/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { now } from '@molstar/core/util/now';
import { type Canvas3D, effectProps, type PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { BufferUsage, MapMode, TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ChromaticAberrationEffect, MotionBlurEffect } from '@molstar/screen-effects-extension';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CameraHelperParams } from '@molstar/graphics/canvas3d/helper/camera-helper';
import { WebGPU } from './webgpu-module.js';

/** a grid of atoms */
const Pdb = `${Array.from({ length: 24 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5, Math.floor(i / 4) * 2.5, (i % 3) * 1.5];
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

// 64 texels of 4 bytes: rows of 256 bytes, as buffer copies align them
const Size = 64;

const BlurOn = effectProps(MotionBlurEffect, { name: 'on', params: { shutter: 1, samples: 8 } });
const BlurOff = effectProps(MotionBlurEffect, { name: 'off', params: {} });
/** an effect before antialiasing (FXAA, the plugin's default) that changes no pixel */
const Aberration = effectProps(ChromaticAberrationEffect, { name: 'on', params: { strength: 1e-4 } });

async function readTexture(graphics: WebGPUContext, texture: GPUTexture) {
  const { device } = graphics;
  const buffer = device.createBuffer({ size: Size * Size * 4, usage: BufferUsage.COPY_DST | BufferUsage.MAP_READ });
  const encoder = device.createCommandEncoder();
  encoder.copyTextureToBuffer({ texture }, { buffer, bytesPerRow: Size * 4 }, [Size, Size]);
  device.queue.submit([encoder.finish()]);
  await buffer.mapAsync(MapMode.READ);
  const bytes = Array.from(new Uint8Array(buffer.getMappedRange().slice(0)));
  buffer.destroy();
  return bytes;
}

describe.skipIf(!WebGPU.module)('screen effects of the extension on WebGPU', () => {
  it('blurs the frame after the camera moved, draws one more settled; none while still or after a gap; a copy before antialiasing changes nothing', {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: Size, height: Size },
      { backend: 'webgpu' },
    );
    let texture: GPUTexture | undefined;
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
      const canvas = plugin.canvas3d as Canvas3D;
      const graphics = canvas.graphics as WebGPUContext;
      canvas.effects.add(MotionBlurEffect);
      canvas.effects.add(ChromaticAberrationEffect);
      canvas.commit(true);
      texture = graphics.device.createTexture({
        size: [Size, Size],
        format: 'rgba8unorm',
        usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC,
      });
      canvas.setOutput(graphics.wrapTarget({ color: texture }));
      // single frames, each drawn whole; no occlusion culling, whose first frame after a jump may differ
      canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode: 'off' }, hiZ: { enabled: false } });
      canvas.requestCameraReset({ durationMs: 0 });

      let time = 1000;
      /** a tick `ms` after the last, then a frame where one is due (`force`: always); whether it drew */
      const frame = async (ms: number, force = false) => {
        time += ms;
        canvas.tick(time as now.Timestamp, { manualDraw: true, isSynchronous: true });
        const drew = canvas.renderView({ force, isSynchronous: true });
        await graphics.resources.pending.whenReady();
        return drew;
      };
      /** `props` set, and frames until one is drawn with them (frames wait while their programs compile) */
      const set = async (props: PartialCanvas3DProps) => {
        canvas.setProps(props);
        for (let i = 0; i < 100 && !(await frame(16, true)); ++i) await graphics.resources.pending.whenReady();
      };
      const image = () => readTexture(graphics, texture!);

      await set({});
      for (let i = 0; i < 2; ++i) await frame(16, true);
      const { position, target, up } = canvas.camera.getSnapshot();
      const turned = (angle: number) => {
        const rotation = Mat4.fromRotation(Mat4(), angle, up);
        return Vec3.add(Vec3(), target, Vec3.transformMat4(Vec3(), Vec3.sub(Vec3(), position, target), rotation));
      };
      const still = await image();

      // an effect before antialiasing that changes no pixel: the frame as without it
      await set(Aberration);
      expect(await image()).toEqual(still);
      await set(effectProps(ChromaticAberrationEffect, { name: 'off', params: {} }));

      // the camera still: the frame as without motion blur
      await set(BlurOn);
      expect(await image()).toEqual(still);

      // the camera turned: the frame after it blurred, then one more drawn though nothing changed, settled
      canvas.camera.setState({ position: turned(0.1) }, 0);
      expect(await frame(16)).toBe(true);
      const blurred = await image();
      expect(await frame(16)).toBe(true);
      const settled = await image();
      expect(await frame(16)).toBe(false);
      await set(BlurOff);
      const sharp = await image();
      expect(settled).toEqual(sharp);
      expect(blurred).not.toEqual(sharp);

      // turned back after a gap longer than a frame of motion: a cut, not blurred
      await set(BlurOn);
      canvas.camera.setState({ position: Vec3.clone(position) }, 0);
      expect(await frame(1000)).toBe(true);
      expect(await image()).toEqual(still);
      // turned again with the time gone back (a loop restarted, a video from its first frame): a cut too
      canvas.camera.setState({ position: turned(0.1) }, 0);
      expect(await frame(-500)).toBe(true);
      canvas.camera.setState({ position: Vec3.clone(position) }, 0);
      expect(await frame(-500)).toBe(true);
      expect(await image()).toEqual(still);

      // multi-sampled with the axes shown (the helpers' overlay: the effect then per sample, its camera jittered), the
      // camera still: the frames stop once the samples are in (a jittered sample no move: no frame asked for)
      await set({
        multiSample: { ...canvas.props.multiSample, mode: 'temporal', sampleLevel: 2 },
        camera: {
          ...canvas.props.camera,
          helper: { ...canvas.props.camera.helper, axes: PD.getDefaultValues(CameraHelperParams).axes },
        },
      });
      let frames = 0;
      while (frames < 100 && (await frame(16))) ++frames;
      expect(frames).toBeLessThan(100);
      expect(await frame(16)).toBe(false);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      texture?.destroy();
      plugin.dispose();
    }
  });
});
