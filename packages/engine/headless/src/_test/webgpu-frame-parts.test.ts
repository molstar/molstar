/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { Color } from '@molstar/core/util/color';
import { Canvas3D, type Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import type { DrawPass } from '@molstar/graphics/canvas3d/passes/draw';
import type { PassBuilder } from '@molstar/graphics/canvas3d/passes/pass-builder';
import type { RenderContext } from '@molstar/graphics/canvas3d/util';
import type { ICamera } from '@molstar/graphics/canvas3d/camera';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { BufferUsage, MapMode, TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import type { Representation } from '@molstar/graphics/repr/representation';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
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

async function createPlugin() {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: Size, height: Size },
    { backend: 'webgpu' },
  );
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const added = await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
  plugin.canvas3d!.commit(true);
  const repr: Representation.Any = added.cell!.obj!.data.repr;
  return { plugin, repr, graphics: plugin.canvas3d!.graphics as WebGPUContext };
}

/** A view of `canvas` into a texture of its own; `turned`: about the y axis, on another background */
function setupView(canvas: Canvas3D, graphics: WebGPUContext, turned: boolean) {
  const texture = graphics.device.createTexture({
    size: [Size, Size],
    format: 'rgba8unorm',
    usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC,
  });
  canvas.setOutput(graphics.wrapTarget({ color: texture }));
  canvas.requestCameraReset({ durationMs: 0 });
  // single frames: no accumulation, the frame drawn whole each time
  const p = canvas.props;
  const props: Partial<Canvas3DProps> = { multiSample: { ...p.multiSample, mode: 'off' } };
  if (turned) {
    const { position, target, up } = canvas.camera.getSnapshot();
    const turn = Mat4.fromRotation(Mat4(), Math.PI / 3, Vec3.unitY);
    const offset = Vec3.transformMat4(Vec3(), Vec3.sub(Vec3(), position, target), turn);
    canvas.camera.setState({ position: Vec3.add(Vec3(), target, offset), up: Vec3.clone(up) }, 0);
    props.renderer = { ...p.renderer, backgroundColor: Color(0x202040) };
  }
  canvas.setProps(props);
  return texture;
}

/** The default frame of the draw pass, composed of its parts as an embedder would (`DrawPass.planFrame`) */
function planDefault(b: PassBuilder, view: RenderContext<ICamera>, props: Canvas3DProps, draw: DrawPass) {
  const spec = draw.planFrame(view, props);
  const target = draw.planScene(b, view, spec, props);
  draw.planHelpers(b, view, spec, target);
  const image = draw.planOutput(b, view, spec, props);
  draw.planAfterChain(b, view, image);
  draw.presentMarking(b, view, spec, props, image);
}

describe.skipIf(!WebGPU.module)('frames of views on WebGPU', () => {
  it('draws two views into textures in one frame scope, each as drawn alone', {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const shared = await createPlugin();
    const alone = await createPlugin();
    const canvases: Canvas3D[] = [];
    const textures: GPUTexture[] = [];
    try {
      const make = (ctx: typeof shared) => {
        const b = Canvas3D.create(
          ctx.plugin.canvas3dContext!,
          ctx.plugin.canvas3d!.props,
          {},
          {
            effects: DefaultCanvasEffects,
          },
        );
        b.add(ctx.repr);
        b.commit(true);
        canvases.push(b);
        return b;
      };
      const views = [
        { canvas: shared.plugin.canvas3d!, turned: false },
        { canvas: make(shared), turned: true },
      ];
      for (const v of views) textures.push(setupView(v.canvas, shared.graphics, v.turned));
      const aloneB = make(alone);
      alone.plugin.canvas3d!.remove(alone.repr);
      alone.plugin.canvas3d!.commit(true);
      const aloneTexture = setupView(aloneB, alone.graphics, true);
      textures.push(aloneTexture);

      let time = now();
      for (let i = 0; i < 6; ++i) {
        // a host's loop: the views ticked without drawing, then drawn in one frame scope
        shared.graphics.beginFrame();
        for (const { canvas } of views) {
          canvas.tick((time += 1000) as now.Timestamp, { manualDraw: true, isSynchronous: true });
          canvas.renderView({ force: true, isSynchronous: true });
        }
        shared.graphics.endFrame();
        await shared.graphics.resources.pending.whenReady();
        aloneB.tick((time += 1000) as now.Timestamp, { manualDraw: true, isSynchronous: true });
        aloneB.renderView({ force: true, isSynchronous: true });
        await alone.graphics.resources.pending.whenReady();
      }
      expect(shared.graphics.takeErrors()).toEqual([]);
      const [a, b] = [await readTexture(shared.graphics, textures[0]), await readTexture(shared.graphics, textures[1])];
      expect(a).not.toEqual(b);
      expect(b).toEqual(await readTexture(alone.graphics, aloneTexture));

      // a frame composed of the parts by the host (`renderView`'s `plan`): the default's image
      const defaultImage = b;
      let planned = 0;
      const plan = (...args: Parameters<typeof planDefault>) => {
        planned += 1;
        planDefault(...args);
      };
      for (let i = 0; i < 2; ++i) {
        expect(views[1].canvas.renderView({ force: true, isSynchronous: true, plan })).toBe(true);
        await shared.graphics.resources.pending.whenReady();
      }
      expect(planned).toBe(2);
      expect(await readTexture(shared.graphics, textures[1])).toEqual(defaultImage);
    } finally {
      for (const texture of textures) texture.destroy();
      for (const c of canvases) c.dispose();
      shared.plugin.dispose();
      alone.plugin.dispose();
    }
  });
  it.for(['on', 'temporal'] as const)(
    "prepares the copy the host's afterChain layer is drawn into (multi-sampling %s)",
    {
      tags: ['medium'],
      timeout: 120_000,
    },
    async (mode) => {
      const { plugin, graphics } = await createPlugin();
      const canvas = plugin.canvas3d!;
      const texture = setupView(canvas, graphics, false);
      try {
        const { pending } = graphics.resources;
        let time = now();
        const frame = () => {
          canvas.tick((time += 1000) as now.Timestamp, { manualDraw: true, isSynchronous: true });
          return canvas.renderView({ force: true, isSynchronous: true });
        };
        // multi-sampled, the average into the output without a copy (temporal: its first frame's sample, lazily):
        // drawn and its pipelines compiled
        canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode, sampleLevel: 1 } });
        for (let i = 0; i < 2; ++i) {
          frame();
          await pending.whenReady();
        }
        // the host's layer over the average: drawn into a copy of it, never into the compose target
        let drawn = 0;
        canvas.layers.set('afterChain', () => {
          drawn += 1;
        });
        await canvas.prepare();
        await pending.whenReady();
        const count = pending.trackedCount;
        expect(frame()).toBe(true);
        expect(drawn).toBe(1);
        // nothing compiled by the first frame (the copy into the colour target, `multi-sample-compose`): prepared
        expect(pending.trackedSince(count).filter((l) => l.startsWith('pipeline'))).toEqual([]);
        await pending.whenReady();
        expect(graphics.takeErrors()).toEqual([]);
      } finally {
        texture.destroy();
        plugin.dispose();
      }
    },
  );
});
