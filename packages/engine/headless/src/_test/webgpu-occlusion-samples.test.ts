/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import fs from 'node:fs';
import path from 'node:path';
import { now } from '@molstar/core/util/now';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { SsaoParams } from '@molstar/graphics/canvas3d/passes/params';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** the frames a side, in pixels */
const Size = 128;

/**
 * A structure as white spacefill without light on black (a pixel's red is how much the occlusion leaves of it), atoms
 * `sizeFactor` times their radius: `frames` draws and returns the last frame, `setOcclusion` the occlusion (off with 0
 * `samples`), the multi-sampling (off without `sampleLevel`, each sample its own occlusion) and its resolution
 */
async function createScene(source: string, format: 'mmcif' | 'pdb', sizeFactor: number) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  // disposed here where the scene fails: the next test's plugin needs the device
  try {
    // Node has no `ImageData` (`readDrawingBuffer` returns one); the setup restores stubbed globals after the file
    if (typeof ImageData === 'undefined') {
      vi.stubGlobal(
        'ImageData',
        class {
          constructor(
            readonly data: Uint8ClampedArray,
            readonly width: number,
            readonly height: number,
          ) {}
        },
      );
    }
    await plugin.init();
    const data = await plugin.builders.data.rawData({ data: source, label: 'structure' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, format);
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'spacefill',
      color: 'uniform',
      colorParams: { value: Color(0xffffff) },
      typeParams: { ignoreLight: true, sizeFactor },
    });
    const canvas = plugin.canvas3d!;
    const { postprocessing } = canvas.props;
    const setOcclusion = (samples: number, sampleLevel?: number, resolutionScale = 0.5) =>
      canvas.setProps({
        multiSample: {
          ...canvas.props.multiSample,
          mode: sampleLevel === undefined ? 'off' : 'on',
          sampleLevel: sampleLevel ?? 0,
          reuseOcclusion: false,
        },
        camera: { ...canvas.props.camera, mode: 'perspective' },
        cameraFog: { name: 'off', params: {} },
        renderer: { ...canvas.props.renderer, backgroundColor: Color(0x000000) },
        postprocessing: {
          ...postprocessing,
          enabled: true,
          occlusion:
            samples > 0
              ? { name: 'on', params: { ...PD.getDefaultValues(SsaoParams), samples, resolutionScale } }
              : { name: 'off', params: {} },
          antialiasing: { name: 'off', params: {} },
        },
      });
    setOcclusion(32);
    canvas.handleResize();
    const graphics = canvas.graphics as WebGPUContext;
    let time = now();
    // the pipelines of the first frames compile in the background: the last of `count` read
    const frames = async (count: number) => {
      for (let i = 0; i < count; ++i) {
        canvas.commit(true);
        canvas.requestDraw();
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await graphics.resources.pending.whenReady();
      }
      return Uint8ClampedArray.from((await graphics.readDrawingBuffer()).data);
    };
    await frames(1);
    return { plugin, canvas, frames, setOcclusion };
  } catch (e) {
    plugin.dispose();
    throw e;
  }
}

describe.skipIf(!WebGPU.module)('occlusion samples on WebGPU', () => {
  // a sample reads the depth at the centre of its pixel, up to half a pixel away, where a tilted surface is nearer than
  // at the sample: counted as an occluder once a pixel is about 1 Å, the more the steeper. The depth read is taken to
  // the sample along the pixel's tangent plane
  it('does not occlude a flat surface by itself', async () => {
    // an atom of 3400 Å, seen from 4000 Å at 60° to its normal: 30 Å a pixel, as good as flat
    const atom = 'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n';
    const { plugin, canvas, frames, setOcclusion } = await createScene(atom, 'pdb', 2000);
    try {
      const radius = 3400;
      const tilt = Math.PI / 3;
      canvas.camera.setState(
        {
          target: Vec3.create(0, 0, radius),
          position: Vec3.create(4000 * Math.sin(tilt), 0, radius + 4000 * Math.cos(tilt)),
          up: Vec3.create(0, 1, 0),
        },
        0,
      );
      canvas.camera.setFixedClip({ near: 200, far: 80000 });
      const occluded = await frames(3);
      setOcclusion(0);
      const plain = await frames(3);
      let surface = 0;
      let sum = 0;
      for (let y = Size / 4; y < (3 * Size) / 4; ++y) {
        for (let x = Size / 4; x < (3 * Size) / 4; ++x) {
          const i = 4 * (y * Size + x);
          if (plain[i] < 250) continue;
          ++surface;
          sum += plain[i] - occluded[i];
        }
      }
      expect(surface).toBeGreaterThan(1000);
      // 25 of 255 without the tangent plane
      expect(sum / surface).toBeLessThan(2);
    } finally {
      plugin.dispose();
    }
  });

  // multi-sampling's samples that draw their own occlusion have a kernel each (`SsaoPass.kernel`): 16 samples of 32 are
  // as 256 samples each, where with one kernel they keep a frame's noise (a mean of 2.6 off, 1.2 with a kernel each)
  it('accumulates the kernels of multi-sampling', { tags: ['medium'] }, async () => {
    const file = path.resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif');
    const { plugin, canvas, frames, setOcclusion } = await createScene(fs.readFileSync(file, 'utf8'), 'mmcif', 1);
    try {
      const { center } = canvas.boundingSphere;
      canvas.camera.setState(
        {
          target: Vec3.clone(center),
          position: Vec3.add(Vec3(), center, Vec3.create(0, 0, 45)),
          up: Vec3.create(0, 1, 0),
        },
        0,
      );
      canvas.camera.setFixedClip({ near: 15, far: 85 });
      setOcclusion(256, 4);
      const reference = await frames(3);
      setOcclusion(32, 4);
      const accumulated = await frames(3);
      let surface = 0;
      let sum = 0;
      for (let i = 0; i < reference.length; i += 4) {
        if (reference[i] < 8) continue;
        ++surface;
        sum += Math.abs(accumulated[i] - reference[i]);
      }
      expect(surface).toBeGreaterThan(1000);
      expect(sum / surface).toBeLessThan(1.8);
    } finally {
      plugin.dispose();
    }
  });

  // the normal is of a pixel and its neighbours in the full depth: at half the resolution a texel of the pass away is
  // two pixels, the normals of small features off (a mean of 14.4 off the full resolution's, 10.6 with the adjacent ones)
  it('takes the normal from adjacent pixels at half the resolution', { tags: ['medium'] }, async () => {
    const file = path.resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif');
    const { plugin, canvas, frames, setOcclusion } = await createScene(fs.readFileSync(file, 'utf8'), 'mmcif', 1);
    try {
      const { center } = canvas.boundingSphere;
      canvas.camera.setState(
        {
          target: Vec3.clone(center),
          position: Vec3.add(Vec3(), center, Vec3.create(0, 0, 60)),
          up: Vec3.create(0, 1, 0),
        },
        0,
      );
      canvas.camera.setFixedClip({ near: 35, far: 100 });
      setOcclusion(256, undefined, 1);
      const reference = await frames(3);
      setOcclusion(256, undefined, 0.5);
      const half = await frames(3);
      let surface = 0;
      let sum = 0;
      for (let i = 0; i < reference.length; i += 4) {
        if (reference[i] < 8) continue;
        ++surface;
        sum += Math.abs(half[i] - reference[i]);
      }
      expect(surface).toBeGreaterThan(1000);
      expect(sum / surface).toBeLessThan(12.5);
    } finally {
      plugin.dispose();
    }
  });
});
