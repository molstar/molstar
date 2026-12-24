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
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** the frames a side, in pixels */
const Size = 128;

/**
 * 1cbs as spacefill (green, the interiors of its clipped atoms red) at `Size`, seen from 20 Å of its center, the near
 * plane 8 Å in front of the center (through the atoms): a frame with occlusion and the far plane at 50 Å (`near`), at
 * 110 Å (`far`) and at 1000000 Å (`huge`), and one without occlusion (`plain`)
 */
async function drawFrames() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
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
  try {
    await plugin.init();
    const file = path.resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif');
    const data = await plugin.builders.data.rawData({ data: fs.readFileSync(file, 'utf8'), label: '1cbs' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'spacefill',
      color: 'uniform',
      colorParams: { value: Color(0x00ff00) },
      typeParams: {
        interior: {
          color: Color(0xff0000),
          colorStrength: 1,
          substance: { metalness: 0, roughness: 1, bumpiness: 0 },
          substanceStrength: 1,
        },
      },
    });
    const canvas = plugin.canvas3d!;
    const { postprocessing } = canvas.props;
    const setOcclusion = (on: boolean) =>
      canvas.setProps({
        postprocessing: {
          ...postprocessing,
          enabled: true,
          occlusion: on
            ? {
                name: 'on',
                params: {
                  samples: 32,
                  multiScale: { name: 'off', params: {} },
                  distance: 32,
                  bias: 0.8,
                  blurReach: 0.013,
                  blurDepthBias: 0.5,
                  resolutionScale: 0.5,
                  color: Color(0x000000),
                  transparentThreshold: 0.4,
                },
              }
            : { name: 'off', params: {} },
          antialiasing: { name: 'off', params: {} },
        },
      });
    canvas.setProps({
      multiSample: { ...canvas.props.multiSample, mode: 'off' },
      camera: { ...canvas.props.camera, mode: 'perspective' },
      // the fog follows the far plane
      cameraFog: { name: 'off', params: {} },
    });
    setOcclusion(true);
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
    const { center } = canvas.boundingSphere;
    canvas.camera.setState(
      {
        target: Vec3.clone(center),
        position: Vec3.add(Vec3(), center, Vec3.create(0, 0, 20)),
        up: Vec3.create(0, 1, 0),
      },
      0,
    );
    canvas.camera.setFixedClip({ near: 12, far: 1e6 });
    const huge = await frames(3);
    canvas.camera.setFixedClip({ near: 12, far: 110 });
    const far = await frames(3);
    canvas.camera.setFixedClip({ near: 12, far: 50 });
    const near = await frames(3);
    setOcclusion(false);
    const plain = await frames(3);
    return { near, far, huge, plain };
  } finally {
    plugin.dispose();
  }
}

/** the frames, drawn once for the file's tests */
let drawn: ReturnType<typeof drawFrames> | undefined;
const getFrames = () => (drawn ??= drawFrames());

describe.skipIf(!WebGPU.module)('occlusion on a surface close to the near plane on WebGPU', () => {
  // the blur reads the packed view z, the near plane's a marker for the clipped (no occlusion): a surface at a depth
  // that packs to the marker (once 255/256 of the range) has a thin unoccluded line along it, at another place for
  // another far plane. The surface is occluded the same wherever the far plane is
  it('is occluded the same for any far plane', async () => {
    const { near, far } = await getFrames();
    expect(new Set(near).size).toBeGreaterThan(16);
    let max = 0;
    for (let i = 0; i < near.length; ++i) max = Math.max(max, Math.abs(near[i] - far[i]));
    expect(max).toBeLessThan(16);
  });

  // the blur and the upsampling compare view z by the packed depth's steps: 24 bits, 0.06 Å of a range of 1000000 Å
  // (16 bits: 15 Å, the occlusion blurred across the atoms and past their edges)
  it('is occluded the same in a scene of 100 µm', async () => {
    const { near, huge } = await getFrames();
    let count = 0;
    for (let i = 0; i < near.length; ++i) {
      if (Math.abs(near[i] - huge[i]) > 8) ++count;
    }
    // about 20 values of the frame, the largest 32; 16 bits: 2300, the largest 164
    expect(count).toBeLessThan(200);
  });

  // the interiors of the atoms the near plane clips (red) are not occluded, the atoms' surfaces (green) are: the blur
  // skips the near plane's texels, and the upsampling takes them for a pixel at the near plane (their depth unpacks to
  // it). A few pixels at an interior's edge take a surface's texel (the occlusion at half the size)
  it('leaves the interiors of clipped atoms unoccluded', async () => {
    const { near, plain } = await getFrames();
    let interior = 0;
    let occluded = 0;
    let surface = 0;
    let surfaceSum = 0;
    for (let i = 0; i < plain.length; i += 4) {
      if (plain[i] > 40 && plain[i + 1] < plain[i] / 2) {
        ++interior;
        if (Math.abs(near[i] - plain[i]) > 2) ++occluded;
      } else if (plain[i + 1] > 40 && plain[i] < plain[i + 1] / 2) {
        ++surface;
        surfaceSum += plain[i + 1] - near[i + 1];
      }
    }
    expect(interior).toBeGreaterThan(1000);
    expect(surface).toBeGreaterThan(1000);
    // about 30 pixels; some 900 with the marker unpacking to a depth off the near plane, 1000 with its texels blurred
    expect(occluded).toBeLessThan(0.05 * interior);
    expect(surfaceSum / surface).toBeGreaterThan(16);
  });
});
