/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createRequire } from 'node:module';
import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import type { PluginContext } from '@molstar/engine/context';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Pdb = 'ATOM      1  C   ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n';
const Size = 96;

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  glModule(1, 1)?.getExtension('STACKGL_destroy_context')?.destroy();
} catch {
  glModule = undefined;
}

/**
 * Two spacefills of an atom whose lod ranges meet: one's max less the overlap the other's min, the same overlap. The one
 * fading out keeps the pixels the other fading in drops (`fadeLod`, `fade_lod`): as many drawn as by one object, each
 * of the two about its share; without levels and with (spheres of a pixel size: their draws' `uLod` their own)
 */
async function splitsBand(plugin: PluginContext) {
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: Pdb, label: 'atom' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const canvas = plugin.canvas3d!;
  const graphics = canvas.graphics;
  canvas.setProps((p) => ({
    multiSample: { ...p.multiSample, mode: 'off' },
    postprocessing: { ...p.postprocessing, antialiasing: { name: 'off', params: {} } },
    renderer: { ...p.renderer, backgroundColor: Color(0x000000) },
  }));
  const image = async () => {
    canvas.requestCameraReset({ durationMs: 0 });
    for (let i = 0; i < 4; ++i) {
      canvas.requestDraw();
      canvas.tick(now(), { isSynchronous: true });
      await graphics.resources.pending.whenReady();
    }
    const passes = plugin.canvas3dContext!.passes;
    return graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size);
  };
  /** pixels drawn, those mostly red, those mostly blue */
  const count = (img: Uint8Array) => {
    let drawn = 0;
    let red = 0;
    let blue = 0;
    for (let i = 0; i < img.length; i += 4) {
      if (img[i] + img[i + 1] + img[i + 2] < 8) continue;
      drawn += 1;
      if (img[i] > img[i + 2]) red += 1;
      else blue += 1;
    }
    return { drawn, red, blue };
  };
  const add = (color: number, extra: object) =>
    plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'spacefill',
      typeParams: extra,
      color: 'uniform',
      colorParams: { value: color },
    } as never);
  const remove = async (ref: string) => plugin.build().delete(ref).commit();

  const whole = await add(0xff0000, {});
  const one = count(await image());
  expect(one.drawn).toBeGreaterThan(200);
  await remove(whole.ref);
  // the atom's center's distance from the camera reset's view: a band over its front half (its radius about 1.7 Å)
  const { position, target: center } = canvas.camera.state;
  const d = Vec3.distance(position, center);
  const overlap = 4;
  const max = d + 0.5;
  for (const levels of [{}, { lodPixelSize: 2 }]) {
    const fine = await add(0xff0000, { ...levels, lod: Vec3.create(-1, max, overlap) });
    const coarse = await add(0x0000ff, { ...levels, lod: Vec3.create(max - overlap, 1e7, overlap) });
    const both = count(await image());
    const levelCounts = canvas
      .getRenderObjects()
      .map((o) => (o.values as { lodLevels?: { ref: { value?: unknown[] } } }).lodLevels?.ref.value?.length ?? 0);
    if ('lodPixelSize' in levels) expect(Math.min(...levelCounts)).toBeGreaterThan(1);
    // each pixel by one: as many drawn as by one object, both objects' a part (288 and 860 of 1,148 here)
    expect(Math.abs(both.drawn - one.drawn)).toBeLessThanOrEqual(2);
    expect(both.red).toBeGreaterThan(one.drawn * 0.1);
    expect(both.blue).toBeGreaterThan(one.drawn * 0.1);
    await remove(fine.ref);
    await remove(coarse.ref);
  }
}

describe.skipIf(!WebGPU.module)("two objects' lod ranges meeting on WebGPU", () => {
  it('splits the pixels of their band between them, as one object covers them', { timeout: 60_000 }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await splitsBand(plugin);
    } finally {
      plugin.dispose();
    }
  });
});

describe("two objects' lod ranges meeting on WebGL", () => {
  (glModule ? it : it.skip)(
    'splits the pixels of their band between them, as one object covers them',
    { tags: ['medium'], timeout: 60_000 },
    async () => {
      const plugin = new HeadlessPluginContext(
        { gl: glModule! },
        DefaultPluginSpec(),
        { width: Size, height: Size },
        {},
      );
      try {
        await splitsBand(plugin);
      } finally {
        plugin.dispose();
      }
    },
  );
});
