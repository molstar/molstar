/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import fs from 'node:fs';
import path from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { Bond, type Structure, StructureElement } from '@molstar/model/model/structure';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 96;
/** about as far as spacefill draws every atom (an earlier end, as the default, draws every atom past it too) */
const Until = 1.15;
const Crambin = fs.readFileSync(path.resolve(import.meta.dirname, '../../../../../data/examples/1crn.cif'), 'utf8');

describe.runIf(!!WebGPU.module)('levels of ball & stick of a structure (WebGPU)', () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  let structure: any;
  let time = now() as number;

  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({
      camera: { ...canvas.props.camera, mode: 'perspective', manualReset: true },
      cameraFog: { name: 'off', params: {} },
      cameraClipping: { ...canvas.props.cameraClipping, far: false },
      multiSample: { mode: 'off' } as never,
      postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } } as never,
    });
    const data = await plugin.builders.data.rawData({ data: Crambin, label: '1crn' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    structure = await plugin.builders.structure.createStructure(model);
  });
  afterAll(() => plugin?.dispose());

  async function image() {
    const canvas = plugin.canvas3d!;
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    await plugin.getImageRaw({ width: Size, height: Size });
    await canvas.graphics.resources.pending.whenReady();
    return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data as ArrayLike<number>);
  }

  /** the camera where the structure's middle has `pixel` Å a pixel */
  function look(pixel: number) {
    const { center } = (structure.data as Structure).boundary.sphere;
    const distance = (pixel * Size) / (2 * Math.tan(plugin.canvas3d!.camera.state.fov / 2));
    plugin.canvas3d!.camera.setState({
      target: center,
      position: Vec3.add(Vec3(), center, Vec3.create(0, 0, distance)),
      up: Vec3.create(0, 1, 0),
    });
  }

  async function draw(type: string, typeParams: object, pixel: number) {
    const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
      type,
      typeParams,
    } as never);
    look(pixel);
    const pixels = await image();
    const kinds = new Set<string>();
    const canvas = plugin.canvas3d!;
    const { pixelRatio } = canvas.graphics;
    // about the middle, where the structure is at each view
    for (let y = Size / 2 - 9; y < Size / 2 + 9; y += 3) {
      for (let x = Size / 2 - 9; x < Size / 2 + 9; x += 3) {
        canvas.requestDraw();
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await canvas.graphics.resources.pending.whenReady();
        const pick = await canvas.asyncIdentify(Vec2.create(x / pixelRatio, y / pixelRatio))?.wait();
        const { loci } = canvas.getLoci(pick?.id);
        if (Bond.isLoci(loci)) kinds.add('bond');
        if (StructureElement.Loci.is(loci)) kinds.add('atom');
      }
    }
    await plugin.build().delete(repr.ref).commit();
    return { pixels, kinds };
  }
  const differing = (a: number[], b: number[]) => {
    let n = 0;
    for (let i = 0; i < a.length; i += 4) if ([0, 1, 2].some((k) => Math.abs(a[i + k] - b[i + k]) > 2)) n += 1;
    return n;
  };
  const Levels = { visuals: ['element-sphere', 'intra-bond'], lodPixelSize: 3, sticksUntil: Until };

  it('is as without levels before their end', async () => {
    const at = 0.1;
    // without a least width: the far double bonds are thinner than a pixel
    const on = await draw('ball-and-stick', { ...Levels, stickMinPixels: 0 }, at);
    const off = await draw('ball-and-stick', { ...Levels, lodPixelSize: 0 }, at);
    expect(on.kinds).toEqual(new Set(['bond', 'atom']));
    expect(off.kinds).toEqual(on.kinds);
    expect(differing(on.pixels, off.pixels)).toBe(0);
  });

  it('draws its sticks at least `stickMinPixels` wide', { tags: ['medium'] }, async () => {
    // 0.5 Å a pixel: sticks 0.3 Å thick, thinner than a pixel; the covered pixels grow with the least width
    const covered = async (stickMinPixels: number) => {
      const { pixels } = await draw('ball-and-stick', { ...Levels, stickMinPixels }, 0.5);
      return differing(pixels, new Array(pixels.length).fill(255));
    };
    const [none, one, three] = [await covered(0), await covered(1), await covered(3)];
    expect(one).toBeGreaterThan(none * 1.1);
    expect(three).toBeGreaterThan(one * 1.1);
  });

  it('draws them no thinner than a pixel of the target where its resolution is lower', {
    tags: ['medium'],
  }, async () => {
    const { graphics, camera } = plugin.canvas3d!;
    graphics.setPixelScale(0.5);
    try {
      for (const mode of ['perspective', 'orthographic'] as const) {
        camera.setState({ mode });
        const at = async (stickMinPixels: number) =>
          (await draw('ball-and-stick', { ...Levels, stickMinPixels }, 0.5)).pixels;
        // half a pixel of the target and a whole one
        const [none, half, whole] = [await at(0), await at(1), await at(2)];
        expect(differing(none, whole)).toBeGreaterThan(50);
        expect(differing(half, whole)).toBeLessThan(5);
        // nor wider
        expect(differing(whole, await at(4))).toBeGreaterThan(200);
      }
    } finally {
      graphics.setPixelScale(1);
      camera.setState({ mode: 'perspective' });
    }
  });

  it('is as spacefill past it, its atoms picked', { tags: ['medium'] }, async () => {
    const at = 1.4;
    const on = await draw('ball-and-stick', Levels, at);
    const off = await draw('ball-and-stick', { ...Levels, lodPixelSize: 0 }, at);
    const shading = { bumpFrequency: 5, density: 0.1 };
    const solid = await draw('spacefill', { lodPixelSize: 3, ...shading }, at);
    expect(on.kinds).toEqual(new Set(['atom']));
    expect(differing(on.pixels, solid.pixels)).toBe(0);
    expect(differing(on.pixels, off.pixels)).toBeGreaterThan(100);
  });
});
