/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BloomParams, type BloomProps } from '@molstar/graphics/canvas3d/passes/bloom';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Pdb = 'ATOM      1  C   ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n';
const Size = 128;

/** Node has no `ImageData` (`readDrawingBuffer` returns one); the setup restores stubbed globals after the file */
class TestImageData {
  constructor(
    readonly data: Uint8ClampedArray,
    readonly width: number,
    readonly height: number,
  ) {}
}

describe.skipIf(!WebGPU.module)('bloom on WebGPU', () => {
  // a canvas drawn at the size it was created with (never resized: headless, an export), its luminosity read at that
  // size, not the placeholder's
  it('glows around a bright atom on black, farther the larger the reach', { timeout: 60_000 }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    if (typeof ImageData === 'undefined') vi.stubGlobal('ImageData', TestImageData);
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'atom' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'spacefill',
        color: 'uniform',
        colorParams: { value: 0xffaa00 },
      });
      const canvas = plugin.canvas3d!;
      const graphics = canvas.graphics as WebGPUContext;
      canvas.setProps((p) => ({
        multiSample: { ...p.multiSample, mode: 'off' },
        renderer: { ...p.renderer, backgroundColor: Color(0x000000) },
      }));
      canvas.requestCameraReset({ durationMs: 0 });
      const image = async (bloom: { name: 'off'; params: {} } | { name: 'on'; params: BloomProps }) => {
        canvas.setProps({ postprocessing: { bloom } });
        for (let i = 0; i < 4; ++i) {
          canvas.requestDraw();
          canvas.tick(now(), { isSynchronous: true });
          await graphics.resources.pending.whenReady();
        }
        return new Uint8Array((await graphics.readDrawingBuffer()).data);
      };
      // the red of the center row at x
      const red = (img: Uint8Array, x: number) => img[((Size >> 1) * Size + x) * 4];
      const on = (reach: number): { name: 'on'; params: BloomProps } => ({
        name: 'on',
        params: { ...PD.getDefaultValues(BloomParams), mode: 'luminosity', threshold: 0, reach },
      });
      const off = await image({ name: 'off', params: {} });
      // the atom's edge on the center row, then a pixel a little and one far outside it
      let edge = Size >> 1;
      while (edge < Size - 1 && red(off, edge + 1) > 0) edge++;
      const near = edge + 3;
      const far = Math.min(Size - 1, edge + 20);
      expect(red(off, near)).toBe(0);
      // in heights of the image: about four levels of the 128-pixel image's five, and all five
      const mid = await image(on(0.11));
      const wide = await image(on(0.25));
      expect(red(mid, near)).toBeGreaterThan(30);
      expect(red(wide, far)).toBeGreaterThan(red(mid, far));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  // the emitters are dimmed behind the transparent layer's depth: an opaque scene draws none, and the target still
  // holds that of the last transparent object
  it('glows the same once a transparent object in front is gone', { tags: ['medium'], timeout: 60_000 }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    if (typeof ImageData === 'undefined') vi.stubGlobal('ImageData', TestImageData);
    try {
      await plugin.init();
      const { structure: builder, data: dataBuilder } = plugin.builders;
      const data = await dataBuilder.rawData({ data: Pdb, label: 'atom' });
      const model = await builder.createModel(await builder.parseTrajectory(data, 'pdb'));
      const structure = await builder.createStructure(model);
      await builder.representation.addRepresentation(structure, {
        type: 'spacefill',
        typeParams: { emissive: 0.8, sizeFactor: 1 },
        color: 'uniform',
        colorParams: { value: 0xffaa00 },
      });
      const canvas = plugin.canvas3d!;
      const graphics = canvas.graphics as WebGPUContext;
      canvas.setProps((p) => ({
        multiSample: { ...p.multiSample, mode: 'off' },
        renderer: { ...p.renderer, backgroundColor: Color(0x000000) },
        postprocessing: {
          ...p.postprocessing,
          bloom: { name: 'on', params: { ...PD.getDefaultValues(BloomParams), mode: 'emissive', reach: 0.25 } },
        },
      }));
      canvas.requestCameraReset({ durationMs: 0 });
      let view: ReturnType<typeof canvas.camera.getSnapshot> | undefined;
      const glow = async () => {
        canvas.commit(true);
        // the first view's, whatever is added to the scene
        if (view) canvas.camera.setState(view, 0);
        for (let i = 0; i < 4; ++i) {
          canvas.requestDraw();
          canvas.tick(now(), { isSynchronous: true });
          await graphics.resources.pending.whenReady();
        }
        const { data } = await graphics.readDrawingBuffer();
        let sum = 0;
        for (let i = 0; i < data.length; i += 4) sum += data[i];
        return sum;
      };
      const before = await glow();
      view = canvas.camera.getSnapshot();
      const cover = await builder.representation.addRepresentation(structure, {
        type: 'spacefill',
        typeParams: { alpha: 0.6, sizeFactor: 2 },
        color: 'uniform',
        colorParams: { value: 0x000000 },
      });
      expect(await glow()).toBeLessThan(before * 0.9);
      await plugin.build().delete(cover!).commit();
      expect(Math.abs((await glow()) - before)).toBeLessThan(before * 0.01);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  // the emitters' depth is a little before what the color render stored (`emissiveDepth`), but not the caps', ordered by less than that
  it('does not glow through the cut of a larger atom around the emitter', { timeout: 60_000 }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    if (typeof ImageData === 'undefined') vi.stubGlobal('ImageData', TestImageData);
    try {
      await plugin.init();
      const { structure: builder, data: dataBuilder } = plugin.builders;
      const data = await dataBuilder.rawData({ data: Pdb, label: 'atom' });
      const model = await builder.createModel(await builder.parseTrajectory(data, 'pdb'));
      const structure = await builder.createStructure(model);
      const add = (typeParams: { emissive?: number; sizeFactor: number }) =>
        builder.representation.addRepresentation(structure, {
          type: 'spacefill',
          typeParams,
          color: 'uniform',
          colorParams: { value: 0xffaa00 },
        });
      await add({ emissive: 0.8, sizeFactor: 0.5 });
      const canvas = plugin.canvas3d!;
      const graphics = canvas.graphics as WebGPUContext;
      const bloomParams = { ...PD.getDefaultValues(BloomParams), mode: 'emissive' as const, reach: 0.25 };
      canvas.setProps((p) => ({
        multiSample: { ...p.multiSample, mode: 'off' },
        renderer: { ...p.renderer, backgroundColor: Color(0x000000) },
        cameraFog: { name: 'off', params: {} },
      }));
      canvas.commit(true);
      canvas.requestCameraReset({ durationMs: 0 });
      canvas.tick(now(), { isSynchronous: true });
      /** the light bloom adds, the near plane through the middle of the atom */
      const glow = async () => {
        const distance = 10;
        canvas.commit(true);
        canvas.setProps((p) => ({ cameraClipping: { ...p.cameraClipping, minNear: distance } }));
        const sums: number[] = [];
        for (const on of [false, true]) {
          canvas.setProps({
            postprocessing: { bloom: on ? { name: 'on', params: bloomParams } : { name: 'off', params: {} } },
          });
          for (let i = 0; i < 4; ++i) {
            const fov = 2 * Math.atan(4 / distance);
            canvas.camera.setState(
              {
                position: Vec3.create(0, 0, distance),
                target: Vec3.create(0, 0, 0),
                fov,
                radius: distance,
                radiusMax: distance,
              },
              0,
            );
            canvas.requestDraw();
            canvas.tick(now(), { isSynchronous: true });
            await graphics.resources.pending.whenReady();
          }
          const { data } = await graphics.readDrawingBuffer();
          let sum = 0;
          for (let i = 0; i < data.length; i += 4) sum += data[i];
          sums.push(sum);
        }
        return sums[1] - sums[0];
      };
      expect(await glow()).toBeGreaterThan(100_000);
      await add({ sizeFactor: 1 });
      // but for the rounding of the composed image
      expect(Math.abs(await glow())).toBeLessThan(1000);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});
