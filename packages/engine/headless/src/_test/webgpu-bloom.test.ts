/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BloomParams, type BloomProps } from '@molstar/graphics/canvas3d/passes/bloom';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

const Pdb = 'ATOM      1  C   ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n';
const Size = 128;

describe.skipIf(!WebGPU.module)('bloom on WebGPU', () => {
  // a canvas drawn at the size it was created with (never resized: headless, an export), its luminosity read at that
  // size, not the placeholder's
  it('glows around a bright atom on black, farther the larger the reach', { timeout: 60_000 }, async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: Size, height: Size },
      { backend: 'webgpu' },
    );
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
});
