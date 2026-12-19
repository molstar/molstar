/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StatsDisplayParams } from '@molstar/graphics/canvas3d/helper/stats-display';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 128;

// a font of filled glyphs (no canvas in Node): that text is drawn is tested, not what it reads
beforeAll(() => {
  const context = {
    measureText: (text: string) => ({ width: 16 * text.length, actualBoundingBoxLeft: 0, actualBoundingBoxRight: 16 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({
      data: new Uint8ClampedArray(w * h * 4).fill(255),
    }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) });
});
afterAll(() => {
  setCanvasModule(undefined);
  clearFontAtlasCache();
});

describe.skipIf(!WebGPU.module)('the stats display', () => {
  it('draws its text on the canvas where on, set again as frames are drawn, and none where off', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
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
      const canvas = plugin.canvas3d!;
      canvas.setProps({
        camera: { helper: { axes: { name: 'off', params: {} }, scale: { name: 'off', params: {} } } },
      });
      let time = now();
      /** the canvas's own pixels after `frames` frames (not an image pass's: the display is the canvas's alone) */
      const draw = async (frames: number) => {
        for (let i = 0; i < frames; ++i) {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 16) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        }
        return Array.from((await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data);
      };
      const off = await draw(3);
      expect(new Set(off).size).toBeLessThan(4);

      canvas.setProps({ stats: { name: 'on', params: { ...PD.getDefaultValues(StatsDisplayParams), interval: 100 } } });
      const on = await draw(3);
      // dark glyphs on the background
      expect(on.filter((v, i) => v !== off[i]).length).toBeGreaterThan(200);
      expect(canvas.props.stats.name).toBe('on');

      canvas.setProps({ stats: { name: 'off', params: {} } });
      expect(await draw(3)).toEqual(off);
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  }, 60_000);
});
