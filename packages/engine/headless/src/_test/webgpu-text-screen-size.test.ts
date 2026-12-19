/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { TextBuilder } from '@molstar/graphics/geo/geometry/text/text-builder';
import * as Shape from '@molstar/graphics/geo/shape/shape';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// @module-tag medium

const Size = 128;
/** The camera's distances to the label */
const Near = 30;
const Far = 60;

// the glyphs are drawn into a font atlas, which Node has no canvas for: a stand-in that draws none, so the label's
// background plane is what is measured (its quad the glyphs', scaled alike)
beforeAll(() => {
  const context = {
    measureText: () => ({ width: 8 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) });
});
afterAll(() => {
  // the module state put back (files share their worker's modules): the canvas module and its atlases
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

/** A label at the origin on a red background, as a representation of its own */
function labelRepr(props: PD.Values<Text.Params>) {
  return ShapeRepresentation((_, __, ___, text?: Text) => {
    const builder = TextBuilder.create(props, 1, 1, text);
    builder.add('A', 0, 0, 0, 0, 1, 0);
    return Shape.create(
      'label',
      {},
      builder.getText(),
      () => Color(0x000000),
      () => 1,
      () => 'label',
    );
  }, Text.Utils);
}

/** The rows of the image's center column that are red: the label's height in pixels */
function redHeight({ data, width, height }: { data: Uint8ClampedArray; width: number; height: number }) {
  let count = 0;
  const x = Math.floor(width / 2);
  for (let y = 0; y < height; ++y) {
    const i = (y * width + x) * 4;
    if (data[i] > 160 && data[i + 1] < 100 && data[i + 2] < 100) count += 1;
  }
  return count;
}

describe.skipIf(!WebGPU.module)('text sized on screen on WebGPU', () => {
  // a label sized on screen keeps its height in pixels at two distances; in world units it halves at twice the distance
  it('keeps a screen-sized label its pixels at any distance', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const canvas = plugin.canvas3d!;
      const base = {
        ...PD.getDefaultValues(Text.Params),
        background: true,
        backgroundColor: Color(0xff0000),
        backgroundOpacity: 1,
      };
      let time = 0;
      const image = () => plugin.getImageRaw({ width: Size, height: Size });
      const heights = async (props: Partial<PD.Values<Text.Params>>) => {
        const repr = labelRepr({ ...base, ...props });
        await repr.createOrUpdate({ ...base, ...props }, {}).run();
        canvas.add(repr);
        canvas.commit(true);
        const out: number[] = [];
        for (const distance of [Near, Far]) {
          canvas.camera.setState({ position: Vec3.create(0, 0, distance), target: Vec3(), up: Vec3.unitY }, 0);
          // the text's pipelines compile in the background: drawn once they are ready
          for (let i = 0; i < 20 && redHeight(await image()) === 0; i++) {
            canvas.requestDraw();
            canvas.tick((time += 1000) as never, { isSynchronous: true });
            await canvas.graphics.resources.pending.whenReady();
          }
          out.push(redHeight(await image()));
        }
        canvas.remove(repr);
        canvas.commit(true);
        return out;
      };

      // the background's height: 1 / 1.25 + 2 margins (0.4 of the margin 0.2) units, of 24 CSS pixels each
      const [screenNear, screenFar] = await heights({ screenSize: 24 });
      expect(Math.abs(screenNear - 0.96 * 24)).toBeLessThanOrEqual(1);
      expect(Math.abs(screenFar - screenNear)).toBeLessThanOrEqual(1);

      const [worldNear, worldFar] = await heights({ sizeFactor: 10 });
      expect(worldNear).toBeGreaterThan(10);
      expect(Math.abs(worldFar - worldNear / 2)).toBeLessThanOrEqual(1);
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  }, 60_000);
});
