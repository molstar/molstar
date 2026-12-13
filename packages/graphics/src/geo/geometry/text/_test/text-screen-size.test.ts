/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Text, TextStride } from '@molstar/graphics/geo/geometry/text/text';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { hasCameraBounds } from '@molstar/graphics/gl/draw-table';
import type { GraphicsRenderable } from '@molstar/graphics/gl/renderable';
import { createTextureImage } from '@molstar/graphics/gl/renderable/util';

function values(props: Partial<PD.Values<Text.Params>> = {}) {
  return Text.Utils.createValuesSimple(Text.createEmpty(), props, ColorNames.orange, 1);
}

/** One glyph of a label at the origin: its depth 1, its corners 2 left and right, 1 up and down */
function glyph() {
  const data = new Float32Array(TextStride);
  data.set([0, 0, 0, 0, 1, 0, 0, 0, -2, 1, 2, -1, 0, 0, 1, 1]);
  return Text.create(createTextureImage(0, 1, Uint8Array), data, 1);
}

const asRenderable = (v: ReturnType<typeof values>) => v as unknown as GraphicsRenderable['values'];

describe('text sized on screen', () => {
  it('is in world units by default, as a mesh', () => {
    expect(Text.Params.screenSize.defaultValue).toBe(0);
    expect(Text.Params.screenSize.defaultValue).toBe(Mesh.Params.screenSize.defaultValue);
    expect(values().uScreenSize.ref.value).toBe(0);
    expect(hasCameraBounds(asRenderable(values()))).toBe(false);
  });

  it('carries the screen size in its values and updates it with the props', () => {
    const v = values({ screenSize: 12 });
    expect(v.uScreenSize.ref.value).toBe(12);
    // constant on screen: its world bounds depend on the camera (not culled by them)
    expect(hasCameraBounds(asRenderable(v))).toBe(true);

    const version = v.uScreenSize.ref.version;
    Text.Utils.updateValues(v, { ...PD.getDefaultValues(Text.Params), screenSize: 12 });
    expect(v.uScreenSize.ref.version).toBe(version);
    Text.Utils.updateValues(v, { ...PD.getDefaultValues(Text.Params), screenSize: 0 });
    expect(v.uScreenSize.ref.value).toBe(0);
    expect(hasCameraBounds(asRenderable(v))).toBe(false);
  });

  it('keeps its bounds in world units, sized on screen', () => {
    const text = glyph();
    // the glyph's corner times the size factor 3: what the scene's planes and a camera's fit hold, with screen-sized
    // text too (its quads face the camera at their labels' depths; it is not culled by its bounds)
    const world = Math.sqrt(2 * 2 + 1 * 1) * 3;
    const v = Text.Utils.createValuesSimple(text, { sizeFactor: 3 }, ColorNames.orange, 1);
    expect(v.invariantBoundingSphere.ref.value.radius).toBeCloseTo(world, 6);
    const props = { ...PD.getDefaultValues(Text.Params), sizeFactor: 3, screenSize: 12 };
    Text.Utils.updateValues(v, props);
    Text.Utils.updateBoundingSphere(v, text);
    expect(v.boundingSphere.ref.value.radius).toBeCloseTo(world, 6);
    expect(
      Text.Utils.createValuesSimple(text, props, ColorNames.orange, 1).boundingSphere.ref.value.radius,
    ).toBeCloseTo(world, 6);
  });
});
