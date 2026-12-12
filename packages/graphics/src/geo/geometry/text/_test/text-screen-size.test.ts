/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { hasCameraBounds } from '@molstar/graphics/gl/draw-table';
import type { GraphicsRenderable } from '@molstar/graphics/gl/renderable';

function values(props: Partial<PD.Values<Text.Params>> = {}) {
  return Text.Utils.createValuesSimple(Text.createEmpty(), props, ColorNames.orange, 1);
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
});
