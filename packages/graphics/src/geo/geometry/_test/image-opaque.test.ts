/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Structure } from '@molstar/model/model/structure';
import { Grid, type Volume } from '@molstar/model/model/volume';
import { createDrawTable, DrawRow } from '@molstar/graphics/gl/draw-table';
import { createRenderObject } from '@molstar/graphics/gl/render-object';
import type { GraphicsRenderable } from '@molstar/graphics/gl/renderable';
import { PassDraws } from '@molstar/graphics/gl/renderer/pass-draws';
import { createTextureImage } from '@molstar/graphics/gl/renderable/util';
import { createPlaneImage, PlaneImageParams } from '@molstar/graphics/repr/structure/visual/plane-image';
import { createImage, SliceParams } from '@molstar/graphics/repr/volume/slice';
import { Theme } from '@molstar/graphics/theme/theme';
import { Image } from '../image/image.js';

function createQuad(opaque?: boolean, image?: Image) {
  return Image.create(
    createTextureImage(1, 4, Uint8Array),
    new Float32Array([-1, 1, 0, 1, 1, 0, -1, -1, 0, 1, -1, 0]),
    createTextureImage(1, 4, Uint8Array),
    createTextureImage(1, 1, Float32Array),
    Image.createEmptyTrim(),
    -1,
    image,
    opaque,
  );
}

/** How the passes draw an image of `alpha`: the passes it is in, its opacity in the scene's average (below 1: transparent) */
function drawn(image: Image, alpha: number) {
  const props = { ...PD.getDefaultValues(Image.Params), alpha };
  const values = Image.Utils.createValuesSimple(image, props, ColorNames.orange, 1);
  const state = Image.Utils.createRenderableState(props);
  const r = createRenderObject('image', values, state, -1) as unknown as GraphicsRenderable;
  const table = createDrawTable([r]);
  table.add(r);
  return () => {
    table.refresh();
    const facts = table.bits[DrawRow.Facts];
    return {
      opaque: PassDraws.opaque.check(facts, table.bits[DrawRow.State]),
      transparent: PassDraws.blendedTransparent.check(facts, table.bits[DrawRow.State]),
      opacity: table.contributions.opacity[0],
    };
  };
}

describe('an opaque image', () => {
  it('is drawn by the opaque pass alone, at alpha 1 only', () => {
    expect(drawn(createQuad(true), 1)()).toEqual({ opaque: true, transparent: false, opacity: 1 });
    expect(drawn(createQuad(true), 0.5)()).toEqual({ opaque: false, transparent: true, opacity: 0.25 });
  });

  it('is said so: any other is drawn by both passes, its texels with an alpha of their own', () => {
    expect(drawn(createQuad(), 1)()).toEqual({ opaque: true, transparent: true, opacity: 0.5 });
  });

  it('follows its geometry updated in place', () => {
    const image = createQuad(true);
    const read = drawn(image, 1);
    expect(read().transparent).toBe(false);
    createQuad(false, image);
    expect(read()).toEqual({ opaque: true, transparent: true, opacity: 0.5 });
  });
});

describe('the makers of images', () => {
  const ctx = { runtime: SyncRuntimeContext };

  it('a slice of a volume is opaque: its iso level cuts it', async () => {
    const volume: Volume = {
      grid: Grid.One,
      instances: [{ transform: Mat4.identity() }],
      sourceData: { kind: 'test', name: 'test', data: {} } as never,
      customProperties: new CustomProperties(),
      _propertyData: Object.create(null),
      _localPropertyData: Object.create(null),
    };
    for (const mode of ['grid', 'frame', 'plane'] as const) {
      const props = { ...PD.getDefaultValues(SliceParams), mode };
      const image = await createImage(ctx, volume, -1, Theme.createEmpty(), props);
      expect(image.opaque.ref.value, mode).toBe(true);
    }
  });

  it('a plane through a structure is opaque unless the structure is cut out of it', () => {
    const plane = (cutout: boolean, image?: Image) => {
      const props = { ...PD.getDefaultValues(PlaneImageParams), mode: 'plane' as const, imageResolution: 1, cutout };
      return createPlaneImage(ctx, Structure.Empty, Theme.createEmpty(), props, image);
    };
    const image = plane(false);
    expect(image.opaque.ref.value).toBe(true);
    expect(plane(true, image).opaque.ref.value).toBe(false);
  });
});
