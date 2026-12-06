/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import type { Texture } from '@molstar/graphics/gl/texture';

// The upsampling of SSAO's targets as their readers set it (the compose program, marking's overlay), apart from the
// SSAO pass: marking reads it without the pass's code

/** Values of passes reading the SSAO targets, which are upsampled depth-aware below the full resolution */
export type OcclusionUpsampleValues = {
  dOcclusionUpsample: ValueCell<boolean>;
  uOcclusionTexSize: ValueCell<Vec2>;
  uOcclusionGridSize: ValueCell<Vec2>;
};

/**
 * The scale of a target of `size` texels reduced from `frame` pixels: a power of two (`ImageTiles.reducedScale`), the
 * target `ceil(frame · scale)` texels (`SsaoPass`), the largest such scale; the frame is its own scale's grid
 */
export function reducedScaleOf(size: number, frame: number) {
  let s = 1;
  while (s > 2 ** -16 && Math.ceil(frame * s) > size) s /= 2;
  return s;
}

/** Updates `values` for SSAO targets of `ssaoTexture`'s size read at `width` x `height`; true if the define changed */
export function updateOcclusionUpsample(
  values: OcclusionUpsampleValues,
  ssaoTexture: Texture,
  width: number,
  height: number,
) {
  const w = ssaoTexture.getWidth();
  const h = ssaoTexture.getHeight();
  const size = values.uOcclusionTexSize.ref.value;
  if (size[0] !== w || size[1] !== h) ValueCell.update(values.uOcclusionTexSize, Vec2.set(size, w, h));
  // the scale of the longer side, which tells it apart where the other is a texel
  const s = width >= height ? reducedScaleOf(w, width) : reducedScaleOf(h, height);
  const grid = values.uOcclusionGridSize.ref.value;
  if (grid[0] !== width * s || grid[1] !== height * s) {
    ValueCell.update(values.uOcclusionGridSize, Vec2.set(grid, width * s, height * s));
  }
  const upsample = w !== width || h !== height;
  if (values.dOcclusionUpsample.ref.value === upsample) return false;
  ValueCell.update(values.dOcclusionUpsample, upsample);
  return true;
}
