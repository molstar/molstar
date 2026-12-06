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
};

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
  const upsample = w !== width || h !== height;
  if (values.dOcclusionUpsample.ref.value === upsample) return false;
  ValueCell.update(values.dOcclusionUpsample, upsample);
  return true;
}
