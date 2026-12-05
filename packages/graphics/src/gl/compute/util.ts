/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { GraphicsContext } from '../context.js';
import { createNullTexture, type Texture } from '../texture.js';
import { ValueCell } from '@molstar/core/util';
import { ValueSpec, AttributeSpec, UniformSpec, type Values, TextureSpec, DefineSpec } from '../renderable/schema.js';
import { Vec2 } from '@molstar/core/math/linear-algebra';
import { ShaderCode } from '../shader-code.js';
import { type ComputeRenderable, createComputeRenderable } from '../renderable.js';
import { createScratch } from '../scratch.js';

/** the scratch resources of this module, per context (`gl/scratch.ts`) */
const ScratchRenderables = createScratch<ComputeRenderable<any>>('compute/util renderables');

export const QuadPositions = new Float32Array([
  1.0,
  1.0,
  -1.0,
  1.0,
  -1.0,
  -1.0, // First triangle
  -1.0,
  -1.0,
  1.0,
  -1.0,
  1.0,
  1.0, // Second triangle
]);

export const QuadSchema = {
  drawCount: ValueSpec('number'),
  instanceCount: ValueSpec('number'),
  aPosition: AttributeSpec('float32', 2, 0),
  uQuadScale: UniformSpec('v2'),
};

export const QuadValues: Values<typeof QuadSchema> = {
  drawCount: ValueCell.create(6),
  instanceCount: ValueCell.create(1),
  aPosition: ValueCell.create(QuadPositions),
  uQuadScale: ValueCell.create(Vec2.create(1, 1)),
};

//

export const CopySchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSize: UniformSpec('v2'),
  /**
   * where the copy starts in the source, in its pixels, counted in the order of the rows it writes (from the top where
   * `dTopDown`, and on WebGPU): a part of the source copied (a crop); 0 by default
   */
  uTexOffset: UniformSpec('v2'),
  /** pack the red channel (depth) into RGBA, for depth copies into non-float targets */
  dPackDepth: DefineSpec('boolean'),
  /** premultiplied color divided by its alpha (straight alpha, as images and video frames take it) */
  dUnpremultiply: DefineSpec('boolean'),
  /** the unpremultiplied colours above 1 kept (the extended range: light above white), not clamped */
  dUnclamped: DefineSpec('boolean'),
  /**
   * rows stored top to bottom (as reads return them, `TextureReaderOptions.topDown`): WebGL flips its bottom-up rows,
   * WebGPU's are top-down already
   */
  dTopDown: DefineSpec('boolean'),
};
export const CopyShaderCode = ShaderCode('copy');
export type CopyRenderable = ComputeRenderable<Values<typeof CopySchema>>;

export function createCopyRenderable(
  ctx: GraphicsContext,
  texture: Texture,
  packDepth = false,
  options: { unpremultiply?: boolean; unclamped?: boolean; topDown?: boolean } = {},
): CopyRenderable {
  const values: Values<typeof CopySchema> = {
    ...QuadValues,
    tColor: ValueCell.create(texture),
    uTexSize: ValueCell.create(Vec2.create(texture.getWidth(), texture.getHeight())),
    uTexOffset: ValueCell.create(Vec2()),
    dPackDepth: ValueCell.create(packDepth),
    dUnpremultiply: ValueCell.create(!!options.unpremultiply),
    dUnclamped: ValueCell.create(!!options.unclamped),
    dTopDown: ValueCell.create(!!options.topDown),
  };

  const schema = { ...CopySchema };
  const renderItem = ctx.createComputeRenderItem('triangles', CopyShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

const SharedCopyName = 'shared-copy';

export function getSharedCopyRenderable(ctx: GraphicsContext, texture: Texture) {
  if (!ScratchRenderables.get(ctx, SharedCopyName)) {
    ScratchRenderables.set(ctx, createCopyRenderable(ctx, createNullTexture()), SharedCopyName);
  }
  const copy = ScratchRenderables.get(ctx, SharedCopyName)! as CopyRenderable;
  ValueCell.update(copy.values.tColor, texture);
  ValueCell.update(
    copy.values.uTexSize,
    Vec2.set(copy.values.uTexSize.ref.value, texture.getWidth(), texture.getHeight()),
  );
  copy.update();
  return copy;
}
