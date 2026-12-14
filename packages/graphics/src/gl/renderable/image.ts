/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Renderable, type RenderableState, createRenderable } from '../renderable.js';
import type { GraphicsContext } from '../context.js';
import type { Transparency } from '../render-item.js';
import {
  AttributeSpec,
  type Values,
  GlobalUniformSchema,
  InternalSchema,
  TextureSpec,
  ElementsSpec,
  DefineSpec,
  type InternalValues,
  BaseSchema,
  UniformSpec,
  ValueSpec,
  GlobalTextureSchema,
  type GlobalDefineValues,
  type GlobalDefines,
  GlobalDefineSchema,
} from './schema.js';
import { ImageShaderCode } from '../shader-code.js';
import { ValueCell } from '@molstar/core/util/value-cell';

export const ImageSchema = {
  ...BaseSchema,

  aGroup: AttributeSpec('float32', 1, 0),
  aPosition: AttributeSpec('float32', 3, 0),
  aUv: AttributeSpec('float32', 2, 0),
  elements: ElementsSpec('uint32'),

  uImageTexDim: UniformSpec('v2'),
  tImageTex: TextureSpec('image-uint8', 'rgba', 'ubyte', 'nearest'),
  tGroupTex: TextureSpec('image-uint8', 'rgba', 'ubyte', 'nearest'),
  tValueTex: TextureSpec('image-float32', 'r', 'float', 'linear'),

  uTrimType: UniformSpec('i'),
  uTrimCenter: UniformSpec('v3'),
  uTrimRotation: UniformSpec('q'),
  uTrimScale: UniformSpec('v3'),
  uTrimTransform: UniformSpec('m4'),

  uIsoLevel: UniformSpec('f'),
  /** every fragment drawn as opaque as the object, whatever its texels' alpha (`Image.opaque`): read by `getCheckFacts` */
  imageOpaque: ValueSpec('boolean'),

  /** Same as `InterpolationTypeNames` in '../../mol-geo/geometry/image/image' */
  dInterpolation: DefineSpec('string', ['nearest', 'catmulrom', 'mitchell', 'bspline']),
};
export type ImageSchema = typeof ImageSchema;
export type ImageValues = Values<ImageSchema>;

/** The schema of the renderable: the object's with the global and internal ones (one object, shared by the items) */
export const ImageRenderableSchema = {
  ...GlobalUniformSchema,
  ...GlobalTextureSchema,
  ...GlobalDefineSchema,
  ...InternalSchema,
  ...ImageSchema,
};

export function ImageRenderable(
  ctx: GraphicsContext,
  id: number,
  values: ImageValues,
  state: RenderableState,
  materialId: number,
  transparency: Transparency,
  globals: GlobalDefines,
): Renderable<ImageValues> {
  const schema = ImageRenderableSchema;
  const renderValues: ImageValues & InternalValues & GlobalDefineValues = {
    ...values,
    uObjectId: ValueCell.create(id),
    dLightCount: ValueCell.create(globals.dLightCount),
    dColorMarker: ValueCell.create(globals.dColorMarker),
    dLinearColor: ValueCell.create(globals.dLinearColor),
  };
  const shaderCode = ImageShaderCode;
  const renderItem = ctx.createGraphicsRenderItem(
    'triangles',
    shaderCode,
    schema,
    renderValues,
    materialId,
    transparency,
  );
  return createRenderable(renderItem, renderValues, state);
}
