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
  /** texels: the texture coordinates; volume: the lattice of the in-plane reads, a grid point at each integer */
  aUv: AttributeSpec('float32', 2, 0),
  elements: ElementsSpec('uint32'),

  /** What is drawn (`Image.source`): the image's own texels, or a plane through a volume's grid texture */
  dImageSource: DefineSpec('string', ['texels', 'volume']),

  uImageTexDim: UniformSpec('v2'),
  tImageTex: TextureSpec('image-uint8', 'rgba', 'ubyte', 'nearest', undefined, { usedIf: ['dImageSource_texels'] }),
  tGroupTex: TextureSpec('image-uint8', 'rgba', 'ubyte', 'nearest', undefined, { usedIf: ['dImageSource_texels'] }),
  tValueTex: TextureSpec('image-float32', 'r', 'float', 'linear', undefined, { usedIf: ['dImageSource_texels'] }),

  /** a corner's place in the grid, a grid point at each integer: the fragment's is interpolated, no matrix applied */
  aGridPosition: AttributeSpec('float32', 3, 0, ['dImageSource_volume']),
  /** the grid's values normalized by its min and max, a texel a grid point (`acquireGridTexture`) */
  tGridTex: TextureSpec('texture', 'r', 'fp16', 'linear', undefined, {
    dimension: '3d',
    usedIf: ['dImageSource_volume'],
  }),
  uGridDim: UniformSpec('v3'),
  /** a cell's group: its grid point by the tensor's strides, its index into the data */
  uGridStrides: UniformSpec('iv3'),
  /** a step of the lattice (`aUv`) along u and v, in grid coordinates: where the cubic interpolations read */
  uGridStepU: UniformSpec('v3'),
  uGridStepV: UniformSpec('v3'),
  /** a slab's samples along the plane's normal, 0 without one, 63 at most; uniforms: a radius scrubbed compiles nothing */
  uSlabCount: UniformSpec('i'),
  uSlabStep: UniformSpec('v3'),
  /** the samples about the cell's grid point, read linearly (grid mode: a cell drawn whole) */
  uSlabAtCell: UniformSpec('b'),
  /** 0 the mean, 1 the greatest, 2 the least */
  uSlabAggregation: UniformSpec('i'),

  uTrimType: UniformSpec('i'),
  uTrimCenter: UniformSpec('v3'),
  uTrimRotation: UniformSpec('q'),
  uTrimScale: UniformSpec('v3'),
  uTrimTransform: UniformSpec('m4'),

  uIsoLevel: UniformSpec('f'),
  /** the layers (overpaint and its kin) by instance: as the markers, or past \`MaxLayerEntries\` group instances */
  uLayerInstanceGranularity: UniformSpec('b'),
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
