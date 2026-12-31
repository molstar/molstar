/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { GraphicsContext } from '../context.js';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { ValueCell } from '@molstar/core/util/value-cell';
import { type ComputeRenderable, createComputeRenderable } from '../renderable.js';
import { TextureSpec, UniformSpec, type Values } from '../renderable/schema.js';
import { ShaderCode } from '../shader-code.js';
import type { Texture } from '../texture.js';
import { OccluderGridSchema, type OccluderGridValues } from './occluder-grid.js';
import { QuadSchema, QuadValues } from './util.js';

export const HiZSchema = {
  ...QuadSchema,
  tPreviousLevel: TextureSpec('texture', 'r', 'float', 'nearest'),
  uInvSize: UniformSpec('v2'),
  /** the region of the previous level sampled, in uv (`xy` its corner, `zw` its extent) */
  uRect: { ...UniformSpec('v4'), windowRect: 'rect' as const },
  /** size of the level rendered */
  uTexSize: UniformSpec('v2'),
};
export const HiZShaderCode = ShaderCode('hi-z');
export type HiZRenderable = ComputeRenderable<Values<typeof HiZSchema>>;

export function createHiZRenderable(ctx: GraphicsContext, previousLevel: Texture): HiZRenderable {
  const values: Values<typeof HiZSchema> = {
    ...QuadValues,
    tPreviousLevel: ValueCell.create(previousLevel),
    uInvSize: ValueCell.create(Vec2()),
    uRect: ValueCell.create(Vec4()),
    uTexSize: ValueCell.create(Vec2()),
  };

  const schema = { ...HiZSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', HiZShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

/** The first level of the farthest back faces (`OcclusionPyramid.isBack`, WebGPU), from their packed depth */
export const HiZBackSchema = {
  ...HiZSchema,
  tPreviousLevel: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
};
export const HiZBackShaderCode = ShaderCode('hi-z-back');
export type HiZBackRenderable = ComputeRenderable<Values<typeof HiZBackSchema>>;

export function createHiZBackRenderable(ctx: GraphicsContext, packedDepth: Texture): HiZBackRenderable {
  const values: Values<typeof HiZBackSchema> = {
    ...QuadValues,
    tPreviousLevel: ValueCell.create(packedDepth),
    uInvSize: ValueCell.create(Vec2()),
    uRect: ValueCell.create(Vec4()),
    uTexSize: ValueCell.create(Vec2()),
  };
  const renderItem = ctx.createComputeRenderItem('triangles', HiZBackShaderCode, { ...HiZBackSchema }, values);
  return createComputeRenderable(renderItem, values);
}

/**
 * The first level primed from an occluder grid (WebGPU): the depth texture's farthest as `HiZSchema`'s, the nearer where
 * a ray through the grid's optical densities reaches `uOpticalDepth` (the gaps between molecules closed)
 */
export const HiZOccluderSchema = {
  ...HiZSchema,
  ...OccluderGridSchema,
  /** the viewport in the drawing buffer's uv (top-left origin): x, y, width, height */
  uViewportRect: UniformSpec('v4'),
  /** the camera's, mapped by the backend to its reversed clip depth (`DepthRangeTag`): near at 1 */
  uInvViewProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },
  uViewProjection: { ...UniformSpec('m4'), depthRange: 'projection' as const },
  uOpticalDepth: UniformSpec('f'),
  /** the camera plane (a point's distance from it) */
  uGridPlane: UniformSpec('v4'),
};
export const HiZOccluderShaderCode = ShaderCode('hi-z-occluder');
export type HiZOccluderRenderable = ComputeRenderable<Values<typeof HiZOccluderSchema>>;

/** Of the grid whose values are `grid` (the cells its own: a grid set there is this one's) */
export function createHiZOccluderRenderable(
  ctx: GraphicsContext,
  previousLevel: Texture,
  grid: OccluderGridValues,
): HiZOccluderRenderable {
  const values: Values<typeof HiZOccluderSchema> = {
    ...QuadValues,
    ...grid,
    tPreviousLevel: ValueCell.create(previousLevel),
    uInvSize: ValueCell.create(Vec2()),
    uRect: ValueCell.create(Vec4()),
    uTexSize: ValueCell.create(Vec2()),
    uViewportRect: ValueCell.create(Vec4()),
    uInvViewProjection: ValueCell.create(Mat4()),
    uViewProjection: ValueCell.create(Mat4()),
    uOpticalDepth: ValueCell.create(5),
    uGridPlane: ValueCell.create(Vec4()),
  };

  const renderItem = ctx.createComputeRenderItem('triangles', HiZOccluderShaderCode, { ...HiZOccluderSchema }, values);
  return createComputeRenderable(renderItem, values);
}

/** The camera of a first level primed from an occluder grid */
export function setHiZOccluderView(values: HiZOccluderRenderable['values'], view: Mat4, projection: Mat4) {
  const viewProjection = Mat4.mul(values.uViewProjection.ref.value, projection, view);
  ValueCell.update(values.uViewProjection, viewProjection);
  ValueCell.update(values.uInvViewProjection, Mat4.invert(values.uInvViewProjection.ref.value, viewProjection));
  // the distance from the camera plane, unscaled as the objects' ranges are (`fadeLod`)
  const s = -1 / Math.hypot(view[2], view[6], view[10]);
  const plane = Vec4.set(values.uGridPlane.ref.value, view[2] * s, view[6] * s, view[10] * s, view[14] * s);
  ValueCell.update(values.uGridPlane, plane);
}
