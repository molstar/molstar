/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type Renderable, type RenderableState, createRenderable } from '../renderable.js';
import type { GraphicsContext } from '../context.js';
import type { Transparency } from '../render-item.js';
import {
  GlobalUniformSchema,
  BaseSchema,
  DefineSpec,
  type Values,
  InternalSchema,
  SizeSchema,
  DataSpec,
  type InternalValues,
  GlobalTextureSchema,
  UniformSpec,
  type GlobalDefineValues,
  type GlobalDefines,
  GlobalDefineSchema,
  AnimationSchema,
  ValueSpec,
} from './schema.js';
import { ValueCell } from '@molstar/core/util';
import { LinesShaderCode } from '../shader-code.js';
import { StorageBufferSpec } from '../compute.js';

export const LinesSchema = {
  ...BaseSchema,
  ...SizeSchema,
  /**
   * Per line 2 texels (`Lines.lineData`): start xyz and group, end xyz and whether it continues the line before (strips);
   * drawn as quads of 4 vertex ids by the shared line indices (`quad-indices.ts`)
   */
  // two elements per line, the first's fourth the group (an integer)
  tLine: DataSpec('rgb32f-i32', undefined, 2),
  /** what a line's size is in (`Lines.Params.lineSizeUnit`) */
  dLineSizeUnit: DefineSpec('string', ['pixel', 'angstrom']),
  uDoubleSided: UniformSpec('b', 'material'),
  dFlipSided: DefineSpec('boolean'),
  /**
   * the lines of an isosurface in pages of the vertex arena instead of `tLine` (WebGPU, `extractArenaIsosurface`
   * `primitive` `lines`), drawn unindexed and indirectly (`drawIndirect`)
   */
  dIsoArena: DefineSpec('boolean'),
  sIsoTable: StorageBufferSpec('u32', 'read', ['dIsoArena']),
  /** the surface's table's first word in `sIsoTable` (the arena's table buffer) */
  uIsoTableBase: UniformSpec('i'),
  sIsoVertices: StorageBufferSpec('u32', 'read', ['dIsoArena']),
  /** the arena's triangles: a line's ends in a triangle's slot, the surface's range from the table */
  sIsoTriangles: StorageBufferSpec('u32', 'read', ['dIsoArena']),
  meta: ValueSpec('unknown'),

  ...AnimationSchema,
};
export type LinesSchema = typeof LinesSchema;
export type LinesValues = Values<LinesSchema>;

/** The schema of the renderable: the object's with the global and internal ones (one object, shared by the items) */
export const LinesRenderableSchema = {
  ...GlobalUniformSchema,
  ...GlobalTextureSchema,
  ...GlobalDefineSchema,
  ...InternalSchema,
  ...LinesSchema,
};

export function LinesRenderable(
  ctx: GraphicsContext,
  id: number,
  values: LinesValues,
  state: RenderableState,
  materialId: number,
  transparency: Transparency,
  globals: GlobalDefines,
): Renderable<LinesValues> {
  const schema = LinesRenderableSchema;
  const renderValues: LinesValues & InternalValues & GlobalDefineValues = {
    ...values,
    uObjectId: ValueCell.create(id),
    dLightCount: ValueCell.create(globals.dLightCount),
    dColorMarker: ValueCell.create(globals.dColorMarker),
    dLinearColor: ValueCell.create(globals.dLinearColor),
  };
  const shaderCode = LinesShaderCode;
  const renderItem = ctx.createGraphicsRenderItem(
    'triangles',
    shaderCode,
    schema,
    renderValues,
    materialId,
    transparency,
  );

  const renderable = createRenderable(renderItem, renderValues, state);
  const getItemByteCount = renderable.getByteCount;
  // with its pages of the shared vertex arena (see `extractArenaIsosurface`), known once read back
  return Object.assign(renderable, {
    getByteCount: () => {
      // the geometry's arena surface (`ArenaSurface`, of the geometry layer: read by its shape)
      const arena = (values.meta.ref.value as { arena?: { readonly byteCount?: number } } | undefined)?.arena;
      return getItemByteCount() + (values.dIsoArena.ref.value ? (arena?.byteCount ?? 0) : 0);
    },
  });
}
