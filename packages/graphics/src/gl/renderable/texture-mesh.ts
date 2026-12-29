/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import {
  type Renderable,
  type RenderableState,
  createRenderable,
  hasLevelBandByPart,
  type LodLevelsValue,
} from '../renderable.js';
import type { GraphicsContext } from '../context.js';
import type { Transparency } from '../render-item.js';
import {
  GlobalUniformSchema,
  BaseSchema,
  DefineSpec,
  type Values,
  InternalSchema,
  LevelBandSchema,
  type LevelBandValues,
  type InternalValues,
  UniformSpec,
  TextureSpec,
  GlobalTextureSchema,
  ValueSpec,
  type GlobalDefineValues,
  type GlobalDefines,
  GlobalDefineSchema,
  InteriorSchema,
  AnimationSchema,
} from './schema.js';
import { SiteColorSchema } from './site-color.js';
import { MeshShaderCode } from '../shader-code.js';
import { StorageBufferSpec } from '../compute.js';
import { ValueCell } from '@molstar/core/util';

export const TextureMeshSchema = {
  ...BaseSchema,
  uGeoTexDim: UniformSpec('v2', 'buffered'),
  tPosition: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  tGroup: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  tNormal: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  /** the distances it is drawn over, one level of several surfaces' (`TextureMesh.lodLevels`); none: at any */
  lodLevels: ValueSpec('unknown'),
  /** vertices in pages of the vertex arena instead of the textures (WebGPU), see `extractArenaIsosurface` */
  dIsoArena: DefineSpec('boolean'),
  sIsoTable: StorageBufferSpec('u32', 'read', ['dIsoArena']),
  /** the surface's table's first word in `sIsoTable` (the arena's table buffer) */
  uIsoTableBase: UniformSpec('i'),
  /** the vertices the surface's table has pages for: the stride of its data by vertex and instance */
  uIsoVertexCapacity: UniformSpec('i'),
  sIsoVertices: StorageBufferSpec('u32', 'read', ['dIsoArena']),
  /** per page of the arena its index in its surface's table: the data index of a vertex (`isoLocalIndex`) */
  sIsoPageIndex: StorageBufferSpec('u32', 'read', ['dIsoArena']),
  /** the arena's triangles, the index buffer of `dIsoArena` (the range's first index in `drawIndirect`) */
  isoIndices: ValueSpec('unknown'),
  dVaryingGroup: DefineSpec('boolean'),
  dFlatShaded: DefineSpec('boolean'),
  uDoubleSided: UniformSpec('b', 'material'),
  dFlipSided: DefineSpec('boolean'),
  dIgnoreLight: DefineSpec('boolean'),
  dCelShaded: DefineSpec('boolean'),
  dXrayShaded: DefineSpec('string', ['off', 'on', 'inverted']),
  dTransparentBackfaces: DefineSpec('string', ['off', 'on', 'opaque']),
  dSolidInterior: DefineSpec('boolean'),
  /** whether the bump noise is compiled (`BaseGeometry.hasBump`; with a substance layer, `dSubstance`, too) */
  dBump: DefineSpec('boolean'),
  uBumpFrequency: UniformSpec('f', 'material'),
  uBumpAmplitude: UniformSpec('f', 'material'),
  meta: ValueSpec('unknown'),

  ...InteriorSchema,
  ...AnimationSchema,
  ...SiteColorSchema,
};
export type TextureMeshSchema = typeof TextureMeshSchema;
export type TextureMeshValues = Values<TextureMeshSchema>;

/** The schema of the renderable: the object's with the global and internal ones (one object, shared by the items) */
export const TextureMeshRenderableSchema = {
  ...GlobalUniformSchema,
  ...GlobalTextureSchema,
  ...GlobalDefineSchema,
  ...InternalSchema,
  ...LevelBandSchema,
  ...TextureMeshSchema,
};

export function TextureMeshRenderable(
  ctx: GraphicsContext,
  id: number,
  values: TextureMeshValues,
  state: RenderableState,
  materialId: number,
  transparency: Transparency,
  globals: GlobalDefines,
): Renderable<TextureMeshValues> {
  const schema = TextureMeshRenderableSchema;
  const renderValues: TextureMeshValues & InternalValues & LevelBandValues & GlobalDefineValues = {
    ...values,
    uObjectId: ValueCell.create(id),
    // kept with its levels by the renderable (`createRenderable`); merged, its culler's (`CulledSchema`)
    dLevelBand:
      (values as Partial<LevelBandValues>).dLevelBand ??
      ValueCell.create(hasLevelBandByPart(values.lodLevels?.ref.value as LodLevelsValue | undefined)),
    dLightCount: ValueCell.create(globals.dLightCount),
    dColorMarker: ValueCell.create(globals.dColorMarker),
    dLinearColor: ValueCell.create(globals.dLinearColor),
  };
  const shaderCode = MeshShaderCode;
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
