/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createInstanceStorage, usesInstanceStorage, withInstanceStorage } from '../instance-storage.js';
import { type Renderable, type RenderableState, createRenderable } from '../renderable.js';
import type { GraphicsContext } from '../context.js';
import type { Transparency } from '../render-item.js';
import {
  GlobalUniformSchema,
  BaseSchema,
  type Values,
  InternalSchema,
  SizeSchema,
  type InternalValues,
  DataSpec,
  ValueSpec,
  DefineSpec,
  GlobalTextureSchema,
  UniformSpec,
  type GlobalDefineValues,
  type GlobalDefines,
  GlobalDefineSchema,
  InteriorSchema,
  AnimationSchema,
} from './schema.js';
import { CylindersShaderCode } from '../shader-code.js';
import { SiteColorSchema } from './site-color.js';
import { ValueCell } from '@molstar/core/util';

export const CylindersSchema = {
  ...BaseSchema,
  ...SizeSchema,
  /**
   * Per cylinder 3 texels (`Cylinders.cylinderData`): start xyz and group, end xyz and radius scale, cap and color mode;
   * drawn as quads of 6 vertex ids by the shared quad indices (`quad-indices.ts`)
   */
  // three elements per cylinder, the first's fourth the group (an integer)
  tCylinder: DataSpec('rgb32f-i32', ['!dCylinderSites'], 3),
  /**
   * between quantized centers (`dCylinderSites`, WebGPU, `Cylinders.fromSites`): per cylinder the two, a `u32` each
   * (a group each), of `tSite` (by group: as the spheres', `SpheresSchema`); as thick as the thinner by the sizes
   */
  tCylinderSites: DataSpec('rgba16i', ['dCylinderSites']),
  tSite: DataSpec('rgba16i', ['dCylinderSites']),
  uSiteOrigin: UniformSpec('v3'),
  uSiteScale: UniformSpec('f'),
  dCylinderSites: DefineSpec('boolean'),

  padding: ValueSpec('number'),
  uDoubleSided: UniformSpec('b', 'material'),
  dIgnoreLight: DefineSpec('boolean'),
  dCelShaded: DefineSpec('boolean'),
  dXrayShaded: DefineSpec('string', ['off', 'on', 'inverted']),
  dTransparentBackfaces: DefineSpec('string', ['off', 'on', 'opaque']),
  dSolidInterior: DefineSpec('boolean'),
  /** whether the bump noise is compiled (`BaseGeometry.hasBump`; with a substance layer, `dSubstance`, too) */
  dBump: DefineSpec('boolean'),
  uBumpFrequency: UniformSpec('f', 'material'),
  uBumpAmplitude: UniformSpec('f', 'material'),
  dDualColor: DefineSpec('boolean'),
  /**
   * a stick between two items (a ball & stick's): its end of a group of its own, the third of its last element; each
   * half of its group's color (`SiteColorSchema`)
   */
  dSecondGroup: DefineSpec('boolean'),
  /** the last of its last element the types of its two ends (`Cylinders.siteTypes`), for sizes and colors by type */
  siteTypes: ValueSpec('boolean'),

  /** the distances it is drawn over (one level: a ball & stick's sticks), each cylinder by its middle's; none: at any */
  lodLevels: ValueSpec('unknown'),

  ...InteriorSchema,
  ...AnimationSchema,
  ...SiteColorSchema,
};
export type CylindersSchema = typeof CylindersSchema;
export type CylindersValues = Values<CylindersSchema>;

/** The schema of the renderable: the object's with the global and internal ones (one object, shared by the items) */
export const CylindersRenderableSchema = withInstanceStorage({
  ...GlobalUniformSchema,
  ...GlobalTextureSchema,
  ...GlobalDefineSchema,
  ...InternalSchema,
  ...CylindersSchema,
});

export function CylindersRenderable(
  ctx: GraphicsContext,
  id: number,
  values: CylindersValues,
  state: RenderableState,
  materialId: number,
  transparency: Transparency,
  globals: GlobalDefines,
): Renderable<CylindersValues> {
  const schema = CylindersRenderableSchema;
  const renderValues: CylindersValues & InternalValues & GlobalDefineValues = {
    ...values,
    uObjectId: ValueCell.create(id),
    dLightCount: ValueCell.create(globals.dLightCount),
    dColorMarker: ValueCell.create(globals.dColorMarker),
    dLinearColor: ValueCell.create(globals.dLinearColor),
  };
  // poses read by index from storage where the context does (`instance-storage.ts`), not packed as rows
  const storage = usesInstanceStorage(ctx, values) ? createInstanceStorage(ctx.compute!, renderValues) : undefined;
  Object.assign(renderValues, storage?.values ?? { dInstanceStorage: ValueCell.create(false) });
  const shaderCode = CylindersShaderCode;
  const renderItem = ctx.createGraphicsRenderItem(
    'triangles',
    shaderCode,
    schema,
    renderValues,
    materialId,
    transparency,
  );
  return createRenderable(renderItem, renderValues, state, storage);
}
