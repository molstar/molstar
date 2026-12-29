/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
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
  type Values,
  InternalSchema,
  LevelBandSchema,
  type LevelBandValues,
  type InternalValues,
  DataSpec,
  ItemLevelsSchema,
  DefineSpec,
  GlobalTextureSchema,
  UniformSpec,
  type GlobalDefineValues,
  type GlobalDefines,
  GlobalDefineSchema,
  InteriorSchema,
  AnimationSchema,
} from './schema.js';
import { createInstanceStorage, usesInstanceStorage, withInstanceStorage } from '../instance-storage.js';
import { SiteColorSchema } from './site-color.js';
import { TubesShaderCode } from '../shader-code.js';
import { ValueCell } from '@molstar/core/util';

export const TubesSchema = {
  ...BaseSchema,
  /**
   * Per control point 3 texels (`Tubes.pointData`): its position and group, the direction across the tube and half the
   * width, half the height, its chain, caps and profile, an arrow's factor and the tension; a point's span a grid of
   * `TubeLinear + 1` rings (and a cap's either side) of `TubeRing` vertex ids the vertex stage makes
   */
  // three elements per point, the first's fourth the group (an integer)
  tTube: DataSpec('rgb32f-i32', undefined, 3),

  uDoubleSided: UniformSpec('b', 'material'),
  dIgnoreLight: DefineSpec('boolean'),
  dCelShaded: DefineSpec('boolean'),
  dFlatShaded: DefineSpec('boolean'),
  dFlipSided: DefineSpec('boolean'),
  dXrayShaded: DefineSpec('string', ['off', 'on', 'inverted']),
  dTransparentBackfaces: DefineSpec('string', ['off', 'on', 'opaque']),
  dSolidInterior: DefineSpec('boolean'),
  /** whether the bump noise is compiled (`BaseGeometry.hasBump`; with a substance layer, `dSubstance`, too) */
  dBump: DefineSpec('boolean'),
  uBumpFrequency: UniformSpec('f', 'material'),
  uBumpAmplitude: UniformSpec('f', 'material'),
  ...ItemLevelsSchema,

  ...InteriorSchema,
  ...AnimationSchema,
  ...SiteColorSchema,
};
export type TubesSchema = typeof TubesSchema;
export type TubesValues = Values<TubesSchema>;

/** The schema of the renderable: the object's with the global and internal ones (one object, shared by the items) */
export const TubesRenderableSchema = withInstanceStorage({
  ...GlobalUniformSchema,
  ...GlobalTextureSchema,
  ...GlobalDefineSchema,
  ...InternalSchema,
  ...LevelBandSchema,
  ...TubesSchema,
});

export function TubesRenderable(
  ctx: GraphicsContext,
  id: number,
  values: TubesValues,
  state: RenderableState,
  materialId: number,
  transparency: Transparency,
  globals: GlobalDefines,
): Renderable<TubesValues> {
  const schema = TubesRenderableSchema;
  const renderValues: TubesValues & InternalValues & LevelBandValues & GlobalDefineValues = {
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
  // poses read by index from storage where the context does (`instance-storage.ts`), not packed as rows
  const storage = usesInstanceStorage(ctx, values) ? createInstanceStorage(ctx.compute!, renderValues) : undefined;
  Object.assign(renderValues, storage?.values ?? { dInstanceStorage: ValueCell.create(false) });
  const shaderCode = TubesShaderCode;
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
