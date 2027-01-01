/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { attachColorLevels, type ColorLevelsProps } from './color-levels.js';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { Theme } from '@molstar/graphics/theme/theme';
import { type GraphicsRenderObject, createRenderObject } from '@molstar/graphics/gl/render-object';
import { NullLocation } from '@molstar/model/model/location';
import { type VisualContext } from '../../../visual.js';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import { type CartoonTargetProps, setCartoonTargetLevel } from './cartoon.js';
import { createIdentityTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { createPendingInstanceGrid } from '@molstar/core/math/geometry/instance-grid';
import { getMaxSize } from '@molstar/graphics/geo/geometry/size-data';
import { isPromiseLike } from '@molstar/core/util/type-helpers';
import type { SizeValues } from '@molstar/graphics/gl/renderable/schema';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { Color } from '@molstar/core/util/color';
import { UniformSizeTheme } from '@molstar/graphics/theme/size/uniform';

import { getTargetMaterialId, type ParticleTargetProps } from './params.js';
import { createTargetGeometry, isElementTarget } from './geometry.js';
import {
  fitTargetInvariantSphere,
  createElementSizes,
  hasElementSizes,
  getDotSizeTheme,
  isVolumeDot,
  createElementTargetSizes,
  getTargetDrawProps,
  setTargetSiteColor,
} from './values.js';

// ---- A member of a store-backed object -------------------------------------

/** A target's member of a store-backed object (`slots.ts`): its geometry and values, its instances the store's */
export interface TargetMember {
  readonly renderObject: GraphicsRenderObject;
  readonly geometry: Geometry;
}

/**
 * `target`'s geometry and values as a member of an object whose instances are kept elsewhere (a page store,
 * `MergedInstanceSource`): one instance of its own, placed at the identity (its transforms, poses and grid are not read),
 * its colors and markers of instance granularity (the source's layers; `theme`'s palette as it is), its sizes as a
 * visual's (`createTargetVisual`: an element target's by element). Its instance count, bounds and markers are set by the
 * store's owner
 */
export async function createTargetMember(
  ctx: VisualContext,
  target: ParticleTarget,
  theme: Theme,
  inputProps: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
  materialId: number,
  /** awaited once its geometry is made, before its values are: `TargetBatches.turn` (made with others) */
  turn?: () => Promise<void>,
  /** its geometry where made already (`shareTargetGeometry`), its values by these props and theme */
  made?: Geometry,
): Promise<TargetMember> {
  // made on the GPU (a surface in the vertex arena) where the owner has it so (`tryUseGpu`)
  const props = { ...inputProps, instanceGranularity: true };
  // nothing awaited where nothing is to be: a surface made in the turn asked joins the open batch (`joinComputeBatch`)
  const attached = attachColorLevels(ctx.runtime, target, props as unknown as Partial<ColorLevelsProps>);
  if (attached) await attached;
  const built = made ?? createTargetGeometry(ctx, target, theme, props, graphics);
  const geometry = isPromiseLike(built) ? await built : built;
  if (turn) await turn();
  const { createValues, createRenderableState } = Geometry.getUtils(geometry);
  const locationIt = LocationIterator(1, 1, 1, () => NullLocation, false);
  // the layer's colors the source's: a placeholder of the granularity they are read by
  const color = {
    ...ColorTheme.Empty,
    granularity: 'instance',
    color: () => Color(0xffffff),
    palette: theme.color.palette,
  } as ColorTheme<any>;
  const elementSizes =
    isElementTarget(target) && hasElementSizes(geometry) ? createElementSizes(target, theme, geometry) : undefined;
  const size = elementSizes
    ? UniformSizeTheme({} as any, { value: getMaxSize(elementSizes) })
    : isVolumeDot(target, props)
      ? getDotSizeTheme()
      : theme.size;
  const values = createValues(
    geometry,
    createIdentityTransform(),
    locationIt,
    { color, size },
    getTargetDrawProps(geometry, props) as any,
  );
  if (elementSizes && 'uSize' in values) {
    const v = values as unknown as { [k: string]: ValueCell<unknown> };
    for (const [k, cell] of Object.entries(elementSizes))
      if (v[k]) ValueCell.update(v[k], (cell as ValueCell<unknown>).ref.value);
    Geometry.getUtils(geometry).updateBoundingSphere(values as any, geometry as any);
  } else if (isElementTarget(target) && 'uSize' in values) {
    createElementTargetSizes(target, theme, values as unknown as SizeValues);
    Geometry.getUtils(geometry).updateBoundingSphere(values as any, geometry as any);
  }
  // one center for every kind of a copy: its fade by the copy's distance at one point (the store's reach by it too)
  fitTargetInvariantSphere(values as any, target);
  setTargetSiteColor(target, geometry, props, values, theme.color);
  setCartoonTargetLevel(geometry, props as unknown as CartoonTargetProps, values);
  // its grid pending: built from the source's poses where a CPU cull needs its cells (`MergedInstanceSource.getMember`)
  ValueCell.update(
    values.instanceGrid,
    createPendingInstanceGrid(props.cellSize, props.batchSize, values.invariantBoundingSphere.ref.value),
  );
  // a grid of cells for what culls by it (`hasInstanceCells`: a CPU cull by its cells and levels, not whole)
  ValueCell.updateIfChanged(values.instanceCellSize, props.cellSize);
  const renderObject = createRenderObject(
    geometry.kind,
    values,
    createRenderableState(props as any),
    getTargetMaterialId(props, materialId),
  );
  return { renderObject, geometry };
}
