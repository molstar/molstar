/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { LodWholeCount } from '@molstar/graphics/gl/renderable';
import { MeshLodFade } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import { ArenaSurface } from '@molstar/graphics/geo/geometry/arena-surface';
import type { Structure } from '@molstar/model/model/structure';
import type { VisualQuality } from '@molstar/graphics/geo/geometry/base';
import { getQualityProps, type QualityProps } from '../../../util.js';
import type { UnitsLevels } from '../../units-levels-representation.js';

// A surface's levels of detail: the same surface from a field at coarser grids, each a geometry of its own (a
// representation a level, `UnitsLevelsRepresentation`) drawn over the distances where it is off the finest by at
// most the tolerance in pixels. The coarsest is made of every unit; a finer one of the units a view draws within its
// distances, as it draws them, and let go over the memory to keep. So the finest grid is what a unit near a view
// affords, not what the whole structure does: with the quality by the structure's size (`auto`) the coarsest is that
// quality's grid and the finest `AutoFinestResolution`. A level costs an eighth of the cells of the one before or
// less; nothing is simplified.

export const SurfaceLevelsParams = {
  lodTolerance: PD.Numeric(
    0,
    { min: 0, max: 8, step: 0.5 },
    {
      description:
        "Levels of detail: the surface at a coarse grid for every unit and at finer ones, up to the quality's, for the units a view is near, each drawn from the distance where it is off the finest by at most this many pixels. With the automatic quality the finest grid is 0.5 Å where the structure's own is at least twice as coarse. 0: one grid for all.",
    },
  ),
  lodMemory: PD.Numeric(
    256,
    { min: 0, max: 4096, step: 32 },
    {
      description:
        'With levels of detail: the MiB of the finer levels kept; over them the ones no view drew lately are let go. 0: all kept.',
      hideIf: (p: { lodTolerance: number }) => !p.lodTolerance,
    },
  ),
  /** the Å a pixel covers a level is drawn from and to (`getSurfaceLevels`); none: at any distance */
  lodRange: PD.Value<readonly [min: number, max: number] | undefined>(undefined, { isHidden: true }),
};
export type SurfaceLevelsProps = PD.Values<typeof SurfaceLevelsParams>;

/** The levels at most: the grid's spacing and three coarser ones */
export const MaxSurfaceLevels = 4;
/**
 * The coarsest grid a level is made at (Å) where the quality is not by the structure's size: past it a unit's surface
 * breaks up
 */
export const MaxSurfaceLevelResolution = 8;
/**
 * The finest level's grid (Å) with the quality by the structure's size (`auto`), where that quality's grid is
 * coarser: what the units near a view afford whatever the structure's size (made as drawn, let go over the memory)
 */
export const AutoFinestResolution = 0.5;
/** How far (in its grid's spacing) a level's surface is off the finest at most: half a cell */
export const SurfaceLevelError = 0.5;

type LevelsProps = SurfaceLevelsProps & { resolution: number; quality?: VisualQuality };

/**
 * The grids of a surface's levels (Å), the finest first, for the grid of its quality: from the finest (that grid;
 * `auto`, the quality by the structure's size: `AutoFinestResolution` where finer) to the coarsest
 * (`MaxSurfaceLevelResolution`; `auto`: that grid, what the whole structure affords), a grid at least twice the
 * spacing of the one before (an eighth of its cells or less). The grid alone without one of twice its spacing
 */
export function getSurfaceLevelResolutions(resolution: number, auto: boolean) {
  const finest = auto ? Math.min(resolution, AutoFinestResolution) : resolution;
  const coarsest = auto ? resolution : Math.max(resolution, MaxSurfaceLevelResolution);
  return getLevelGrids(finest, coarsest) ?? [resolution];
}

/**
 * The grids of levels (Å) from the finest to the coarsest, `MaxSurfaceLevels` at most, a grid at least twice the
 * spacing of the one before; none without a grid of twice the finest's spacing
 */
export function getLevelGrids(finest: number, coarsest: number) {
  const count = Math.min(MaxSurfaceLevels, Math.floor(Math.log2(coarsest / finest)) + 1);
  if (!(count > 1)) return;
  const grids: number[] = [];
  for (let j = 0; j < count; ++j) {
    grids.push(Math.round(finest * (coarsest / finest) ** (j / (count - 1)) * 1000) / 1000);
  }
  return grids;
}

/** The grids of a kind of surface's levels for its quality's grid, as `getSurfaceLevelResolutions`; one: no levels */
export type SurfaceLevelGrids<P> = (resolution: number, auto: boolean, props: P) => number[];

/**
 * The grids of the levels of `props` (`getSurfaceLevelResolutions`; one without a tolerance) and the props its
 * quality stands for (none: `props`' own): a level's representation is given its grid as it is (`custom`), the
 * quality's other props with it
 */
function getLevelResolutions<P extends LevelsProps>(
  props: P,
  data: Structure | undefined,
  grids: SurfaceLevelGrids<P>,
) {
  if (!(props.lodTolerance > 0)) return { resolutions: [props.resolution] };
  const quality =
    props.quality === undefined || props.quality === 'custom'
      ? undefined
      : { ...getQualityProps(props as Partial<QualityProps>, data), quality: 'custom' as const };
  const resolution = quality ? quality.resolution : props.resolution;
  return { resolutions: grids(resolution, props.quality === 'auto', props), quality };
}

/**
 * The props of a surface's levels, the finest first, each with its grid and the range it is drawn over: level `j`
 * from where a pixel covers its error over the tolerance; `props` alone without a tolerance or a coarser grid
 * (`getLevelResolutions`). `data`: the structure a quality by its size is of; `grids`: the kind of surface's, and
 * `own` what a level's props need for its grid to be made as it is
 */
export function getSurfaceLevels<P extends LevelsProps>(
  props: P,
  data?: Structure,
  grids: SurfaceLevelGrids<P> = getSurfaceLevelResolutions,
  own?: Partial<P>,
): P[] {
  const { resolutions, quality } = getLevelResolutions(props, data, grids);
  if (resolutions.length === 1) return [props.lodRange ? { ...props, lodRange: undefined } : props];
  const boundary = (j: number) => (SurfaceLevelError * resolutions[j]) / props.lodTolerance;
  return resolutions.map((r, j) => ({
    ...props,
    ...quality,
    ...own,
    resolution: r,
    lodRange: [j === 0 ? 0 : boundary(j), j === resolutions.length - 1 ? Infinity : boundary(j + 1)] as const,
  }));
}

/** The ranges of a surface's levels (`getSurfaceLevels`) as a view's levels (a unit's told by them); none for one */
export function getSurfaceViewLevels(levels: readonly LevelsProps[]): LodLevelsValue | undefined {
  if (levels.length < 2) return;
  const value = levels.map((l) => [l.lodRange![0], l.lodRange![1], 0, 1, 1, 0]) as unknown as LodLevelsValue[0][];
  return Object.assign(value, { pixelSize: levels[0].lodTolerance, ranges: true, fade: 0 }) as LodLevelsValue;
}

/** What a unit's surface of a level costs to make, about: its grid's cells against a grid of 1 Å */
export function getSurfaceLevelCost(props: { resolution: number }) {
  return 1 / props.resolution ** 3;
}

/** Whether the range a level is drawn over differs between the props */
export function isSurfaceLevelChanged(a: SurfaceLevelsProps, b: SurfaceLevelsProps) {
  if (a.lodTolerance !== b.lodTolerance) return true;
  if (!a.lodRange || !b.lodRange) return a.lodRange !== b.lodRange;
  return a.lodRange[0] !== b.lodRange[0] || a.lodRange[1] !== b.lodRange[1];
}

/**
 * The range of `props` into a geometry's levels (`Mesh.lodLevels`, `TextureMesh.lodLevels`), or none: all of the
 * geometry over the level's range and, a level of its own, before it (in a finer level's place while that is not
 * made: `setSurfaceLevelDrawn`). The coarsest level drawn over both, a finer one over neither, till set
 */
export function applySurfaceLevel<G extends { readonly lodLevels: ValueCell<LodLevelsValue> }>(
  geometry: G,
  props: Partial<SurfaceLevelsProps>,
): G {
  const { lodRange, lodTolerance } = props;
  if (lodRange && lodTolerance) {
    const [min, max] = lodRange;
    const count = max === Infinity ? LodWholeCount : 0;
    const value: LodLevelsValue[0][] = [[min, max, count, 1, 1, 0]];
    if (min > 0) value.push([0, min, count, 1, 1, 0]);
    ValueCell.update(
      geometry.lodLevels,
      Object.assign(value, { pixelSize: lodTolerance, ranges: true, fade: MeshLodFade }) as LodLevelsValue,
    );
  } else if (geometry.lodLevels.ref.value.length > 0) {
    ValueCell.update(geometry.lodLevels, [] as LodLevelsValue);
  }
  return geometry;
}

type LevelValues = { readonly [k: string]: unknown };

/**
 * Whether the surface of `values` (a level's, `applySurfaceLevel`) is drawn over its range and before it, written in
 * place (its levels the same value: what its geometry was made with, another once made again); whether it changed
 */
export function setSurfaceLevelDrawn(values: LevelValues, range: boolean, before: boolean) {
  const cell = values.lodLevels as ValueCell<LodLevelsValue> | undefined;
  const levels = cell?.ref.value;
  if (!cell || !levels || levels.length === 0) return false;
  const r = range ? LodWholeCount : 0;
  const b = before ? LodWholeCount : 0;
  if (levels[0][2] === r && (levels.length < 2 || levels[1][2] === b)) return false;
  levels[0][2] = r;
  if (levels.length > 1) levels[1][2] = b;
  ValueCell.update(cell, levels);
  return true;
}

/** What tells a level's geometry of `values` from one made again: its levels' value (`applySurfaceLevel`) */
export function getSurfaceLevelToken(values: LevelValues) {
  return (values.lodLevels as ValueCell<LodLevelsValue> | undefined)?.ref.value;
}

/** Settles once the surface of `values` is extracted (drawn from the vertex arena: its count read back); none: is */
export function whenSurfaceExtracted(values: LevelValues) {
  return ArenaSurface.fromValues(values as { meta: ValueCell<unknown> })?.extracted;
}

/** The bytes of the surface of `values`, about: its arena pages' once read back, else by its draw count */
export function getSurfaceBytes(values: LevelValues) {
  const bytes = ArenaSurface.fromValues(values as { meta: ValueCell<unknown> })?.byteCount;
  if (bytes !== undefined) return bytes;
  return ((values.drawCount as ValueCell<number> | undefined)?.ref.value ?? 0) * 16;
}

/** A surface's levels of detail, as a units representation in levels reads them (`UnitsLevelsRepresentation`) */
export const SurfaceLevels: UnitsLevels<any> = {
  getLevels: (props: LevelsProps, data?: Structure) => getSurfaceLevels(props, data),
  getViewLevels: getSurfaceViewLevels,
  getMemory: (props: SurfaceLevelsProps) => props.lodMemory,
  getCost: getSurfaceLevelCost,
  setDrawn: setSurfaceLevelDrawn,
  getToken: getSurfaceLevelToken,
  whenReady: whenSurfaceExtracted,
  getBytes: getSurfaceBytes,
};
