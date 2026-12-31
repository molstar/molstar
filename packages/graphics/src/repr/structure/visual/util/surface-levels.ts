/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import { Axes3D } from '@molstar/core/math/geometry/primitives/axes3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { LodFadeBy } from '@molstar/graphics/gl/lod-pixels';
import { LodWholeCount } from '@molstar/graphics/gl/renderable';
import { MeshLodFade } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import { ArenaSurface } from '@molstar/graphics/geo/geometry/arena-surface';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { calculateInvariantBoundingSphere } from '@molstar/graphics/gl/renderable/util';
import type { Structure, Unit } from '@molstar/model/model/structure';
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
    4,
    { min: 0, max: 8, step: 0.5 },
    {
      description:
        "Levels of detail: the surface at a coarse grid for every unit and at finer ones, up to the quality's, for the units a view is near, each drawn from the distance where it is off the finest by at most this many pixels. With the automatic quality the finest grid is 0.5 Å where the structure's own is at least twice as coarse. 0: one grid for all.",
    },
  ),
  lodFade: PD.Numeric(
    0,
    { min: 0, max: 0.5, step: 0.01 },
    {
      description:
        "Levels of detail: the share of a level's start before it over which an instance is drawn at both levels, each fragment by one (a dither). 0: levels switch.",
      hideIf: (p: { lodTolerance: number }) => !p.lodTolerance,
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
  lodRange: PD.Value<readonly [min: number, max: number, level?: number] | undefined>(undefined, { isHidden: true }),
  /** the finest level's grid (Å) of a coarser level (`getSurfaceLevels`): its offset's (`getSurfaceLevelPropsOffset`) */
  lodFinest: PD.Value<number | undefined>(undefined, { isHidden: true }),
  /** the coarsest level's grid (Å) of every level (`getSurfaceLevels`): their bounds' (`getSurfaceLevelsOutwards`) */
  lodCoarsest: PD.Value<number | undefined>(undefined, { isHidden: true }),
  /** whether the coarsest level's grid is what the whole structure affords (quality `auto`), kept by every unit */
  lodAffords: PD.Value<boolean | undefined>(undefined, { isHidden: true }),
};
export type SurfaceLevelsProps = PD.Values<typeof SurfaceLevelsParams>;

/** Kinds of surface whose coarser levels are offset by an estimate (`getSurfaceLevelOffset`) */
export type SurfaceLevelKind = 'gaussian' | 'molecular' | 'blob';

/**
 * A kind's bias of its surface's apparent size at a grid `g` (Å) against a fine one, `a · g + b · g²` (Å, outwards
 * above 0), measured as the offset that gives a coarser grid's surface the projected area of the one at 1 Å, on
 * proteins and DNA (one chain to several, 300 to 9,000 atoms, along three axes): a molecular surface, a distance,
 * thins at a coarse grid (its crevices and narrow parts cut), by the same fraction of the grid whatever the shape;
 * a Gaussian's chords add volume in its crevices, not to its outline (within 5 % to 4 Å), and at 8 Å its thin parts
 * are kept or lost by the shape (−1.7 to +1.5 Å): no estimate by grid; a blob's grid is coarse by its own size
 */
const SurfaceLevelBias: { readonly [K in SurfaceLevelKind]: readonly [a: number, b: number] } = {
  gaussian: [0, 0],
  molecular: [-0.15, -0.025],
  blob: [0, 0],
};

/**
 * The Å a coarser surface level of grid `grid` is drawn moved along its normals (outwards above 0) to its finest's size
 * (of grid `finest`), one value for surfaces made on the CPU and on the GPU, applied where a level is drawn
 * (`LodLevelsValue`'s `offset`, the vertex stage's; the surface as made): `measured` where the finest is at hand (its
 * volume against the level's, `measureSurfaceLevelOffset`), else its kind's bias at the finest's grid less its own
 * (`SurfaceLevelBias`); within half its cell (`SurfaceLevelError`); none for the finest. The finest is not at hand
 * where a structure's or a GPU-made level is made (made first, the finer ones as a view draws near): the estimate
 * (`levels-of-detail.md` §8)
 */
export function getSurfaceLevelOffset(
  kind: SurfaceLevelKind | undefined,
  grid: number,
  finest: number,
  measured?: number,
) {
  if (!(grid > finest)) return 0;
  let offset = measured ?? 0;
  if (measured === undefined && kind) {
    const [a, b] = SurfaceLevelBias[kind];
    const bias = (g: number) => a * g + b * g * g;
    offset = bias(finest) - bias(grid);
  }
  const limit = SurfaceLevelError * grid;
  return Math.min(limit, Math.max(-limit, offset));
}

/**
 * The offset of the level of `props` (`getSurfaceLevelOffset`) by its finest's grid (`lodFinest`, set with the levels:
 * `getSurfaceLevels`); none without levels or for the finest
 */
export function getSurfaceLevelPropsOffset(
  kind: SurfaceLevelKind,
  props: { readonly resolution: number; readonly lodFinest?: number },
) {
  return props.lodFinest === undefined ? 0 : getSurfaceLevelOffset(kind, props.resolution, props.lodFinest);
}

/**
 * How far (Å) the bounds of a surface of `props` go out for its offset: the farthest any of its levels is drawn out
 * (`lodCoarsest`: an offset grows with the grid), its own alone where they are not known. One for all levels: an
 * instance is drawn by the level whose range holds its bounds' nearest point (`cull_level_instance`), so by bounds of
 * another radius a level it stood between two, drawn by neither (`levels-of-detail.md §1`)
 */
export function getSurfaceLevelsOutwards(
  kind: SurfaceLevelKind,
  props: { readonly resolution: number; readonly lodFinest?: number; readonly lodCoarsest?: number },
) {
  const { lodFinest, lodCoarsest } = props;
  const own = getSurfaceLevelPropsOffset(kind, props);
  if (lodFinest === undefined || lodCoarsest === undefined) return Math.max(0, own);
  return Math.max(0, own, getSurfaceLevelOffset(kind, lodCoarsest, lodFinest));
}

/**
 * `level`'s offset to the finest's volume (`finestVolume`), measured: `(V_finest − V_level) / A_level` of the level as
 * drawn (`getMovedPositions`), twice (the second the curvature's part, the area changed by the first), outwards above
 * 0. A coarse grid's marching cubes cut a Gaussian's convex falloff by chords (a blob 4 % larger at 2 Å than at
 * 0.5 Å, 12 % at 4 Å), a part thinner than the grid smaller. None where `level` is not closed (its volume not one) or
 * its normals point neither way (`getMeshNormalSide`)
 */
export function measureSurfaceLevelOffset(level: Mesh, finestVolume: number) {
  const side = isMeshClosed(level) ? getMeshNormalSide(level) : 0;
  if (side === 0) return 0;
  let offset = 0;
  for (let k = 0; k < 2; ++k) {
    const { volume, area } = getMeshVolume(level, getMovedPositions(level, offset * side));
    if (!(area > 0)) break;
    offset += (finestVolume - volume) / area;
  }
  return offset;
}

/**
 * The offset a coarser level's mesh made on the CPU is drawn at, along its own normals (`LodLevelsValue`'s `offset`):
 * `outwards` (Å, out above 0) where it is closed (its volume one, as a target's levels) and its normals point one way
 * (`getMeshNormalSide`), none otherwise
 */
export function getMeshLevelOffset(mesh: Mesh, outwards: number) {
  if (outwards === 0 || mesh.triangleCount === 0 || !isMeshClosed(mesh)) return 0;
  return outwards * getMeshNormalSide(mesh);
}

/**
 * `mesh`'s vertices moved by `offset` (Å) along their unit normals, as the vertex stage draws a level of that offset
 * (`LodLevelsValue`'s `offset`): a copy, the mesh as made; a vertex without a normal where it is
 */
export function getMovedPositions(mesh: Mesh, offset: number) {
  const v = mesh.vertexBuffer.ref.value;
  const out = Float32Array.from(v.subarray(0, mesh.vertexCount * 3));
  if (offset === 0) return out;
  const n = mesh.normalBuffer.ref.value;
  for (let i = 0, il = mesh.vertexCount * 3; i < il; i += 3) {
    const l = Math.hypot(n[i], n[i + 1], n[i + 2]);
    if (!(l > 0)) continue;
    const f = offset / l;
    out[i] += n[i] * f;
    out[i + 1] += n[i + 1] * f;
    out[i + 2] += n[i + 2] * f;
  }
  return out;
}

/**
 * Which way a closed mesh's normals point: 1 out of its volume (its triangles' winding, `getMeshVolume`), -1 in, 0
 * neither (none, or as many each way, by its triangles' areas)
 */
export function getMeshNormalSide(mesh: Mesh) {
  const v = mesh.vertexBuffer.ref.value;
  const n = mesh.normalBuffer.ref.value;
  const ix = mesh.indexBuffer.ref.value;
  const { winding } = getMeshVolume(mesh);
  let sum = 0;
  for (let t = 0, tl = mesh.triangleCount; t < tl; ++t) {
    const a = ix[t * 3] * 3;
    const b = ix[t * 3 + 1] * 3;
    const c = ix[t * 3 + 2] * 3;
    const [ux, uy, uz] = [v[b] - v[a], v[b + 1] - v[a + 1], v[b + 2] - v[a + 2]];
    const [wx, wy, wz] = [v[c] - v[a], v[c + 1] - v[a + 1], v[c + 2] - v[a + 2]];
    const [fx, fy, fz] = [uy * wz - uz * wy, uz * wx - ux * wz, ux * wy - uy * wx];
    for (const k of [a, b, c]) sum += n[k] * fx + n[k + 1] * fy + n[k + 2] * fz;
  }
  return sum === 0 ? 0 : Math.sign(sum) * winding;
}

/**
 * A closed mesh's volume (its triangles' signed tetrahedra about the origin, the sign its winding's: 1 where its
 * triangles' normals point out) and area, at its vertices or at `positions` (`getMovedPositions`)
 */
export function getMeshVolume(mesh: Mesh, positions: ArrayLike<number> = mesh.vertexBuffer.ref.value) {
  const v = positions;
  const ix = mesh.indexBuffer.ref.value;
  let volume = 0;
  let area = 0;
  for (let t = 0, tl = mesh.triangleCount; t < tl; ++t) {
    const a = ix[t * 3] * 3;
    const b = ix[t * 3 + 1] * 3;
    const c = ix[t * 3 + 2] * 3;
    const [ux, uy, uz] = [v[b] - v[a], v[b + 1] - v[a + 1], v[b + 2] - v[a + 2]];
    const [wx, wy, wz] = [v[c] - v[a], v[c + 1] - v[a + 1], v[c + 2] - v[a + 2]];
    const [nx, ny, nz] = [uy * wz - uz * wy, uz * wx - ux * wz, ux * wy - uy * wx];
    area += Math.hypot(nx, ny, nz) / 2;
    volume += (v[a] * nx + v[a + 1] * ny + v[a + 2] * nz) / 6;
  }
  return { volume: Math.abs(volume), area, winding: volume < 0 ? -1 : 1 };
}

/**
 * Whether every edge of a mesh's triangles is two triangles' (by vertex index): a closed surface, its volume one. The
 * edges in lists by their lower vertex, in typed arrays: a map by both was most of making a large surface
 */
export function isMeshClosed(mesh: Mesh) {
  const ix = mesh.indexBuffer.ref.value;
  const corners = mesh.triangleCount * 3;
  // each edge two triangles': half as many edges as corners
  if (corners === 0 || corners % 2 !== 0) return false;
  const maxEdges = corners / 2;
  // a vertex's first edge and an edge's next, plus one: 0 none
  const first = new Int32Array(mesh.vertexCount);
  const next = new Int32Array(maxEdges);
  const upper = new Int32Array(maxEdges);
  const isShared = new Uint8Array(maxEdges);
  let edges = 0;
  for (let t = 0; t < corners; t += 3) {
    let a = ix[t + 2];
    for (let k = 0; k < 3; ++k) {
      const b = ix[t + k];
      const lo = a < b ? a : b;
      const hi = a < b ? b : a;
      a = b;
      let e = first[lo];
      // (`> 0`: an index past the vertices, of a mesh not valid, has none)
      while (e > 0 && upper[e - 1] !== hi) e = next[e - 1];
      if (!(e > 0)) {
        if (edges === maxEdges) return false;
        upper[edges] = hi;
        next[edges] = first[lo];
        first[lo] = ++edges;
      } else {
        if (isShared[e - 1]) return false;
        isShared[e - 1] = 1;
      }
    }
  }
  // none of more than two: as many as that are of two each
  return edges === maxEdges;
}

/**
 * The props a unit's level of `props` is made with: its grid the coarsest the unit holds at most, no finer than the
 * finest, one for all its levels (they stay in order). A unit holds a grid of two fifths of its thickness: its atoms'
 * least extent along their own axes, whatever way it is turned. Why: a small unit (a ligand, a short peptide) falls
 * between the points of an 8 Å grid, its surface empty: gone from afar, and near till a finer level is made. Of a
 * molecular surface's volume at 1 Å crambin and a DNA strand (21 Å) keep half and a fifth at 8 Å, a ligand (6) and an
 * ion nothing. The coarsest grid halved, not set: units of one grid are computed in one batch. Not the coarsest level
 * where that is what the whole structure affords (`lodAffords`). Not held: scattered atoms (a unit of waters), thick
 * together, thin each
 */
export function getUnitLevelProps<P extends Partial<SurfaceLevelsProps> & { readonly resolution: number }>(
  unit: Unit,
  props: P,
): P {
  const { resolution, lodFinest, lodCoarsest, lodAffords } = props;
  if (lodFinest === undefined || lodCoarsest === undefined || resolution <= lodFinest) return props;
  if (lodAffords && resolution === lodCoarsest) return props;
  const held = getUnitThickness(unit) * 0.4;
  let most = lodCoarsest;
  while (most > held && most > lodFinest) most /= 2;
  return resolution <= most ? props : { ...props, resolution: Math.max(most, lodFinest) };
}

/** A unit's least extent (Å) along its atoms' principal axes, with their radius, about (carbon's) */
export function getUnitThickness(unit: Unit) {
  const size = Axes3D.size(Vec3(), unit.principalAxes.boxAxes);
  // atoms on a line have no axes across it (not a number)
  return (Math.min(size[0], size[1], size[2]) || 0) + 2 * 1.7;
}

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
  // one grid: never offset (a finest grid given with the props, or kept from levels before, unused)
  if (resolutions.length === 1) {
    return [
      props.lodRange || props.lodFinest !== undefined || props.lodCoarsest !== undefined
        ? { ...props, lodRange: undefined, lodFinest: undefined, lodCoarsest: undefined, lodAffords: undefined }
        : props,
    ];
  }
  const boundary = (j: number) => (SurfaceLevelError * resolutions[j]) / props.lodTolerance;
  return resolutions.map((r, j) => ({
    ...props,
    ...quality,
    ...own,
    resolution: r,
    lodRange: [j === 0 ? 0 : boundary(j), j === resolutions.length - 1 ? Infinity : boundary(j + 1), j] as const,
    lodFinest: resolutions[0],
    lodCoarsest: resolutions[resolutions.length - 1],
    lodAffords: props.quality === 'auto' ? true : undefined,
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

/** Whether the range a level is drawn over, or its band before it (`lodFade`), differs between the props */
export function isSurfaceLevelChanged(a: SurfaceLevelsProps, b: SurfaceLevelsProps) {
  if (a.lodTolerance !== b.lodTolerance || a.lodFinest !== b.lodFinest || a.lodFade !== b.lodFade) return true;
  if (a.lodCoarsest !== b.lodCoarsest || a.lodAffords !== b.lodAffords) return true;
  if (!a.lodRange || !b.lodRange) return a.lodRange !== b.lodRange;
  return a.lodRange[0] !== b.lodRange[0] || a.lodRange[1] !== b.lodRange[1];
}

/**
 * The range of `props` into a geometry's levels (`Mesh.lodLevels`, `TextureMesh.lodLevels`), or none: all of the
 * geometry over the level's range and, a level of its own, before it (in a finer level's place while that is not
 * made: `setSurfaceLevelDrawn`), its band by `lodFade` and `lodFadeBy` (a target's). The coarsest level drawn over both, a
 * finer one over neither, till set. A coarser
 * level of `kind` drawn at its offset (`getSurfaceLevelPropsOffset`, along its normals in the vertex stage); a mesh
 * made on the CPU where closed (`getMeshLevelOffset`), its bounds out by it; one made on the GPU, or of levels that are
 * objects of their own (`lodCoarsest`), its maker's bounds, the same for each (`getSurfaceLevelsOutwards`)
 */
export function applySurfaceLevel<G extends { readonly lodLevels: ValueCell<LodLevelsValue> }>(
  geometry: G,
  props: Partial<SurfaceLevelsProps> & { readonly resolution?: number; readonly lodFadeBy?: LodFadeBy },
  kind?: SurfaceLevelKind,
): G {
  const { lodRange, lodTolerance, lodFade = MeshLodFade, lodFadeBy } = props;
  if (lodRange && lodTolerance) {
    const [min, max, level] = lodRange;
    const count = max === Infinity ? LodWholeCount : 0;
    let offset =
      kind && props.resolution !== undefined
        ? getSurfaceLevelPropsOffset(kind, { resolution: props.resolution, lodFinest: props.lodFinest })
        : 0;
    if (offset !== 0 && isMesh(geometry)) {
      const outwards = offset;
      offset = getMeshLevelOffset(geometry, outwards);
      // the sphere of its vertices (not one set before: made again in place, it is applied again), out by it
      if (offset !== 0 && outwards > 0 && props.lodCoarsest === undefined) {
        const v = geometry.vertexBuffer.ref.value;
        const sphere = calculateInvariantBoundingSphere(v, geometry.vertexCount, 1);
        geometry.setBoundingSphere(Sphere3D.expand(sphere, sphere, outwards));
      }
    }
    // its level the debug tint's (`LodLevelsValue`'s `level`), before its range too; its offset where it has one
    const entry = (from: number, to: number): LodLevelsValue[0] =>
      offset !== 0 ? [from, to, count, 1, 1, 0, level, offset] : [from, to, count, 1, 1, 0, level];
    const value: LodLevelsValue[0][] = [entry(min, max)];
    if (min > 0) value.push(entry(0, min));
    ValueCell.update(
      geometry.lodLevels,
      Object.assign(value, {
        pixelSize: lodTolerance,
        ranges: true,
        fade: lodFade,
        ...(lodFadeBy ? { fadeBy: lodFadeBy } : {}),
      }) as LodLevelsValue,
    );
  } else if (geometry.lodLevels.ref.value.length > 0) {
    ValueCell.update(geometry.lodLevels, [] as LodLevelsValue);
  }
  return geometry;
}

const isMesh = (geometry: object): geometry is Mesh => (geometry as { kind?: string }).kind === 'mesh';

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
  // a member's own ranges (`LodLevelsValue.own`): in order, the band before its range first
  const ri = levels.own && levels.length > 1 ? 1 : 0;
  const bi = ri === 1 ? 0 : 1;
  if (levels[ri][2] === r && (levels.length < 2 || levels[bi][2] === b)) return false;
  levels[ri][2] = r;
  if (levels.length > 1) levels[bi][2] = b;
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

/** Whether the surface of `values`, extracted, has all its triangles (`ArenaSurface.incomplete`) */
export function isSurfaceWhole(values: LevelValues) {
  return !ArenaSurface.fromValues(values as { meta: ValueCell<unknown> })?.incomplete;
}

/** Whether the surface of `values`, extracted, has no triangles: smaller than a cell of its grid, no point of it within */
export function isSurfaceEmpty(values: LevelValues) {
  const arena = ArenaSurface.fromValues(values as { meta: ValueCell<unknown> });
  if (arena) return arena.readCount === 0;
  return (values.drawCount as ValueCell<number> | undefined)?.ref.value === 0;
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
  isWhole: isSurfaceWhole,
  isEmpty: isSurfaceEmpty,
  getBytes: getSurfaceBytes,
};
