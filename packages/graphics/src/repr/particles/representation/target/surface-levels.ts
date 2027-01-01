/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ArenaExtractionResult, VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { IsosurfaceBrickSize } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import { joinComputeBatch } from '@molstar/graphics/gl/compute/batch';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { PrincipalAxes } from '@molstar/core/math/linear-algebra/matrix/principal-axes';
import type { Axes3D } from '@molstar/core/math/geometry';
import type { ParticleSites, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import type { Structure } from '@molstar/model/model/structure';
import { NullLocation } from '@molstar/model/model/location';
import type { Theme } from '@molstar/graphics/theme/theme';
import { getSizeScale } from './structure.js';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import {
  computeTextureMeshIsosurface,
  extractIsosurface,
  extractIsosurfaces,
  type IsosurfaceTarget,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import type { Texture } from '@molstar/graphics/gl/texture';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { octahedronIndices } from '@molstar/graphics/geo/primitive/octahedron';
import { ValueCell } from '@molstar/core/util';
import {
  DefaultMeshLodLevels,
  MeshLodFade,
  type MeshLodLevel,
  setMeshLodLevels,
} from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import type { LodFadeBy } from '@molstar/graphics/gl/lod-pixels';
import {
  getMeshNormalSide,
  getMeshVolume,
  getMovedPositions,
  getSurfaceLevelOffset,
  getSurfaceLevelPropsOffset,
  type SurfaceLevelKind,
  isMeshClosed,
  measureSurfaceLevelOffset,
  SurfaceLevelError,
} from '../../../structure/visual/util/surface-levels.js';
import { type BatchRequestEntry, collectBatchRequest } from '../../../structure/visual/util/batch-requests.js';
import {
  getFill,
  type SurfacePointsFill,
  type SurfaceRadius,
  getSitesSurfacePoints,
  getStructureSurfacePoints,
  getSurfacePointsFill,
  getSurfacePointsReach,
  measureSurfacePoints,
  measureSurfacePointSample,
  type SurfacePoints,
} from './surface-points.js';

export { getMeshVolume, isMeshClosed };

/**
 * `mesh` (a target's surface, its grid `finest`) with its levels of detail (`tolerance` above 0): the surface at those
 * of `grids` of at least twice its own spacing (`build`'s), as ranges of the one mesh (`setMeshLodLevels`): an
 * instance drawn at the level of its distance. All made with the mesh: one geometry for a target's instances, small
 * against them. `grids` are the same for every target of a kind whatever its quality and size: their meshes' ranges
 * are then the same, and the targets of a list merge (a merged object is of one set of ranges, `getMergeLodKey`; the
 * quality by a target's size would give each its own ranges). None coarser than `maxGrid` (`getSurfaceMaxGrid`). A
 * level drawn offset along its normals to the finest's volume (`measureSurfaceLevelOffset`, `getSurfaceLevelOffset`:
 * the vertex stage's, the level as made), the mesh's bounds out by the most. Its band `band` (the target's `lodFade`,
 * `lodFadeBy`; the defaults without). With `points` (the target's atoms or sites) its coarsest level one octahedron of
 * them instead (`createTargetOctahedron`), from where the target's bounds cover `FarOctahedronPixels` on: its start the
 * target's own (`LodLevelsValue.own`), a grid level starting past it none
 */
export async function setTargetSurfaceLevels(
  mesh: Mesh,
  finest: number,
  tolerance: number,
  grids: readonly number[],
  build: (grid: number) => Promise<Mesh>,
  maxGrid = Infinity,
  band?: { readonly lodFade?: number; readonly lodFadeBy?: LodFadeBy; readonly lodFarPixels?: number },
  points?: SurfacePoints,
) {
  const coarser: MeshLodLevel[] = [];
  let grown = 0;
  if (tolerance > 0) {
    let covers = true;
    let own: ReturnType<typeof getMeshVolume> | null | undefined;
    // the far level's start (Å a pixel covers): where the target's bounds cover `FarOctahedronPixels`; its grids the
    // levels before it, as many as a mesh has with it
    const farStart = points ? getTargetFarStart(points, band?.lodFarPixels) : Infinity;
    const levelGrids = points ? grids.slice(0, DefaultMeshLodLevels - 2) : grids;
    for (const grid of levelGrids) {
      // a level starting at or past the far one: no surface of its own, no range (the far level's start its own)
      if ((SurfaceLevelError * grid) / tolerance >= farStart) {
        coarser.push({ error: farStart * tolerance });
        continue;
      }
      let level: Mesh | undefined;
      let offset = 0;
      // a level of at least twice the finest's spacing, its grid as it is
      if (covers && grid >= 2 * finest && grid <= maxGrid) {
        level = await build(grid);
        // to the finest's volume, within half its cell, outwards above 0
        let outwards = 0;
        if (level.triangleCount > 0) {
          own ??= isMeshClosed(mesh) ? getMeshVolume(mesh) : null;
          if (own)
            outwards = getSurfaceLevelOffset(undefined, grid, finest, measureSurfaceLevelOffset(level, own.volume));
        }
        // along its own normals, as drawn
        offset = outwards === 0 ? 0 : outwards * getMeshNormalSide(level);
        // a grid too coarse for the target (nothing of it left, or parts of it gone), as drawn: no level of it, nor
        // coarser ones
        const drawn = getMovedPositions(level, offset);
        if (!coversSurface(level, drawn, mesh, grid)) {
          covers = false;
          level = undefined;
          offset = 0;
        } else {
          // as drawn: past the finest by its grid's cells and its atoms' radii offset (`build`'s) too
          grown = Math.max(grown, getReachPast(drawn, level.vertexCount, mesh.boundingSphere));
        }
      }
      // without a surface of its own the level before's: the ranges every target's
      coarser.push({ mesh: level, error: SurfaceLevelError * grid, offset });
    }
    if (points) {
      own ??= isMeshClosed(mesh) ? getMeshVolume(mesh) : null;
      const octahedron = createTargetOctahedron(points, own?.volume);
      grown = Math.max(
        grown,
        getReachPast(octahedron.vertexBuffer.ref.value, octahedron.vertexCount, mesh.boundingSphere),
      );
      coarser.push({ mesh: octahedron, error: farStart * tolerance });
    }
  }
  const sphere = Sphere3D.clone(mesh.boundingSphere);
  setMeshLodLevels(
    mesh,
    coarser,
    tolerance > 0 ? tolerance : undefined,
    band?.lodFade ?? MeshLodFade,
    [],
    false,
    band?.lodFadeBy,
  );
  // the far level's start the target's: its ranges its own where merged (`LodLevelsValue.own`)
  if (points && tolerance > 0 && mesh.lodLevels.ref.value.length > 0) {
    ValueCell.update(mesh.lodLevels, Object.assign(mesh.lodLevels.ref.value, { own: true }));
  }
  // a level drawn out past the finest's bounds
  if (grown > 0) mesh.setBoundingSphere(Sphere3D.expand(Sphere3D(), sphere, grown));
  return mesh;
}

/**
 * Whether `level` (a surface at a grid of `resolution`, its vertices drawn at `positions`) still is of all that
 * `finest` is: any of it, and reaching as far to every side within two of its cells (a part smaller than the grid is
 * not in it)
 */
function coversSurface(level: Mesh, positions: Float32Array, finest: Mesh, resolution: number) {
  if (level.triangleCount === 0) return false;
  const a = Box3D.fromPositionArray(Box3D(), positions, level.vertexCount);
  const b = Box3D.fromPositionArray(Box3D(), finest.vertexBuffer.ref.value, finest.vertexCount);
  for (let k = 0; k < 3; ++k) {
    if (Math.abs(a.min[k] - b.min[k]) > 2 * resolution || Math.abs(a.max[k] - b.max[k]) > 2 * resolution) return false;
  }
  return true;
}

/** The points a target's thinnest extent is taken of at most: every n-th of more */
const MaxGridPoints = 2048;

/**
 * The coarsest grid (Å) a surface of the points at `positions` (x, y, z each), of radius `radius`, is still one at: its
 * thinnest half extent (of its principal axes' box) out by the radius. At a coarser grid few of its cells, or none,
 * are within it (a lipid, 6 Å across, at 8 Å: a surface of a dozen triangles or none, its copies gone from a view)
 */
export function getSurfaceMaxGrid(positions: ArrayLike<number>, radius: number) {
  return getBoxMaxGrid(
    positions.length < 9 ? undefined : PrincipalAxes.ofPositions(positions as number[]).boxAxes,
    radius,
  );
}

/** `getSurfaceMaxGrid` of points of `boxAxes` (none: fewer than three) */
function getBoxMaxGrid(boxAxes: Axes3D | undefined, radius: number) {
  if (!boxAxes) return radius;
  const { dirA, dirB, dirC } = boxAxes;
  const thinnest = Math.min(Vec3.magnitude(dirA), Vec3.magnitude(dirB), Vec3.magnitude(dirC));
  return Number.isFinite(thinnest) ? thinnest + radius : radius;
}

/** The distances (Å) the fill about a target's points is looked at: the grids of its levels (Å) past their spheres */
const FillGrids: readonly number[] = [4, 8, 16, 32];
/**
 * The fill (`getSurfacePointsFill`) within a grid's cell about the atoms their radii are offset to on a level of that
 * grid (`getAtomSurfaceFit`), by a surface's kind. At it a chain of beads, a coil and a packed ball of them (3.8 Å apart,
 * radius 1.7 Å) are drawn at 4 to 16 Å at about the projected area of the surface at 1 Å; without, at 4 to 70 % of it,
 * down to nothing. A molecular surface thins at a coarse grid, so more. Compact targets are mostly at 0.4 to 0.7
 */
const GridFill = { gaussian: 0.3, molecular: 0.5 } as const;

/**
 * The most the radii are offset, of a grid's spacing: half of what a level is off at most (`SurfaceLevelError`). A grid
 * that needs more is too coarse: atoms far apart would grow to many times their size
 */
const MaxGridOffset = 0.25;

/** What offsets are rounded up to (Å): the levels of like targets the same */
const GridOffsetStep = 0.1;

/** What of a surface of atoms its coarsest grid is by: its kind, its radii (the size theme's) and their offset */
export interface AtomSurface {
  readonly kind: 'gaussian' | 'molecular';
  readonly radius: SurfaceRadius;
}

/**
 * The surface of atoms of `props` by `theme`: a Gaussian's radii offset (`radiusOffset`). Not a molecular one's probe:
 * it closes crevices, the surface about an atom apart is at its radius whatever the probe
 */
export function getAtomSurface(
  kind: AtomSurface['kind'],
  theme: Pick<Theme, 'size'>,
  props: { readonly radiusOffset?: number } = {},
): AtomSurface {
  const { size } = theme;
  return {
    kind,
    radius: {
      uniform: size.granularity === 'uniform' ? size.size(NullLocation) : undefined,
      scale: getSizeScale(theme),
      offset: kind === 'gaussian' ? (props.radiusOffset ?? 0) : 0,
    },
  };
}

/** How a target's surface is made at its coarser levels */
export interface SurfaceFit {
  /** the coarsest grid (Å) it is still one at */
  readonly maxGrid: number;
  /** what its atoms' radii are offset by (Å) at a grid, so that it holds them */
  getOffset(grid: number): number;
}

const getNoOffset = () => 0;

/** The least offset (Å) of the radii `fill` is `least` with, up to `most`; none */
function getFillOffset(fill: SurfacePointsFill, least: number, most: number) {
  if (getFill(fill) >= least) return 0;
  if (getFill(fill, most) < least) return undefined;
  let low = 0;
  let high = most;
  for (let i = 0; i < 12; ++i) {
    const middle = (low + high) / 2;
    if (getFill(fill, middle) < least) low = middle;
    else high = middle;
  }
  return Math.min(most, Math.ceil(high / GridOffsetStep) * GridOffsetStep);
}

/** The offsets at `FillGrids`, to the coarsest that holds `points` */
function getFillOffsets(points: SurfacePoints, { kind, radius }: AtomSurface) {
  const offsets = getSurfacePointsFill(points, FillGrids, radius).map((fill, k) =>
    getFillOffset(fill, GridFill[kind], MaxGridOffset * FillGrids[k]),
  );
  // to the coarsest that holds them: a large target's few points looked at may miss the nearest ones
  let count = offsets.length;
  while (count > 0 && offsets[count - 1] === undefined) count -= 1;
  return offsets.slice(0, count).map((offset, k) => offset ?? MaxGridOffset * FillGrids[k]);
}

const fillOffsets = new WeakMap<object, Map<string, readonly number[]>>();

/**
 * How the `surface` of a target's atoms (`points`) is made at coarser grids: within its box (`maxGrid`,
 * `getSurfaceMaxGrid`), and by how full the atoms' surroundings are. The box of loose ones (beads of a chain) is as
 * wide as a compact target's, each of them is smaller than a cell and lost: their radii offset till the grid holds
 * them, a grid that would take too much (`MaxGridOffset`) not used
 */
export function getAtomSurfaceFit(points: SurfacePoints, maxGrid: number, surface: AtomSurface): SurfaceFit {
  const { of } = points;
  let bySurface = of && fillOffsets.get(of);
  if (of && !bySurface) fillOffsets.set(of, (bySurface = new Map()));
  const { uniform, scale, offset } = surface.radius;
  const key = `${surface.kind} ${uniform} ${scale} ${offset}`;
  let offsets = bySurface?.get(key);
  if (!offsets) {
    offsets = getFillOffsets(points, surface);
    bySurface?.set(key, offsets);
  }
  const { length } = offsets;
  const byFill = length === FillGrids.length ? Infinity : length === 0 ? FillGrids[0] / 2 : FillGrids[length - 1];
  return { maxGrid: Math.min(maxGrid, byFill), getOffset: (grid) => offsets[FillGrids.indexOf(grid)] ?? 0 };
}

/**
 * How a target's surface of `props` is made at coarser grids (`getAtomSurfaceFit`); a blob one's by its box alone: its
 * blobs are of many atoms each
 */
export function getTargetSurfaceFit(
  target: ParticleTarget,
  props: { readonly type?: string; readonly radiusOffset?: number },
  theme: Pick<Theme, 'size'>,
): SurfaceFit {
  if (target.kind !== 'structure' && target.kind !== 'sites') return { maxGrid: Infinity, getOffset: getNoOffset };
  const isStructure = target.kind === 'structure';
  const maxGrid = isStructure ? getStructureSurfaceMaxGrid(target.structure) : getSitesSurfaceMaxGrid(target.sites);
  if (props.type === 'blob-surface') return { maxGrid, getOffset: getNoOffset };
  const points = isStructure ? getStructureSurfacePoints(target.structure) : getSitesSurfacePoints(target.sites);
  const kind = props.type === 'molecular-surface' ? 'molecular' : 'gaussian';
  return getAtomSurfaceFit(points, maxGrid, getAtomSurface(kind, theme, props));
}

const maxGrids = new WeakMap<object, number>();

/** `getSurfaceMaxGrid` of a structure target's elements (an atom's radius about) */
export function getStructureSurfaceMaxGrid(structure: Structure) {
  let maxGrid = maxGrids.get(structure);
  if (maxGrid === undefined) {
    const step = Math.max(1, Math.ceil(structure.elementCount / MaxGridPoints));
    const positions: number[] = [];
    const p = Vec3();
    let k = 0;
    for (const unit of structure.units) {
      const { elements, conformation } = unit;
      for (let i = 0, il = elements.length; i < il; ++i, ++k) {
        if (k % step !== 0) continue;
        conformation.position(elements[i], p);
        positions.push(p[0], p[1], p[2]);
      }
    }
    maxGrid = getSurfaceMaxGrid(positions, 1.7);
    maxGrids.set(structure, maxGrid);
  }
  return maxGrid;
}

/** `getSurfaceMaxGrid` of a sites target's sites, the radius their largest */
export function getSitesSurfaceMaxGrid(sites: ParticleSites) {
  let maxGrid = maxGrids.get(sites);
  if (maxGrid === undefined) {
    const step = Math.max(1, Math.ceil(sites.count / MaxGridPoints));
    const { boxAxes, maxRadius } = measureSurfacePointSample(getSitesSurfacePoints(sites), step);
    maxGrid = getBoxMaxGrid(boxAxes, maxRadius);
    maxGrids.set(sites, maxGrid);
  }
  return maxGrid;
}

/**
 * The levels of a target's surface made on the GPU (`levels`, the finest first, each with its grid and range) for a
 * target of `maxGrid`: a level of a coarser grid at the coarsest one within it, over its own range (every target's
 * ranges the same); one thinner than the finest level's at the coarsest of `grids` within it (the finer ones the
 * levels leave out). `levels` itself where all are within
 */
export function capSurfaceLevels<P extends { resolution: number }>(
  levels: readonly P[],
  maxGrid: number,
  grids: readonly number[] = [],
): readonly P[] {
  if (levels[0].resolution > maxGrid && grids.length > 0) {
    let resolution = Math.min(grids[0], levels[0].resolution);
    for (const grid of grids) if (grid <= maxGrid) resolution = Math.max(resolution, grid);
    if (resolution < levels[0].resolution) return levels.map((level) => ({ ...level, resolution }));
  }
  let cap = 0;
  while (cap < levels.length - 1 && levels[cap + 1].resolution <= maxGrid) cap += 1;
  if (cap === levels.length - 1) return levels;
  return levels.map((level, j) => (j > cap ? { ...level, resolution: levels[cap].resolution } : level));
}

/**
 * How far (Å) a target's surfaces of `levels` may reach past its points' spheres: their radii as drawn larger than the
 * points' (the size theme's, `radiusOffset`), offset by a level, a level drawn out along its normals
 */
export function getSurfaceLevelsReach(
  points: SurfacePoints,
  levels: readonly { resolution: number; lodFinest?: number; lodRadiusOffset?: number; radiusOffset?: number }[],
  kind: SurfaceLevelKind,
  theme: Pick<Theme, 'size'>,
) {
  const { maxRadius } = measureSurfacePoints(points);
  const { uniform, scale } = getAtomSurface('gaussian', theme, {}).radius;
  let reach = 0;
  for (const level of levels) {
    // a blob surface's offset once more by its smoothness, at most
    const own = kind === 'molecular' ? 0 : (level.radiusOffset ?? 0) * (kind === 'blob' ? 2 : 1);
    const outwards = Math.max(0, getSurfaceLevelPropsOffset(kind, level));
    reach = Math.max(reach, own + (level.lodRadiusOffset ?? 0) + outwards);
  }
  return reach + Math.max(0, (uniform ?? maxRadius * scale) - maxRadius);
}

/**
 * The `levels` of a target's surface made on the GPU for the target of `fit`: to the coarsest grid that holds it
 * (`capSurfaceLevels`), the atoms' radii of a level coarser than the finest made (`lodFinest`) offset by what its grid
 * needs; the finest's as asked for, as on the CPU and without levels. `levels` itself where nothing is another
 */
export function fitSurfaceLevels<P extends { resolution: number; lodFinest?: number; lodRadiusOffset?: number }>(
  levels: readonly P[],
  fit: SurfaceFit,
  grids?: readonly number[],
): readonly P[] {
  const capped = capSurfaceLevels(levels, fit.maxGrid, grids);
  const getOffset = (level: P) =>
    level.lodFinest !== undefined && level.resolution <= level.lodFinest ? 0 : fit.getOffset(level.resolution);
  if (capped.every((level) => getOffset(level) === 0)) return capped;
  return capped.map((level) => {
    const lodRadiusOffset = getOffset(level);
    return lodRadiusOffset === 0 ? level : { ...level, lodRadiusOffset };
  });
}

/** The pixels a target's bounding radius covers where its far level (one octahedron) starts */
export const FarOctahedronPixels = 6;

/**
 * Where a target's far level starts (Å a pixel covers): its points' bounds (about their mean, out by each one's radius)
 * over `pixels` (a target's `lodFarPixels`, `FarOctahedronPixels` by default). Of its points, not a surface: the same for its far octahedron made alone
 */
export function getTargetFarStart(points: SurfacePoints, pixels = FarOctahedronPixels) {
  return measureSurfacePoints(points).reach / Math.max(pixels, 1);
}

/**
 * A target's far octahedron made alone (`createTargetOctahedron`) as its levels: before its far level's start as a
 * stand-in (`standIn`: drawn till its surface is made, elsewhere), from it on its own; its starts its own
 * (`LodLevelsValue.own`)
 */
export function setTargetFarLevels(
  mesh: Mesh,
  points: SurfacePoints,
  tolerance: number,
  standIn: boolean,
  band?: { lodFade?: number; lodFadeBy?: LodFadeBy; lodFarPixels?: number },
) {
  return setFarLevels(mesh, getTargetFarStart(points, band?.lodFarPixels), tolerance, standIn, band);
}

/**
 * All of `mesh` as a target's far level from `start` on (Å a pixel covers), and with `standIn` before it
 * (`setTargetFarLevels`); of `flat` pieces (`MeshLodLevel.flat`)
 */
export function setFarLevels(
  mesh: Mesh,
  start: number,
  tolerance: number,
  standIn: boolean,
  band?: { lodFade?: number; lodFadeBy?: LodFadeBy },
  flat = false,
) {
  const whole = mesh.triangleCount * 3;
  const side = flat ? -1 : 1;
  const value = [
    [0, start, standIn ? whole : 0, side, 1, 0, 0],
    [start, Infinity, whole, side, 1, 0, DefaultMeshLodLevels - 1],
  ] as unknown as LodLevelsValue[0][];
  ValueCell.update(
    mesh.lodLevels,
    Object.assign(value, {
      pixelSize: tolerance,
      ranges: true,
      fade: band?.lodFade ?? MeshLodFade,
      own: true,
      ...(band?.lodFadeBy ? { fadeBy: band.lodFadeBy } : {}),
    }) as LodLevelsValue,
  );
  return mesh;
}

/** Whether a target's far level made alone (`setFarLevels`) stands in before its start; whether that changed */
export function setTargetFarStandIn(mesh: { readonly lodLevels: ValueCell<LodLevelsValue> }, standIn: boolean) {
  const levels = mesh.lodLevels.ref.value;
  if (levels.length !== 2 || !levels.own) return false;
  const count = standIn ? levels[1][2] : 0;
  if (levels[0][2] === count) return false;
  levels[0][2] = count;
  ValueCell.update(mesh.lodLevels, levels);
  return true;
}

/**
 * A level of a target's surface made on the GPU (`applySurfaceLevel`'s: its range, then the band before it) ended at
 * the target's far start `start` (its octahedron's, `setTargetFarLevels`): its own ranges in order, before its range,
 * its range, past the far start (never drawn), as every member of a merged object of its level's
 * (`LodLevelsValue.own`). A level that starts past the far start is drawn nowhere
 */
export function capTargetSurfaceLevel<G extends { readonly lodLevels: ValueCell<LodLevelsValue> }>(
  geometry: G,
  start: number,
): G {
  const levels = geometry.lodLevels.ref.value;
  if (!levels.ranges || levels.length === 0 || levels.own) return geometry;
  const range = levels[0];
  const lo = Math.min(range[0], start);
  const hi = Math.min(range[1], start);
  const entry = (from: number, to: number, count: number) => {
    const e = [...range] as unknown as LodLevelsValue[0];
    e[0] = from;
    e[1] = to;
    e[2] = count;
    return e;
  };
  // drawn nowhere till its levels are told it draws (`setSurfaceLevelDrawn`): the octahedron the coarsest, not it
  const value = [entry(0, lo, 0), entry(lo, hi, 0), entry(hi, Infinity, 0)];
  const { pixelSize, ranges, fade, overlap, fadeMode, fadeBy, isoBases } = levels;
  const props = { pixelSize, ranges, fade, overlap, fadeMode, fadeBy, isoBases, own: true };
  for (const k of Object.keys(props) as (keyof typeof props)[]) if (props[k] === undefined) delete props[k];
  ValueCell.update(geometry.lodLevels, Object.assign(value, props) as LodLevelsValue);
  return geometry;
}

/** A target's levels in one mesh without its far one (its octahedron, drawn by one made alone, elsewhere) */
export function dropTargetFarLevel(mesh: Mesh) {
  const levels = mesh.lodLevels.ref.value;
  if (levels.length < 2 || !levels.own) return mesh;
  const value = levels.map((l) => [...l]) as unknown as LodLevelsValue[0][];
  value[value.length - 1][2] = 0;
  const { pixelSize, ranges, fade, overlap, fadeMode, fadeBy, isoBases, own } = levels;
  const props = { pixelSize, ranges, fade, overlap, fadeMode, fadeBy, isoBases, own };
  for (const k of Object.keys(props) as (keyof typeof props)[]) if (props[k] === undefined) delete props[k];
  ValueCell.update(mesh.lodLevels, Object.assign(value, props) as LodLevelsValue);
  return mesh;
}

/**
 * The directions of a box's axes, one of no length (its points flat or in a line) across the others: x, y or z may lie
 * in their plane, the octahedron then of no volume
 */
function getAxisUnits(dirs: readonly Vec3[]) {
  const units = dirs.map((d) => (Vec3.isZero(d) ? undefined : Vec3.normalize(Vec3(), d)));
  for (let k = 0; k < 3; ++k) {
    if (units[k]) continue;
    const a = units[(k + 1) % 3];
    const b = units[(k + 2) % 3];
    units[k] =
      a && b ? Vec3.normalize(Vec3(), Vec3.cross(Vec3(), a, b)) : Vec3.orthogonalDirection(Vec3(), a ?? b ?? Vec3());
  }
  return units as Vec3[];
}

/**
 * One octahedron of `points` (a target's far level): its vertices on the points' principal axes (their box's, out by
 * their mean radius; none thinner than it), of `volume` where given (the finest surface's), else of the points' spheres'
 * together; of a `region` its own, as it is. Its normals out along the axes, as a sphere's; its groups 0 (a target's
 * member one group)
 */
export function createTargetOctahedron(points: SurfacePoints, volume?: number): Mesh {
  const { count } = points;
  const { cubes, radii, min, max, boxAxes: box } = measureSurfacePoints(points);
  const mean = count > 0 ? radii / count : 1;
  const axes: Vec3[] = [];
  let center = Vec3();
  // a few points' axes may not be finite (three: their covariance degenerate): then their box's, along x, y and z
  if (box && [box.origin, box.dirA, box.dirB, box.dirC].every(Vec3.isFinite)) {
    center = Vec3.clone(box.origin);
    const dirs = [box.dirA, box.dirB, box.dirC];
    const units = getAxisUnits(dirs);
    for (let k = 0; k < 3; ++k) axes.push(Vec3.scale(Vec3(), units[k], Vec3.magnitude(dirs[k]) + mean));
  } else {
    if (points.count > 0) Vec3.scale(center, Vec3.add(center, min, max), 0.5);
    for (let k = 0; k < 3; ++k) {
      const half = points.count > 0 ? (max[k] - min[k]) / 2 + mean : mean;
      axes.push(Vec3.create(k === 0 ? half : 0, k === 1 ? half : 0, k === 2 ? half : 0));
    }
  }
  // an octahedron of half axes a, b, c: (4/3) a b c
  const abc = Vec3.magnitude(axes[0]) * Vec3.magnitude(axes[1]) * Vec3.magnitude(axes[2]);
  const target = volume && volume > 0 ? volume : (4 / 3) * Math.PI * cubes;
  const scale = abc > 0 && target > 0 && !points.region ? Math.cbrt(target / ((4 / 3) * abc)) : 1;
  const vertices = new Float32Array(18);
  const normals = new Float32Array(18);
  // the primitive's vertices: +x, -x, +y, -y, +z, -z
  for (let v = 0; v < 6; ++v) {
    const axis = axes[v >> 1];
    const sign = v % 2 === 0 ? 1 : -1;
    const length = Vec3.magnitude(axis);
    for (let k = 0; k < 3; ++k) {
      vertices[v * 3 + k] = center[k] + sign * axis[k] * scale;
      normals[v * 3 + k] = length > 0 ? (sign * axis[k]) / length : 0;
    }
  }
  // wound as the primitive's where the axes are right-handed, else the other way
  const right = Vec3.dot(Vec3.cross(Vec3(), axes[0], axes[1]), axes[2]) >= 0;
  const indices = new Uint32Array(24);
  for (let i = 0; i < 24; i += 3) {
    indices[i] = octahedronIndices[i];
    indices[i + 1] = octahedronIndices[right ? i + 1 : i + 2];
    indices[i + 2] = octahedronIndices[right ? i + 2 : i + 1];
  }
  return Mesh.create(vertices, indices, normals, new Uint32Array(6), 6, 8);
}

/** per context the field a vertex arena's octahedron is of (`createTargetOctahedronTextureMesh`) */
const octahedronFields = new WeakMap<ComputeContext, Texture>();

/**
 * The field of 3³ points whose surface at 0.5 is one octahedron: its center 1, the rest 0 (marching cubes then makes a
 * triangle in each of the 8 cells about the center, its vertices halfway to the 6 points next to it), the group 0 in
 * every point's rgb (`packIntToRGB`: the group plus one), the value in alpha as a Gaussian density's
 */
function getOctahedronField(graphics: GraphicsContext & { compute: ComputeContext }) {
  let field = octahedronFields.get(graphics.compute);
  if (field) return field;
  const array = new Float32Array(27 * 4);
  for (let i = 0; i < 27; ++i) array[i * 4 + 2] = 1 / 255;
  array[13 * 4 + 3] = 1;
  field = graphics.resources.texture('volume-float32', 'rgba', 'float', 'nearest');
  field.load({ array, width: 3, height: 3, depth: 3 });
  octahedronFields.set(graphics.compute, field);
  return field;
}

/** The octahedra extracted together at most: the bricks of `getOctahedronBricks` */
export const OctahedraBatch = 256;

/** per context the bricks a batch's octahedra are of (`extractOctahedra`) */
const octahedronBricks = new WeakMap<ComputeContext, StorageBuffer>();

/** `OctahedraBatch` bricks (`IsosurfaceInput`'s `data`), each `getOctahedronField`'s field in its first 3³ points */
function getOctahedronBricks(compute: ComputeContext) {
  let buffer = octahedronBricks.get(compute);
  if (buffer) return buffer;
  const size = IsosurfaceBrickSize;
  const points = OctahedraBatch * size ** 3;
  const values = new Float32Array(2 * points);
  for (let i = 0; i < OctahedraBatch; ++i) values[i * size ** 3 + 1 + size * (1 + size)] = 1;
  // the group 0 (plus one) of every point
  new Uint32Array(values.buffer).fill(1, points);
  buffer = compute.createBuffer(values.byteLength, 'octahedra bricks');
  buffer.write(values);
  octahedronBricks.set(compute, buffer);
  return buffer;
}

interface OctahedronRequest {
  readonly graphics: GraphicsContext & { compute: ComputeContext };
  readonly transform: Mat4;
  readonly target: IsosurfaceTarget;
}
const OctahedraKey = {};

/** The octahedra of a batch extracted together, a brick each (`extractIsosurfaces`), their counts one readback */
async function extractOctahedra(entries: readonly BatchRequestEntry<OctahedronRequest, ArenaExtractionResult>[]) {
  for (let first = 0; first < entries.length; first += OctahedraBatch) {
    const part = entries.slice(first, first + OctahedraBatch);
    const { graphics } = part[0].request;
    const { compute } = graphics;
    const count = part.length;
    // the bricks kept (and one more count), per brick its slot plus one, per slot its brick, per unit its first slot and
    // its bricks: a brick a unit, in order
    const meta = new Uint32Array(2 + 4 * count);
    meta[0] = meta[1] = count;
    // 8 workgroups a brick
    const unitArgs = new Uint32Array(3 * count);
    for (let i = 0; i < count; ++i) {
      meta[2 + i] = i + 1;
      meta[2 + count + i] = i;
      meta[2 + 2 * count + 2 * i] = i;
      meta[3 + 2 * count + 2 * i] = 1;
      unitArgs.set([8, 1, 1], 3 * i);
    }
    const make = (array: Uint32Array, label: string) => {
      const buffer = compute.createBuffer(array.byteLength, label);
      buffer.write(array);
      return buffer;
    };
    const buffers = {
      meta: make(meta, 'octahedra meta'),
      args: make(new Uint32Array([8 * count, 1, 1]), 'octahedra args'),
      unitArgs: make(unitArgs, 'octahedra unit args'),
    };
    try {
      const extracted = await extractIsosurfaces(
        graphics,
        {
          kind: 'bricks',
          brickDim: Vec3.create(count, 1, 1),
          capacity: OctahedraBatch,
          meta: buffers.meta,
          data: getOctahedronBricks(compute),
          args: buffers.args,
          segments: { metaWord: 2 + 2 * count, count },
        },
        buffers.unitArgs,
        0.5,
        false,
        part.map(({ request }, i) => ({
          segment: i,
          gridDim: Vec3.create(3, 3, 3),
          origin: Vec3.create(i, 0, 0),
          transform: request.transform,
          target: request.target,
        })),
      );
      for (let i = 0; i < count; ++i) part[i].resolve(extracted[i]);
    } finally {
      // destroyed after the commands recorded with them
      for (const buffer of Object.values(buffers)) buffer.destroy();
    }
  }
}

/**
 * A target's far octahedron (`createTargetOctahedron`: its points' axes, their volume) as a surface of the vertex arena,
 * a texture mesh as its grids' surfaces: the store's coarsest level of a surface made on the GPU, its member drawn with
 * its finer levels' surfaces (`paged-surface-levels.ts`) and no other kind of object. Marching cubes of a field of 3³
 * points (`getOctahedronField`) with the grid mapped onto the octahedron's axes, right-handed (the octahedron the same
 * with an axis flipped): its 6 vertices those of the mesh. Its group 0, as the mesh's
 */
export function createTargetOctahedronTextureMesh(
  graphics: GraphicsContext & { compute: ComputeContext },
  points: SurfacePoints,
  groupCount: number,
  volume?: number,
  existing?: TextureMesh,
  beside?: VertexArena,
  /** how far its member's finer levels' surfaces reach past the points' spheres (`getSurfaceLevelsReach`) */
  reach = 0,
): Promise<TextureMesh> {
  const mesh = createTargetOctahedron(points, volume);
  const v = mesh.vertexBuffer.ref.value;
  const at = (k: number) => Vec3.fromArray(Vec3(), v, k * 3);
  const center = Vec3.scale(Vec3(), Vec3.add(Vec3(), at(0), at(1)), 0.5);
  const axes = [0, 2, 4].map((k) => Vec3.sub(Vec3(), at(k), center));
  if (Vec3.dot(Vec3.cross(Vec3(), axes[0], axes[1]), axes[2]) < 0) Vec3.negate(axes[2], axes[2]);
  // a grid point g at center + 2 (g - 1) · axes: the vertex halfway from the center to a point next to it at an axis' end
  const transform = Mat4.identity();
  for (let k = 0; k < 3; ++k) {
    for (let c = 0; c < 3; ++c) transform[k * 4 + c] = 2 * axes[k][c];
  }
  for (let c = 0; c < 3; ++c) transform[12 + c] = center[c] - 2 * (axes[0][c] + axes[1][c] + axes[2][c]);
  const field = getOctahedronField(graphics);
  const input = { kind: 'texture', texture: field, channel: 'alpha', packedGroup: true } as const;
  const gridDim = Vec3.create(3, 3, 3);
  // its member's finer levels are culled by it too: out to the points' spheres, and as far past them as they reach
  const sphere = Sphere3D.clone(mesh.boundingSphere);
  sphere.radius = Math.max(sphere.radius, getSurfacePointsReach(points, sphere.center) + reach);
  // of an open batch (a list's targets made together): its extraction with theirs
  let ticket = joinComputeBatch(graphics.compute);
  const extractAlone = (target: IsosurfaceTarget) =>
    extractIsosurface(graphics, input, gridDim, 0.5, transform, false, target);
  return computeTextureMeshIsosurface(
    graphics,
    async (target) => {
      const member = ticket;
      ticket = undefined;
      const run = await member?.wait();
      if (!run || run.size === 1) return extractAlone(target);
      const request: OctahedronRequest = { graphics, transform, target };
      return collectBatchRequest(run, OctahedraKey, request, extractOctahedra, (fn) => fn());
    },
    Math.max(groupCount, 1),
    sphere,
    existing,
    24,
    beside,
  ).finally(() => ticket?.leave());
}

/** How far `mesh`'s vertices reach past `sphere` (0 within) */
export function getReachPast(v: ArrayLike<number>, count: number, sphere: Sphere3D) {
  const c = sphere.center;
  let far = 0;
  for (let i = 0; i < count; ++i) {
    const d = Math.hypot(v[i * 3] - c[0], v[i * 3 + 1] - c[1], v[i * 3 + 2] - c[2]);
    if (d > far) far = d;
  }
  return Math.max(0, far - sphere.radius);
}
