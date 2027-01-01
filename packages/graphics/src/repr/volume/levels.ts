/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  countGridArea,
  createCoarserGrid,
  getGridLevelIsoValue,
  getGridLevels,
  type GridAreaRange,
  type GridLevel,
} from '@molstar/core/math/geometry/grid-levels';
import { type GridRegion, isGridRegionBelow, measureGridRegion } from '@molstar/core/math/geometry/grid-region';
import { estimateIsosurfaceVertexCount } from '@molstar/core/math/geometry/marching-cubes/estimate';
import { Interval } from '@molstar/core/data/int/interval';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshLodFade } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import {
  computeTextureMeshIsosurface,
  extractIsosurface,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import {
  type ComputedGridLevels,
  computeGridLevels,
  isGridLevelsComputeSupported,
} from '@molstar/graphics/gl/compute/grid-levels';
import type { VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { LodWholeCount } from '@molstar/graphics/gl/renderable';
import type { Theme } from '@molstar/graphics/theme/theme';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { Grid, Volume } from '@molstar/model/model/volume';
import type { VisualContext } from '../visual.js';
import {
  createVolumeIsosurfaceMesh,
  isVolumeWrapped,
  VolumeIsosurfaceBuffer,
  type VolumeIsosurfaceProps,
} from './isosurface.js';
import { getStridedGrid, getVolumeGpuFallbackReason } from './util.js';

// The levels of detail of a volume's isosurface: the surface of its coarser grids (each a point the mean of the finer
// ones about it), each at the value that encloses what covers as much of a view as at the finest: at the finest's own
// value peaks averaged away are gone. Its far level an octahedron of what is enclosed (`getVolumeRegion`).
// With compute kernels the grids and their counts are made on the GPU, once a volume and side of its mean: another iso
// value needs neither again.

export interface VolumeLevels {
  /** whether the grid goes on around its cell */
  readonly periodic: boolean;
  /** the finest, the volume's own grid, first */
  readonly grids: readonly GridLevel[];
  /** how far (Å) the points of a level are apart along its longest step */
  readonly cells: readonly number[];
}

const volumeLevels = new WeakMap<Grid, VolumeLevels[]>();

export function getVolumeLevels(volume: Volume, wrap: VolumeIsosurfaceProps['wrap']): VolumeLevels {
  const periodic = isVolumeWrapped(volume, wrap);
  let cached = volumeLevels.get(volume.grid);
  if (!cached) volumeLevels.set(volume.grid, (cached = []));
  let levels = cached[+periodic];
  if (!levels) {
    const grids = getGridLevels(volume.grid.cells.space.dimensions, periodic);
    const m = Grid.getGridToCartesianTransform(volume.grid);
    const axes = [0, 1, 2].map((k) => Math.hypot(m[k * 4], m[k * 4 + 1], m[k * 4 + 2]));
    const cells = grids.map(({ step }) => Math.max(...axes.map((a, k) => a * step[k])));
    cached[+periodic] = levels = { periodic, grids, cells };
  }
  return levels;
}

/** The part of a cell a level's surface is off the finest's at most, about */
export const VolumeLevelError = 0.5;

/**
 * Where levels of cells of `cells` Å start (Å a pixel covers), the finest first: each where its surface is off by
 * `tolerance` pixels
 */
export function getVolumeLevelStarts(cells: readonly number[], tolerance: number) {
  return cells.map((cell, j) => (j === 0 ? 0 : (VolumeLevelError * cell) / tolerance));
}

/**
 * The range of level `level` of a volume's isosurface that is an object a level, as its geometry's `lodLevels`: whole
 * from its start to the next one's, nothing before it (told from the finest by that: what exports leave out)
 */
export function getVolumeLevelRange(starts: readonly number[], level: number, tolerance: number): LodLevelsValue {
  const start = starts[level];
  const value: LodLevelsValue[0][] = [[start, starts[level + 1] ?? Infinity, LodWholeCount, 1, 1, 0, level]];
  if (level > 0) value.push([0, start, 0, 1, 1, 0, level]);
  return Object.assign(value, { pixelSize: tolerance, ranges: true, fade: MeshLodFade }) as LodLevelsValue;
}

// A level's surface is of its own cells. What it picks and is colored by is the volume's cell nearest to one of them,
// what is marked of the volume's cells the level's cell nearest to each: a cell picked at a level is marked there too.

/** The volume's cell nearest to `cell` of level `level` */
export function getVolumeLevelCell(volume: Volume, { grids }: VolumeLevels, level: number, cell: number) {
  const { space } = volume.grid.cells;
  const { dim, step } = grids[level];
  const at = (i: number, k: number) => Math.round(i * step[k]) % space.dimensions[k];
  const row = Math.floor(cell / dim[0]);
  return space.dataOffset(at(cell % dim[0], 0), at(row % dim[1], 1), at(Math.floor(row / dim[1]), 2));
}

/**
 * Puts a point of level `level`'s surface on the volume's own: along its normal to the nearest place of the iso value,
 * up to a cell of the level away, else to the value nearest to it. What is looked up there (this volume's values, which
 * are one all over the surface, or another's) is the surface's, not that of what is beside it
 */
export function createVolumeSurfaceFinder(
  volume: Volume,
  props: Pick<VolumeIsosurfaceProps, 'isoValue' | 'wrap'>,
  level: number,
) {
  const getValue = Grid.makeGetTrilinearlyInterpolated(volume.grid, 'none');
  const value = getIsoValue(volume, props);
  const { cells } = getVolumeLevels(volume, props.wrap);
  const step = cells[0] / 2;
  const count = Math.ceil(cells[level] / step);
  const at = Vec3();
  const unit = Vec3();
  const getOff = (position: Vec3, normal: Vec3, d: number) =>
    getValue(Vec3.scaleAndAdd(at, position, normal, d)) - value;
  /** where between `a` and `b` the value is, off it by `offA` and to the other side at `b` */
  const findBetween = (position: Vec3, normal: Vec3, a: number, offA: number, b: number) => {
    for (let n = 0; n < 6; ++n) {
      const middle = (a + b) / 2;
      const off = getOff(position, normal, middle);
      if (off * offA > 0) a = middle;
      else b = middle;
    }
    return (a + b) / 2;
  };
  return (out: Vec3, position: Vec3, direction: Vec3) => {
    // (a mesh made on the CPU has normals as long as the values are steep)
    const normal = Vec3.normalize(unit, direction);
    const first = getOff(position, normal, 0);
    let nearest = 0;
    let least = Number.isNaN(first) ? Infinity : Math.abs(first);
    // outwards and inwards at once
    let outer = first;
    let inner = first;
    for (let i = 1; i <= count && least > 0; ++i) {
      for (let side = 1; side >= -1; side -= 2) {
        const d = side * i * step;
        const off = getOff(position, normal, d);
        const before = side > 0 ? outer : inner;
        if (off * before <= 0) {
          return Vec3.scaleAndAdd(out, position, normal, findBetween(position, normal, d - side * step, before, d));
        }
        if (Math.abs(off) < least) {
          least = Math.abs(off);
          nearest = d;
        }
        if (side > 0) outer = off;
        else inner = off;
      }
    }
    return Vec3.scaleAndAdd(out, position, normal, nearest);
  };
}

/** `apply` for cells of the volume, as `eachVolumeLoci` tells them, of level `level`'s: a copy's all or each once */
export function applyToVolumeLevel(
  volume: Volume,
  { grids }: VolumeLevels,
  level: number,
  each: (apply: (interval: Interval) => boolean) => boolean,
  apply: (interval: Interval) => boolean,
) {
  const { space, data } = volume.grid.cells;
  const { dim, step } = grids[level];
  const count = dim[0] * dim[1] * dim[2];
  const cells = new Set<number>();
  const coords = [0, 0, 0];
  const at = (k: number) => Math.round(coords[k] / step[k]) % dim[k];
  let changed = false;
  each((interval) => {
    const start = Interval.start(interval);
    const end = Interval.end(interval);
    if (start % data.length === 0 && end % data.length === 0) {
      changed = apply(Interval.ofBounds((start / data.length) * count, (end / data.length) * count)) || changed;
      return true;
    }
    for (let i = start; i < end; ++i) {
      space.getCoords(i % data.length, coords);
      cells.add(Math.floor(i / data.length) * count + at(0) + dim[0] * (at(1) + dim[1] * at(2)));
    }
    return true;
  });
  for (const cell of cells) changed = apply(Interval.ofSingleton(cell)) || changed;
  return changed;
}

interface GridData {
  readonly data: ArrayLike<number>;
  readonly dim: Vec3;
  readonly strides: Vec3;
}

function getGridData({ grid }: Volume): GridData {
  const { data, sx, sy, sz } = getStridedGrid(grid.cells);
  return { data, dim: Vec3.clone(grid.cells.space.dimensions as Vec3), strides: Vec3.create(sx, sy, sz) };
}

const getIsoValue = (volume: Volume, props: Pick<VolumeIsosurfaceProps, 'isoValue'>) =>
  Volume.IsoValue.toAbsolute(props.isoValue, volume.grid.stats).absoluteValue;

interface RegionEntry {
  readonly value: number;
  /** whether what is below the value is enclosed */
  readonly below: boolean;
  /** (each a pass over all values, made when asked for) */
  region?: GridRegion;
  vertices?: number;
}
/** a grid's regions of the last iso values: its representations' */
const regions = new WeakMap<Grid, RegionEntry[]>();
const RegionValues = 4;

function getRegionEntry(volume: Volume, value: number): RegionEntry {
  let cached = regions.get(volume.grid);
  if (!cached) regions.set(volume.grid, (cached = []));
  let entry = cached.find((e) => e.value === value);
  if (!entry) {
    const { data, dim, strides } = getGridData(volume);
    // by the values, not the sign alone: matter may be the dark part of values all positive
    entry = { value, below: isGridRegionBelow(data, dim, strides, value, value < 0) };
    if (cached.length === RegionValues) cached.shift();
    cached.push(entry);
  }
  return entry;
}

/** What the isosurface of `props` encloses: its far level's octahedron, how far it reaches */
export function getVolumeRegion(volume: Volume, props: Pick<VolumeIsosurfaceProps, 'isoValue'>): GridRegion {
  const entry = getRegionEntry(volume, getIsoValue(volume, props));
  if (!entry.region) {
    const { data, dim, strides } = getGridData(volume);
    const transform = Grid.getGridToCartesianTransform(volume.grid);
    entry.region = measureGridRegion(data, dim, strides, entry.value, entry.below, transform);
  }
  return entry.region;
}

/** Vertices, about, of the surface at the volume's own grid */
function estimateVertices(volume: Volume, value: number, periodic: boolean) {
  const entry = getRegionEntry(volume, value);
  if (entry.vertices === undefined) {
    const { data, dim, strides } = getGridData(volume);
    entry.vertices = estimateIsosurfaceVertexCount(data, getSurfaceDim(dim, periodic), strides, value, dim);
  }
  return entry.vertices;
}

/** a grid's points with the first of the next cell */
const getSurfaceDim = (dim: ArrayLike<number>, periodic: boolean) =>
  Vec3.create(dim[0] + +periodic, dim[1] + +periodic, dim[2] + +periodic);

interface GridStats {
  readonly min: number;
  readonly max: number;
  readonly mean: number;
  readonly sigma: number;
  /** whether every value is a number */
  readonly isFinite: boolean;
}
const gridStats = new WeakMap<Grid, GridStats>();

/** Of the values that are numbers, not the grid's `stats`: a file's header may be wrong */
function getGridStats({ grid }: Volume): GridStats {
  let stats = gridStats.get(grid);
  if (!stats) {
    const { data } = grid.cells;
    let n = 0;
    let sum = 0;
    let min = Infinity;
    let max = -Infinity;
    for (let i = 0; i < data.length; ++i) {
      const v = data[i];
      if (!Number.isFinite(v)) continue;
      n += 1;
      sum += v;
      if (v < min) min = v;
      if (v > max) max = v;
    }
    const mean = n > 0 ? sum / n : 0;
    let squares = 0;
    for (let i = 0; i < data.length; ++i) if (Number.isFinite(data[i])) squares += (data[i] - mean) ** 2;
    stats = { min, max, mean, sigma: n > 0 ? Math.sqrt(squares / n) : 0, isFinite: n === data.length };
    gridStats.set(grid, stats);
  }
  return stats;
}

/** What a level's lines of sight are counted by */
function getAreaRange(volume: Volume, value: number): GridAreaRange {
  const { mean, sigma } = getGridStats(volume);
  return { mean, sigma, below: getRegionEntry(volume, value).below };
}

/** The iso value of a level of the counts `counts`: its surface covers what the volume's own (`finest`) at `value` does */
function getLevelIsoValue(
  volume: Volume,
  finest: Uint32Array,
  counts: Uint32Array,
  value: number,
  range: GridAreaRange,
) {
  const { min, max, sigma } = getGridStats(volume);
  if (range.below ? min < value : max > value) {
    return getGridLevelIsoValue(finest, counts, value, range, true) ?? value;
  }
  // nothing is enclosed: a value past all of the level's too, whose rounded means are not all those of a constant volume
  return value + (range.below ? -1 : 1) * (sigma + Math.abs(value) + 1);
}

/**
 * The values the coarser levels are of: the mean where one is no number (a map's masked part), which would else spread
 * to all about it, a level at a time
 */
function getFiniteData(volume: Volume) {
  const grid = getGridData(volume);
  const { mean, isFinite } = getGridStats(volume);
  if (isFinite) return grid;
  return { ...grid, data: Float32Array.from(grid.data, (v) => (Number.isFinite(v) ? v : mean)) };
}

/** A level's points to where they are, from the finest's (the first point of every level is the same) */
function getLevelTransform(volume: Volume, { step }: GridLevel) {
  const scale = Mat4.fromScaling(Mat4(), Vec3.create(step[0], step[1], step[2]));
  return Mat4.mul(Mat4(), Grid.getGridToCartesianTransform(volume.grid), scale);
}

// ---- On the CPU

interface CpuLevels {
  readonly periodic: boolean;
  /** of each level past the finest its values, the finest first and undefined */
  readonly grids: (Float32Array | undefined)[];
  /** per side enclosed the counts of each level: a map may be shown with both, a surface each */
  readonly above: Uint32Array[];
  readonly below: Uint32Array[];
}
const cpuLevels = new WeakMap<Grid, CpuLevels>();

/** the values of level `level` (past the finest) and its counts, those before it made too */
function getCpuLevel(volume: Volume, { grids, periodic }: VolumeLevels, level: number, range: GridAreaRange) {
  let made = cpuLevels.get(volume.grid);
  if (made?.periodic !== periodic) {
    cpuLevels.set(volume.grid, (made = { periodic, grids: [undefined], above: [], below: [] }));
  }
  const counts = range.below ? made.below : made.above;
  const finest = made.grids.length <= level || counts.length === 0 ? getFiniteData(volume) : undefined;
  const getStrides = ([x, y]: readonly number[]) => [1, x, x * y];
  for (let j = made.grids.length; j <= level; ++j) {
    const before = made.grids[j - 1];
    const { dim: n } = grids[j - 1];
    const { dim } = grids[j];
    made.grids.push(
      before
        ? createCoarserGrid(before, n, getStrides(n), dim, periodic)
        : createCoarserGrid(finest!.data, finest!.dim, finest!.strides, dim, periodic),
    );
  }
  for (let j = counts.length; j <= level; ++j) {
    const { dim } = grids[j];
    const data = made.grids[j];
    counts.push(
      data
        ? countGridArea(data, dim, getStrides(dim), periodic, range)
        : countGridArea(finest!.data, finest!.dim, finest!.strides, periodic, range),
    );
  }
  return { data: made.grids[level]!, finest: counts[0], counts: counts[level] };
}

/** The isosurface of level `level` of a volume, made on the CPU */
export function createVolumeLevelMesh(
  ctx: VisualContext,
  volume: Volume,
  level: number,
  theme: Theme,
  props: VolumeIsosurfaceProps,
  mesh?: Mesh,
): Promise<Mesh> {
  if (level === 0) return createVolumeIsosurfaceMesh(ctx, volume, 0, theme, props, mesh);
  const levels = getVolumeLevels(volume, props.wrap);
  const value = getIsoValue(volume, props);
  const range = getAreaRange(volume, value);
  const { data, finest, counts } = getCpuLevel(volume, levels, level, range);
  // moved to the finest's iso value: its sign tells the side enclosed
  const offset = value - getLevelIsoValue(volume, finest, counts, value, range);
  const { dim } = levels.grids[level];
  const grid: Grid = {
    ...volume.grid,
    transform: { kind: 'matrix', matrix: getLevelTransform(volume, levels.grids[level]) },
    cells: Tensor.create(Tensor.Space([...dim], [2, 1, 0], Float32Array), Tensor.Data1(data.map((v) => v + offset))),
  };
  return createVolumeIsosurfaceMesh(
    ctx,
    { ...volume, grid },
    0,
    theme,
    { ...props, isoValue: Volume.IsoValue.absolute(value), wrap: levels.periodic ? 'on' : 'off' },
    mesh,
  );
}

// ---- With compute kernels

/** Why the levels of `volume` are not made with compute kernels, if they are not */
export function getVolumeLevelsGpuFallbackReason(
  volume: Volume,
  props: Pick<VolumeIsosurfaceProps, 'floodfill'>,
  graphics: GraphicsContext | undefined,
) {
  if (!graphics || !isGridLevelsComputeSupported(graphics)) return 'no compute kernels';
  if (props.floodfill !== 'off') return `floodfill is '${props.floodfill}'`;
  if (!Tensor.strides(volume.grid.cells.space)) return 'the values are not in the order of a grid';
  return getVolumeGpuFallbackReason(volume, graphics, 0, []);
}

/** The levels of a volume in storage buffers, kept by it: per side and period */
namespace VolumeLevelBuffers {
  const name = 'volume-level-buffers';
  export const descriptor = CustomPropertyDescriptor({ name });

  interface Entry {
    readonly compute: ComputeContext;
    readonly made: Map<string, Promise<ComputedGridLevels>>;
  }

  export function get(volume: Volume, levels: VolumeLevels, range: GridAreaRange, compute: ComputeContext) {
    let entry = volume._propertyData[name] as Entry | undefined;
    if (entry?.compute !== compute) {
      const own: Entry = { compute, made: new Map() };
      entry = volume._propertyData[name] = own;
      volume.customProperties.add(descriptor);
      // those of another context before it let go with it
      const disposeOwn = () => {
        dispose(own);
        // made again where still asked for
        if (volume._propertyData[name] === own) delete volume._propertyData[name];
      };
      volume.customProperties.assets(descriptor, [{ dispose: disposeOwn }]);
    }
    const { made } = entry!;
    const key = `${levels.periodic}|${range.below}`;
    let computed = made.get(key);
    if (!computed) {
      const { data, dim, strides } = getFiniteData(volume);
      // a buffer of their own for values made numbers, for as long as the levels are made
      const own = getGridStats(volume).isFinite ? undefined : compute.createBuffer(data.length * 4, 'finite volume');
      own?.write(data as Float32Array);
      const buffer = own ?? VolumeIsosurfaceBuffer.get(volume, compute);
      computed = computeGridLevels(compute, { buffer, dim, strides }, levels.grids, levels.periodic, range).finally(
        () => own?.destroy(),
      );
      made.set(key, computed);
      // tried again where it failed
      computed.catch(() => made.delete(key));
    }
    return computed;
  }

  function dispose({ made }: Entry) {
    for (const computed of made.values()) {
      computed.then(
        (c) => c.destroy(),
        () => {},
      );
    }
    made.clear();
  }
}

/** The isosurface of level `level` of a volume, extracted into the vertex arena */
export async function createVolumeLevelTextureMesh(
  graphics: GraphicsContext & { compute: ComputeContext },
  volume: Volume,
  level: number,
  props: VolumeIsosurfaceProps,
  textureMesh?: TextureMesh,
  /** the arena it is first made in where that has the room (`reserveVertexArenaPages`) */
  beside?: VertexArena,
): Promise<TextureMesh> {
  const levels = getVolumeLevels(volume, props.wrap);
  const { periodic } = levels;
  const { compute } = graphics;
  const iso = getIsoValue(volume, props);
  let value = iso;
  let grid = { ...getGridData(volume), buffer: VolumeIsosurfaceBuffer.get(volume, compute) };
  if (level > 0) {
    const range = getAreaRange(volume, iso);
    const { grids, counts } = await VolumeLevelBuffers.get(volume, levels, range, compute);
    grid = { ...grid, ...grids[level] };
    value = getLevelIsoValue(volume, counts[0], counts[level], iso, range);
  }
  const input = { kind: 'buffer', volume: grid.buffer, strides: grid.strides, dataDim: grid.dim } as const;
  const gridDim = getSurfaceDim(grid.dim, periodic);
  const transform = getLevelTransform(volume, levels.grids[level]);
  return computeTextureMeshIsosurface(
    graphics,
    (target) => extractIsosurface(graphics, input, gridDim, value, transform, iso < 0, target),
    grid.dim[0] * grid.dim[1] * grid.dim[2],
    Grid.getBoundingSphere(volume.grid),
    textureMesh,
    // as much of a view covered with cells twice as wide: a quarter of the triangles
    () => estimateVertices(volume, iso, periodic) / 4 ** level,
    beside,
  );
}
