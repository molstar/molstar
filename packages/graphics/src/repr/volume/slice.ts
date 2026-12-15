/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Ludovic Autin <autin@scripps.edu>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Image } from '@molstar/graphics/geo/geometry/image/image';
import type { ThemeRegistryContext, Theme } from '@molstar/graphics/theme/theme';
import { Grid, Volume } from '@molstar/model/model/volume';
import { VolumeRepresentation, VolumeRepresentationProvider } from './representation.js';
import { PositionLocation } from '@molstar/graphics/geo/util/location-iterator';
import { logGpuFallback, type VisualUpdateState } from '../util.js';
import type { RepresentationContext, RepresentationParamsGetter } from '../representation.js';
import type { VisualContext } from '../visual.js';
import { PickingId } from '@molstar/graphics/geo/geometry/picking';
import { EmptyLoci, type Loci } from '@molstar/model/model/loci';
import { transformPositionArray } from '@molstar/graphics/geo/util';
import { Color } from '@molstar/core/util/color';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { packIntToRGBAArray } from '@molstar/core/util/number-packing';
import { createPeriodicVolume, createVolumeSliceCellLocationIterator, eachVolumeLoci } from './util.js';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Quat } from '@molstar/core/math/linear-algebra/3d/quat';
import { degToRad } from '@molstar/core/math/misc';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Mat3 } from '@molstar/core/math/linear-algebra/3d/mat3';
import { clamp, normalize } from '@molstar/core/math/interpolate';
import { assertUnreachable } from '@molstar/core/util/type-helpers';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Interval } from '@molstar/core/data/int/interval';
import { VolumeVisual } from './visual.js';
import { cantorPairing } from '@molstar/core/data/util/hash-functions';
import { Tensor } from '@molstar/core/math/linear-algebra/tensor';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { acquireGridTexture, type GridTexture } from './grid-texture.js';

/** How the values of a slab are taken together: their mean, their greatest or their least */
export const SlabAggregation = PD.Select('mean', PD.arrayToOptions(['mean', 'max', 'min'] as const), {
  description: 'How the values across the slab are taken together.',
});
export type SlabAggregation = PD.Values<{ a: typeof SlabAggregation }>['a'];

/** The most samples of a slab: 31 each side of the plane */
const MaxSlabSamples = 63;

/** A radius in Å up to `maxRadius`, half the volume's size */
function createSlabParam(maxRadius: number) {
  return PD.MappedStatic(
    'off',
    {
      off: PD.EmptyGroup(),
      slices: PD.Group({
        radius: PD.Numeric(2, { min: 1, max: 31, step: 1 }, { immediateUpdate: true, description: 'Slices each side' }),
        aggregation: SlabAggregation,
      }),
      angstrom: PD.Group({
        radius: PD.Numeric(
          Math.min(5, maxRadius),
          { min: 0.1, max: maxRadius, step: 0.1 },
          { immediateUpdate: true, description: 'Å each side' },
        ),
        aggregation: SlabAggregation,
      }),
    },
    { description: 'The values of a slab around the slice taken together: its radius in slices or Å each side.' },
  );
}

export const SliceParams = {
  ...Image.Params,
  quality: { ...Image.Params.quality, isEssential: false },
  dimension: PD.MappedStatic(
    'x',
    {
      x: PD.Numeric(0, { min: 0, max: 0, step: 1 }, { immediateUpdate: true }),
      y: PD.Numeric(0, { min: 0, max: 0, step: 1 }, { immediateUpdate: true }),
      z: PD.Numeric(0, { min: 0, max: 0, step: 1 }, { immediateUpdate: true }),
      relativeX: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }, { immediateUpdate: true }),
      relativeY: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }, { immediateUpdate: true }),
      relativeZ: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }, { immediateUpdate: true }),
    },
    { isEssential: true, hideIf: (p) => p.mode !== 'grid', description: 'Slice position in grid coordinates.' },
  ),
  isoValue: Volume.IsoValueParam,
  mode: PD.Select('grid', PD.arrayToOptions(['grid', 'frame', 'plane'] as const), {
    description:
      'Grid: slice through the volume along the grid axes in integer steps. Frame: slice through the volume along arbitrary axes in any step size. Plane: an arbitrary plane defined by point and normal.',
  }),
  offset: PD.Numeric(
    0,
    { min: -1, max: 1, step: 0.01 },
    {
      isEssential: true,
      immediateUpdate: true,
      hideIf: (p) => p.mode !== 'frame',
      description: 'Relative offset from center.',
    },
  ),
  axis: PD.Select('a', PD.arrayToOptions(['a', 'b', 'c'] as const), {
    isEssential: true,
    hideIf: (p) => p.mode !== 'frame',
    description: 'Axis of the frame.',
  }),
  rotation: PD.Group(
    {
      axis: PD.Vec3(Vec3.create(1, 0, 0), {}, { description: 'Axis of rotation' }),
      angle: PD.Numeric(
        0,
        { min: -180, max: 180, step: 1 },
        { immediateUpdate: true, description: 'Axis rotation angle in Degrees' },
      ),
    },
    { isExpanded: true, hideIf: (p) => p.mode !== 'frame' },
  ),
  plane: PD.Group(
    {
      point: PD.Vec3(Vec3.create(0, 0, 0), {}, { description: 'Plane point' }),
      normal: PD.Vec3(Vec3.create(1, 0, 0), {}, { description: 'Plane normal' }),
    },
    { isExpanded: true, hideIf: (p) => p.mode !== 'plane' },
  ),
  slab: createSlabParam(100),
  tryUseGpu: PD.Boolean(true, {
    description: "Draw from the grid's texture on the GPU where it can: a moved plane then makes no image.",
  }),
};
export type SliceParams = typeof SliceParams;
export type SliceProps = PD.Values<SliceParams>;

export function getSliceParams(ctx: ThemeRegistryContext, volume: Volume) {
  const periodicRange = Volume.getPeriodicRange(volume);
  if (periodicRange) {
    const { min, max } = periodicRange;
    volume = createPeriodicVolume(volume, min, max);
  }

  const p = PD.clone(SliceParams);
  const dim = volume.grid.cells.space.dimensions;
  p.dimension = PD.MappedStatic(
    'x',
    {
      x: PD.Numeric(0, { min: 0, max: dim[0] - 1, step: 1 }, { immediateUpdate: true }),
      y: PD.Numeric(0, { min: 0, max: dim[1] - 1, step: 1 }, { immediateUpdate: true }),
      z: PD.Numeric(0, { min: 0, max: dim[2] - 1, step: 1 }, { immediateUpdate: true }),
      relativeX: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }, { immediateUpdate: true }),
      relativeY: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }, { immediateUpdate: true }),
      relativeZ: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }, { immediateUpdate: true }),
    },
    { isEssential: true, hideIf: (p) => p.mode !== 'grid' },
  );
  p.isoValue = Volume.createIsoValueParam(Volume.IsoValue.absolute(volume.grid.stats.min), volume.grid.stats);
  // a radius up to half the volume's size
  p.slab = createSlabParam(Math.max(0.1, Math.round(getSliceBox(volume.grid).sphere.radius * 10) / 10));
  return p;
}

export async function createImage(
  ctx: VisualContext,
  volume: Volume,
  key: number,
  theme: Theme,
  props: SliceProps,
  image?: Image,
): Promise<Image> {
  const reason = getGpuFallback(volume, props, theme, ctx.graphics);
  if (!reason) return createVolumeImage(ctx, volume, props, image);
  if (props.tryUseGpu) logGpuFallback('Volume slice', reason);
  const result = await createTexelImage(ctx, volume, key, theme, props, image);
  releaseGridTexture(result);
  return result;
}

/** The most bytes of a grid's texture (1024 × 1024 × 256 half floats): past it the image is made on the CPU */
const MaxGridTextureBytes = 512 * 1024 * 1024;

/** Why the slice is not drawn from the grid's texture (`Image.VolumeSource`), undefined where it is */
export function getGpuFallback(
  volume: Volume,
  props: Pick<SliceProps, 'tryUseGpu'>,
  theme: Theme,
  graphics: GraphicsContext | undefined,
): string | undefined {
  if (!props.tryUseGpu) return 'tryUseGpu is off';
  if (!graphics) return 'no graphics context';
  const { capabilities, resources } = graphics;
  if (!capabilities.texture3d) return 'no 3d textures';
  if (!capabilities.halfFloatTexture || !capabilities.halfFloatTextureLinear) return 'no filtered half-float textures';
  // its instances are unit cells, each drawing its part of the plane: not done from the texture
  if (Volume.getPeriodicRange(volume)) return 'a periodic volume';
  const { space } = volume.grid.cells;
  const [nx, ny, nz] = space.dimensions;
  if (Math.max(nx, ny, nz) > resources.limits.max3dTextureSize / 2) return 'a side over half the largest 3d texture';
  if (2 * nx * ny * nz > MaxGridTextureBytes) return 'a texture over 512 MB';
  if (!Tensor.strides(space)) return 'a grid without strides';
  const { granularity } = theme.color;
  if (granularity !== 'uniform' && !(granularity === 'direct' && theme.color.palette)) {
    return 'a color theme other than uniform or by value';
  }
  return undefined;
}

/** The grid's texture an image drawing it holds (`acquireGridTexture`) */
const heldTextures = new WeakMap<Image, GridTexture>();

function releaseGridTexture(image: Image) {
  heldTextures.get(image)?.release();
  heldTextures.delete(image);
}

async function createVolumeImage(ctx: VisualContext, volume: Volume, props: SliceProps, image?: Image) {
  const held = await acquireGridTexture(ctx.runtime, ctx.graphics!, volume.grid, 'halfFloat');
  // the texels' let go
  const im = image && image.source.ref.value === 'volume' ? image : Image.createEmpty(image);
  setVolumeSource(im, volume, props, held.texture);
  // the one before let go once its cell has the new one
  releaseGridTexture(im);
  heldTextures.set(im, held);
  return im;
}

/** Moves the plane of an image drawn from the grid's texture, or sets its level; false for an image of texels */
function updateVolumeImage(volume: Volume, props: SliceProps, image: Image) {
  const held = heldTextures.get(image);
  if (!held || image.source.ref.value !== 'volume') return false;
  setVolumeSource(image, volume, props, held.texture);
  return true;
}

function setVolumeSource(image: Image, volume: Volume, props: SliceProps, texture: GridTexture['texture']) {
  const { grid } = volume;
  const { stats } = grid;
  const isoLevel = clamp(
    normalize(Volume.IsoValue.toAbsolute(props.isoValue, stats).absoluteValue, stats.min, stats.max),
    0,
    1,
  );
  Image.setVolumeSource(image, getVolumeSource(grid, props, texture), isoLevel, Image.createEmptyTrim());
  image.setBoundingSphere(getSliceBox(grid).sphere);
  // picked and marked by cell (`createVolumeCellLocationIterator`)
  delete image.meta.mapping;
}

/**
 * The quad of the plane, its corners' places in the grid (in doubles, then stored) and in the lattice of the in-plane
 * reads: in grid mode the layer's cells, a grid point at each integer; else the square of the texels' image, a read at
 * each of its texels' centres (`getSamplingInfo`: a smallest cell edge apart, or more past `MaxImageSize`)
 */
function getVolumeSource(grid: Grid, props: SliceProps, texture: GridTexture['texture']): Image.VolumeSource {
  const gridToCartn = Grid.getGridToCartesianTransform(grid);
  const cartnToGrid = Mat4.invert(Mat4(), gridToCartn);
  const dimensions = Vec3.clone(grid.cells.space.dimensions as Vec3);
  const strides = Vec3.clone(Tensor.strides(grid.cells.space)! as unknown as Vec3);

  const corners = new Float32Array(12);
  const gridPositions = new Float32Array(12);
  const uvs = new Float32Array(8);
  const stepU = Vec3();
  const stepV = Vec3();
  const p = Vec3();
  const g = Vec3();

  let slab: Slab;
  if (props.mode === 'grid') {
    const dim = props.dimension.name;
    const { axis, normal } = getGridSliceNormal(grid, dim);
    slab = getSlab(grid, props.slab, normal, axis);
    const positions = getGridCorners(dim, getSliceInfo(grid, props));
    // the in-plane axes: the other two
    const [u, v] = dim === 'x' || dim === 'relativeX' ? [1, 2] : dim === 'y' || dim === 'relativeY' ? [0, 2] : [0, 1];
    stepU[u] = 1;
    stepV[v] = 1;
    for (let i = 0; i < 4; ++i) {
      Vec3.fromArray(g, positions, 3 * i);
      Vec3.toArray(g, gridPositions, 3 * i);
      Vec3.toArray(Vec3.transformMat4(p, g, gridToCartn), corners, 3 * i);
      uvs[2 * i] = g[u];
      uvs[2 * i + 1] = g[v];
    }
  } else {
    const { m, point } = getPlaneRotation(grid, props);
    slab = getSlab(grid, props.slab, Vec3.normalize(Vec3(), Vec3.create(m[8], m[9], m[10])));
    const { m: placed, width: size } = getSamplingInfo(grid, m, point);
    const side = Vec3.magnitude(Vec3.create(placed[0], placed[1], placed[2]));
    const step = side / size;
    const center = Mat4.getTranslation(Vec3(), placed);
    const centerInGrid = Vec3.transformMat4(Vec3(), center, cartnToGrid);
    const axisStep = (out: Vec3, column: number) => {
      const axis = Vec3.create(placed[column], placed[column + 1], placed[column + 2]);
      Vec3.scaleAndAdd(p, center, axis, step / side);
      return Vec3.sub(out, Vec3.transformMat4(out, p, cartnToGrid), centerInGrid);
    };
    axisStep(stepU, 0);
    axisStep(stepV, 4);
    const local = [-0.5, 0.5, 0.5, 0.5, -0.5, -0.5, 0.5, -0.5];
    for (let i = 0; i < 4; ++i) {
      Vec3.transformMat4(p, Vec3.set(g, local[2 * i], local[2 * i + 1], 0), placed);
      Vec3.toArray(p, corners, 3 * i);
      Vec3.toArray(Vec3.transformMat4(g, p, cartnToGrid), gridPositions, 3 * i);
      // a lattice point at each texel's centre
      uvs[2 * i] = (local[2 * i] + 0.5) * size - 0.5;
      uvs[2 * i + 1] = (local[2 * i + 1] + 0.5) * size - 0.5;
    }
  }

  return { texture, dimensions, strides, corners, gridPositions, uvs, stepU, stepV, slab };
}

async function createTexelImage(
  ctx: VisualContext,
  volume: Volume,
  key: number,
  theme: Theme,
  props: SliceProps,
  image?: Image,
): Promise<Image> {
  const periodicRange = Volume.getPeriodicRange(volume);
  if (periodicRange) {
    const { min, max } = periodicRange;
    volume = createPeriodicVolume(volume, min, max);
  }
  switch (props.mode) {
    case 'frame':
    case 'plane':
      return createPlaneImage(volume, theme, props, image);
    case 'grid':
      return createGridImage(ctx, volume, key, theme, props, image);
    default:
      assertUnreachable(props.mode);
  }
}

/**
 * The colour of a texel by its value normalized by the grid's min and max: a theme by value without colours by location
 * (`direct`, the provider listing `direct-location`) as the index into its palette over its normalized domain
 */
function getTexelColor(theme: Theme) {
  const { granularity, palette } = theme.color;
  if (granularity === 'direct' && palette) {
    const [d0, d1] = palette.domain ?? [0, 1];
    return (_location: PositionLocation, value: number) =>
      (clamp((value - d0) / (d1 - d0), 0, 1) * ColorTheme.PaletteScale) as Color;
  }
  const color = 'color' in theme.color && theme.color.color ? theme.color.color : () => Color(0xffffff);
  return (location: PositionLocation, _value: number) => color(location, false);
}

//

/** The samples of a slab: how many (0 without one), the step between them in grid coordinates, how taken together */
export type Slab = {
  readonly count: number;
  readonly step: Vec3;
  /** grid mode: the samples about the cell's grid point, a cell drawn whole (by slices the cell's own in each layer) */
  readonly atCell: boolean;
  readonly aggregation: SlabAggregation;
};

const NoSlab: Slab = { count: 0, step: Vec3(), atCell: false, aggregation: 'mean' };

/**
 * The slab around a slice of Cartesian unit `normal` (`geometry.md §3`): by slices, one a smallest cell edge thick (grid
 * mode: a layer, `gridAxis`); by Å a sample each half edge, 63 at most: past them a mean spreads its samples, a maximum
 * and a minimum end at 31 half edges
 */
export function getSlab(grid: Grid, slab: SliceProps['slab'], normal: Vec3, gridAxis?: number): Slab {
  if (slab.name === 'off') return NoSlab;
  const { radius, aggregation } = slab.params;
  if (slab.name === 'slices' && gridAxis !== undefined) {
    const step = Vec3();
    step[gridAxis] = 1;
    return { count: 2 * radius + 1, step, atCell: true, aggregation };
  }
  const gridToCartn = Grid.getGridToCartesianTransform(grid);
  const edge = Math.min(...Mat4.getScaling(Vec3(), gridToCartn));
  let side: number;
  let length: number;
  if (slab.name === 'slices') {
    side = radius;
    length = edge;
  } else {
    side = Math.min((MaxSlabSamples - 1) / 2, Math.ceil(radius / (edge / 2)));
    length = side * (edge / 2) < radius && aggregation !== 'mean' ? edge / 2 : radius / side;
  }
  const toGrid = Mat3.fromMat4(Mat3(), Mat4.invert(Mat4(), gridToCartn));
  const step = Vec3.transformMat3(Vec3(), Vec3.scale(Vec3(), normal, length), toGrid);
  return { count: 2 * side + 1, step, atCell: gridAxis !== undefined, aggregation };
}

/** The cell nearest `g` (grid coordinates), as the shader has it (the lower halfway between two), within `[0, last]` */
function setNearestCell(out: Vec3, g: Vec3, last: Vec3) {
  for (let a = 0; a < 3; ++a) out[a] = Math.min(Math.max(Math.floor(g[a] + 0.5 - 1e-3), 0), last[a]);
  return out;
}

/** Whether the cell nearest `g` (grid coordinates) is in the grid, as the shader has it: the lower halfway between two */
function isInGrid(g: Vec3, dimensions: ArrayLike<number>) {
  for (let a = 0; a < 3; ++a) {
    const c = Math.floor(g[a] + 0.5 - 1e-3);
    if (c < 0 || c > dimensions[a] - 1) return false;
  }
  return true;
}

/** The slab's value about `g`: its samples in the grid taken together, the middle one always */
function getSlabValue(slab: Slab, g: Vec3, dimensions: ArrayLike<number>, read: (q: Vec3) => number) {
  const c = (slab.count - 1) / 2;
  const q = Vec3();
  let sum = 0;
  let n = 0;
  let hi = -Infinity;
  let lo = Infinity;
  for (let k = 0; k < slab.count; ++k) {
    Vec3.scaleAndAdd(q, g, slab.step, k - c);
    if (k !== c && !isInGrid(q, dimensions)) continue;
    const v = read(q);
    sum += v;
    n += 1;
    if (v > hi) hi = v;
    if (v < lo) lo = v;
  }
  return slab.aggregation === 'max' ? hi : slab.aggregation === 'min' ? lo : sum / n;
}

/** The Cartesian unit normal of a grid slice's layer, and its axis */
function getGridSliceNormal(grid: Grid, dim: SliceProps['dimension']['name']) {
  const axis = dim === 'x' || dim === 'relativeX' ? 0 : dim === 'y' || dim === 'relativeY' ? 1 : 2;
  const m = Grid.getGridToCartesianTransform(grid);
  const column = (a: number) => Vec3.create(m[4 * a], m[4 * a + 1], m[4 * a + 2]);
  const normal = Vec3.cross(Vec3(), column((axis + 1) % 3), column((axis + 2) % 3));
  return { axis, normal: Vec3.normalize(normal, normal) };
}

/**
 * What a slice draws of a grid (`geometry.md §3`): its cells whole, each centred on its grid point, so from half a cell
 * before the first point to half a cell past the last, in grid coordinates (`trim`) and as a sphere
 */
function getSliceBox(grid: Grid) {
  const gridToCartn = Grid.getGridToCartesianTransform(grid);
  const dimensions = grid.cells.space.dimensions as Vec3;

  const corner = Mat4.fromTranslation(Mat4(), Vec3.create(-0.5, -0.5, -0.5));
  Mat4.mul(corner, gridToCartn, corner);
  const sphere = Sphere3D.fromDimensionsAndTransform(Sphere3D(), dimensions, corner);

  const trim: Image.Trim = {
    type: 3,
    center: Vec3.scale(Vec3(), Vec3.subScalar(Vec3(), dimensions, 1), 0.5),
    scale: Vec3.clone(dimensions),
    rotation: Quat.identity(),
    transform: Mat4.invert(Mat4(), gridToCartn),
  };

  return { sphere, trim };
}

/**
 * The most texels along a side of a plane's image: a cell much shorter along one axis would ask for thousands, seconds
 * of sampling and past some devices' textures
 */
const MaxImageSize = 2048;

/**
 * The image of a plane, by the rotation `m` whose z axis is the plane's normal and a `point` on it: a square around the
 * box of the slice (`getSliceBox`), a texel at most the grid's smallest cell edge, or as large as `MaxImageSize` asks
 */
function getSamplingInfo(grid: Grid, m: Mat4, point: Vec3): SamplingInfo {
  const { sphere, trim } = getSliceBox(grid);

  const normal = Vec3.normalize(Vec3(), Vec3.create(m[8], m[9], m[10]));
  const distance = Vec3.dot(normal, Vec3.sub(Vec3(), point, sphere.center));
  Mat4.setTranslation(m, Vec3.scaleAndAdd(Vec3(), sphere.center, normal, distance));

  const side = 2 * sphere.radius;
  Mat4.scale(m, m, Vec3.create(side, side, 1));

  const cellEdges = Mat4.getScaling(Vec3(), Grid.getGridToCartesianTransform(grid));
  const size = Math.min(MaxImageSize, Math.ceil(side / Math.min(...cellEdges)));

  return { m, width: size, height: size, trim };
}

type SamplingInfo = {
  m: Mat4;
  width: number;
  height: number;
  trim: Image.Trim;
};

/** How far outside the box, in cells, a texel still has the face's value and cell: past the cubic interpolations' reach */
const OutsideTexels = 4;

type SampledImageMapping = {
  instance: Int16Array;
  cell: Uint32Array;
  index: Map<number, number[]>;
};

function getSampledImage(
  volume: Volume,
  theme: Theme,
  info: SamplingInfo,
  isoValue: Volume.IsoValue,
  slab: Slab,
  /** a texel the value of its nearest cell (`nearest`), as the shader reads it, else interpolated there */
  nearest: boolean,
  image?: Image,
): Image {
  const { m, width, height, trim } = info;

  const {
    cells: { space },
    stats,
  } = volume.grid;
  const { min, max } = stats;

  const isUniform = theme.color.granularity === 'uniform';
  const color = getTexelColor(theme);

  const v = Vec3();

  const gridToCartn = Grid.getGridToCartesianTransform(volume.grid);
  const cartnToGrid = Mat4.invert(Mat4(), gridToCartn);
  const [mx, my, mz] = space.dimensions;

  const imageArray = new Uint8Array(width * height * 4);
  const groupArray = new Uint8Array(width * height * 4);
  const valueArray = new Float32Array(width * height);

  const mapping: SampledImageMapping = {
    instance: new Int16Array(width * height),
    cell: new Uint32Array(width * height),
    index: new Map(),
  };

  const gridCoords = Vec3();
  const cell = Vec3();
  const last = Vec3.create(mx - 1, my - 1, mz - 1);

  const pl = PositionLocation(Vec3(), Vec3());
  const getTrilinearlyInterpolated = Grid.makeGetTrilinearlyInterpolated(volume.grid, 'none');

  const isPeriodic = Volume.isPeriodic(volume);
  const periodicMapping = Volume.getPeriodicMapping(volume);

  // a slab's sample: no values past the outer points; with `nearest` its nearest cell's
  const sample = Vec3();
  const readSample = (q: Vec3) => {
    if (nearest) {
      setNearestCell(sample, q, last);
      return normalize(space.get(volume.grid.cells.data, sample[0], sample[1], sample[2]), min, max);
    }
    Vec3.min(sample, Vec3.max(sample, q, Vec3.origin), last);
    return normalize(getTrilinearlyInterpolated(Vec3.transformMat4(sample, sample, gridToCartn)), min, max);
  };

  let i = 0;
  for (let ih = 0; ih < height; ++ih) {
    for (let iw = 0; iw < width; ++iw) {
      const i4 = i * 4;

      const y = (iw + 0.5) / width - 0.5;
      const x = (ih + 0.5) / height - 0.5;
      Vec3.set(v, x, -y, 0);
      Vec3.transformMat4(v, v, m);

      Vec3.copy(gridCoords, v);
      Vec3.transformMat4(gridCoords, gridCoords, cartnToGrid);

      // the nearest cell. A texel just outside the box (within what the interpolation reads) has the value and the cell
      // of the face, so that the outer cells are drawn and picked up to the trim. Halfway between two layers (a frame
      // through the middle of an even grid) the lower, not either by rounding
      setNearestCell(cell, gridCoords, last);
      const isNear = Vec3.distance(cell, gridCoords) < OutsideTexels;
      const [ix, iy, iz] = cell;

      if (!isPeriodic && isNear) {
        // no values past the outer points
        Vec3.min(gridCoords, Vec3.max(gridCoords, gridCoords, Vec3.origin), last);
        Vec3.transformMat4(v, gridCoords, gridToCartn);
      }

      Vec3.copy(pl.position, v);
      const val =
        slab.count > 0
          ? getSlabValue(slab, gridCoords, space.dimensions, readSample)
          : nearest
            ? normalize(space.get(volume.grid.cells.data, ix, iy, iz), min, max)
            : normalize(getTrilinearlyInterpolated(v), min, max);
      Color.toArray(color(pl, val), imageArray, i4);
      if (isUniform) {
        imageArray[i4] *= val;
        imageArray[i4 + 1] *= val;
        imageArray[i4 + 2] *= val;
      }
      valueArray[i] = val;

      if (isNear) {
        packIntToRGBAArray(i, groupArray, i4);

        if (periodicMapping) {
          const pm = periodicMapping.get(ix, iy, iz);
          if (pm) {
            mapping.instance[i] = pm.instance;
            mapping.cell[i] = pm.cell;
            const key = cantorPairing(pm.instance, pm.cell);
            if (mapping.index.has(key)) {
              mapping.index.get(key)!.push(i);
            } else {
              mapping.index.set(key, [i]);
            }
          } else {
            imageArray[i4] = 0;
            imageArray[i4 + 1] = 0;
            imageArray[i4 + 2] = 0;
            imageArray[i4 + 3] = 0;
            valueArray[i] = NaN;
          }
        } else {
          const o = space.dataOffset(ix, iy, iz);
          mapping.instance[i] = -1;
          mapping.cell[i] = o;
          if (mapping.index.has(o)) {
            mapping.index.get(o)!.push(i);
          } else {
            mapping.index.set(o, [i]);
          }
        }
      }

      i += 1;
    }
  }

  const imageTexture = { width, height, array: imageArray, flipY: true };
  const groupTexture = { width, height, array: groupArray, flipY: true };
  const valueTexture = { width, height, array: valueArray, flipY: true };

  const corners = new Float32Array([-0.5, 0.5, 0, 0.5, 0.5, 0, -0.5, -0.5, 0, 0.5, -0.5, 0]);
  transformPositionArray(m, corners, 0, 4);

  const isoLevel = clamp(normalize(Volume.IsoValue.toAbsolute(isoValue, stats).absoluteValue, min, max), 0, 1);

  // cut by the iso level: its fragments take the object's alpha
  const im = Image.create(imageTexture, corners, groupTexture, valueTexture, trim, isoLevel, image, true);
  im.setBoundingSphere(getSliceBox(volume.grid).sphere);
  im.meta.mapping = mapping;

  return im;
}

/** Frame and plane modes: the rotation whose z axis is the plane's normal, and a point of the plane */
function getPlaneRotation(grid: Grid, props: SliceProps): { m: Mat4; point: Vec3 } {
  if (props.mode === 'plane') {
    const { point, normal } = props.plane;
    return { m: Mat4.fromPlane(Mat4(), Vec3.normalize(Vec3(), normal), point), point };
  }
  const { axis, rotation, offset } = props;

  const gridToCartn = Grid.getGridToCartesianTransform(grid);
  const [a, b, c] = grid.cells.space.dimensions;

  const dirA = Vec3.create(a, 0, 0);
  const dirB = Vec3.create(0, b, 0);
  const dirC = Vec3.create(0, 0, c);

  const min = Vec3.create(0, 0, 0);
  const max = Vec3.create(a, b, c);
  Vec3.transformMat4(min, min, gridToCartn);
  Vec3.transformMat4(max, max, gridToCartn);
  // of the cells drawn, between the outer grid points: the one layer of a grid one cell thick
  const center = Vec3.transformMat4(Vec3(), Vec3.create((a - 1) / 2, (b - 1) / 2, (c - 1) / 2), gridToCartn);

  const major = Vec3();
  const minor = Vec3();
  const normal = Vec3();

  if (axis === 'c') {
    Vec3.copy(major, dirA);
    Vec3.copy(minor, dirB);
    Vec3.copy(normal, dirC);
  } else if (axis === 'b') {
    Vec3.copy(major, dirA);
    Vec3.copy(normal, dirB);
    Vec3.copy(minor, dirC);
  } else {
    Vec3.copy(normal, dirA);
    Vec3.copy(major, dirB);
    Vec3.copy(minor, dirC);
  }

  if (rotation.angle !== 0) {
    const ra = Vec3();
    Vec3.scaleAndAdd(ra, ra, dirA, rotation.axis[0]);
    Vec3.scaleAndAdd(ra, ra, dirB, rotation.axis[1]);
    Vec3.scaleAndAdd(ra, ra, dirC, rotation.axis[2]);
    Vec3.normalize(ra, ra);

    const rm = Mat4.fromRotation(Mat4(), degToRad(rotation.angle), ra);
    Vec3.transformDirection(major, major, rm);
    Vec3.transformDirection(minor, minor, rm);
    Vec3.transformDirection(normal, normal, rm);
  }

  Vec3.transformDirection(major, major, gridToCartn);
  Vec3.transformDirection(minor, minor, gridToCartn);
  Vec3.transformDirection(normal, normal, gridToCartn);

  // the offset is a fraction of half the grid's diagonal, along the axis
  const point = Vec3.scaleAndAdd(Vec3(), center, normal, (Vec3.distance(min, max) / 2) * offset);

  const m = Mat4.identity();
  Mat4.targetTo(m, center, Vec3.add(Vec3(), center, major), minor);
  Mat4.mul(m, m, Mat4.rotY90);

  return { m, point };
}

function createPlaneImage(volume: Volume, theme: Theme, props: SliceProps, image?: Image): Image {
  const { m, point } = getPlaneRotation(volume.grid, props);
  const slab = getSlab(volume.grid, props.slab, Vec3.normalize(Vec3(), Vec3.create(m[8], m[9], m[10])));
  const info = getSamplingInfo(volume.grid, m, point);
  return getSampledImage(volume, theme, info, props.isoValue, slab, props.interpolation === 'nearest', image);
}

async function createGridImage(
  ctx: VisualContext,
  volume: Volume,
  key: number,
  theme: Theme,
  props: SliceProps,
  image?: Image,
): Promise<Image> {
  const {
    dimension: { name: dim },
    isoValue,
  } = props;

  const {
    cells: { space, data },
    stats,
  } = volume.grid;
  const { min, max } = stats;

  const isUniform = theme.color.granularity === 'uniform';
  const color = getTexelColor(theme);

  const info = getSliceInfo(volume.grid, props);
  const { width, height, x0, y0, z0, nx, ny, nz } = info;
  const corners = getGridCorners(dim, info);

  const { axis, normal } = getGridSliceNormal(volume.grid, dim);
  const slab = getSlab(volume.grid, props.slab, normal, axis);
  const last = Vec3.create(space.dimensions[0] - 1, space.dimensions[1] - 1, space.dimensions[2] - 1);
  const sample = Vec3();
  // stored values by slices, else interpolated; none past the outer points
  const isStored = slab.step.every(Number.isInteger);
  const getTrilinearlyInterpolated = isStored ? undefined : Grid.makeGetTrilinearlyInterpolated(volume.grid, 'none');
  const readSample = (q: Vec3) => {
    if (isStored) return normalize(space.get(data, q[0], q[1], q[2]), min, max);
    Vec3.min(sample, Vec3.max(sample, q, Vec3.origin), last);
    return normalize(getTrilinearlyInterpolated!(Vec3.transformMat4(sample, sample, gridToCartn)), min, max);
  };
  const cellCoords = Vec3();

  const imageArray = new Uint8Array(width * height * 4);
  const groupArray = new Uint8Array(width * height * 4);
  const valueArray = new Float32Array(width * height);

  const mapping: SampledImageMapping = {
    instance: new Int16Array(width * height),
    cell: new Uint32Array(width * height),
    index: new Map(),
  };

  const gridToCartn = Grid.getGridToCartesianTransform(volume.grid);
  const l = PositionLocation(Vec3(), Vec3());

  const periodicMapping = Volume.getPeriodicMapping(volume);

  let i = 0;
  for (let iy = y0; iy < ny; ++iy) {
    for (let ix = x0; ix < nx; ++ix) {
      for (let iz = z0; iz < nz; ++iz) {
        const i4 = i * 4;

        Vec3.set(l.position, ix, iy, iz);
        Vec3.transformMat4(l.position, l.position, gridToCartn);
        const val =
          slab.count > 0
            ? getSlabValue(slab, Vec3.set(cellCoords, ix, iy, iz), space.dimensions, readSample)
            : normalize(space.get(data, ix, iy, iz), min, max);
        Color.toArray(color(l, val), imageArray, i4);
        if (isUniform) {
          imageArray[i4] *= val;
          imageArray[i4 + 1] *= val;
          imageArray[i4 + 2] *= val;
        }
        valueArray[i] = val;
        packIntToRGBAArray(i, groupArray, i4);

        if (periodicMapping) {
          const pm = periodicMapping.get(ix, iy, iz);
          if (pm) {
            mapping.instance[i] = pm.instance;
            mapping.cell[i] = pm.cell;
            mapping.index.set(cantorPairing(pm.instance, pm.cell), [i]);
          } else {
            imageArray[i4] = 0;
            imageArray[i4 + 1] = 0;
            imageArray[i4 + 2] = 0;
            imageArray[i4 + 3] = 0;
            valueArray[i] = NaN;
          }
        } else {
          const o = space.dataOffset(ix, iy, iz);
          mapping.instance[i] = -1;
          mapping.cell[i] = o;
          mapping.index.set(o, [i]);
        }

        i += 1;
      }
    }
  }

  const imageTexture = { width, height, array: imageArray, flipY: true };
  const groupTexture = { width, height, array: groupArray, flipY: true };
  const valueTexture = { width, height, array: valueArray, flipY: true };

  const transform = Grid.getGridToCartesianTransform(volume.grid);
  transformPositionArray(transform, corners, 0, 4);

  const trim = Image.createEmptyTrim();
  const isoLevel = clamp(normalize(Volume.IsoValue.toAbsolute(isoValue, stats).absoluteValue, min, max), 0, 1);

  // cut by the iso level: its fragments take the object's alpha
  const im = Image.create(imageTexture, corners, groupTexture, valueTexture, trim, isoLevel, image, true);
  im.setBoundingSphere(getSliceBox(volume.grid).sphere);
  im.meta.mapping = mapping;

  return im;
}

//

/**
 * The corners of a grid slice in grid coordinates: the layer's cells, half a cell around the outer grid points (a
 * texel's centre, half a texel in, is its cell's point)
 */
function getGridCorners(dim: SliceProps['dimension']['name'], info: { x: number; y: number; z: number }) {
  const { x, y, z } = info;
  const [x1, y1, z1] = [x - 0.5, y - 0.5, z - 0.5];
  return new Float32Array(
    dim === 'x' || dim === 'relativeX'
      ? [x, -0.5, -0.5, x, y1, -0.5, x, -0.5, z1, x, y1, z1]
      : dim === 'y' || dim === 'relativeY'
        ? [-0.5, y, -0.5, x1, y, -0.5, -0.5, y, z1, x1, y, z1]
        : [-0.5, -0.5, z, -0.5, y1, z, x1, -0.5, z, x1, y1, z],
  );
}

function getRelativeIndex(dim: number, index: number) {
  return clamp(Math.round((dim - 1) * index), 0, dim - 1);
}

function getSliceInfo(grid: Grid, props: SliceProps) {
  const {
    dimension: { name: dim, params: index },
  } = props;
  const { space } = grid.cells;

  let width, height;
  let x, y, z;
  let x0 = 0,
    y0 = 0,
    z0 = 0;
  let [nx, ny, nz] = space.dimensions;

  if (dim === 'x') {
    (x = index), (y = ny), (z = nz);
    (width = nz), (height = ny);
    (x0 = x), (nx = x0 + 1);
  } else if (dim === 'y') {
    (x = nx), (y = index), (z = nz);
    (width = nz), (height = nx);
    (y0 = y), (ny = y0 + 1);
  } else if (dim === 'z') {
    (x = nx), (y = ny), (z = index);
    (width = nx), (height = ny);
    (z0 = z), (nz = z0 + 1);
  } else if (dim === 'relativeX') {
    x = getRelativeIndex(nx, index);
    y = ny;
    z = nz;
    (width = nz), (height = ny);
    (x0 = x), (nx = x0 + 1);
  } else if (dim === 'relativeY') {
    x = nx;
    y = getRelativeIndex(ny, index);
    z = nz;
    (width = nz), (height = nx);
    (y0 = y), (ny = y0 + 1);
  } /* if (dim === 'relativeZ') */ else {
    x = nx;
    y = ny;
    z = getRelativeIndex(nz, index);
    (width = nx), (height = ny);
    (z0 = z), (nz = z0 + 1);
  }
  return {
    width,
    height,
    x,
    y,
    z,
    x0,
    y0,
    z0,
    nx,
    ny,
    nz,
  };
}

function getObjectLoci(volume: Volume, instances: OrderedSet<Volume.InstanceIndex>, props: SliceProps) {
  // TODO: get exact groups
  return Volume.Loci(volume, instances);
}

function getLoci(volume: Volume, props: SliceProps) {
  const instances = Interval.ofLength(volume.instances.length as Volume.InstanceIndex);
  return getObjectLoci(volume, instances, props);
}

function getSliceLoci(pickingId: PickingId, volume: Volume, _key: number, props: SliceProps, id: number, image: Image) {
  let { objectId, groupId, instanceId } = pickingId;
  if (id === objectId) {
    const mapping = image.meta.mapping as SampledImageMapping;
    if (mapping) {
      const instanceIndex = mapping.instance[groupId];
      if (instanceIndex >= 0) instanceId = instanceIndex;
      groupId = mapping.cell[groupId];
    }

    const granularity = Volume.PickingGranularity.get(volume);
    const instances = OrderedSet.ofSingleton(instanceId as Volume.InstanceIndex);
    if (granularity === 'volume') {
      return Volume.Loci(volume, instances);
    }
    if (granularity === 'object' || groupId === PickingId.Null) {
      return getObjectLoci(volume, instances, props);
    } else {
      const indices = Interval.ofSingleton(groupId as Volume.CellIndex);
      return Volume.Cell.Loci(volume, [{ indices, instances }]);
    }
  }
  return EmptyLoci;
}

export function applySliceObjectLoci(
  loci: Volume.Loci,
  volume: Volume,
  groupCount: number,
  apply: (interval: Interval) => boolean,
) {
  if (Volume.isLociEmpty(loci) || !Volume.areEquivalent(loci.volume, volume)) return false;

  if (Volume.isPeriodic(volume)) {
    return apply(Interval.ofBounds(0, groupCount));
  }

  let changed = false;
  if (Interval.is(loci.instances)) {
    const start = Interval.start(loci.instances) * groupCount;
    const end = Interval.end(loci.instances) * groupCount;
    if (apply(Interval.ofBounds(start, end))) changed = true;
  } else {
    OrderedSet.forEach(loci.instances, (instanceIndex) => {
      const offset = instanceIndex * groupCount;
      if (apply(Interval.ofBounds(offset, offset + groupCount))) changed = true;
    });
  }
  return changed;
}

export function applySliceGroupIntervals(
  indices: number[] | undefined,
  offset: number,
  apply: (interval: Interval) => boolean,
) {
  if (!indices || indices.length === 0) return false;

  let changed = false;
  let start = indices[0] + offset;
  let prev = start;

  for (let i = 1, il = indices.length; i < il; ++i) {
    const value = indices[i] + offset;
    if (value === prev + 1) {
      prev = value;
      continue;
    }
    if (apply(Interval.ofBounds(start, prev + 1))) changed = true;
    start = value;
    prev = value;
  }

  if (apply(Interval.ofBounds(start, prev + 1))) changed = true;
  return changed;
}

function eachSlice(
  loci: Loci,
  volume: Volume,
  key: number,
  props: SliceProps,
  apply: (interval: Interval) => boolean,
  image: Image,
) {
  const mapping = image.meta.mapping as SampledImageMapping;
  if (mapping) {
    const groupCount = mapping.cell.length;
    const cellCount = volume.grid.cells.data.length;
    const isPeriodic = Volume.isPeriodic(volume);

    if (Volume.isLoci(loci)) {
      return applySliceObjectLoci(loci, volume, groupCount, apply);
    }

    return eachVolumeLoci(loci, volume, undefined, (interval) => {
      let changed = false;
      for (let i = Interval.start(interval), il = Interval.end(interval); i < il; ++i) {
        const instanceIndex = Math.floor(i / cellCount);
        const groupIndex = i % cellCount;
        if (isPeriodic) {
          if (applySliceGroupIntervals(mapping.index.get(cantorPairing(instanceIndex, groupIndex)), 0, apply)) {
            changed = true;
          }
        } else {
          const offset = instanceIndex * groupCount;
          if (applySliceGroupIntervals(mapping.index.get(groupIndex), offset, apply)) {
            changed = true;
          }
        }
      }
      return changed;
    });
  } else {
    return eachVolumeLoci(loci, volume, undefined, apply);
  }
}

//

/**
 * The image's interpolation under a slab: its texels drawn whole (`nearest`), as the shader draws a slab's value a
 * lattice point (a texel's centre) or a cell; the cubic filters neither
 */
function getImageProps<P extends PD.Values<Image.Params>>(props: P, source: Image.Source): P {
  const { slab } = props as unknown as Partial<SliceProps>;
  return slab && slab.name !== 'off' && source === 'texels' ? { ...props, interpolation: 'nearest' } : props;
}

const SliceImageUtils: typeof Image.Utils = {
  ...Image.Utils,
  createValues: (image, transform, locationIt, theme, props) =>
    Image.Utils.createValues(image, transform, locationIt, theme, getImageProps(props, image.source.ref.value)),
  updateValues: (values, props) =>
    Image.Utils.updateValues(values, getImageProps(props, values.dImageSource.ref.value as Image.Source)),
};

export function SliceVisual(materialId: number): VolumeVisual<SliceParams> {
  return VolumeVisual<Image, SliceParams>(
    {
      defaultProps: PD.getDefaultValues(SliceParams),
      createGeometry: createImage,
      updateGeometry: (volume, _key, _theme, props, image) => updateVolumeImage(volume, props, image),
      dispose: releaseGridTexture,
      // both sources, the volume's where 3d textures are
      signatureDefines: (_props, graphics) => ({
        dImageSource: graphics && !graphics.capabilities.texture3d ? ['texels'] : ['texels', 'volume'],
      }),
      picksGroupOfInstance: true,
      keepsMarkedCount: true,
      createLocationIterator: createVolumeSliceCellLocationIterator,
      getLoci: getSliceLoci,
      eachLocation: eachSlice,
      setUpdateState: (
        state: VisualUpdateState,
        newVolume: Volume,
        currentVolume: Volume,
        newProps: SliceProps,
        currentProps: SliceProps,
        newTheme: Theme,
        currentTheme: Theme,
      ) => {
        // the plane and the level: drawn from the texture, its cells written (`updateGeometry`), else a new image
        state.updateGeometry =
          newProps.dimension.name !== currentProps.dimension.name ||
          newProps.dimension.params !== currentProps.dimension.params ||
          newProps.mode !== currentProps.mode ||
          !Vec3.equals(newProps.rotation.axis, currentProps.rotation.axis) ||
          newProps.rotation.angle !== currentProps.rotation.angle ||
          newProps.offset !== currentProps.offset ||
          newProps.axis !== currentProps.axis ||
          !Vec3.equals(newProps.plane.point, currentProps.plane.point) ||
          !Vec3.equals(newProps.plane.normal, currentProps.plane.normal) ||
          !Volume.IsoValue.areSame(newProps.isoValue, currentProps.isoValue, newVolume.grid.stats) ||
          !PD.isParamEqual(SliceParams.slab, newProps.slab, currentProps.slab) ||
          // the texels' values: a texel's nearest cell's or interpolated (`getSampledImage`)
          newProps.interpolation !== currentProps.interpolation;
        // what may change the source
        state.createGeometry =
          newProps.tryUseGpu !== currentProps.tryUseGpu ||
          !ColorTheme.areEqual(newTheme.color, currentTheme.color) ||
          !Volume.areInstanceTransformsEqual(newVolume, currentVolume);
      },
      geometryUtils: SliceImageUtils,
    },
    materialId,
  );
}

export function SliceRepresentation(
  ctx: RepresentationContext,
  getParams: RepresentationParamsGetter<Volume, SliceParams>,
): VolumeRepresentation<SliceParams> {
  return VolumeRepresentation('Slice', ctx, getParams, SliceVisual, getLoci);
}

export const SliceRepresentationProvider = VolumeRepresentationProvider({
  name: 'slice',
  label: 'Slice',
  description: 'Slice of volume rendered as image with interpolation.',
  factory: SliceRepresentation,
  getParams: getSliceParams,
  defaultValues: PD.getDefaultValues(SliceParams),
  defaultColorTheme: { name: 'uniform' },
  defaultSizeTheme: { name: 'uniform' },
  // a theme by value gives its palette alone (\`direct\`), drawn from the texture or by the image's texels
  locationKinds: ['position-location', 'direct-location'],
  isApplicable: (volume: Volume) => !Volume.isEmpty(volume) && !Volume.Segmentation.get(volume),
});
