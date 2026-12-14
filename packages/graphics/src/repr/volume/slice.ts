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
import type { VisualUpdateState } from '../util.js';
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
import { clamp, normalize } from '@molstar/core/math/interpolate';
import { assertUnreachable } from '@molstar/core/util/type-helpers';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Interval } from '@molstar/core/data/int/interval';
import { VolumeVisual } from './visual.js';
import { cantorPairing } from '@molstar/core/data/util/hash-functions';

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
  const periodicRange = Volume.getPeriodicRange(volume);
  if (periodicRange) {
    const { min, max } = periodicRange;
    volume = createPeriodicVolume(volume, min, max);
  }
  switch (props.mode) {
    case 'frame':
      return createFrameImage(ctx, volume, key, theme, props, image);
    case 'grid':
      return createGridImage(ctx, volume, key, theme, props, image);
    case 'plane':
      return createPlaneImage(ctx, volume, key, theme, props, image);
    default:
      assertUnreachable(props.mode);
  }
}

//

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
  image?: Image,
): Image {
  const { m, width, height, trim } = info;

  const {
    cells: { space },
    stats,
  } = volume.grid;
  const { min, max } = stats;

  const isUniform = theme.color.granularity === 'uniform';
  const color = 'color' in theme.color && theme.color.color ? theme.color.color : () => Color(0xffffff);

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
      Vec3.round(cell, Vec3.subScalar(cell, gridCoords, 1e-4));
      Vec3.min(cell, Vec3.max(cell, cell, Vec3.origin), last);
      const isNear = Vec3.distance(cell, gridCoords) < OutsideTexels;
      const [ix, iy, iz] = cell;

      if (!isPeriodic && isNear) {
        // no values past the outer points
        Vec3.min(gridCoords, Vec3.max(gridCoords, gridCoords, Vec3.origin), last);
        Vec3.transformMat4(v, gridCoords, gridToCartn);
      }

      Vec3.copy(pl.position, v);
      const c = color(pl, false);
      Color.toArray(c, imageArray, i4);

      const val = normalize(getTrilinearlyInterpolated(v), min, max);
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

async function createFrameImage(
  ctx: VisualContext,
  volume: Volume,
  key: number,
  theme: Theme,
  props: SliceProps,
  image?: Image,
): Promise<Image> {
  const { axis, rotation, offset, isoValue } = props;

  const gridToCartn = Grid.getGridToCartesianTransform(volume.grid);
  const [a, b, c] = volume.grid.cells.space.dimensions;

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

  return getSampledImage(volume, theme, getSamplingInfo(volume.grid, m, point), isoValue, image);
}

async function createPlaneImage(
  ctx: VisualContext,
  volume: Volume,
  key: number,
  theme: Theme,
  props: SliceProps,
  image?: Image,
): Promise<Image> {
  const {
    plane: { point, normal },
    isoValue,
  } = props;

  const m = Mat4.fromPlane(Mat4(), Vec3.normalize(Vec3(), normal), point);

  return getSampledImage(volume, theme, getSamplingInfo(volume.grid, m, point), isoValue, image);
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
  const color = 'color' in theme.color && theme.color.color ? theme.color.color : () => Color(0xffffff);

  const { width, height, x, y, z, x0, y0, z0, nx, ny, nz } = getSliceInfo(volume.grid, props);

  // half a cell around the outer grid points: a texel's centre, half a texel in, is its cell's point
  const [x1, y1, z1] = [x - 0.5, y - 0.5, z - 0.5];
  const corners = new Float32Array(
    dim === 'x' || dim === 'relativeX'
      ? [x, -0.5, -0.5, x, y1, -0.5, x, -0.5, z1, x, y1, z1]
      : dim === 'y' || dim === 'relativeY'
        ? [-0.5, y, -0.5, x1, y, -0.5, -0.5, y, z1, x1, y, z1]
        : [-0.5, -0.5, z, -0.5, y1, z, x1, -0.5, z, x1, y1, z],
  );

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
        Color.toArray(color(l, false), imageArray, i4);

        const val = normalize(space.get(data, ix, iy, iz), min, max);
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

export function SliceVisual(materialId: number): VolumeVisual<SliceParams> {
  return VolumeVisual<Image, SliceParams>(
    {
      defaultProps: PD.getDefaultValues(SliceParams),
      createGeometry: createImage,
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
        state.createGeometry =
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
          !ColorTheme.areEqual(newTheme.color, currentTheme.color) ||
          !Volume.areInstanceTransformsEqual(newVolume, currentVolume);
      },
      geometryUtils: Image.Utils,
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
  isApplicable: (volume: Volume) => !Volume.isEmpty(volume) && !Volume.Segmentation.get(volume),
});
