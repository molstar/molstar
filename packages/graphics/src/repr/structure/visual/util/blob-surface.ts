/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import type { Unit, Structure } from '@molstar/model/model/structure';
import { type RuntimeContext, Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  getUnitConformationAndRadius,
  getStructureConformationAndRadius,
  CommonSurfaceParams,
  getReasonableResolution,
} from './common.js';
import { computeBlobSurface, type BlobSurfaceData } from '@molstar/core/math/geometry/blob-surface';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import type { SizeTheme } from '@molstar/graphics/theme/size';
import { type PositionData, Sphere3D } from '@molstar/core/math/geometry';
import type { Boundary } from '@molstar/core/math/geometry/boundary';
import type { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { isDebugMode } from '@molstar/core/util/debug';

export const BlobSurfaceCoreParams = {
  blobSize: PD.Numeric(
    30,
    { min: 4, max: 200, step: 1 },
    {
      description:
        'Size of the spatial bins used to coarsen atoms into a small number of "blobs" before surfacing. Higher means fewer, bigger, blobbier blobs.',
    },
  ),
  blobMethod: PD.MappedStatic(
    'clustering',
    {
      grid: PD.Group({}),
      clustering: PD.Group({
        iterations: PD.Numeric(
          1,
          { min: 1, max: 20, step: 1 },
          {
            description:
              'Number of k-means refinement passes. More iterations better separate atoms into spatially coherent clusters (softens the grid-binning boundary-splitting artifact) at extra cost.',
          },
        ),
      }),
      emeans: PD.Group({
        epochs: PD.Numeric(
          2,
          { min: 1, max: 10, step: 1 },
          {
            description:
              'Number of passes over the atoms. Two come close to the best possible clustering; each costs about 1.3x a k-means iteration.',
          },
        ),
      }),
    },
    {
      description:
        'How atoms are grouped into blobs before fitting a shape to each group. "grid" bins atoms on a fixed spatial grid (fast, single pass). "clustering" refines those grid bins further via k-means, which can better separate atoms that are close in space but land on opposite sides of a bin boundary. "emeans" refines them via mini-batch e-means, which gets closer to the best clustering in fewer passes than k-means.',
    },
  ),
  resolution: PD.Numeric(
    1,
    { min: 0.1, max: 10, step: 0.1 },
    {
      description:
        'Base grid resolution/cell spacing used to polygonize the union of blobs. When `adjustResolution` is enabled this is the atomic-scale reference that is coarsened to match the (larger) blob feature size.',
      ...BaseGeometry.CustomQualityParamInfo,
    },
  ),
  adjustResolution: PD.Boolean(true, {
    description:
      'Automatically coarsen `resolution` to match the blob feature size implied by `blobSize` (and, secondarily, `blobShape` and `blobMethod`). Blobs are much larger and smoother than individual atoms, so the atomic-scale resolution would otherwise produce a needlessly fine, expensive grid. Disable to use `resolution` exactly as chosen (can get expensive with large blobs).',
  }),
  blobShape: PD.MappedStatic(
    'ellipsoid',
    {
      ellipsoid: PD.Group({}),
      sphericalHarmonics: PD.Group({
        degree: PD.Numeric(
          2,
          { min: 0, max: 12, step: 1 },
          {
            description:
              'Max degree of the fitted spherical-harmonics radial boundary. Higher degrees can hug non-ellipsoidal, even mildly concave, blob shapes more closely, at extra cost.',
          },
        ),
        regularization: PD.Numeric(
          0.05,
          { min: 0, max: 1, step: 0.01 },
          {
            description:
              'Tikhonov regularization strength for the spherical-harmonics fit. Higher values relax degenerate/sparse groups (e.g. single-atom blobs, high degrees) toward a smooth mean-radius sphere instead of oscillating/overfitting; 0 disables it.',
          },
        ),
      }),
    },
    {
      description:
        'Shape fitted to each group of atoms. "ellipsoid" fits a fixed quadratic boundary (fast). "sphericalHarmonics" fits an angularly-varying radial boundary that can better follow non-ellipsoidal blob shapes.',
    },
  ),
  radiusOffset: PD.Numeric(
    0,
    { min: 0, max: 10, step: 0.1 },
    {
      description:
        'Extra/offset radius added to the atoms/coarse elements for blob calculation. Useful to create coarse, low resolution surfaces.',
    },
  ),
  smoothness: PD.Numeric(
    1.5,
    { min: 1, max: 3, step: 0.1 },
    { description: 'Smoothness of the blob surface, lower is smoother.' },
  ),
};
export type BlobSurfaceCoreParams = typeof BlobSurfaceCoreParams;
export type BlobSurfaceCoreProps = PD.Values<BlobSurfaceCoreParams>;

export const BlobDensityParams = {
  ...BlobSurfaceCoreParams,
  ...CommonSurfaceParams,
};
export const DefaultBlobDensityProps = PD.getDefaultValues(BlobDensityParams);
export type BlobDensityProps = typeof DefaultBlobDensityProps;

/** The CPU's blob surface and the largest radius of its atoms (`getBlobSurfaceBoundingSphere`) */
export type BlobDensityData = BlobSurfaceData & { readonly maxAtomRadius: number };

/**
 * The reach of blobs of a few atoms past them by `blobSize` (two atoms at +-L: a semi-axis of sqrt(3) L, the
 * covariance's), measured: sparse units the most, 0.2 of `blobSize` covering all but a few in thousands of surfaces
 */
const BlobOvershootPerSize = 0.2;

/**
 * Overlapping blobs counted by the bounding sphere's reach (`getBlobSurfaceBoundingSphere`): measured, about 5 near the
 * surface of a large `radiusOffset`
 */
const BlobOverlapCount = 8;

/**
 * The bounding sphere of a blob surface by its atoms' boundary `sphere` and the props alone, not its blobs, the same on
 * the CPU and the GPU: grown by the atoms' largest radius and `radiusOffset` (a blob's semi-axes add their mean)
 * times the reach of overlapping blobs, and by the larger of the overshoot of blobs of a few atoms
 * (`BlobOvershootPerSize`) and a cell of the grid at `resolution` (the marching cubes' vertices). Each blob adds
 * `exp(-smoothness q)` against the level `exp(-smoothness)`: where k overlap evenly, the surface is at
 * `q = 1 + ln k / smoothness`, `sqrt(q)` times the semi-axes, 2 at most (the cutoff `q <= 4`). A heuristic: measured
 * over 7 k surfaces (1crn to 4v6x and 3j3q, the methods and shapes, `blobSize` 4 to 60, `smoothness` 1 to 3), one
 * past it by 0.01 Å, and `radiusOffset` 10 at `blobSize` 8 to 30, `smoothness` 1 to 3, inside; a blob's largest
 * semi-axis on top of the atoms' sphere instead counted a blob as large as its unit twice
 */
export function getBlobSurfaceBoundingSphere(
  out: Sphere3D,
  sphere: Sphere3D,
  maxAtomRadius: number,
  props: Pick<BlobDensityProps, 'blobSize' | 'radiusOffset' | 'smoothness'> & { readonly lodCoarsest?: number },
  resolution: number,
) {
  const reach = Math.min(2, Math.sqrt(1 + Math.log(BlobOverlapCount) / props.smoothness));
  // of a level the coarsest's grid: the same bounds for each (`getSurfaceLevelsOutwards`)
  const margin = Math.max(resolution, props.lodCoarsest ?? 0, BlobOvershootPerSize * props.blobSize);
  return Sphere3D.expand(out, sphere, reach * (maxAtomRadius + props.radiusOffset) + margin);
}

/**
 * In debug mode, logs where a CPU blob surface's vertices (`vertices`, 3 a vertex) leave its bounding sphere
 * (`getBlobSurfaceBoundingSphere`, a heuristic): how far, once per distance
 */
export function checkBlobSurfaceBoundingSphere(vertices: ArrayLike<number>, vertexCount: number, sphere: Sphere3D) {
  if (!isDebugMode) return;
  const { center, radius } = sphere;
  let max = 0;
  for (let i = 0; i < vertexCount; ++i) {
    const d = Math.hypot(vertices[3 * i] - center[0], vertices[3 * i + 1] - center[1], vertices[3 * i + 2] - center[2]);
    if (d > max) max = d;
  }
  if (max > radius) console.warn(`blob surface: a vertex ${(max - radius).toFixed(2)} Å past its bounding sphere`);
}

/** The largest radius of the atoms of `position` (a place's index without `OrderedSet.getAt` a call each) */
function getMaxAtomRadius(position: PositionData, radius: (index: number) => number) {
  const { indices } = position;
  const count = OrderedSet.size(indices);
  let max = 0;
  if (OrderedSet.isInterval(indices)) {
    const first = OrderedSet.start(indices);
    for (let t = 0; t < count; ++t) max = Math.max(max, radius(first + t));
  } else {
    const array = indices as ArrayLike<number>;
    for (let t = 0; t < count; ++t) max = Math.max(max, radius(array[t]));
  }
  return max;
}

export function shouldUpdateBlobGeometry(newProps: BlobDensityProps, currentProps: BlobDensityProps) {
  return (
    newProps.blobSize !== currentProps.blobSize ||
    newProps.blobMethod.name !== currentProps.blobMethod.name ||
    (newProps.blobMethod.name === 'clustering' &&
      currentProps.blobMethod.name === 'clustering' &&
      newProps.blobMethod.params.iterations !== currentProps.blobMethod.params.iterations) ||
    (newProps.blobMethod.name === 'emeans' &&
      currentProps.blobMethod.name === 'emeans' &&
      newProps.blobMethod.params.epochs !== currentProps.blobMethod.params.epochs) ||
    newProps.blobShape.name !== currentProps.blobShape.name ||
    (newProps.blobShape.name === 'sphericalHarmonics' &&
      currentProps.blobShape.name === 'sphericalHarmonics' &&
      (newProps.blobShape.params.degree !== currentProps.blobShape.params.degree ||
        newProps.blobShape.params.regularization !== currentProps.blobShape.params.regularization)) ||
    newProps.resolution !== currentProps.resolution ||
    newProps.adjustResolution !== currentProps.adjustResolution ||
    newProps.radiusOffset !== currentProps.radiusOffset ||
    newProps.smoothness !== currentProps.smoothness ||
    newProps.ignoreHydrogens !== currentProps.ignoreHydrogens ||
    newProps.ignoreHydrogensVariant !== currentProps.ignoreHydrogensVariant ||
    newProps.traceOnly !== currentProps.traceOnly ||
    newProps.includeParent !== currentProps.includeParent
  );
}

/**
 * Reference feature radius (~vdW/atomic radius) that the incoming quality `resolution` is
 * calibrated to resolve (see `getQualityProps`).
 */
const BlobReferenceRadius = 1.6;
/**
 * How much a blob's characteristic radius grows per unit `blobSize`. Atoms binned into cells of
 * side `blobSize` produce blobs whose principal semi-axis is ~`0.5 * blobSize` (a uniformly
 * filled cell has per-axis std-dev `blobSize / sqrt(12)`, and `PrincipalAxes` reports
 * `sqrt(3) * std-dev` as the semi-axis, i.e. `blobSize / 2`).
 */
const BlobRadiusPerSize = 0.5;
/**
 * Empirical fudge factor biasing the adapted resolution finer. The feature-size model keys off a
 * blob's broad radius, which over-estimates how coarse a grid can be and still look smooth
 * (visible surface detail lives at a finer scale than a blob's overall radius). Lower means
 * finer/more detail (and more expensive); `1` disables the bias (pure feature-size model).
 */
const BlobResolutionScale = 0.5;
/** Hard ceiling on the adjusted resolution (also re-guarded by box size in `getReasonableResolution`). */
export const BlobMaxResolution = 20;

/** The grid's resolution of a blob surface of `box`: `resolution` adjusted to the blobs' size (`adjustResolution`) */
export function getBlobSurfaceResolution(box: Box3D, props: BlobDensityProps) {
  // the resolution alone, not a copy of the props per unit (the NPC: 94 k units, 0.35 s)
  const baseResolution = getReasonableResolution(box, props.resolution);
  if (!props.adjustResolution) return baseResolution;
  return adjustBlobSurfaceResolution(baseResolution, props);
}

/** A grid's resolution coarsened to the blobs' size (`adjustResolution`), whatever the box */
export function adjustBlobSurfaceResolution(
  baseResolution: number,
  props: Pick<BlobDensityProps, 'blobSize' | 'blobMethod' | 'blobShape'>,
) {
  const { blobSize, blobMethod, blobShape } = props;

  // The incoming resolution is calibrated to resolve atomic-scale features (radius
  // ~`BlobReferenceRadius`). Blobs are much larger and smoother, so `adjustResolution` coarsens
  // the grid to keep a roughly constant number of cells per blob feature instead of a needlessly
  // fine (and expensive) atomic-scale grid.

  // Characteristic radius of a blob feature; `blobSize -> 0` recovers the atomic reference
  // radius (no coarsening), larger bins grow the feature linearly.
  const broadRadius = BlobRadiusPerSize * blobSize + BlobReferenceRadius;
  // Spherical-harmonics of degree `d` express angular detail down to ~`radius / (d/2)`
  // relative to the ellipsoid's fixed quadratic (degree-2) boundary, so higher degrees
  // resolve finer features and want a finer grid (less coarsening). Ellipsoid == degree 2.
  const degree = blobShape.name === 'sphericalHarmonics' ? Math.max(2, blobShape.params.degree) : 2;
  const featureRadius = broadRadius * (2 / degree);
  // Grid binning can split a coherent cluster across a bin boundary into smaller fragments
  // (slightly finer features); clustering merges them into rounder, slightly larger blobs.
  // Minor secondary effect.
  const methodFactor = blobMethod.name === 'grid' ? 0.9 : 1;
  // Scale the atomic-calibrated resolution by the feature-size ratio (biased finer by
  // `BlobResolutionScale`), but never go finer than the base resolution and never coarser
  // than the hard cap.
  return Math.min(
    Math.max(
      baseResolution * (featureRadius / BlobReferenceRadius) * methodFactor * BlobResolutionScale,
      baseResolution,
    ),
    BlobMaxResolution,
  );
}

/** The passes of the blobs' grouping: `clustering`'s iterations, `emeans`' epochs, none for `grid` */
export function getBlobClusterIterations({ blobMethod }: Pick<BlobDensityProps, 'blobMethod'>) {
  return blobMethod.name === 'clustering'
    ? blobMethod.params.iterations
    : blobMethod.name === 'emeans'
      ? blobMethod.params.epochs
      : 0;
}

async function getBlobDensityData(
  ctx: RuntimeContext,
  position: PositionData,
  boundary: Boundary,
  radius: (index: number) => number,
  props: BlobDensityProps,
): Promise<BlobDensityData> {
  const { blobSize, blobMethod, blobShape, radiusOffset, smoothness } = props;
  const data = await computeBlobSurface(ctx, position, boundary, radius, {
    blobSize,
    method: blobMethod.name,
    clusterIterations: getBlobClusterIterations(props),
    shape: blobShape.name === 'sphericalHarmonics' ? 'sh' : 'ellipsoid',
    shDegree: blobShape.name === 'sphericalHarmonics' ? blobShape.params.degree : 0,
    shRegularization: blobShape.name === 'sphericalHarmonics' ? blobShape.params.regularization : 0,
    resolution: getBlobSurfaceResolution(boundary.box, props),
    radiusOffset,
    smoothness,
  });
  return { ...data, maxAtomRadius: getMaxAtomRadius(position, radius) };
}

export function computeUnitBlobSurface(
  structure: Structure,
  unit: Unit,
  sizeTheme: SizeTheme<any>,
  props: BlobDensityProps,
) {
  const { position, boundary, radius } = getUnitConformationAndRadius(structure, unit, sizeTheme, props);
  return Task.create('Blob Surface', async (ctx) => {
    return await getBlobDensityData(ctx, position, boundary, radius, props);
  });
}

export function computeStructureBlobSurface(structure: Structure, sizeTheme: SizeTheme<any>, props: BlobDensityProps) {
  const { position, boundary, radius } = getStructureConformationAndRadius(structure, sizeTheme, props);
  return Task.create('Blob Surface', async (ctx) => {
    return await getBlobDensityData(ctx, position, boundary, radius, props);
  });
}

/** The blob surface of positions given as they are, not of a structure (a particle target's sites) */
export function computePositionBlobSurface(
  position: PositionData,
  boundary: Boundary,
  radius: (index: number) => number,
  props: BlobDensityProps,
) {
  return Task.create('Blob Surface', async (ctx) => {
    return await getBlobDensityData(ctx, position, boundary, radius, props);
  });
}
