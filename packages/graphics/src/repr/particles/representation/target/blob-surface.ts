/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { LodFadeBy } from '@molstar/graphics/gl/lod-pixels';
import type { VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { PackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import { type Box3D, Sphere3D } from '@molstar/core/math/geometry';
import type { Structure } from '@molstar/model/model/structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { VisualContext } from '../../../visual.js';
import {
  BlobMaxResolution,
  DefaultBlobDensityProps,
  computeStructureBlobSurface,
  type BlobDensityProps,
  adjustBlobSurfaceResolution,
  checkBlobSurfaceBoundingSphere,
  getBlobSurfaceBoundingSphere,
  getBlobSurfaceResolution,
} from '../../../structure/visual/util/blob-surface.js';
import {
  type BlobSurfaceAtoms,
  BlobSurfaceGpuLimitError,
  getBlobSurfaceAtoms,
  type PackedBlobSurfaceAtoms,
} from '../../../structure/visual/util/blob-surface-gpu.js';
import {
  createAtomsBlobSurfaceTextureMesh,
  getBlobSurfaceGpuResolution,
  getBlobSurfacePropsGpuFallbackReason,
} from '../../../structure/visual/blob-surface-mesh.js';
import { getStructureConformationAndRadius } from '../../../structure/visual/util/common.js';
import { applySurfaceLevel } from '../../../structure/visual/util/surface-levels.js';
import { getStructureTargetSizeTheme } from './structure.js';
import { setTargetSurfaceLevels } from './surface-levels.js';
import { getStructureSurfacePoints, type SurfacePoints } from './surface-points.js';

/** The subset of representation props needed to build a blob surface target geometry. */
export interface BlobSurfaceTargetProps {
  blobSize: number;
  blobMethod: BlobDensityProps['blobMethod'];
  resolution: number;
  adjustResolution: boolean;
  blobShape: BlobDensityProps['blobShape'];
  radiusOffset: number;
  smoothness: number;
  /** the pixels a coarser level of the surface is off it at most where drawn; 0: no levels */
  lodTolerance: number;
  /** the band before a coarser level's start (its share) and where its share is taken (`LodLevelsValue.fadeBy`) */
  lodFade?: number;
  lodFadeBy?: LodFadeBy;
  /** extracted on the GPU where it can be (`blobSurfaceTargetUseGpu`): a level a surface of its own */
  tryUseGpu?: boolean;
  /** a level's of a surface extracted on the GPU: the Å a pixel covers it is drawn from and to */
  lodRange?: readonly [min: number, max: number, level?: number];
  /** a coarser level's of a surface extracted on the GPU: the finest level's grid (Å) */
  lodFinest?: number;
  /** the vertex arena a level's surface is first made in: its target's others' (`resident-levels.ts`) */
  lodArena?: () => VertexArena | undefined;
  /** where a level's target's packed atoms are kept on the GPU (`resident-levels.ts`) */
  lodAtoms?: PackedAtomStore;
}

/**
 * The targets (a structure, sites) with a blob surface past the GPU's limits, by the props its size depends on and its
 * grid: the CPU's for them from then on (`blobSurfaceTargetUseGpu`)
 */
const gpuUnfit = new WeakMap<object, Set<string>>();
function getUnfitKey(props: BlobSurfaceTargetProps, box: Box3D) {
  const { blobSize, radiusOffset, blobShape } = props;
  const shape = blobShape.name === 'sphericalHarmonics' ? `sh ${blobShape.params.degree}` : 'ellipsoid';
  // a level past them at the coarsest grid alone (`createBlobSurfaceTargetTextureMesh`)
  const grid = isInLevels(props) ? BlobMaxResolution : getGrid(box, props);
  return `${blobSize} ${radiusOffset} ${shape} ${grid}`;
}
const getGrid = (box: Box3D, props: BlobSurfaceTargetProps) =>
  getBlobSurfaceResolution(box, { ...DefaultBlobDensityProps, ...props });

/** The surface of `of` (in `box`) by `props` past the GPU's limits, found as it was extracted */
export function setBlobSurfaceTargetGpuUnfit(of: object, box: Box3D, props: BlobSurfaceTargetProps) {
  let keys = gpuUnfit.get(of);
  if (!keys) gpuUnfit.set(of, (keys = new Set()));
  keys.add(getUnfitKey(props, box));
}

/**
 * Whether a blob surface target of `count` elements is extracted on the GPU (`tryUseGpu`, where the compute kernels
 * are, its shape within their degree): small ones too, drawn and picked with the others; not one of `of` (in `box`) past
 * its limits: in levels at every grid (a finer one past them is made coarser, `createBlobSurfaceTargetTextureMesh`),
 * else at its own. Told before any of it is made: the copies of one on the CPU are drawn by its far octahedron till
 * its surface is
 */
export function blobSurfaceTargetUseGpu(
  props: BlobSurfaceTargetProps,
  graphics: GraphicsContext | undefined,
  count: number,
  of: object,
  box: Box3D,
) {
  const { tryUseGpu = false, blobShape } = props;
  if (!tryUseGpu || count === 0 || gpuUnfit.get(of)?.has(getUnfitKey(props, box))) return false;
  if (getBlobSurfacePropsGpuFallbackReason({ tryUseGpu, blobShape }, graphics)) return false;
  const resolution = getGrid(box, props);
  const fit = getBlobSurfaceGpuResolution(graphics!.compute!, box, count, props, resolution);
  return isInLevels(props) ? fit !== undefined : fit === resolution;
}

/** Whether `props` are of a surface in levels, or of one of its levels (`getSurfaceTargetGpuLevels`) */
const isInLevels = ({ lodTolerance, lodFinest }: BlobSurfaceTargetProps) => lodTolerance > 0 || lodFinest !== undefined;

/**
 * The blob surface of `atoms` (a target's elements, within `sphere`) extracted on the GPU into the vertex arena, at the
 * grid of `props` alone: a level's drawn over its range (`lodRange`), at a coarser grid where its own is past the GPU's
 * limits (what draws the levels draws surfaces of the arena alone, no mesh of the CPU's). Rejected past them
 * (`BlobSurfaceGpuLimitError`)
 */
export async function createBlobSurfaceTargetTextureMesh(
  ctx: VisualContext,
  atoms: BlobSurfaceAtoms | PackedBlobSurfaceAtoms,
  sphere: Sphere3D,
  props: BlobSurfaceTargetProps,
  existing?: TextureMesh,
): Promise<TextureMesh> {
  if (!ctx.graphics) throw new Error('expected compute kernels to extract a blob surface target');
  const resolution = getGrid(atoms.box, props);
  const { graphics } = ctx;
  const make = (r: number) =>
    createAtomsBlobSurfaceTextureMesh(graphics, atoms, sphere, props, r, atoms.count, {
      textureMesh: existing,
      batched: true,
      beside: props.lodArena?.(),
    });
  if (!isInLevels(props)) return make(resolution);
  const { box, count, maxRadius } = atoms;
  let grid = getBlobSurfaceGpuResolution(graphics.compute!, box, count, props, resolution, maxRadius) ?? resolution;
  for (;;) {
    try {
      return applySurfaceLevel(await make(grid), props, 'blob');
    } catch (e) {
      // its field found larger than its first grid
      if (!(e instanceof BlobSurfaceGpuLimitError) || grid >= BlobMaxResolution) throw e;
      grid = Math.min(2 * grid, BlobMaxResolution);
    }
  }
}

/** As `createBlobSurfaceTargetTextureMesh`, of a structure's elements */
export function createStructureBlobSurfaceTargetTextureMesh(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: BlobSurfaceTargetProps,
  existing?: TextureMesh,
) {
  const { position, boundary, radius } = getStructureConformationAndRadius(
    target,
    getStructureTargetSizeTheme(theme),
    DefaultBlobDensityProps,
  );
  const atoms = getBlobSurfaceAtoms(position, boundary.box, radius);
  return createBlobSurfaceTargetTextureMesh(ctx, atoms, target.boundary.sphere, props, existing);
}

/**
 * The geometry for a blob surface target is a coarse surface of the target's elements, built by
 * fitting a small number of blobs to them and polygonizing their union.
 */
export async function createBlobSurfaceTargetGeometry(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: BlobSurfaceTargetProps,
  existing?: Mesh,
): Promise<Mesh> {
  const surface = await createBlobSurfaceTargetLevel(ctx, target, theme, props, existing);
  return setBlobSurfaceTargetLevels(
    surface,
    props,
    (level) => createBlobSurfaceTargetLevel(ctx, target, theme, level),
    getStructureSurfacePoints(target),
  );
}

/**
 * The grids (Å) of a target's coarser levels, the same for every target whatever its quality and size: their meshes'
 * ranges are then the same, and the targets of a list merge (a merged object is of one set of ranges, `getMergeLodKey`;
 * the quality by a target's size would give each its own ranges). To the blob surface's coarsest grid
 */
export const BlobSurfaceTargetLevelGrids: readonly number[] = [5, 10, 20];

/**
 * `mesh` (a target's blob surface) with its levels of detail (`lodTolerance` above 0): the surface at the grids of
 * `BlobSurfaceTargetLevelGrids` of at least twice its own spacing, `build`'s of the props each is made with
 * (`setTargetSurfaceLevels`)
 */
export function setBlobSurfaceTargetLevels(
  mesh: Mesh,
  props: BlobSurfaceTargetProps,
  build: (props: BlobSurfaceTargetProps) => Promise<Mesh>,
  points?: SurfacePoints,
) {
  const finest = props.adjustResolution ? adjustBlobSurfaceResolution(props.resolution, props) : props.resolution;
  return setTargetSurfaceLevels(
    mesh,
    finest,
    props.lodTolerance,
    BlobSurfaceTargetLevelGrids,
    (grid) => build({ ...props, resolution: grid, adjustResolution: false }),
    Infinity,
    props,
    points,
  );
}

/** A target's blob surface at the grid of `props` alone */
async function createBlobSurfaceTargetLevel(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: BlobSurfaceTargetProps,
  existing?: Mesh,
): Promise<Mesh> {
  const { blobSize, blobMethod, resolution, adjustResolution, blobShape, radiusOffset, smoothness } = props;

  const sizeTheme = getStructureTargetSizeTheme(theme);
  const {
    transform,
    field,
    idField,
    radiusFactor,
    maxAtomRadius,
    resolution: gridResolution,
  } = await computeStructureBlobSurface(target, sizeTheme, {
    ...DefaultBlobDensityProps,
    blobSize,
    blobMethod,
    resolution,
    adjustResolution,
    blobShape,
    radiusOffset,
    smoothness,
  }).runInContext(ctx.runtime);

  const isoLevel = Math.exp(-smoothness) / radiusFactor;
  const surface = await computeMarchingCubesMesh({ isoLevel, scalarField: field, idField }, existing).runAsChild(
    ctx.runtime,
  );

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }

  const sphere = getBlobSurfaceBoundingSphere(Sphere3D(), target.boundary.sphere, maxAtomRadius, props, gridResolution);
  surface.setBoundingSphere(sphere);
  checkBlobSurfaceBoundingSphere(surface.vertexBuffer.ref.value, surface.vertexCount, sphere);

  return surface;
}

/** Whether the blob surface geometry must be rebuilt because relevant props changed. */
export function blobSurfaceTargetGeometryPropsChanged(
  oldProps: BlobSurfaceTargetProps,
  newProps: BlobSurfaceTargetProps,
): boolean {
  return (
    newProps.blobSize !== oldProps.blobSize ||
    newProps.blobMethod.name !== oldProps.blobMethod.name ||
    (newProps.blobMethod.name === 'clustering' &&
      oldProps.blobMethod.name === 'clustering' &&
      newProps.blobMethod.params.iterations !== oldProps.blobMethod.params.iterations) ||
    (newProps.blobMethod.name === 'emeans' &&
      oldProps.blobMethod.name === 'emeans' &&
      newProps.blobMethod.params.epochs !== oldProps.blobMethod.params.epochs) ||
    newProps.resolution !== oldProps.resolution ||
    newProps.adjustResolution !== oldProps.adjustResolution ||
    newProps.blobShape.name !== oldProps.blobShape.name ||
    (newProps.blobShape.name === 'sphericalHarmonics' &&
      oldProps.blobShape.name === 'sphericalHarmonics' &&
      (newProps.blobShape.params.degree !== oldProps.blobShape.params.degree ||
        newProps.blobShape.params.regularization !== oldProps.blobShape.params.regularization)) ||
    newProps.radiusOffset !== oldProps.radiusOffset ||
    newProps.smoothness !== oldProps.smoothness ||
    newProps.lodTolerance !== oldProps.lodTolerance ||
    newProps.lodFade !== oldProps.lodFade ||
    newProps.lodFadeBy !== oldProps.lodFadeBy ||
    (newProps as { lodFarPixels?: number }).lodFarPixels !== (oldProps as { lodFarPixels?: number }).lodFarPixels ||
    newProps.lodRange?.[0] !== oldProps.lodRange?.[0] ||
    newProps.lodRange?.[1] !== oldProps.lodRange?.[1] ||
    newProps.lodFinest !== oldProps.lodFinest ||
    !!newProps.tryUseGpu !== !!oldProps.tryUseGpu
  );
}
