/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type Box3D, Sphere3D } from '@molstar/core/math/geometry';
import type { PositionData } from '@molstar/core/math/geometry/common';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  createPositionGaussianSurfaceTextureMesh,
  isGaussianSurfaceComputeSupported,
} from '../../../structure/visual/gaussian-surface-mesh.js';
import { getStructureConformationAndRadius } from '../../../structure/visual/util/common.js';
import type { GaussianDensityData } from '@molstar/core/math/geometry/gaussian-density';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { Structure } from '@molstar/model/model/structure';
import {
  computeStructureGaussianDensity,
  DefaultGaussianDensityProps,
} from '../../../structure/visual/util/gaussian.js';
import type { VisualContext } from '../../../visual.js';
import { getStructureTargetSizeTheme } from './structure.js';
import { getStructureSurfaceMaxGrid, setTargetSurfaceLevels } from './surface-levels.js';
import { applySurfaceLevel, SurfaceLevelError } from '../../../structure/visual/util/surface-levels.js';

/** The subset of representation props needed to build a Gaussian surface target geometry. */
export interface GaussianSurfaceTargetProps {
  resolution: number;
  radiusOffset: number;
  smoothness: number;
  /** the pixels a coarser level of the surface is off it at most where drawn; 0: no levels */
  lodTolerance: number;
  /** extracted on the GPU where it can be (`gaussianSurfaceTargetUseGpu`): a level a surface of its own */
  tryUseGpu?: boolean;
  /** the MiB of the finer levels of the surfaces extracted on the GPU kept (0: all) */
  lodMemory?: number;
  /** a level's of a surface extracted on the GPU: the Å a pixel covers it is drawn from and to */
  lodRange?: readonly [min: number, max: number];
  quality?: string;
}

/** What the levels of a target's surface extracted on the GPU read of its props: a Gaussian's, a molecular one's */
export interface SurfaceTargetGpuLevelProps {
  resolution: number;
  lodTolerance: number;
  tryUseGpu?: boolean;
  quality?: string;
}

/**
 * The grids (Å) of the levels of a target's surface extracted on the GPU, the finest first, the same for every target
 * (a level's merge): the coarsest of every target, a finer one of the targets a view draws a copy of within its
 * distances, made as it does (`ParticleTargetRepresentation`). So the finest is what the targets near a view afford,
 * whatever the model's size
 */
export const GaussianSurfaceTargetGpuLevelGrids: readonly number[] = [1, 2, 4, 8];
/**
 * The finest grid (Å) with the quality by a target's size (`auto`): a level finer is four times the triangles of the
 * copies at a view (a surface in the vertex arena shares no vertices), for a difference seen only with a copy filling
 * the view
 */
export const GaussianSurfaceTargetGpuAutoGrid = 2;

/**
 * The props of the levels of a target's surface extracted on the GPU (`GaussianSurfaceTargetGpuLevelGrids`), each
 * with its grid and the range it is drawn over (as `getSurfaceLevels`); none without a tolerance
 */
export function getGaussianSurfaceTargetGpuLevels<P extends SurfaceTargetGpuLevelProps>(props: P): P[] | undefined {
  if (!(props.lodTolerance > 0) || !props.tryUseGpu) return;
  const grids = GaussianSurfaceTargetGpuLevelGrids;
  const boundary = (j: number) => (SurfaceLevelError * grids[j]) / props.lodTolerance;
  return grids.map((resolution, j) => ({
    ...props,
    resolution,
    lodRange: [j === 0 ? 0 : boundary(j), j === grids.length - 1 ? Infinity : boundary(j + 1)] as const,
  }));
}

/**
 * The finest level a target's surface is made at: the first of its quality's grid or coarser; with the quality by
 * the target's size (`auto`) of `GaussianSurfaceTargetGpuAutoGrid`, whatever the target's size (made for the targets
 * a view is near alone)
 */
export function getGaussianSurfaceTargetGpuFinest(props: SurfaceTargetGpuLevelProps) {
  const grids = GaussianSurfaceTargetGpuLevelGrids;
  const grid = props.quality === 'auto' ? GaussianSurfaceTargetGpuAutoGrid : props.resolution;
  let finest = 0;
  while (finest < grids.length - 1 && grids[finest] < grid * 0.999) finest++;
  return finest;
}

/**
 * The grids (Å) of a target's coarser levels, the same for every target (`setTargetSurfaceLevels`): to the coarsest
 * grid a Gaussian surface of atoms still is one at
 */
export const GaussianSurfaceTargetLevelGrids: readonly number[] = [2, 4, 8];

/**
 * The geometry for a Gaussian surface target: the Gaussian surface of all the target's elements as one mesh (on the
 * CPU: a target's geometry is a mesh its instances share), with its levels of detail
 */
export async function createGaussianSurfaceTargetGeometry(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: GaussianSurfaceTargetProps,
  existing?: Mesh,
): Promise<Mesh> {
  const { surface, resolution } = await createGaussianSurfaceTargetLevel(ctx, target, theme, props, existing);
  return setTargetSurfaceLevels(
    surface,
    resolution,
    props.lodTolerance,
    GaussianSurfaceTargetLevelGrids,
    async (grid) =>
      (await createGaussianSurfaceTargetLevel(ctx, target, theme, { ...props, resolution: grid })).surface,
    getStructureSurfaceMaxGrid(target),
  );
}

/** A target's Gaussian surface at the grid of `props` alone, and the grid it was made at (coarser for a large box) */
async function createGaussianSurfaceTargetLevel(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: GaussianSurfaceTargetProps,
  existing?: Mesh,
) {
  const { radiusOffset, smoothness } = props;
  // every element of the target, as it is (`ElementProps` of the sphere targets)
  const density = await computeStructureGaussianDensity(target, getStructureTargetSizeTheme(theme), {
    ...DefaultGaussianDensityProps,
    resolution: props.resolution,
    radiusOffset,
    smoothness,
  }).runInContext(ctx.runtime);
  return createGaussianDensitySurface(ctx, density, target.boundary.sphere, props, existing);
}

/** The surface of a target's Gaussian `density` (its elements within `sphere`), and the grid it is at */
export async function createGaussianDensitySurface(
  ctx: VisualContext,
  density: GaussianDensityData,
  sphere: Sphere3D,
  props: GaussianSurfaceTargetProps,
  existing?: Mesh,
) {
  const { radiusOffset, smoothness } = props;
  const { transform, field, idField, radiusFactor, resolution, maxRadius } = density;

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

  const extraRadius = radiusOffset * (1 + Math.exp(-smoothness));
  surface.setBoundingSphere(Sphere3D.expand(Sphere3D(), sphere, maxRadius + extraRadius));
  return { surface, resolution };
}

/** Whether a Gaussian surface target is extracted on the GPU (`tryUseGpu`, where the compute kernels are) */
export function gaussianSurfaceTargetUseGpu(props: GaussianSurfaceTargetProps, graphics: GraphicsContext | undefined) {
  return !!props.tryUseGpu && isGaussianSurfaceComputeSupported(graphics);
}

/**
 * The Gaussian surface of `position`s (a target's elements, within `box` and `sphere`) extracted on the GPU into the
 * vertex arena, at the grid of `props` alone: a level's drawn over its range (`lodRange`)
 */
export function createGaussianSurfaceTargetTextureMesh(
  ctx: VisualContext,
  position: PositionData,
  box: Box3D,
  sphere: Sphere3D,
  radius: (index: number) => number,
  count: number,
  props: GaussianSurfaceTargetProps,
  existing?: TextureMesh,
): Promise<TextureMesh> {
  const { resolution, radiusOffset, smoothness } = props;
  const surface = createPositionGaussianSurfaceTextureMesh(
    ctx.graphics,
    position,
    box,
    sphere,
    radius,
    count,
    { ...DefaultGaussianDensityProps, resolution, radiusOffset, smoothness },
    existing,
  );
  if (!surface) throw new Error('expected compute kernels to extract a Gaussian surface target');
  return surface.then((mesh) => applySurfaceLevel(mesh, props));
}

/** As `createGaussianSurfaceTargetTextureMesh`, of a structure's elements */
export function createStructureGaussianSurfaceTargetTextureMesh(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: GaussianSurfaceTargetProps,
  existing?: TextureMesh,
) {
  const { position, boundary, radius } = getStructureConformationAndRadius(
    target,
    getStructureTargetSizeTheme(theme),
    DefaultGaussianDensityProps,
  );
  const { box, sphere } = boundary;
  return createGaussianSurfaceTargetTextureMesh(
    ctx,
    position,
    box,
    sphere,
    radius,
    target.elementCount,
    props,
    existing,
  );
}

/** Whether the Gaussian surface geometry must be rebuilt because relevant props changed. */
export function gaussianSurfaceTargetGeometryPropsChanged(
  oldProps: GaussianSurfaceTargetProps,
  newProps: GaussianSurfaceTargetProps,
): boolean {
  return (
    newProps.resolution !== oldProps.resolution ||
    newProps.radiusOffset !== oldProps.radiusOffset ||
    newProps.smoothness !== oldProps.smoothness ||
    newProps.lodTolerance !== oldProps.lodTolerance ||
    newProps.lodRange?.[0] !== oldProps.lodRange?.[0] ||
    newProps.lodRange?.[1] !== oldProps.lodRange?.[1] ||
    !!newProps.tryUseGpu !== !!oldProps.tryUseGpu
  );
}
