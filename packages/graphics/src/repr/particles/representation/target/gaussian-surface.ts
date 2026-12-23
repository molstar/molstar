/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { LodFadeBy } from '@molstar/graphics/gl/lod-pixels';
import type { VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { PackedAtoms, PackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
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
import {
  getAtomSurface,
  getAtomSurfaceFit,
  getStructureSurfaceMaxGrid,
  setTargetSurfaceLevels,
} from './surface-levels.js';
import { getStructureSurfacePoints } from './surface-points.js';
import { applySurfaceLevel } from '../../../structure/visual/util/surface-levels.js';

/** The subset of representation props needed to build a Gaussian surface target geometry. */
export interface GaussianSurfaceTargetProps {
  resolution: number;
  radiusOffset: number;
  smoothness: number;
  /** the pixels a coarser level of the surface is off it at most where drawn; 0: no levels */
  lodTolerance: number;
  /** the band before a coarser level's start (its share) and where its share is taken (`LodLevelsValue.fadeBy`) */
  lodFade?: number;
  lodFadeBy?: LodFadeBy;
  /** extracted on the GPU where it can be (`gaussianSurfaceTargetUseGpu`): a level a surface of its own */
  tryUseGpu?: boolean;
  /** the MiB of the finer levels of the surfaces extracted on the GPU kept (0: all) */
  lodMemory?: number;
  /** a level's of a surface extracted on the GPU: the Å a pixel covers it is drawn from and to */
  lodRange?: readonly [min: number, max: number, level?: number];
  /** a coarser level's of a surface extracted on the GPU: the finest level's grid (Å), its offset's (`getSurfaceLevelPropsOffset`) */
  lodFinest?: number;
  /** a coarser level's: what its atoms' radii are offset by besides (Å), so that its grid holds them (`getAtomSurfaceFit`) */
  lodRadiusOffset?: number;
  /** the vertex arena a level's surface is first made in: its target's others' (`resident-levels.ts`) */
  lodArena?: () => VertexArena | undefined;
  /** where a level's target's packed atoms are kept on the GPU (`resident-levels.ts`) */
  lodAtoms?: PackedAtomStore;
  /** the first of the grids its list has a level of (`getSurfaceTargetGpuFirst`) */
  lodFirst?: number;
  quality?: string;
}

/** What the atoms' radii of the surface of `props` are offset by (Å): the props' own, and its level's */
export function getGaussianSurfaceTargetOffset(props: GaussianSurfaceTargetProps) {
  return props.radiusOffset + (props.lodRadiusOffset ?? 0);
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
  const points = getStructureSurfacePoints(target);
  const fit = getAtomSurfaceFit(points, getStructureSurfaceMaxGrid(target), getAtomSurface('gaussian', theme, props));
  return setTargetSurfaceLevels(
    surface,
    resolution,
    props.lodTolerance,
    GaussianSurfaceTargetLevelGrids,
    async (grid) => {
      const level = { ...props, resolution: grid, lodRadiusOffset: fit.getOffset(grid) };
      return (await createGaussianSurfaceTargetLevel(ctx, target, theme, level)).surface;
    },
    fit.maxGrid,
    props,
    points,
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
  const { smoothness } = props;
  const radiusOffset = getGaussianSurfaceTargetOffset(props);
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
  const { smoothness } = props;
  const radiusOffset = getGaussianSurfaceTargetOffset(props);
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
  getPosition: () => PositionData,
  box: Box3D,
  sphere: Sphere3D,
  radius: (index: number) => number,
  count: number,
  props: GaussianSurfaceTargetProps,
  existing?: TextureMesh,
  packed?: { readonly atoms: PackedAtoms; readonly maxRadius: number },
): Promise<TextureMesh> {
  const { resolution, smoothness } = props;
  const radiusOffset = getGaussianSurfaceTargetOffset(props);
  // its bounds out by its atoms' spheres and their offset, as a structure's (`sphere` of their centers)
  let maxRadius = packed ? packed.maxRadius - radiusOffset : 0;
  if (!packed) for (let i = 0; i < count; ++i) maxRadius = Math.max(maxRadius, radius(i));
  const reach = maxRadius + radiusOffset * (1 + Math.exp(-smoothness));
  const surface = createPositionGaussianSurfaceTextureMesh(
    ctx.graphics,
    getPosition,
    box,
    Sphere3D.expand(Sphere3D(), sphere, Math.max(0, reach)),
    radius,
    count,
    { ...DefaultGaussianDensityProps, resolution, radiusOffset, smoothness, lodFinest: props.lodFinest },
    existing,
    props.lodArena,
    packed && { ...packed, store: props.lodAtoms },
  );
  if (!surface) throw new Error('expected compute kernels to extract a Gaussian surface target');
  return surface.then((mesh) => applySurfaceLevel(mesh, props, 'gaussian'));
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
    () => position,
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
    newProps.lodFade !== oldProps.lodFade ||
    newProps.lodFadeBy !== oldProps.lodFadeBy ||
    (newProps as { lodFarPixels?: number }).lodFarPixels !== (oldProps as { lodFarPixels?: number }).lodFarPixels ||
    newProps.lodRange?.[0] !== oldProps.lodRange?.[0] ||
    newProps.lodRange?.[1] !== oldProps.lodRange?.[1] ||
    newProps.lodFinest !== oldProps.lodFinest ||
    newProps.lodRadiusOffset !== oldProps.lodRadiusOffset ||
    !!newProps.tryUseGpu !== !!oldProps.tryUseGpu
  );
}
