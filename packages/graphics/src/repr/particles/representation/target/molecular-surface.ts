/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { LodFadeBy } from '@molstar/graphics/gl/lod-pixels';
import type { VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { PackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { MolecularSurfaceData } from '@molstar/core/math/geometry/molecular-surface';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { Structure } from '@molstar/model/model/structure';
import { CommonSurfaceParams } from '../../../structure/visual/util/common.js';
import {
  computeStructureMolecularSurface,
  getStructureMolecularSurfaceComputeInput,
  type MolecularSurfaceComputeInput,
} from '../../../structure/visual/util/molecular-surface.js';
import {
  createPositionMolecularSurfaceTextureMesh,
  isMolecularSurfaceComputeSupported,
} from '../../../structure/visual/molecular-surface-mesh.js';
import { applySurfaceLevel } from '../../../structure/visual/util/surface-levels.js';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { VisualContext } from '../../../visual.js';
import { GaussianSurfaceTargetGpuLevelGrids } from './surface-gpu-levels.js';
import { getStructureTargetSizeTheme } from './structure.js';
import {
  getAtomSurface,
  getAtomSurfaceFit,
  getStructureSurfaceMaxGrid,
  setTargetSurfaceLevels,
} from './surface-levels.js';
import { getStructureSurfacePoints } from './surface-points.js';

/** The subset of representation props needed to build a molecular surface target geometry. */
export interface MolecularSurfaceTargetProps {
  resolution: number;
  probeRadius: number;
  /** the pixels a coarser level of the surface is off it at most where drawn; 0: no levels */
  lodTolerance: number;
  /** the band before a coarser level's start (its share) and where its share is taken (`LodLevelsValue.fadeBy`) */
  lodFade?: number;
  lodFadeBy?: LodFadeBy;
  /** extracted on the GPU where it can be (`molecularSurfaceTargetUseGpu`): a level a surface of its own */
  tryUseGpu?: boolean;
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
  quality?: string;
}

/**
 * The grids (Å) of a target's coarser levels, the same for every target (`setTargetSurfaceLevels`): a level a grid
 * does not hold the target's surface at any more is left out there (a probe's surface thins out before a Gaussian's)
 */
export const MolecularSurfaceTargetLevelGrids: readonly number[] = [2, 4, 8];

const DefaultSurfaceProps = PD.getDefaultValues(CommonSurfaceParams);

/**
 * The targets the GPU could not draw a molecular surface of (its band beyond a storage buffer), by what they are of (a
 * structure, sites), probe and grid: a level's at a coarser grid then (`getMolecularSurfaceTargetCoarser`), else the
 * CPU's mesh for them from then on (`molecularSurfaceTargetUseGpu`)
 */
const gpuUnfit = new WeakMap<object, Set<string>>();
const getUnfitKey = (probeRadius: number, resolution: number) => `${probeRadius} ${resolution}`;

/** The coarsest grid (Å) of a level past the GPU's limits at its own */
const CoarsestGrid = GaussianSurfaceTargetGpuLevelGrids[GaussianSurfaceTargetGpuLevelGrids.length - 1];

/**
 * The props of a level (`getSurfaceTargetGpuLevels`) at the next coarser grid, where its own is past the GPU's limits:
 * what draws the levels draws surfaces of the arena alone, no mesh of the CPU's; none: not a level, or the coarsest
 */
export function getMolecularSurfaceTargetCoarser(props: MolecularSurfaceTargetProps) {
  if (props.lodFinest === undefined || props.resolution >= CoarsestGrid) return undefined;
  return { ...props, resolution: Math.min(2 * props.resolution, CoarsestGrid) };
}

/**
 * Whether the GPU could not draw the molecular surface of `of` (a target's structure or sites) at the probe and grid of
 * `props`
 */
export function isMolecularSurfaceTargetGpuUnfit(of: object, props: MolecularSurfaceTargetProps) {
  return !!gpuUnfit.get(of)?.has(getUnfitKey(props.probeRadius, props.resolution));
}

/** Whether `props` are of a surface in levels, or of one of its levels */
const isInLevels = ({ lodTolerance, lodFinest }: MolecularSurfaceTargetProps) =>
  lodTolerance > 0 || lodFinest !== undefined;

function setGpuUnfit(of: object, props: MolecularSurfaceTargetProps) {
  let probes = gpuUnfit.get(of);
  if (!probes) gpuUnfit.set(of, (probes = new Set()));
  probes.add(getUnfitKey(props.probeRadius, props.resolution));
}

/**
 * Whether a molecular surface target of `count` elements is extracted on the GPU (`tryUseGpu`, where the compute
 * kernels are): single ones too, an ion of millions of copies, drawn and picked with the others; not one of `of` the GPU
 * could not draw (in levels: at any grid)
 */
export function molecularSurfaceTargetUseGpu(
  props: MolecularSurfaceTargetProps,
  graphics: GraphicsContext | undefined,
  count: number,
  of?: object,
) {
  return (
    !!props.tryUseGpu &&
    count > 0 &&
    !!graphics &&
    isMolecularSurfaceComputeSupported(graphics) &&
    !(of && isMolecularSurfaceTargetGpuUnfit(of, isInLevels(props) ? { ...props, resolution: CoarsestGrid } : props))
  );
}

/**
 * The molecular surface of `input` (a target's elements, within `sphere`) extracted on the GPU into the vertex arena,
 * at the grid of `props` alone: a level's drawn over its range (`lodRange`). `cpuField` the field where the GPU can't
 * compute it; where it can't draw it, an empty surface and `of` (the target's structure or sites) marked
 * (`isMolecularSurfaceTargetGpuUnfit`)
 */
export function createMolecularSurfaceTargetTextureMesh(
  ctx: VisualContext,
  input: MolecularSurfaceComputeInput,
  sphere: Sphere3D,
  count: number,
  of: object,
  cpuField: (own: boolean) => Promise<MolecularSurfaceData>,
  props: MolecularSurfaceTargetProps,
  existing?: TextureMesh,
): Promise<TextureMesh> {
  const surface = createPositionMolecularSurfaceTextureMesh(
    ctx.graphics,
    input,
    {
      ...DefaultSurfaceProps,
      probeRadius: props.probeRadius,
      resolution: props.resolution,
      floodfill: 'off',
      tryUseGpu: true,
      lodFinest: props.lodFinest,
    },
    sphere,
    count,
    cpuField,
    existing,
    () => setGpuUnfit(of, props),
    props.lodArena,
  );
  if (!surface) throw new Error('expected compute kernels to extract a molecular surface target');
  return surface.then((mesh) => applySurfaceLevel(mesh, props, 'molecular'));
}

/** As `createMolecularSurfaceTargetTextureMesh`, of a structure's elements */
export function createStructureMolecularSurfaceTargetTextureMesh(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: MolecularSurfaceTargetProps,
  existing?: TextureMesh,
) {
  const size = getStructureTargetSizeTheme(theme, props.lodRadiusOffset);
  const surfaceProps = { ...DefaultSurfaceProps, probeRadius: props.probeRadius, resolution: props.resolution };
  return createMolecularSurfaceTargetTextureMesh(
    ctx,
    getStructureMolecularSurfaceComputeInput(target, size, surfaceProps),
    target.boundary.sphere,
    target.elementCount,
    target,
    (own) => {
      const task = computeStructureMolecularSurface(target, size, surfaceProps, { bricks: true });
      return own ? task.run() : task.runInContext(ctx.runtime);
    },
    props,
    existing,
  );
}

/** A structure target's molecular surface: extracted on the GPU (`gpu`), else the mesh of its levels */
export function createStructureMolecularSurfaceTarget(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: MolecularSurfaceTargetProps,
  gpu: boolean,
  existing?: Mesh | TextureMesh,
): Promise<Mesh | TextureMesh> {
  return gpu
    ? createStructureMolecularSurfaceTargetTextureMesh(
        ctx,
        target,
        theme,
        props,
        existing?.kind === 'texture-mesh' ? existing : undefined,
      )
    : createMolecularSurfaceTargetGeometry(ctx, target, theme, props, existing?.kind === 'mesh' ? existing : undefined);
}

/**
 * The geometry for a molecular surface target: the molecular surface of all the target's elements as one mesh (on the
 * CPU: a target's geometry is a mesh its instances share), with its levels of detail
 */
export async function createMolecularSurfaceTargetGeometry(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: MolecularSurfaceTargetProps,
  existing?: Mesh,
): Promise<Mesh> {
  const points = getStructureSurfacePoints(target);
  const fit = getAtomSurfaceFit(points, getStructureSurfaceMaxGrid(target), getAtomSurface('molecular', theme));
  const level = async (resolution: number, offset = 0, mesh?: Mesh) => {
    const data = await computeStructureMolecularSurface(
      target,
      getStructureTargetSizeTheme(theme, offset),
      { ...DefaultSurfaceProps, probeRadius: props.probeRadius, resolution },
      { bricks: true },
    ).runInContext(ctx.runtime);
    return createMolecularSurfaceTargetLevel(ctx, data, target.boundary.sphere, props.probeRadius, mesh);
  };
  const { surface, resolution } = await level(props.resolution, props.lodRadiusOffset, existing);
  return setTargetSurfaceLevels(
    surface,
    resolution,
    props.lodTolerance,
    MolecularSurfaceTargetLevelGrids,
    async (grid) => (await level(grid, fit.getOffset(grid))).surface,
    fit.maxGrid,
    props,
    points,
  );
}

/** The surface of a target's molecular surface `data` (its elements within `sphere`), and the grid it is at */
export async function createMolecularSurfaceTargetLevel(
  ctx: VisualContext,
  data: MolecularSurfaceData,
  sphere: Sphere3D,
  probeRadius: number,
  existing?: Mesh,
) {
  const { transform, field, idField, resolution, maxRadius, bricks } = data;
  const surface = await computeMarchingCubesMesh(
    { isoLevel: probeRadius, scalarField: field, idField, bricks },
    existing,
  ).runAsChild(ctx.runtime);

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }
  surface.setBoundingSphere(Sphere3D.expand(Sphere3D(), sphere, maxRadius));
  return { surface, resolution };
}

/** Whether the molecular surface geometry must be rebuilt because relevant props changed. */
export function molecularSurfaceTargetGeometryPropsChanged(
  oldProps: MolecularSurfaceTargetProps,
  newProps: MolecularSurfaceTargetProps,
): boolean {
  return (
    newProps.resolution !== oldProps.resolution ||
    newProps.probeRadius !== oldProps.probeRadius ||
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
