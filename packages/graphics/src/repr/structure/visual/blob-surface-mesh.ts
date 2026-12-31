/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  UnitsMeshParams,
  UnitsTextureMeshParams,
  UnitsTextureMeshVisual,
  type UnitsVisual,
  UnitsMeshVisual,
} from '../units-visual.js';
import {
  type ComplexVisual,
  ComplexMeshParams,
  ComplexMeshVisual,
  ComplexTextureMeshParams,
  ComplexTextureMeshVisual,
} from '../complex-visual.js';
import type { VisualContext } from '../../visual.js';
import type { Unit, Structure } from '@molstar/model/model/structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import {
  ElementIterator,
  getElementLoci,
  eachElement,
  getSerialElementLoci,
  eachSerialElement,
} from './util/element.js';
import type { VisualUpdateState } from '../../util.js';
import {
  BlobMaxResolution,
  BlobDensityParams,
  type BlobDensityProps,
  computeUnitBlobSurface,
  computeStructureBlobSurface,
  getBlobClusterIterations,
  getBlobSurfaceResolution,
  shouldUpdateBlobGeometry,
  checkBlobSurfaceBoundingSphere,
  getBlobSurfaceBoundingSphere,
} from './util/blob-surface.js';
import { getStructureConformationAndRadius, getUnitConformationAndRadius, type StructureGroup } from './util/common.js';
import {
  type BlobSurfaceAtoms,
  type BlobSurfaceMeta,
  type BlobSurfaceGpuProps,
  BlobSurfaceGpuLimitError,
  computeArenaBlobSurface,
  estimateBlobSurfaceVertexCount,
  getBlobSurfaceAtoms,
  getBlobSurfaceGpuGridFit,
  isBlobSurfaceGpuSupported,
  type PackedBlobSurfaceAtoms,
} from './util/blob-surface-gpu.js';
import { isComputeIsosurfaceSupported } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import { getBlobShMaxDegree } from '@molstar/graphics/gl/compute/blob-surface';
import type { VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { logGpuFallback } from '../../util.js';
import { selectVisual } from '../../visual-factory.js';
import { isBatchedSurfaceScale } from './util/batch-requests.js';
import { SizeTheme } from '@molstar/graphics/theme/size';
import type { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import { Sphere3D } from '@molstar/core/math/geometry';
import { ValueCell } from '@molstar/core/util/value-cell';
import { getSurfaceSignatureDefines } from '@molstar/graphics/repr/signatures';
import {
  applySurfaceLevel,
  getSurfaceLevels,
  isSurfaceLevelChanged,
  SurfaceLevels,
  SurfaceLevelsParams,
} from './util/surface-levels.js';
import type { UnitsLevels } from '../units-levels-representation.js';
import { getBlobSurfaceLevelResolutions } from './util/blob-surface-levels.js';

const SharedParams = {
  ...BlobDensityParams,
  ...SurfaceLevelsParams,
  tryUseGpu: PD.Boolean(true, {
    description: 'Compute the surface on the GPU where supported (ellipsoids, spherical harmonics up to degree 6)',
  }),
};

export const BlobSurfaceMeshParams = {
  ...UnitsMeshParams,
  ...UnitsTextureMeshParams,
  ...SharedParams,
};
export type BlobSurfaceMeshParams = typeof BlobSurfaceMeshParams;

export const StructureBlobSurfaceMeshParams = {
  ...ComplexMeshParams,
  ...ComplexTextureMeshParams,
  ...SharedParams,
};
export type StructureBlobSurfaceMeshParams = typeof StructureBlobSurfaceMeshParams;

//

async function createBlobSurfaceMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: PD.Values<BlobSurfaceMeshParams>,
  mesh?: Mesh,
): Promise<Mesh> {
  const { smoothness } = props;
  const {
    transform,
    field,
    idField,
    radiusFactor,
    maxAtomRadius,
    resolution: gridResolution,
  } = await computeUnitBlobSurface(structure, unit, theme.size, props).runInContext(ctx.runtime);

  const isoLevel = Math.exp(-smoothness) / radiusFactor;
  const surface = await computeMarchingCubesMesh({ isoLevel, scalarField: field, idField }, mesh).runAsChild(
    ctx.runtime,
  );

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }

  const sphere = getBlobSurfaceBoundingSphere(Sphere3D(), unit.boundary.sphere, maxAtomRadius, props, gridResolution);
  surface.setBoundingSphere(sphere);
  checkBlobSurfaceBoundingSphere(surface.vertexBuffer.ref.value, surface.vertexCount, sphere);

  // with the range it is drawn over where it is a level of detail (`BlobSurfaceLevels`)
  return applySurfaceLevel(surface, props, 'blob');
}

export function BlobSurfaceMeshVisual(materialId: number): UnitsVisual<BlobSurfaceMeshParams> {
  return UnitsMeshVisual<BlobSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(BlobSurfaceMeshParams),
      signatureDefines: getSurfaceSignatureDefines,
      createGeometry: createBlobSurfaceMesh,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<BlobSurfaceMeshParams>,
        currentProps: PD.Values<BlobSurfaceMeshParams>,
      ) => {
        state.createGeometry =
          shouldUpdateBlobGeometry(newProps, currentProps) || isSurfaceLevelChanged(newProps, currentProps);
      },
    },
    materialId,
  );
}

//

async function createStructureBlobSurfaceMesh(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: PD.Values<StructureBlobSurfaceMeshParams>,
  mesh?: Mesh,
): Promise<Mesh> {
  const { smoothness } = props;
  const {
    transform,
    field,
    idField,
    radiusFactor,
    maxAtomRadius,
    resolution: gridResolution,
  } = await computeStructureBlobSurface(structure, theme.size, props).runInContext(ctx.runtime);

  const isoLevel = Math.exp(-smoothness) / radiusFactor;
  const surface = await computeMarchingCubesMesh({ isoLevel, scalarField: field, idField }, mesh).runAsChild(
    ctx.runtime,
  );

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }

  const sphere = getBlobSurfaceBoundingSphere(
    Sphere3D(),
    structure.boundary.sphere,
    maxAtomRadius,
    props,
    gridResolution,
  );
  surface.setBoundingSphere(sphere);
  checkBlobSurfaceBoundingSphere(surface.vertexBuffer.ref.value, surface.vertexCount, sphere);

  return surface;
}

export function StructureBlobSurfaceMeshVisual(materialId: number): ComplexVisual<StructureBlobSurfaceMeshParams> {
  return ComplexMeshVisual<StructureBlobSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(StructureBlobSurfaceMeshParams),
      signatureDefines: getSurfaceSignatureDefines,
      createGeometry: createStructureBlobSurfaceMesh,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<StructureBlobSurfaceMeshParams>,
        currentProps: PD.Values<StructureBlobSurfaceMeshParams>,
      ) => {
        state.createGeometry = shouldUpdateBlobGeometry(newProps, currentProps);
      },
    },
    materialId,
  );
}

//

/**
 * The structure's blob surface on the GPU (`computeArenaBlobSurface`): the shape, the grid, the passes and the
 * resolution as the CPU's (`computeStructureBlobSurface`)
 */
export async function createStructureBlobSurfaceTextureMesh(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: PD.Values<StructureBlobSurfaceMeshParams>,
  textureMesh?: TextureMesh,
): Promise<TextureMesh> {
  const graphics = ctx.graphics;
  if (!graphics?.compute) throw new Error('compute kernels required to create a blob surface on the GPU');
  const gathered = getBlobAtoms(structure, undefined, theme.size, props, textureMesh);
  const surface = await computeGathered(graphics, gathered, props, structure.elementCount, textureMesh, false);
  (surface.meta as BlobSurfaceMeta).blobAtoms = gathered;
  return surface;
}

/**
 * The unit's blob surface on the GPU (`computeArenaBlobSurface`), batched with the other units' of the open batch
 * (joined before the first await): as the CPU's (`computeUnitBlobSurface`)
 */
export function createBlobSurfaceTextureMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: PD.Values<BlobSurfaceMeshParams>,
  textureMesh?: TextureMesh,
): Promise<TextureMesh> {
  const graphics = ctx.graphics;
  if (!graphics?.compute) throw new Error('compute kernels required to create a blob surface on the GPU');
  const gathered = getBlobAtoms(structure, unit, theme.size, props, textureMesh);
  return computeGathered(graphics, gathered, props, unit.elements.length, textureMesh, true).then((surface) => {
    (surface.meta as BlobSurfaceMeta).blobAtoms = gathered;
    return applySurfaceLevel(surface, props, 'blob');
  });
}

/** a level's grid made as it is: adjusted by the levels (`getBlobSurfaceLevelResolutions`) */
const LevelGridProps = { adjustResolution: false };

/** A blob surface's levels of detail (`SurfaceLevels`), its grids by the blobs' size */
export const BlobSurfaceLevels: UnitsLevels<any> = {
  ...SurfaceLevels,
  getLevels: (props: PD.Values<BlobSurfaceMeshParams>, data?: Structure) =>
    getSurfaceLevels(props, data, getBlobSurfaceLevelResolutions, LevelGridProps),
};

/** What a blob surface on the GPU reads of the props, but its grid's */
type BlobSurfaceShapeProps = Pick<
  BlobDensityProps,
  'blobSize' | 'blobMethod' | 'blobShape' | 'radiusOffset' | 'smoothness'
> & { readonly lodCoarsest?: number };

/** What the GPU computes of the props: the CPU's passes, at `resolution` */
function getGpuProps(props: BlobSurfaceShapeProps, resolution: number): BlobSurfaceGpuProps {
  return {
    blobSize: props.blobSize,
    method: props.blobMethod.name,
    iterations: getBlobClusterIterations(props),
    radiusOffset: props.radiusOffset,
    smoothness: props.smoothness,
    resolution,
    sh: props.blobShape.name === 'sphericalHarmonics' ? props.blobShape.params : undefined,
  };
}

/** The surface of gathered atoms (`computeArenaBlobSurface`): the CPU's resolution and passes */
function computeGathered(
  graphics: NonNullable<VisualContext['graphics']>,
  gathered: GatheredBlobAtoms,
  props: BlobDensityProps,
  groupCount: number,
  textureMesh: TextureMesh | undefined,
  batched: boolean,
) {
  const resolution = getBlobSurfaceResolution(gathered.box, props);
  const { unit, structure, atoms } = gathered;
  const target = unit ?? structure;
  return createAtomsBlobSurfaceTextureMesh(graphics, atoms, target.boundary.sphere, props, resolution, groupCount, {
    textureMesh,
    batched,
  }).catch((e) => {
    // its representation recreates the visual as the CPU's (`selectVisual`)
    if (e instanceof BlobSurfaceGpuLimitError) setBlobGpuUnfit(target, props);
    throw e;
  });
}

/**
 * The surface of `atoms` (within `boundary`) at the grid of `resolution` alone, rejected with a
 * `BlobSurfaceGpuLimitError` past the GPU's limits. `batched`: with the open batch's; `beside`: first made in that arena
 */
export function createAtomsBlobSurfaceTextureMesh(
  graphics: GraphicsContext,
  atoms: BlobSurfaceAtoms | PackedBlobSurfaceAtoms,
  boundary: Sphere3D,
  props: BlobSurfaceShapeProps,
  resolution: number,
  groupCount: number,
  { textureMesh, batched, beside }: { textureMesh?: TextureMesh; batched: boolean; beside?: VertexArena },
): Promise<TextureMesh> {
  const gpuProps = getGpuProps(props, resolution);
  // the CPU's sphere: of the boundary, the atoms' largest radius and the props
  const sphere = getBlobSurfaceBoundingSphere(Sphere3D(), boundary, atoms.maxRadius, props, resolution);
  const compute = graphics.compute!;
  // the first grid by the atoms' radii, not their bound (`MaxRadiusBound`), and their count: past the limits on the CPU
  const unfit = getBlobSurfaceGpuGridFit(atoms.box, atoms.maxRadius, atoms.count, gpuProps, compute);
  if (unfit) return Promise.reject(new BlobSurfaceGpuLimitError(`blob surface: ${unfit}`));
  return computeArenaBlobSurface(
    graphics as typeof graphics & { compute: NonNullable<typeof graphics.compute> },
    atoms,
    gpuProps,
    groupCount,
    sphere,
    estimateBlobSurfaceVertexCount(compute, atoms, gpuProps),
    textureMesh,
    batched,
    beside,
  );
}

/**
 * The finest grid from `resolution` on, each twice the one before to the blobs' coarsest (`BlobMaxResolution`), at
 * which the surface of `count` atoms in `box` is within the GPU's limits; none: past them at any grid (its clustering)
 */
export function getBlobSurfaceGpuResolution(
  compute: ComputeContext,
  box: Box3D,
  count: number,
  props: BlobSurfaceShapeProps,
  resolution: number,
  maxRadius = MaxRadiusBound,
) {
  for (let r = resolution; ; r = Math.min(2 * r, BlobMaxResolution)) {
    if (!getBlobSurfaceGpuGridFit(box, maxRadius, count, getGpuProps(props, r), compute)) return r;
    if (r >= BlobMaxResolution) return undefined;
  }
}

/**
 * Surfaces found past the GPU's limits computing them (`BlobSurfaceGpuLimitError`): the CPU's for them, at their
 * element count or more (`getBlobSurfaceGpuFallbackReason`). Keyed by the model's hierarchy (kept across a trajectory's
 * frames), the unit's invariant id or the structure's, and the props the grid and clustering depend on
 */
const blobGpuUnfit = new WeakMap<object, Map<string, number>>();

function getBlobGpuUnfitKey(target: Structure | Unit, props: BlobDensityProps) {
  const isStructure = 'units' in target;
  const model = isStructure ? target.models[0] : target.model;
  const shape = props.blobShape.name === 'sphericalHarmonics' ? `sh ${props.blobShape.params.degree}` : 'ellipsoid';
  const where = isStructure ? 'structure' : `unit ${target.invariantId}`;
  return {
    owner: (model?.atomicHierarchy ?? target) as object,
    key: `${where} ${props.blobSize} ${props.radiusOffset} ${props.resolution} ${props.adjustResolution} ${shape}`,
  };
}

function getElementCount(target: Structure | Unit) {
  return 'units' in target ? target.elementCount : target.elements.length;
}

function setBlobGpuUnfit(target: Structure | Unit, props: BlobDensityProps) {
  const { owner, key } = getBlobGpuUnfitKey(target, props);
  let keys = blobGpuUnfit.get(owner);
  if (!keys) blobGpuUnfit.set(owner, (keys = new Map()));
  const count = getElementCount(target);
  keys.set(key, Math.min(count, keys.get(key) ?? count));
}

function isBlobGpuUnfit(target: Structure | Unit, props: BlobDensityProps) {
  const { owner, key } = getBlobGpuUnfitKey(target, props);
  const count = blobGpuUnfit.get(owner)?.get(key);
  return count !== undefined && getElementCount(target) >= count;
}

/**
 * The atoms of a blob surface and what they were gathered of (the structure, its unit for a unit's surface, the size
 * theme, the filters)
 */
type GatheredBlobAtoms = {
  readonly structure: Structure;
  readonly unit: Unit | undefined;
  readonly size: SizeTheme<any>;
  readonly filters: string;
  readonly atoms: BlobSurfaceAtoms;
  readonly box: Box3D;
};

function getFilters(props: BlobDensityProps) {
  const { ignoreHydrogens, ignoreHydrogensVariant, traceOnly, includeParent } = props;
  return `${ignoreHydrogens} ${ignoreHydrogensVariant} ${traceOnly} ${includeParent}`;
}

/**
 * The atoms of the blob surface of the structure, or of its `unit` (`getBlobSurfaceAtoms`), those its geometry kept
 * where gathered of the same (a change of the blobs' props: the GPU's work alone, not the positions and radii gathered
 * again, 3j3q 0.2-0.7 s); released with the geometry
 */
function getBlobAtoms(
  structure: Structure,
  unit: Unit | undefined,
  size: SizeTheme<any>,
  props: BlobDensityProps,
  textureMesh?: TextureMesh,
): GatheredBlobAtoms {
  const filters = getFilters(props);
  const kept = (textureMesh?.meta as BlobSurfaceMeta | undefined)?.blobAtoms as GatheredBlobAtoms | undefined;
  if (
    kept &&
    kept.structure === structure &&
    kept.unit === unit &&
    kept.filters === filters &&
    SizeTheme.areEqual(kept.size, size)
  ) {
    return kept;
  }
  const { position, boundary, radius } = unit
    ? getUnitConformationAndRadius(structure, unit, size, props)
    : getStructureConformationAndRadius(structure, size, props);
  const atoms = getBlobSurfaceAtoms(position, boundary.box, radius);
  return { structure, unit, size, filters, atoms, box: boundary.box };
}

export function BlobSurfaceTextureMeshVisual(materialId: number): UnitsVisual<BlobSurfaceMeshParams> {
  return UnitsTextureMeshVisual<BlobSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(BlobSurfaceMeshParams),
      // its units' surfaces batched (`computeArenaBlobSurface`)
      batched: true,
      createGeometry: createBlobSurfaceTextureMesh,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<BlobSurfaceMeshParams>,
        currentProps: PD.Values<BlobSurfaceMeshParams>,
      ) => {
        state.createGeometry =
          shouldUpdateBlobGeometry(newProps, currentProps) || isSurfaceLevelChanged(newProps, currentProps);
      },
      dispose: disposeTextureMesh,
    },
    materialId,
  );
}

function disposeTextureMesh(geometry: TextureMesh) {
  geometry.vertexTexture.ref.value.destroy();
  geometry.groupTexture.ref.value.destroy();
  geometry.normalTexture.ref.value.destroy();
  TextureMesh.destroy(geometry);
}

export function StructureBlobSurfaceTextureMeshVisual(
  materialId: number,
): ComplexVisual<StructureBlobSurfaceMeshParams> {
  return ComplexTextureMeshVisual<StructureBlobSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(StructureBlobSurfaceMeshParams),
      createGeometry: createStructureBlobSurfaceTextureMesh,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<StructureBlobSurfaceMeshParams>,
        currentProps: PD.Values<StructureBlobSurfaceMeshParams>,
      ) => {
        state.createGeometry = shouldUpdateBlobGeometry(newProps, currentProps);
      },
      dispose: disposeTextureMesh,
    },
    materialId,
  );
}

//

/** What the GPU path reads of the props of a blob surface's visual */
type BlobSurfaceSelectProps = BlobDensityProps & { readonly tryUseGpu: boolean };

/**
 * Below it, a surface is computed on the CPU unless its units are batched (`isBatchedSurfaceScale`): its whole surface
 * there takes about what the GPU path's CPU work does (the atoms gathered, the dispatches recorded), measured on Dawn
 * at `blobSize` 8: 1cbs (1.2 k atoms) 4.3 ms on the CPU, 4.6 ms on the GPU with its wait for the GPU; balls of 1.5 k
 * and 5 k atoms 6 and 14 ms on the CPU, the GPU path's CPU work 3-9 ms and its GPU's 25-35 ms besides (frames go on);
 * the atoms alone, not the grid's cells (padded by a bound of the blobs' reach, far more than a surface's)
 */
const SmallSurfaceAtoms = 5000;
/** A bound of the atoms' radii for the first grid's size (the physical size theme's largest about 3 Å) */
const MaxRadiusBound = 3;

/** Why not on the GPU by the props and the context alone */
export function getBlobSurfacePropsGpuFallbackReason(
  props: Pick<BlobSurfaceSelectProps, 'tryUseGpu' | 'blobShape'> & { readonly includeParent?: boolean },
  graphics: GraphicsContext | undefined,
) {
  if (!props.tryUseGpu) return 'tryUseGpu is off';
  if (!graphics) return 'no graphics context';
  if (props.blobShape.name === 'sphericalHarmonics') {
    const { regularization } = props.blobShape.params;
    if (!(regularization > 0)) return 'spherical harmonics unregularized';
  }
  if (props.includeParent) return 'includeParent is on';
  if (!isComputeIsosurfaceSupported(graphics) || !isBlobSurfaceGpuSupported(graphics.compute)) {
    return 'no compute kernels';
  }
  if (props.blobShape.name === 'sphericalHarmonics') {
    // the normal equations within a workgroup's memory (unregularized: the CPU's SVD)
    const maxDegree = getBlobShMaxDegree(graphics.compute);
    if (props.blobShape.params.degree > maxDegree) return `spherical harmonics of degree past ${maxDegree}`;
  }
}

/**
 * Why the blob surface of `target` is computed on the CPU, if it is (the props, the context, the size): a unit's as a
 * surface per symmetry group (`groups` its structure's: batched at their scale), a structure's as one surface
 */
export function getBlobSurfaceGpuFallbackReason(
  target: Structure | Unit,
  props: BlobSurfaceSelectProps,
  graphics: GraphicsContext | undefined,
  groups = 1,
) {
  const reason = getBlobSurfacePropsGpuFallbackReason(props, graphics);
  if (reason || !graphics?.compute) return reason;
  const isUnit = !('units' in target);
  const { box } = target.boundary;
  const gpuProps = getGpuProps(props, getBlobSurfaceResolution(box, props));
  const elementCount = getElementCount(target);
  const unfit = getBlobSurfaceGpuGridFit(box, MaxRadiusBound, elementCount, gpuProps, graphics.compute);
  if (unfit) return unfit;
  if (isBlobGpuUnfit(target, props)) return 'past the GPU limits before';
  // without the counts: logged once, not once per small unit (`logGpuFallback`)
  if (!(isUnit && isBatchedSurfaceScale(groups)) && elementCount < SmallSurfaceAtoms) {
    return `small (under ${SmallSurfaceAtoms} atoms): about as fast on the CPU`;
  }
}

/** Whether the blob surface of `target` is computed on the GPU (`getBlobSurfaceGpuFallbackReason`); logged if not */
function useBlobSurfaceGpu(
  target: Structure | Unit,
  props: BlobSurfaceSelectProps,
  graphics: GraphicsContext | undefined,
  groups?: number,
) {
  const reason = getBlobSurfaceGpuFallbackReason(target, props, graphics, groups);
  if (reason && props.tryUseGpu) logGpuFallback('Blob surface', reason);
  return !reason;
}

function getBlobSurfaceCandidates(props: BlobSurfaceSelectProps, graphics: GraphicsContext | undefined) {
  return getBlobSurfacePropsGpuFallbackReason(props, graphics) ? (['cpu'] as const) : (['gpu', 'cpu'] as const);
}

export const BlobSurfaceVisual = selectVisual(
  { gpu: BlobSurfaceTextureMeshVisual, cpu: BlobSurfaceMeshVisual },
  // by the unit the geometry is created of, each unit its own surface
  ({ group, structure }: StructureGroup, props, graphics) =>
    useBlobSurfaceGpu(group.units[0], props, graphics, structure.unitSymmetryGroups.length) ? 'gpu' : 'cpu',
  (props, graphics) => getBlobSurfaceCandidates(props, graphics),
);

export const StructureBlobSurfaceVisual = selectVisual(
  { gpu: StructureBlobSurfaceTextureMeshVisual, cpu: StructureBlobSurfaceMeshVisual },
  (structure: Structure, props, graphics) => (useBlobSurfaceGpu(structure, props, graphics) ? 'gpu' : 'cpu'),
  (props, graphics) => getBlobSurfaceCandidates(props, graphics),
);
