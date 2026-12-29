/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  applySurfaceLevel,
  getSurfaceLevelsOutwards,
  getUnitLevelProps,
  isSurfaceLevelChanged,
  SurfaceLevelsParams,
  type SurfaceLevelsProps,
} from './util/surface-levels.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  UnitsMeshParams,
  type UnitsVisual,
  UnitsMeshVisual,
  UnitsTextureMeshParams,
  UnitsTextureMeshVisual,
} from '../units-visual.js';
import type { VisualContext } from '../../visual.js';
import { getMaxEstimatedTriangles, type VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { Unit, Structure } from '@molstar/model/model/structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import {
  CommonMolecularSurfaceCalculationParams,
  computeStructureMolecularSurface,
  computeUnitMolecularSurface,
  getStructureMolecularSurfaceComputeInput,
  getUnitMolecularSurfaceComputeInput,
  type MolecularSurfaceComputeInput,
} from './util/molecular-surface.js';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import {
  ElementIterator,
  getElementLoci,
  eachElement,
  getSerialElementLoci,
  eachSerialElement,
} from './util/element.js';
import { logGpuFallback, type VisualUpdateState } from '../../util.js';
import {
  CommonSurfaceParams,
  type CommonSurfaceProps,
  getReasonableResolution,
  type StructureGroup,
} from './util/common.js';
import { Box3D, Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { MeshValues } from '@molstar/graphics/gl/renderable/mesh';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { applyMeshColorSmoothing } from '@molstar/graphics/geo/geometry/mesh/color-smoothing';
import { ColorSmoothingParams, getColorSmoothingProps } from '@molstar/graphics/geo/geometry/base';
import { ValueCell } from '@molstar/core/util';
import { ComplexMeshVisual, ComplexTextureMeshVisual, type ComplexVisual } from '../complex-visual.js';
import { Tensor } from '@molstar/core/math/linear-algebra/tensor';
import type { MolecularSurfaceData } from '@molstar/core/math/geometry/molecular-surface';
import { getSurfaceSignatureDefines } from '@molstar/graphics/repr/signatures';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import { GatherAtomsKernels } from '@molstar/graphics/gl/compute/packed-atoms-gather';
import { type ComputeBatchTicket, joinComputeBatch } from '@molstar/graphics/gl/compute/batch';
import { getScratchBuffer } from '@molstar/graphics/gl/compute/scratch';
import { computeBatchedMolecularSurface } from './util/molecular-surface-batch.js';
import { isBatchedSurfaceScale } from './util/batch-requests.js';
import {
  BrickSize,
  BricksPerAtomResolutionSq,
  isComputeMolecularSurfaceSupported,
  MolecularSurfaceKernels,
  runMolecularSurfaceExclusive,
} from '@molstar/graphics/gl/compute/molecular-surface';
import {
  getBatchedIsosurfaceKernels,
  getIsosurfaceKernels,
  type IsosurfacePrimitive,
  isComputeIsosurfaceSupported,
} from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { KernelRequest } from '@molstar/graphics/gl/compute';
import { ColorSmoothingKernels } from '@molstar/graphics/gl/compute/color-smoothing';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import {
  computeTextureMeshIsosurface,
  textureMeshIsosurfaceBeside,
  extractIsosurface,
  type IsosurfaceExtraction,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import type { TextureMeshValues } from '@molstar/graphics/gl/renderable/texture-mesh';
import { applyTextureMeshColorSmoothing } from '@molstar/graphics/geo/geometry/texture-mesh/color-smoothing';
import { selectVisual } from '../../visual-factory.js';

export const MolecularSurfaceMeshParams = {
  ...UnitsMeshParams,
  ...UnitsTextureMeshParams,
  ...CommonMolecularSurfaceCalculationParams,
  ...CommonSurfaceParams,
  ...ColorSmoothingParams,
  ...SurfaceLevelsParams,
  tryUseGpu: PD.Boolean(true, { description: 'The exact field and its isosurface with compute kernels (WebGPU).' }),
};
export type MolecularSurfaceMeshParams = typeof MolecularSurfaceMeshParams;
export type MolecularSurfaceMeshProps = PD.Values<MolecularSurfaceMeshParams>;

type MolecularSurfaceMeta = {
  resolution?: number;
  colorTexture?: Texture;
  /** the GPU field's key of its needs (`computeMolecularSurfaceField`), the visual's own, kept with its geometry */
  fieldKey?: object;
};

function setUpdateState(
  state: VisualUpdateState,
  newProps: PD.Values<MolecularSurfaceMeshParams>,
  currentProps: PD.Values<MolecularSurfaceMeshParams>,
) {
  state.createGeometry =
    newProps.resolution !== currentProps.resolution ||
    newProps.probeRadius !== currentProps.probeRadius ||
    newProps.ignoreHydrogens !== currentProps.ignoreHydrogens ||
    newProps.ignoreHydrogensVariant !== currentProps.ignoreHydrogensVariant ||
    newProps.traceOnly !== currentProps.traceOnly ||
    newProps.includeParent !== currentProps.includeParent ||
    newProps.floodfill !== currentProps.floodfill ||
    isSurfaceLevelChanged(newProps, currentProps);

  if (newProps.smoothColors.name !== currentProps.smoothColors.name) {
    state.updateColor = true;
  } else if (newProps.smoothColors.name === 'on' && currentProps.smoothColors.name === 'on') {
    if (newProps.smoothColors.params.resolutionFactor !== currentProps.smoothColors.params.resolutionFactor)
      state.updateColor = true;
    if (newProps.smoothColors.params.sampleStride !== currentProps.smoothColors.params.sampleStride)
      state.updateColor = true;
  }
}

//

async function createMolecularSurfaceMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: MolecularSurfaceMeshProps,
  mesh?: Mesh,
): Promise<Mesh> {
  const { transform, field, idField, resolution, maxRadius, bricks } = await computeUnitMolecularSurface(
    structure,
    unit,
    theme.size,
    props, // banded where not floodfilled (floodfill walks the whole field)
    { bricks: props.floodfill === 'off' },
  ).runInContext(ctx.runtime);

  const params = {
    isoLevel: props.probeRadius,
    scalarField:
      props.floodfill !== 'off' ? Tensor.createFloodfilled(field, props.probeRadius, props.floodfill) : field,
    idField,
    bricks,
  };
  const surface = await computeMarchingCubesMesh(params, mesh).runAsChild(ctx.runtime);

  if (props.includeParent) {
    const iterations = Math.ceil(2 / props.resolution);
    Mesh.smoothEdges(surface, { iterations, maxNewEdgeLength: Math.sqrt(2) });
  }

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }

  // for each level the same (`getSurfaceLevelsOutwards`)
  const outwards = getSurfaceLevelsOutwards('molecular', props);
  const sphere = Sphere3D.expand(Sphere3D(), unit.boundary.sphere, maxRadius + outwards);
  surface.setBoundingSphere(sphere);
  (surface.meta as MolecularSurfaceMeta).resolution = resolution;

  return surface;
}

/**
 * The surface with the range it is drawn over where it is a level of detail (`getSurfaceLevels`). One function for
 * every visual made: a merged visual is kept by its builder's.
 */
async function createLeveledMolecularSurfaceMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: MolecularSurfaceMeshProps,
  mesh?: Mesh,
) {
  const own = getUnitLevelProps(unit, props);
  return applySurfaceLevel(await createMolecularSurfaceMesh(ctx, unit, structure, theme, own, mesh), own, 'molecular');
}

export function MolecularSurfaceMeshVisual(materialId: number): UnitsVisual<MolecularSurfaceMeshParams> {
  return UnitsMeshVisual<MolecularSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(MolecularSurfaceMeshParams),
      signatureDefines: getSurfaceSignatureDefines,
      createGeometry: createLeveledMolecularSurfaceMesh,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState,
      processValues: (
        values: MeshValues,
        geometry: Mesh,
        props: PD.Values<MolecularSurfaceMeshParams>,
        theme: Theme,
        graphics?: GraphicsContext,
        perVertexOnGpu?: boolean,
      ) => {
        const { resolution, colorTexture } = geometry.meta as MolecularSurfaceMeta;
        const csp = getColorSmoothingProps(props.smoothColors, theme.color.preferSmoothing, resolution);
        if (csp) {
          applyMeshColorSmoothing(values, csp, graphics, colorTexture, perVertexOnGpu);
          (geometry.meta as MolecularSurfaceMeta).colorTexture = values.tColorGrid.ref.value;
        }
      },
      dispose: (geometry: Mesh | undefined) => {
        (geometry?.meta as MolecularSurfaceMeta | undefined)?.colorTexture?.destroy();
      },
    },
    materialId,
  );
}

//

async function createStructureMolecularSurfaceMesh(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: MolecularSurfaceMeshProps,
  mesh?: Mesh,
): Promise<Mesh> {
  const { transform, field, idField, resolution, maxRadius, bricks } = await computeStructureMolecularSurface(
    structure,
    theme.size,
    props, // banded where not floodfilled (floodfill walks the whole field)
    { bricks: props.floodfill === 'off' },
  ).runInContext(ctx.runtime);

  const params = {
    isoLevel: props.probeRadius,
    scalarField:
      props.floodfill !== 'off' ? Tensor.createFloodfilled(field, props.probeRadius, props.floodfill) : field,
    idField,
    bricks,
  };
  const surface = await computeMarchingCubesMesh(params, mesh).runAsChild(ctx.runtime);

  if (props.includeParent) {
    const iterations = Math.ceil(2 / props.resolution);
    Mesh.smoothEdges(surface, { iterations, maxNewEdgeLength: Math.sqrt(2) });
  }

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }

  const sphere = Sphere3D.expand(Sphere3D(), structure.boundary.sphere, maxRadius);
  surface.setBoundingSphere(sphere);
  (surface.meta as MolecularSurfaceMeta).resolution = resolution;

  return surface;
}

export function StructureMolecularSurfaceMeshVisual(materialId: number): ComplexVisual<MolecularSurfaceMeshParams> {
  return ComplexMeshVisual<MolecularSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(MolecularSurfaceMeshParams),
      signatureDefines: getSurfaceSignatureDefines,
      createGeometry: createStructureMolecularSurfaceMesh,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState,
      processValues: (
        values: MeshValues,
        geometry: Mesh,
        props: PD.Values<MolecularSurfaceMeshParams>,
        theme: Theme,
        graphics?: GraphicsContext,
      ) => {
        const { resolution, colorTexture } = geometry.meta as MolecularSurfaceMeta;
        const csp = getColorSmoothingProps(props.smoothColors, theme.color.preferSmoothing, resolution);
        if (csp) {
          applyMeshColorSmoothing(values, csp, graphics, colorTexture);
          (geometry.meta as MolecularSurfaceMeta).colorTexture = values.tColorGrid.ref.value;
        }
      },
      dispose: (geometry: Mesh | undefined) => {
        (geometry?.meta as MolecularSurfaceMeta | undefined)?.colorTexture?.destroy();
      },
    },
    materialId,
  );
}

//

// GPU: the exact field with compute kernels (`computeMolecularSurfaceField`) in the bricks of the band the surface can
// cross, its isosurface by the compute marching cubes on them into the vertex arena (`computeTextureMeshIsosurface`,
// the wireframe's lines by `computeLinesIsosurface`); WebGL keeps the CPU field

/** What the GPU path reads of the props of a molecular surface's visual (the surface's and the wireframe's) */
export type MolecularSurfaceGpuProps = PD.Values<typeof CommonMolecularSurfaceCalculationParams> &
  CommonSurfaceProps & { readonly tryUseGpu: boolean } & Partial<SurfaceLevelsProps>;

/**
 * Below `40 × resolution²` atoms, at most `SmallSurfaceAtomsMax`, a surface is computed on the CPU: the compute path
 * costs about 4 ms whatever the size (its dispatches, one readback, the isosurface), the CPU field grows with the atoms
 * and much less with the cells, its circles and vertices per atom whatever the grid (`pnpm benchmark --filter
 * 'mc/molecular-surface-cutoff/*'`: they cross near 15 atoms at resolution 0.5, 40 at 1 and 1.3, 100 at 3 and 8; a
 * chain of 1.7 k atoms at resolution 8, the lowest quality's, 90 ms on the CPU). Units of single waters and ions stay
 * on the CPU. None for the units of a structure batched (`isBatchedSurfaceScale`): the fixed cost is shared
 */
const SmallSurfaceAtomsPerResolutionSq = 40;
/** the CPU field's cost per atom at any resolution: no coarse grid makes a larger surface faster on the CPU */
const SmallSurfaceAtomsMax = 100;

/** Per context and primitive, whether its kernels are supported (asked for by every unit's visual) */
const computeSupport = new WeakMap<ComputeContext, Map<IsosurfacePrimitive, boolean>>();

export function isMolecularSurfaceComputeSupported(
  graphics: GraphicsContext,
  primitive: IsosurfacePrimitive = 'triangles',
): graphics is GraphicsContext & { compute: ComputeContext } {
  const { compute } = graphics;
  if (!compute) return false;
  let support = computeSupport.get(compute);
  if (!support) computeSupport.set(compute, (support = new Map()));
  let supported = support.get(primitive);
  if (supported === undefined) {
    // the bricks' marching cubes with their schemas: their storage buffers against the device's limit
    supported =
      isComputeMolecularSurfaceSupported(compute) &&
      isComputeIsosurfaceSupported(graphics) &&
      getIsosurfaceKernels({ kind: 'bricks' }, primitive).every((k) => compute.isKernelSupported(k.code, k.schema));
    support.set(primitive, supported);
  }
  return supported;
}

/** The kernels of a surface's field and extraction, by primitive, batch and extra kernels (asked per unit and frame) */
const surfaceKernels = new WeakMap<readonly KernelRequest[], Map<string, readonly KernelRequest[]>>();
const NoKernels: readonly KernelRequest[] = [];
function getSurfaceKernels(primitive: IsosurfacePrimitive, batched: boolean, kernels: readonly KernelRequest[]) {
  // none: one entry whoever passed them (an array of its own each call)
  const extra = kernels.length > 0 ? kernels : NoKernels;
  let byKey = surfaceKernels.get(extra);
  if (!byKey) surfaceKernels.set(extra, (byKey = new Map()));
  const key = `${primitive} ${batched}`;
  let requests = byKey.get(key);
  if (!requests) {
    requests = [
      ...MolecularSurfaceKernels,
      ...getIsosurfaceKernels({ kind: 'bricks' }, primitive),
      // a batch's units' (`extractArenaIsosurfaces`): together, and alone by a unit's segment
      ...(batched ? getBatchedIsosurfaceKernels(primitive) : NoKernels),
      ...extra,
    ];
    byKey.set(key, requests);
  }
  return requests;
}

/** Why not on the GPU by the props and the context alone */
function getPropsGpuFallbackReason(
  props: MolecularSurfaceGpuProps,
  graphics: GraphicsContext | undefined,
  primitive: IsosurfacePrimitive,
) {
  if (!props.tryUseGpu) return 'tryUseGpu is off';
  if (!graphics) return 'no graphics context';
  if (props.includeParent) return 'includeParent is on';
  if (props.floodfill !== 'off') return `floodfill is '${props.floodfill}'`;
  if (!isMolecularSurfaceComputeSupported(graphics, primitive)) {
    return 'no compute kernels (WebGL computes it on the CPU)';
  }
}

/** The grid of the field of `target`, as `calcMolecularSurface` lays it out (the resolution guarded alike) */
function getFieldGrid(target: Structure | Unit, props: MolecularSurfaceGpuProps) {
  const box = target.boundary.box;
  const resolution = getReasonableResolution(box, props.resolution);
  // the largest van der Waals radius is not known before the size theme: 3 Å bounds it
  const pad = 3 + resolution;
  const size = Box3D.size(Vec3(), box);
  const dim = [0, 1, 2].map((i) => Math.ceil((size[i] + 2 * pad) / resolution));
  return { dim, cells: dim[0] * dim[1] * dim[2], resolution };
}

function getGpuFallbackReason(
  target: Structure | Unit,
  props: MolecularSurfaceGpuProps,
  graphics: GraphicsContext | undefined,
  primitive: IsosurfacePrimitive,
  /** a unit's structure's symmetry groups: its surface batched with theirs */
  groups = 1,
) {
  const reason = getPropsGpuFallbackReason(props, graphics, primitive);
  if (reason || !graphics || !isMolecularSurfaceComputeSupported(graphics, primitive)) return reason;
  const elementCount = getElementCount(target);
  const { cells, resolution } = getFieldGrid(target, props);
  if (isGpuUnfit(target, props, resolution)) return 'too large for the GPU before (its band beyond a storage buffer)';
  // at least 2: a single atom on the CPU at any resolution; batched units of any size else (`isBatchedSurfaceScale`)
  const batched = !('units' in target) && isBatchedSurfaceScale(groups);
  const small = batched
    ? 2
    : Math.max(
        2,
        Math.min(SmallSurfaceAtomsMax, Math.ceil(SmallSurfaceAtomsPerResolutionSq * resolution * resolution)),
      );
  if (elementCount < small) return `small (under ${small} atoms at resolution ${resolution}): faster on the CPU`;
  // the field's buffers by its first estimates, with a margin (else the GPU field finds them too large and the CPU
  // computes it then): the band's cells (8 B each: the value and the group), a little more with a larger probe, and the
  // neighbour lists (an entry 4 B in each of two), with the cube of the SAS radius (about 3.1 Å at 1.4 Å)
  const maxBytes = graphics.compute.maxStorageBufferSize;
  const radiusScale = (1.7 + props.probeRadius) / 3.1;
  const bricksPerAtom = (BricksPerAtomResolutionSq * Math.max(1, radiusScale)) / resolution ** 2;
  const bandCells = Math.min(cells, elementCount * bricksPerAtom * BrickSize ** 3);
  if (bandCells * 8 * 1.5 > maxBytes) return `the band of the field has about ${Math.round(bandCells)} cells`;
  const entries = elementCount * 64 * radiusScale ** 3;
  if (entries * 4 * 1.5 > maxBytes) return `the neighbour lists have about ${Math.round(entries)} entries`;
}

/**
 * Why the molecular surface of `target` is computed on the CPU, if it is (the props, the context, the size): a unit's
 * as a surface per symmetry group, a structure's as the surface of the whole structure; `primitive` `'lines'` of its
 * wireframe
 */
export function getMolecularSurfaceGpuFallbackReason(
  target: Structure | Unit,
  props: MolecularSurfaceGpuProps,
  graphics?: GraphicsContext,
  primitive: IsosurfacePrimitive = 'triangles',
  /** a unit's structure's symmetry groups */
  groups?: number,
) {
  return getGpuFallbackReason(target, props, graphics, primitive, groups);
}

/** Whether the surface (or the wireframe: `primitive` `'lines'`) of `target` is computed on the GPU, logged if not */
export function useMolecularSurfaceGpu(
  target: Structure | Unit,
  props: MolecularSurfaceGpuProps,
  graphics: GraphicsContext | undefined,
  primitive: IsosurfacePrimitive = 'triangles',
  /** a unit's structure's symmetry groups */
  groups?: number,
) {
  const reason = getGpuFallbackReason(target, props, graphics, primitive, groups);
  if (reason && props.tryUseGpu) {
    logGpuFallback(primitive === 'lines' ? 'Molecular surface wireframe' : 'Molecular surface', reason);
  }
  return !reason;
}

/** The visuals the props and context allow, before the size decides (`useMolecularSurfaceGpu`) */
export function getMolecularSurfaceCandidates(
  props: MolecularSurfaceGpuProps,
  graphics: GraphicsContext | undefined,
  primitive: IsosurfacePrimitive = 'triangles',
) {
  return getPropsGpuFallbackReason(props, graphics, primitive) ? (['cpu'] as const) : (['gpu', 'cpu'] as const);
}

/**
 * Vertex count estimate of a molecular surface of `atomCount` atoms (unindexed, three per triangle), as the Gaussian
 * surface's: polymer chains of PDB entries (3j3q, 4v6x, 3pqr, 1m4x at resolutions 0.7 to 4) have 42–70 · atoms /
 * resolution² as the median (lower at coarser resolutions), 92 at most (RNA): within the arena's triangle headroom
 * (1.5×) of 70; extracted again where short. At most what the device's buffers take (`getMaxEstimatedTriangles`)
 */
export function estimateMolecularSurfaceVertexCount(
  compute: { readonly maxStorageBufferSize: number },
  atomCount: number,
  resolution: number,
) {
  return Math.min(3 * getMaxEstimatedTriangles(compute), (70 * atomCount) / (resolution * resolution));
}

/**
 * Surfaces the GPU could not draw (their band beyond a storage buffer, the GPU's field and the CPU's packed alike),
 * by probe and resolution: the CPU mesh for them (`getGpuFallbackReason`), at their element count or more (a smaller
 * selection tried on the GPU again). Keyed by the model's hierarchy (kept across a trajectory's frames) and the unit's
 * invariant id or the structure's
 */
const gpuUnfit = new WeakMap<object, Map<string, number>>();

/**
 * What a surface on the GPU is of: a structure's or a unit's marked where the GPU can't draw it (`setGpuUnfit`), or told
 * so (positions of another's: their owner keeps the mark)
 */
type SurfaceOf = Structure | Unit | (() => void);

function getElementCount(target: Structure | Unit) {
  return 'units' in target ? target.elementCount : target.elements.length;
}

function getGpuUnfitKey(
  target: Structure | Unit,
  props: MolecularSurfaceGpuProps,
  // the field's (`getFieldGrid`), where known
  resolution = getFieldGrid(target, props).resolution,
) {
  const isStructure = 'units' in target;
  const model = isStructure ? target.models[0] : target.model;
  return {
    owner: (model?.atomicHierarchy ?? target) as object,
    key: `${isStructure ? 'structure' : `unit ${target.invariantId}`} ${props.probeRadius} ${resolution}`,
  };
}

function setGpuUnfit(target: Structure | Unit, props: MolecularSurfaceGpuProps) {
  const { owner, key } = getGpuUnfitKey(target, props);
  let keys = gpuUnfit.get(owner);
  if (!keys) gpuUnfit.set(owner, (keys = new Map()));
  const count = getElementCount(target);
  keys.set(key, Math.min(count, keys.get(key) ?? count));
}

function isGpuUnfit(target: Structure | Unit, props: MolecularSurfaceGpuProps, resolution?: number) {
  const { owner, key } = getGpuUnfitKey(target, props, resolution);
  const count = gpuUnfit.get(owner)?.get(key);
  return count !== undefined && getElementCount(target) >= count;
}

/** No bricks: an empty surface by the same marching cubes */
function getEmptyBricks(compute: ComputeContext) {
  const upload = (array: Uint32Array, label: string) => {
    const buffer = getScratchBuffer(compute, label, array.byteLength);
    buffer.write(array);
    return buffer;
  };
  return {
    kind: 'bricks',
    brickDim: Vec3.create(1, 1, 1),
    capacity: 1,
    // no kept bricks, the brick not kept
    meta: upload(new Uint32Array(4), 'molecular surface no brick meta'),
    data: upload(new Uint32Array(2 * BrickSize ** 3), 'molecular surface no brick data'),
    args: upload(Uint32Array.of(1, 1, 1), 'molecular surface no brick dispatch'),
  } as const;
}

/**
 * The CPU field (`calcMolecularSurface`, the GPU field's grid) in the bricks the compute marching cubes read
 * (`IsosurfaceInput` `bricks`): what the GPU field can't compute (`computeMolecularSurfaceField` `ok: false`), drawn by
 * the same visual. The CPU field's own bricks (computed banded: those the marching cubes may read, marked as the GPU
 * field marks them); the values `d − r_p` clamped as the GPU's (deep inside 1001, unvisited −1001), the groups plus
 * one. Uploaded into scratch buffers: valid until the next one, its isosurface's commands recorded before
 * (`runMolecularSurfaceExclusive`)
 */
export function getCpuFieldBricks(compute: ComputeContext, density: MolecularSurfaceData, probeRadius: number) {
  const { field, idField, resolution } = density;
  const { dim, table, count } = density.bricks!;
  const B = BrickSize;
  const capacity = Math.max(1, count);
  const cells = capacity * B ** 3;
  if (cells * 8 > compute.maxStorageBufferSize) return undefined;

  const bricks = table.length;
  const meta = new Uint32Array(2 + bricks + capacity);
  meta[0] = count;
  meta[1] = count;
  const values = new Float32Array(2 * cells);
  const groups = new Uint32Array(values.buffer);
  const data = field.data;
  const ids = idField.data;
  const limit = probeRadius + 4 * resolution;
  for (let b = 0; b < bricks; ++b) {
    const o = table[b];
    if (o < 0) continue;
    const slot = o / B ** 3;
    meta[2 + b] = slot + 1;
    meta[2 + bricks + slot] = b;
    // its cells z-fastest on the CPU, x-fastest here (the cells beyond the grid unvisited: outside, none)
    for (let lx = 0; lx < B; ++lx) {
      for (let ly = 0; ly < B; ++ly) {
        for (let lz = 0; lz < B; ++lz) {
          const src = o + ((lx << 6) | (ly << 3) | lz);
          const i = slot * B ** 3 + lx + ly * B + lz * B * B;
          const v = data[src] - probeRadius;
          values[i] = Math.max(-limit, Math.min(limit, v));
          const id = ids[src];
          groups[cells + i] = id >= 0 ? id + 1 : 0;
        }
      }
    }
  }
  const workgroups = Math.max(1, count * 8);
  const x = Math.min(workgroups, 65535);
  const args = Uint32Array.of(x, Math.ceil(workgroups / x), 1);

  const upload = (array: Uint32Array | Float32Array, label: string) => {
    const buffer = getScratchBuffer(compute, label, Math.max(4, array.byteLength));
    buffer.write(array);
    return buffer;
  };
  return {
    kind: 'bricks',
    brickDim: Vec3.create(dim[0], dim[1], dim[2]),
    capacity,
    meta: upload(meta, 'molecular surface cpu brick meta'),
    data: upload(values, 'molecular surface cpu brick data'),
    args: upload(args, 'molecular surface cpu brick dispatch'),
  } as const;
}

/** The vertex arena's lifecycle of a geometry (`computeTextureMeshIsosurface`, `computeLinesIsosurface`) */
type ArenaIsosurface<G> = (
  graphics: GraphicsContext & { compute: ComputeContext },
  extract: IsosurfaceExtraction,
  groupCount: number,
  boundingSphere: () => Sphere3D,
  geometry: G | undefined,
  estimate: number,
) => Promise<G>;

/**
 * The molecular surface of `input` on the GPU: its field in bricks (the CPU's where the GPU can't compute it,
 * `getCpuFieldBricks`), the isosurface (`primitive`: triangles, or the wireframe's lines) extracted from them into
 * `geometry` by `isosurface`. `kernels`, compiled with the field's and the marching cubes' before the field (in the
 * background), are what the visual's synchronous update dispatches. `estimate` the drawn vertex count
 */
export async function computeArenaMolecularSurface<G extends { readonly meta: { [k: string]: unknown } }>(
  graphics: GraphicsContext & { compute: ComputeContext },
  primitive: IsosurfacePrimitive,
  isosurface: ArenaIsosurface<G>,
  input: MolecularSurfaceComputeInput,
  props: MolecularSurfaceGpuProps,
  sphere: Sphere3D,
  groupCount: number,
  /** the field on the CPU, where the GPU can't compute it: on the update's task context, else (`own`) its own */
  cpuField: (own: boolean) => Promise<MolecularSurfaceData>,
  /** what the surface is of: marked (or told) where the GPU can't draw it, the CPU geometry from the next update */
  surfaceOf: SurfaceOf | undefined,
  kernels: readonly KernelRequest[],
  estimate: number,
  geometry?: G,
) {
  // the open batch's member (`openComputeBatch`: the caller's window of surfaces), joined before the first await: its
  // field queued once the window's are, in their order; an extraction again alone
  const batch = { ticket: joinComputeBatch(graphics.compute) };
  try {
    return await computeArenaSurface(
      batch,
      graphics,
      primitive,
      isosurface,
      input,
      props,
      sphere,
      groupCount,
      cpuField,
      surfaceOf,
      kernels,
      estimate,
      geometry,
    );
  } finally {
    batch.ticket?.leave();
  }
}

async function computeArenaSurface<G extends { readonly meta: { [k: string]: unknown } }>(
  batch: { ticket: ComputeBatchTicket | undefined },
  graphics: GraphicsContext & { compute: ComputeContext },
  primitive: IsosurfacePrimitive,
  isosurface: ArenaIsosurface<G>,
  input: MolecularSurfaceComputeInput,
  props: MolecularSurfaceGpuProps,
  sphere: Sphere3D,
  groupCount: number,
  /** the field on the CPU, where the GPU can't compute it: on the update's task context, else (`own`) its own */
  cpuField: (own: boolean) => Promise<MolecularSurfaceData>,
  /** what the surface is of: marked (or told) where the GPU can't draw it, the CPU geometry from the next update */
  surfaceOf: SurfaceOf | undefined,
  kernels: readonly KernelRequest[],
  estimate: number,
  geometry?: G,
) {
  const { compute } = graphics;
  // the field's needs keyed by the visual's geometry (kept across its updates and a trajectory's frames): unique to it,
  // where a unit's invariant id is not (it restarts with every structure)
  const key = (geometry?.meta as MolecularSurfaceMeta | undefined)?.fieldKey ?? {};
  const requests = getSurfaceKernels(primitive, !!batch.ticket, kernels);
  if (!compute.hasKernels(requests)) await compute.prepareKernels(requests);
  const { atoms, grid, transform, maxRadius } = input;
  // the CPU field, where the GPU can't compute it: computed once a geometry (an extraction again reuses it)
  let density: Promise<MolecularSurfaceData> | undefined;
  const surface = await isosurface(
    graphics,
    async (target) => {
      const { ticket } = batch;
      batch.ticket = undefined;
      const run = await ticket?.wait();
      // the GPU field and its isosurface's commands, recorded before another field writes the shared buffers (of a
      // batch one field over its units, `computeBatchedMolecularSurface`); a field short of a capacity (read back
      // afterwards: lists, circles, bricks) is extracted again alone, its needs recorded
      const gpu = await computeBatchedMolecularSurface(run, {
        graphics,
        atoms,
        grid,
        transform,
        probeRadius: props.probeRadius,
        key,
        target,
      });
      if ('skipped' in gpu) return undefined;
      if ('result' in gpu) return gpu.result;

      // the GPU can't: the CPU's field in bricks, drawn by the same marching cubes (this visual's geometry is a texture
      // mesh). Computed outside the queue (seconds: the other surfaces' fields go on), on the update's context for the
      // first extraction, else on its own (the update's task has finished)
      logGpuFallback('Molecular surface field', gpu.reason);
      density ??= cpuField(!!target.isCurrent);
      const cpuDensity = await density;
      return runMolecularSurfaceExclusive(compute, async () => {
        if (target.isCurrent && !target.isCurrent()) return undefined;
        const cpu = getCpuFieldBricks(compute, cpuDensity, props.probeRadius);
        if (cpu) return extractIsosurface(graphics, cpu, grid.dim, 0, transform, false, target);
        // its band beyond a storage buffer either way: the CPU geometry from the next update
        // (`getGpuFallbackReason`); an extraction again keeps the surface drawn, a first draws none and its
        // representation recreates the visual as the CPU's right after (`selectVisual`)
        if (typeof surfaceOf === 'function') surfaceOf();
        else if (surfaceOf) setGpuUnfit(surfaceOf, props);
        graphics.resources.outOfMemory.next(
          `A molecular surface (${gpu.reason}) is too large for the GPU's storage buffers: computed on the CPU, or at a coarser grid.`,
        );
        if (target.isCurrent) return undefined;
        return extractIsosurface(graphics, getEmptyBricks(compute), grid.dim, 0, transform, false, target);
      });
    },
    groupCount,
    // out by the offset its levels are drawn at at most (the vertex stage's), for each level the same
    () => Sphere3D.expand(Sphere3D(), sphere, maxRadius + getSurfaceLevelsOutwards('molecular', props)),
    geometry,
    estimate,
  );
  (surface.meta as MolecularSurfaceMeta).resolution = input.resolution;
  (surface.meta as MolecularSurfaceMeta).fieldKey = key;
  return surface;
}

async function createComputeMolecularSurface(
  graphics: GraphicsContext & { compute: ComputeContext },
  input: MolecularSurfaceComputeInput,
  props: MolecularSurfaceMeshProps,
  sphere: Sphere3D,
  groupCount: number,
  cpuField: (own: boolean) => Promise<MolecularSurfaceData>,
  target: Structure | Unit,
  textureMesh?: TextureMesh,
) {
  // with color smoothing also its kernels, which the visual's synchronous update (`processValues`) dispatches
  const kernels = props.smoothColors.name !== 'off' ? ColorSmoothingKernels : NoKernels;
  const surface = await computeArenaMolecularSurface(
    graphics,
    'triangles',
    computeTextureMeshIsosurface,
    input,
    props,
    sphere,
    groupCount,
    cpuField,
    target,
    kernels,
    estimateMolecularSurfaceVertexCount(graphics.compute, input.atoms.count, input.resolution),
    textureMesh,
  );
  surface.meta.vertexBox = TextureMesh.getGridVertexBox(input.grid.dim, input.transform);
  return surface;
}

/**
 * The molecular surface of `input` (positions within `sphere`, a group each) extracted on the GPU into the vertex
 * arena, as a structure's; nothing where the compute kernels are not supported
 */
export function createPositionMolecularSurfaceTextureMesh(
  graphics: GraphicsContext | undefined,
  input: MolecularSurfaceComputeInput,
  props: MolecularSurfaceGpuProps,
  sphere: Sphere3D,
  groupCount: number,
  cpuField: (own: boolean) => Promise<MolecularSurfaceData>,
  textureMesh?: TextureMesh,
  /** told where the GPU can't draw it (its band beyond a storage buffer): an empty surface then */
  unfit?: () => void,
  /** the arena it is first made in (`computeTextureMeshIsosurface`) */
  beside?: () => VertexArena | undefined,
): Promise<TextureMesh> | undefined {
  if (!graphics || !isMolecularSurfaceComputeSupported(graphics)) return undefined;
  return computeArenaMolecularSurface(
    graphics,
    'triangles',
    textureMeshIsosurfaceBeside(beside),
    input,
    props,
    sphere,
    groupCount,
    cpuField,
    unfit,
    'units' in input.atoms ? GatherAtomsKernels : NoKernels,
    estimateMolecularSurfaceVertexCount(graphics.compute, input.atoms.count, input.resolution),
    textureMesh,
  ).then((surface) => {
    surface.meta.vertexBox = TextureMesh.getGridVertexBox(input.grid.dim, input.transform);
    return surface;
  });
}

function createMolecularSurfaceTextureMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: MolecularSurfaceMeshProps,
  textureMesh?: TextureMesh,
): Promise<TextureMesh> {
  const graphics = ctx.graphics;
  if (!graphics || !isMolecularSurfaceComputeSupported(graphics)) {
    throw new Error('compute kernels required to create a molecular surface texture mesh');
  }
  const input = getUnitMolecularSurfaceComputeInput(structure, unit, theme.size, props);
  return createComputeMolecularSurface(
    graphics,
    input,
    props,
    unit.boundary.sphere,
    unit.elements.length,
    (own) => {
      const task = computeUnitMolecularSurface(structure, unit, theme.size, props, { bricks: true });
      return own ? task.run() : task.runInContext(ctx.runtime);
    },
    unit,
    textureMesh,
  );
}

/** As `createLeveledMolecularSurfaceMesh`, of the surface made on the GPU */
function createLeveledMolecularSurfaceTextureMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: MolecularSurfaceMeshProps,
  textureMesh?: TextureMesh,
) {
  const own = getUnitLevelProps(unit, props);
  return createMolecularSurfaceTextureMesh(ctx, unit, structure, theme, own, textureMesh).then((s) =>
    applySurfaceLevel(s, own, 'molecular'),
  );
}

function createStructureMolecularSurfaceTextureMesh(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: MolecularSurfaceMeshProps,
  textureMesh?: TextureMesh,
): Promise<TextureMesh> {
  const graphics = ctx.graphics;
  if (!graphics || !isMolecularSurfaceComputeSupported(graphics)) {
    throw new Error('compute kernels required to create a molecular surface texture mesh');
  }
  const input = getStructureMolecularSurfaceComputeInput(structure, theme.size, props);
  return createComputeMolecularSurface(
    graphics,
    input,
    props,
    structure.boundary.sphere,
    structure.elementCount,
    (own) => {
      const task = computeStructureMolecularSurface(structure, theme.size, props, { bricks: true });
      return own ? task.run() : task.runInContext(ctx.runtime);
    },
    structure,
    textureMesh,
  );
}

function processTextureMeshValues(
  values: TextureMeshValues,
  geometry: TextureMesh,
  props: MolecularSurfaceMeshProps,
  theme: Theme,
  graphics?: GraphicsContext,
) {
  const { resolution, colorTexture } = geometry.meta as MolecularSurfaceMeta;
  const csp = getColorSmoothingProps(props.smoothColors, theme.color.preferSmoothing, resolution);
  if (csp && graphics) {
    applyTextureMeshColorSmoothing(values, csp, graphics, colorTexture);
    (geometry.meta as MolecularSurfaceMeta).colorTexture = values.tColorGrid.ref.value;
  }
}

function disposeTextureMesh(geometry: TextureMesh | undefined) {
  // none where the first geometry failed (the visual destroyed then)
  if (!geometry) return;
  geometry.vertexTexture.ref.value.destroy();
  geometry.groupTexture.ref.value.destroy();
  geometry.normalTexture.ref.value.destroy();
  TextureMesh.destroy(geometry);
  (geometry.meta as MolecularSurfaceMeta).colorTexture?.destroy();
}

export function MolecularSurfaceTextureMeshVisual(materialId: number): UnitsVisual<MolecularSurfaceMeshParams> {
  return UnitsTextureMeshVisual<MolecularSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(MolecularSurfaceMeshParams),
      // its fields batched (`computeArenaMolecularSurface`)
      batched: true,
      createGeometry: createLeveledMolecularSurfaceTextureMesh,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState,
      processValues: processTextureMeshValues,
      dispose: disposeTextureMesh,
    },
    materialId,
  );
}

export function StructureMolecularSurfaceTextureMeshVisual(
  materialId: number,
): ComplexVisual<MolecularSurfaceMeshParams> {
  return ComplexTextureMeshVisual<MolecularSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(MolecularSurfaceMeshParams),
      createGeometry: createStructureMolecularSurfaceTextureMesh,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState,
      processValues: processTextureMeshValues,
      dispose: disposeTextureMesh,
    },
    materialId,
  );
}

/** The unit visual: the texture mesh of the compute path where the unit's field suits it, the CPU mesh otherwise */
export const MolecularSurfaceVisual = selectVisual(
  { gpu: MolecularSurfaceTextureMeshVisual, cpu: MolecularSurfaceMeshVisual },
  // by the unit the geometry is created of, each unit having its own field
  ({ group, structure }: StructureGroup, props, graphics) =>
    useMolecularSurfaceGpu(
      group.units[0],
      getUnitLevelProps(group.units[0], props),
      graphics,
      'triangles',
      structure.unitSymmetryGroups.length,
    )
      ? 'gpu'
      : 'cpu',
  (props, graphics) => getMolecularSurfaceCandidates(props, graphics),
);

export const StructureMolecularSurfaceVisual = selectVisual(
  { gpu: StructureMolecularSurfaceTextureMeshVisual, cpu: StructureMolecularSurfaceMeshVisual },
  (structure: Structure, props, graphics) => (useMolecularSurfaceGpu(structure, props, graphics) ? 'gpu' : 'cpu'),
  (props, graphics) => getMolecularSurfaceCandidates(props, graphics),
);
