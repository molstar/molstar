/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import {
  applySurfaceLevel,
  getSurfaceLevelPropsOffset,
  isSurfaceLevelChanged,
  SurfaceLevelsParams,
  type SurfaceLevelsProps,
} from './util/surface-levels.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  UnitsMeshParams,
  UnitsTextureMeshParams,
  type UnitsVisual,
  UnitsMeshVisual,
  UnitsTextureMeshVisual,
} from '../units-visual.js';
import {
  GaussianDensityParams,
  computeUnitGaussianDensity,
  computeUnitGaussianDensityTexture,
  computeUnitGaussianDensityTexture2d,
  type GaussianDensityProps,
  computeStructureGaussianDensity,
  computePositionGaussianDensityTexture,
  computeStructureGaussianDensityTexture,
  computeStructureGaussianDensityTexture2d,
  getComputeDensityMaxCells,
  computePackedGaussianDensityTexture,
  preparePackedGaussianDensity,
  preparePositionGaussianDensity,
  prepareUnitGaussianDensity,
} from './util/gaussian.js';
import type { VisualContext } from '../../visual.js';
import { getMaxEstimatedTriangles, type VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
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
import { logGpuFallback, missingCapabilities, type VisualUpdateState } from '../../util.js';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import {
  textureMeshIsosurfaceBeside,
  extractIsosurface,
  type IsosurfaceExtraction,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import { getAtlasIsosurfaceExtraction } from '@molstar/graphics/gl/compute/marching-cubes/atlas';
import { Box3D, Sphere3D } from '@molstar/core/math/geometry';
import type { PositionData } from '@molstar/core/math/geometry/common';
import {
  type ComplexVisual,
  ComplexMeshParams,
  ComplexMeshVisual,
  ComplexTextureMeshVisual,
  ComplexTextureMeshParams,
} from '../complex-visual.js';
import { getVolumeSliceInfo, type StructureGroup } from './util/common.js';
import type { ComputeContext, KernelRequest } from '@molstar/graphics/gl/compute';
import type { PackedAtoms, PackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
import { GatherAtomQuadsKernels } from '@molstar/graphics/gl/compute/packed-atoms-gather';
import {
  getBatchedIsosurfaceKernels,
  getIsosurfaceKernels,
  type IsosurfacePrimitive,
  isComputeIsosurfaceSupported,
} from '@molstar/graphics/gl/compute/marching-cubes/compute';
import { isGaussianDensityTextureSupported } from '@molstar/graphics/geo/gaussian-density/gpu';
import type { GaussianDensityTextureData } from '@molstar/graphics/geo/gaussian-density';
import { GaussianDensityBrickKernels, GaussianDensityKernels } from '@molstar/graphics/gl/compute/gaussian-density';
import type { GaussianDensityGridData } from '@molstar/graphics/geo/gaussian-density/gpu';
import { type ComputeBatchTicket, joinComputeBatch } from '@molstar/graphics/gl/compute/batch';
import type { Mat4 } from '@molstar/core/math/linear-algebra';
import { computeBatchedGaussianSurface } from './util/gaussian-surface-batch.js';
import { isBatchedSurfaceScale } from './util/batch-requests.js';
import { ColorSmoothingKernels } from '@molstar/graphics/gl/compute/color-smoothing';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { MeshValues } from '@molstar/graphics/gl/renderable/mesh';
import type { TextureMeshValues } from '@molstar/graphics/gl/renderable/texture-mesh';
import type { Texture } from '@molstar/graphics/gl/texture';
import { applyMeshColorSmoothing } from '@molstar/graphics/geo/geometry/mesh/color-smoothing';
import { applyTextureMeshColorSmoothing } from '@molstar/graphics/geo/geometry/texture-mesh/color-smoothing';
import { ColorSmoothingParams, getColorSmoothingProps } from '@molstar/graphics/geo/geometry/base';
import { Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { isTimingMode } from '@molstar/core/util/debug';
import { ValueCell } from '@molstar/core/util/value-cell';
import { getSurfaceSignatureDefines } from '@molstar/graphics/repr/signatures';
import { selectVisual } from '../../visual-factory.js';
import { createScratch } from '@molstar/graphics/gl/scratch';

/** the density textures the surfaces share, per context (`gl/scratch.ts`) */
const ScratchTextures = createScratch<Texture>('gaussian-surface-mesh textures');

const SharedParams = {
  ...GaussianDensityParams,
  ...ColorSmoothingParams,
  ...SurfaceLevelsParams,
  tryUseGpu: PD.Boolean(true),
};
type SharedParams = typeof SharedParams;

export const GaussianSurfaceMeshParams = {
  ...UnitsMeshParams,
  ...UnitsTextureMeshParams,
  ...SharedParams,
};
export type GaussianSurfaceMeshParams = typeof GaussianSurfaceMeshParams;

export const StructureGaussianSurfaceMeshParams = {
  ...ComplexMeshParams,
  ...ComplexTextureMeshParams,
  ...SharedParams,
};
export type StructureGaussianSurfaceMeshParams = typeof StructureGaussianSurfaceMeshParams;

/** Of the WebGL path */
const GpuCapabilities = ['floatRenderTarget', 'floatTextureLinear', 'multipleRenderTargets'] as const;

/**
 * What a density is computed over: the unit's box and atoms for the surface of a symmetry group (each unit has its own
 * density; `groups` its structure's symmetry groups, its surface computed in a batch with theirs), the structure's for
 * the surface of the whole structure
 */
type DensityExtent = { readonly box: Box3D; readonly elementCount: number; readonly groups: number };

function getDensityExtent(target: Structure | Unit, groups = 1): DensityExtent {
  return 'units' in target
    ? { box: target.boundary.box, elementCount: target.elementCount, groups: 1 }
    : { box: target.boundary.box, elementCount: target.elements.length, groups };
}

/** What the GPU path reads of the props of a Gaussian surface's visual (the surface's and the wireframe's) */
export type GaussianSurfaceGpuProps = GaussianDensityProps & { readonly tryUseGpu: boolean };

/** Why the 2d density of the WebGL path doesn't fit, if it doesn't */
function unsuitableForGpu(extent: DensityExtent, props: GaussianSurfaceGpuProps, graphics: GraphicsContext) {
  // the GPU is much more memory contraint, especially true for integrated GPUs,
  // being conservative here still allows for small and medium sized assemblies
  const d = graphics.resources.limits.maxTextureSize / 3;
  const { areaCells, maxAreaCells } = getVolumeSliceInfo(extent.box, props.resolution, d * d);
  if (areaCells >= maxAreaCells) return `the largest slice has ${areaCells} cells, at most ${maxAreaCells} fit`;
}

/**
 * Why the 3d density of the compute path doesn't fit, if it doesn't: each dimension a 3d texture's, all cells the
 * budget (the WebGL criterion is the 2d atlas of slices, sized by the smaller WebGPU 2d texture limit it would exclude
 * medium structures)
 */
function unsuitableForCompute(
  extent: DensityExtent,
  props: GaussianSurfaceGpuProps,
  graphics: GraphicsContext & { compute: ComputeContext },
) {
  const { dim, cells } = getComputeDensityGrid(extent.box, props);
  const max3d = graphics.resources.limits.max3dTextureSize;
  const n = Math.max(dim[0], dim[1], dim[2]);
  if (n > max3d) return `the density grid has ${n} cells along an axis, 3d textures at most ${max3d}`;
  const maxCells = getComputeDensityMaxCells(graphics.compute);
  if (cells > maxCells) return `the density grid has ${cells} cells, at most ${maxCells}`;
  // without the counts: logged once, not once per small unit (`logGpuFallback`)
  // (batched: of any size, `isBatchedSurfaceScale`)
  const batched = isBatchedSurfaceScale(extent.groups);
  if (!batched && cells < SmallSurfaceCells && extent.elementCount < SmallSurfaceAtoms) {
    return `small (under ${SmallSurfaceCells} density cells and ${SmallSurfaceAtoms} atoms): faster on the CPU`;
  }
}

/** The cells of the compute path's 3d density of `box` */
function getComputeDensityGrid(box: Box3D, props: GaussianSurfaceGpuProps) {
  // the padding of the density: twice the largest radius (3 Å bounds it) and four cells
  const pad = 2 * 3 + 4 * props.resolution;
  const size = Box3D.size(Vec3(), box);
  const dim = [0, 1, 2].map((i) => Math.ceil((size[i] + 2 * pad) / props.resolution));
  return { dim, cells: dim[0] * dim[1] * dim[2] };
}

/**
 * Below both, the compute path's surfaces are computed on the CPU: it takes 1–6 ms there, less than the compute path's
 * dispatches and readback (about 6–7 ms whatever the size); above, the compute path is faster at any resolution, on a
 * weak integrated GPU too (AMD Radeon of a Ryzen 7900X: 30k atoms at resolution 2 in 11 ms against 30 ms on the CPU).
 * The atoms bound the CPU's density work on coarse grids (10k atoms at resolution 3: 43k cells, 10 ms).
 */
const SmallSurfaceCells = 100_000;
const SmallSurfaceAtoms = 5000;

/** Compute marching cubes on the GPU gaussian density (WebGPU), of triangles or (the wireframe's) lines */
function computeSupport(
  graphics: GraphicsContext,
  primitive: IsosurfacePrimitive = 'triangles',
): graphics is GraphicsContext & { compute: ComputeContext } {
  return (
    graphics.capabilities.texture3d &&
    isGaussianDensityTextureSupported(graphics) &&
    isComputeIsosurfaceSupported(graphics) &&
    (primitive === 'triangles' ||
      getIsosurfaceKernels(DensityInput, primitive).every((k) => graphics.compute.isKernelSupported(k.code, k.schema)))
  );
}

/** Why GPU surfaces are not available, if they are not (compute kernels, or the WebGL path), before what a structure needs */
export function getGaussianSurfaceGpuUnsupportedReason(graphics: GraphicsContext): string | undefined {
  if (computeSupport(graphics)) return;
  if (!getAtlasIsosurfaceExtraction(graphics)) return 'no compute kernels or fragment-shader marching cubes';
  const missing = missingCapabilities(graphics, GpuCapabilities);
  if (missing.length) return `missing ${missing.join(', ')}`;
}

/** Whether GPU surfaces are available (compute kernels, or the WebGL path), before what a structure needs */
export function isGaussianSurfaceGpuSupported(graphics: GraphicsContext) {
  return !getGaussianSurfaceGpuUnsupportedReason(graphics);
}

/**
 * Why not on the GPU by the props and the context alone, see `getGpuFallbackReason`; the wireframe's lines
 * (`primitive` `'lines'`) by compute kernels only
 */
function getPropsGpuFallbackReason(
  props: GaussianSurfaceGpuProps,
  graphics: GraphicsContext | undefined,
  primitive: IsosurfacePrimitive,
) {
  if (!props.tryUseGpu) return 'tryUseGpu is off';
  if (!graphics) return 'no graphics context';
  if (props.includeParent) return 'includeParent is on';
  if (props.floodfill !== 'off') return `floodfill is '${props.floodfill}'`;
  // the compute path decides by the size of the surface instead (`unsuitableForCompute`)
  if (computeSupport(graphics, primitive)) return;
  if (primitive === 'lines') return 'no compute kernels (WebGL computes it on the CPU)';
  // WebGL: lower resolutions are about as fast on the CPU as with the histogram pyramid on integrated GPUs, and very
  // low resolutions have artifacts there
  if (props.resolution > 1) return `the resolution ${props.resolution} is above 1 (about as fast on the CPU)`;
  if (!getAtlasIsosurfaceExtraction(graphics)) return 'no compute kernels or fragment-shader marching cubes';
  const missing = missingCapabilities(graphics, GpuCapabilities);
  if (missing.length) return `missing ${missing.join(', ')}`;
}

/**
 * Why the Gaussian surface of `target` is computed on the CPU, if it is (the props, the context, the size): a unit's
 * as a surface per symmetry group, a structure's as the surface of the whole structure; `primitive` `'lines'` of its
 * wireframe
 */
export function getGaussianSurfaceGpuFallbackReason(
  target: Structure | Unit,
  props: GaussianSurfaceGpuProps,
  graphics?: GraphicsContext,
  primitive: IsosurfacePrimitive = 'triangles',
  /** a unit's structure's symmetry groups */
  groups?: number,
) {
  return getGpuFallbackReason(getDensityExtent(target, groups), props, graphics, primitive);
}

function getGpuFallbackReason(
  extent: DensityExtent,
  props: GaussianSurfaceGpuProps,
  graphics: GraphicsContext | undefined,
  primitive: IsosurfacePrimitive,
) {
  const reason = getPropsGpuFallbackReason(props, graphics, primitive);
  if (reason || !graphics) return reason;
  if (computeSupport(graphics, primitive)) return unsuitableForCompute(extent, props, graphics);
  return unsuitableForGpu(extent, props, graphics);
}

/**
 * GPU surfaces: the WebGL histogram pyramid on the 2d density, or compute kernels on the 3d density (WebGPU); the
 * wireframe's lines (`primitive` `'lines'`) by compute kernels only. Logged if not
 */
export function useGaussianSurfaceGpu(
  target: Structure | Unit,
  props: GaussianSurfaceGpuProps,
  graphics: GraphicsContext | undefined,
  primitive: IsosurfacePrimitive = 'triangles',
  /** a unit's structure's symmetry groups */
  groups?: number,
): boolean {
  const reason = getGpuFallbackReason(getDensityExtent(target, groups), props, graphics, primitive);
  if (reason && props.tryUseGpu) {
    logGpuFallback(primitive === 'lines' ? 'Gaussian surface wireframe' : 'Gaussian surface', reason);
  }
  return !reason;
}

/**
 * The 3d density texture of the compute path, shared by the surfaces and only grown: the isosurface reads it by grid
 * coordinates, and defining it to each unit's grid recreated it per unit
 */
export function getComputeDensityTexture(graphics: GraphicsContext) {
  return ScratchTextures.getOrCreate(
    graphics,
    () => graphics.resources.texture('volume-float16', 'rgba', 'fp16', 'linear'),
    'gaussian-surface-3d',
  );
}

/** The 2d density texture of the fragment-shader path, shared by the surfaces */
function getDensityTexture2d(graphics: GraphicsContext) {
  const { resources, capabilities } = graphics;
  return ScratchTextures.getOrCreate(
    graphics,
    () =>
      capabilities.halfFloatRenderTarget
        ? resources.texture('image-float16', 'rgba', 'fp16', 'linear')
        : capabilities.floatBlend
          ? resources.texture('image-float32', 'rgba', 'float', 'linear')
          : resources.texture('image-uint8', 'rgba', 'ubyte', 'linear'),
    GaussianSurfaceName,
  );
}

/**
 * Vertex count estimate of a Gaussian surface of `atomCount` atoms (unindexed, three per triangle): polymer chains of
 * PDB entries (3j3q, 4v6x, 3pqr, 1m4x at resolutions 0.7 to 4) have 57–80 · atoms / resolution² as the median (lower
 * at coarser resolutions; cavities inside make it linear in the atoms), 96 at most: within the arena's triangle
 * headroom (1.5×) of 75; units of isolated atoms (ions, waters) about 250, extracted again. Fewer at grids coarser than
 * 6 Å, whose cells hold many atoms (medians of 9,000 surfaces of proteins: 40 at 8 Å, 23 at 16, 13 at 32; estimated
 * above them, for their spread). At most what the device's buffers take (`getMaxEstimatedTriangles`)
 */
export function estimateGaussianSurfaceVertexCount(
  compute: { readonly maxStorageBufferSize: number },
  atomCount: number,
  resolution: number,
) {
  const coarse = resolution > 6 ? (6 / resolution) ** 0.7 : 1;
  return Math.min(3 * getMaxEstimatedTriangles(compute), (75 * coarse * atomCount) / (resolution * resolution));
}

/** The visual's props: the density, and the color smoothing applied to the surface once created */
type GaussianSurfaceProps = GaussianDensityProps &
  Partial<Pick<PD.Values<GaussianSurfaceMeshParams>, 'smoothColors'>> &
  Partial<SurfaceLevelsProps>;

/** How the isosurface reads the density texture */
const DensityInput = { kind: 'texture', channel: 'alpha', packedGroup: true } as const;

/** The vertex arena's lifecycle of a geometry (`computeTextureMeshIsosurface`, `computeLinesIsosurface`) */
type ArenaIsosurface<G> = (
  graphics: GraphicsContext & { compute: ComputeContext },
  extract: IsosurfaceExtraction,
  groupCount: number,
  boundingSphere: () => Sphere3D,
  geometry: G | undefined,
  estimate: number,
) => Promise<G>;

/** What a surface's extraction knows of its density: the grid it was extracted on */
type DensityLayout = { maxRadius: number; resolution: number; gridDim: Vec3; transform: Mat4 };

/**
 * The isosurface (`primitive`: triangles, or the wireframe's lines) of a 3d gaussian density with compute kernels, the
 * group packed in the density's rgb, extracted into `geometry` by `isosurface`; drawn indirectly. `computeDensity` is
 * called by each extraction (the density texture is shared). With `layout` (a unit's atoms and grid, not computed) a
 * member of the open batch (`openComputeBatch`): its density in bricks with the batch's others, extracted together
 * (`computeBatchedGaussianSurface`), the dense texture where not batched. `kernels`, compiled with the density's and
 * the marching cubes' (in the background), are what the visual's synchronous update dispatches; `estimate` the drawn
 * vertex count. Returns the geometry and the grid of its last density
 */
export async function computeArenaGaussianSurface<G extends { readonly meta: { [k: string]: unknown } }>(
  graphics: GraphicsContext & { compute: ComputeContext },
  primitive: IsosurfacePrimitive,
  isosurface: ArenaIsosurface<G>,
  computeDensity: () => GaussianDensityTextureData,
  props: GaussianDensityProps,
  sphere: Sphere3D,
  groupCount: number,
  kernels: readonly KernelRequest[],
  estimate: number,
  geometry?: G,
  layout?: () => GaussianDensityGridData,
) {
  // the open batch's member, joined before the first await: its density queued once the window's are; an extraction
  // again alone
  const batch = { ticket: layout ? joinComputeBatch(graphics.compute) : undefined };
  try {
    return await computeArenaDensitySurface(
      batch,
      graphics,
      primitive,
      isosurface,
      computeDensity,
      props,
      sphere,
      groupCount,
      kernels,
      estimate,
      geometry,
      layout,
    );
  } finally {
    batch.ticket?.leave();
  }
}

async function computeArenaDensitySurface<G extends { readonly meta: { [k: string]: unknown } }>(
  batch: { ticket: ComputeBatchTicket | undefined },
  graphics: GraphicsContext & { compute: ComputeContext },
  primitive: IsosurfacePrimitive,
  isosurface: ArenaIsosurface<G>,
  computeDensity: () => GaussianDensityTextureData,
  props: GaussianDensityProps,
  sphere: Sphere3D,
  groupCount: number,
  kernels: readonly KernelRequest[],
  estimate: number,
  geometry: G | undefined,
  layout: (() => GaussianDensityGridData) | undefined,
) {
  // compiled in the background, not blocking the queue (and frames) at the first dispatch: all before the density is
  // computed, into a texture shared by the surfaces, which another surface could write while the isosurface waited for
  // its kernels
  await graphics.compute.prepareKernels(getDensitySurfaceKernels(primitive, !!batch.ticket, kernels));
  // the bricks a unit's density marked in a batch, keyed by the visual's geometry (kept across its updates and a
  // trajectory's frames)
  const key = (geometry?.meta as GaussianSurfaceMeta | undefined)?.densityKey ?? {};
  // computed by each extraction, right before its commands: the texture is shared, and the pages of the surface are
  // reserved (awaited) before
  const last: { density?: DensityLayout } = {};
  const extraRadius = props.radiusOffset * (1 + Math.exp(-props.smoothness));
  const surface = await isosurface(
    graphics,
    async (target) => {
      const { ticket } = batch;
      batch.ticket = undefined;
      if (ticket && layout) {
        let density: GaussianDensityGridData;
        try {
          density = layout();
        } catch (e) {
          ticket.leave();
          throw e;
        }
        const run = await ticket.wait();
        const outcome = await computeBatchedGaussianSurface(run, {
          graphics,
          density,
          smoothness: props.smoothness,
          key,
          target,
        });
        if ('skipped' in outcome) return undefined;
        if ('result' in outcome) {
          const { maxRadius, resolution, dim, transform } = density;
          last.density = { maxRadius, resolution, gridDim: dim, transform };
          return outcome.result;
        }
      }
      const d = computeDensity();
      last.density = d;
      const isoLevel = Math.exp(-props.smoothness) / d.radiusFactor;
      const input = { ...DensityInput, texture: d.texture };
      return extractIsosurface(graphics, input, d.gridDim, isoLevel, d.transform, false, target);
    },
    groupCount,
    () => Sphere3D.expand(Sphere3D(), sphere, (last.density?.maxRadius ?? 0) + extraRadius),
    geometry,
    estimate,
  );
  const { density } = last;
  if (!density) throw new Error('expected the density of the surface');
  (surface.meta as GaussianSurfaceMeta).densityKey = key;
  return { surface, density };
}

/** The kernels of a surface's density and extraction, by primitive, batch and extra kernels (asked per unit and frame) */
const densitySurfaceKernels = new WeakMap<readonly KernelRequest[], Map<string, readonly KernelRequest[]>>();
const NoKernels: readonly KernelRequest[] = [];
function getDensitySurfaceKernels(primitive: IsosurfacePrimitive, batched: boolean, kernels: readonly KernelRequest[]) {
  // none: one entry whoever passed them (an array of its own each call)
  const extra = kernels.length > 0 ? kernels : NoKernels;
  let byKey = densitySurfaceKernels.get(extra);
  if (!byKey) densitySurfaceKernels.set(extra, (byKey = new Map()));
  const key = `${primitive} ${batched}`;
  let requests = byKey.get(key);
  if (!requests) {
    requests = [
      ...GaussianDensityKernels,
      ...getIsosurfaceKernels(DensityInput, primitive),
      // a batch's units' (`computeBatchedGaussianSurface`)
      ...(batched ? [...GaussianDensityBrickKernels, ...getBatchedIsosurfaceKernels(primitive)] : NoKernels),
      ...extra,
    ];
    byKey.set(key, requests);
  }
  return requests;
}

/**
 * `sphere` out by the offset a coarser level of `props` is drawn at (`getSurfaceLevelPropsOffset`, the vertex stage's:
 * the surface as made), outwards
 */
function getLevelSphere(sphere: Sphere3D, props: { readonly resolution: number; readonly lodFinest?: number }) {
  const offset = getSurfaceLevelPropsOffset('gaussian', props);
  return offset > 0 ? Sphere3D.expand(Sphere3D(), sphere, offset) : sphere;
}

const PackedSmoothingKernels: readonly KernelRequest[] = [...ColorSmoothingKernels, ...GatherAtomQuadsKernels];

async function createComputeGaussianSurface(
  graphics: GraphicsContext & { compute: ComputeContext },
  computeDensity: () => GaussianDensityTextureData,
  props: GaussianSurfaceProps,
  sphere: Sphere3D,
  groupCount: number,
  textureMesh?: TextureMesh,
  layout?: () => GaussianDensityGridData,
  beside?: () => VertexArena | undefined,
  isPacked = false,
) {
  // with color smoothing also its kernels, which the visual's synchronous update (`processValues`) dispatches (the
  // color type not known yet)
  const isSmoothed = !!props.smoothColors && props.smoothColors.name !== 'off';
  const kernels = isPacked
    ? isSmoothed
      ? PackedSmoothingKernels
      : GatherAtomQuadsKernels
    : isSmoothed
      ? ColorSmoothingKernels
      : [];
  const { surface, density } = await computeArenaGaussianSurface(
    graphics,
    'triangles',
    textureMeshIsosurfaceBeside(beside),
    computeDensity,
    props,
    getLevelSphere(sphere, props),
    groupCount,
    kernels,
    // by the resolution asked for (the density's may be coarser for large grids: fewer vertices)
    estimateGaussianSurfaceVertexCount(graphics.compute, groupCount, props.resolution),
    textureMesh,
    layout,
  );
  (surface.meta as GaussianSurfaceMeta).resolution = density.resolution;
  // a re-extraction computes the same grid
  surface.meta.vertexBox = TextureMesh.getGridVertexBox(density.gridDim, density.transform);
  return surface;
}

/** The visuals the props and context allow, before the size decides (`useGaussianSurfaceGpu`) */
export function getGaussianSurfaceCandidates(
  props: GaussianSurfaceGpuProps,
  graphics: GraphicsContext | undefined,
  primitive: IsosurfacePrimitive = 'triangles',
) {
  return getPropsGpuFallbackReason(props, graphics, primitive) ? (['cpu'] as const) : (['gpu', 'cpu'] as const);
}

export const GaussianSurfaceVisual = selectVisual(
  { gpu: GaussianSurfaceTextureMeshVisual, cpu: GaussianSurfaceMeshVisual },
  // by the unit the geometry is created of (`createGaussianSurfaceMesh`), each unit having its own density
  ({ group, structure }: StructureGroup, props, graphics) =>
    useGaussianSurfaceGpu(group.units[0], props, graphics, 'triangles', structure.unitSymmetryGroups.length)
      ? 'gpu'
      : 'cpu',
  (props, graphics) => getGaussianSurfaceCandidates(props, graphics),
);

export const StructureGaussianSurfaceVisual = selectVisual(
  { gpu: StructureGaussianSurfaceTextureMeshVisual, cpu: StructureGaussianSurfaceMeshVisual },
  (structure: Structure, props, graphics) => (useGaussianSurfaceGpu(structure, props, graphics) ? 'gpu' : 'cpu'),
  (props, graphics) => getGaussianSurfaceCandidates(props, graphics),
);

type GaussianSurfaceMeta = {
  resolution?: number;
  colorTexture?: Texture;
  /** the needs of its density in a batch (`computeBatchedGaussianSurface`) */
  densityKey?: object;
};

//

async function createGaussianSurfaceMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: GaussianDensityProps,
  mesh?: Mesh,
): Promise<Mesh> {
  const { smoothness, floodfill, includeParent, radiusOffset } = props;
  const { transform, field, idField, radiusFactor, resolution, maxRadius } = await computeUnitGaussianDensity(
    structure,
    unit,
    theme.size,
    props,
  ).runInContext(ctx.runtime);

  const isoLevel = Math.exp(-smoothness) / radiusFactor;
  const params = {
    isoLevel,
    scalarField: floodfill !== 'off' ? Tensor.createFloodfilled(field, isoLevel, floodfill) : field,
    idField,
  };
  const surface = await computeMarchingCubesMesh(params, mesh).runAsChild(ctx.runtime);
  (surface.meta.resolution as GaussianSurfaceMeta['resolution']) = resolution;

  if (includeParent) {
    const iterations = Math.ceil(2 / resolution);
    Mesh.smoothEdges(surface, { iterations, maxNewEdgeLength: Math.sqrt(2) });
  }

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }

  const extraRadius = radiusOffset * (1 + Math.exp(-smoothness));
  const sphere = Sphere3D.expand(Sphere3D(), unit.boundary.sphere, maxRadius + extraRadius);
  surface.setBoundingSphere(sphere);

  return surface;
}

/**
 * The surface with the range it is drawn over where it is a level of detail (`getSurfaceLevels`). One function for
 * every visual made: a merged visual is kept by its builder's.
 */
async function createLeveledGaussianSurfaceMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: PD.Values<GaussianSurfaceMeshParams>,
  mesh?: Mesh,
) {
  return applySurfaceLevel(
    await createGaussianSurfaceMesh(ctx, unit, structure, theme, props, mesh),
    props,
    'gaussian',
  );
}

export function GaussianSurfaceMeshVisual(materialId: number): UnitsVisual<GaussianSurfaceMeshParams> {
  return UnitsMeshVisual<GaussianSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(GaussianSurfaceMeshParams),
      signatureDefines: getSurfaceSignatureDefines,
      createGeometry: createLeveledGaussianSurfaceMesh,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<GaussianSurfaceMeshParams>,
        currentProps: PD.Values<GaussianSurfaceMeshParams>,
      ) => {
        state.createGeometry =
          newProps.resolution !== currentProps.resolution ||
          newProps.radiusOffset !== currentProps.radiusOffset ||
          newProps.smoothness !== currentProps.smoothness ||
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
      },
      processValues: (
        values: MeshValues,
        geometry: Mesh,
        props: PD.Values<GaussianSurfaceMeshParams>,
        theme: Theme,
        graphics?: GraphicsContext,
        perVertexOnGpu?: boolean,
      ) => {
        const { resolution, colorTexture } = geometry.meta as GaussianSurfaceMeta;
        const csp = getColorSmoothingProps(props.smoothColors, theme.color.preferSmoothing, resolution);
        if (csp) {
          applyMeshColorSmoothing(values, csp, graphics, colorTexture, perVertexOnGpu);
          (geometry.meta.colorTexture as GaussianSurfaceMeta['colorTexture']) = values.tColorGrid.ref.value;
        }
      },
      dispose: (geometry: Mesh) => {
        (geometry.meta as GaussianSurfaceMeta).colorTexture?.destroy();
      },
    },
    materialId,
  );
}

//

async function createStructureGaussianSurfaceMesh(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: GaussianDensityProps,
  mesh?: Mesh,
): Promise<Mesh> {
  const { smoothness, floodfill, includeParent, radiusOffset } = props;
  const { transform, field, idField, radiusFactor, resolution, maxRadius } = await computeStructureGaussianDensity(
    structure,
    theme.size,
    props,
  ).runInContext(ctx.runtime);

  const isoLevel = Math.exp(-smoothness) / radiusFactor;
  const params = {
    isoLevel,
    scalarField: floodfill !== 'off' ? Tensor.createFloodfilled(field, isoLevel, floodfill) : field,
    idField,
  };
  const surface = await computeMarchingCubesMesh(params, mesh).runAsChild(ctx.runtime);
  (surface.meta.resolution as GaussianSurfaceMeta['resolution']) = resolution;

  if (includeParent) {
    const iterations = Math.ceil(2 / resolution);
    Mesh.smoothEdges(surface, { iterations, maxNewEdgeLength: Math.sqrt(2) });
  }

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }

  const extraRadius = radiusOffset * (1 + Math.exp(-smoothness));
  const sphere = Sphere3D.expand(Sphere3D(), structure.boundary.sphere, maxRadius + extraRadius);
  surface.setBoundingSphere(sphere);

  return surface;
}

export function StructureGaussianSurfaceMeshVisual(
  materialId: number,
): ComplexVisual<StructureGaussianSurfaceMeshParams> {
  return ComplexMeshVisual<StructureGaussianSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(StructureGaussianSurfaceMeshParams),
      signatureDefines: getSurfaceSignatureDefines,
      createGeometry: createStructureGaussianSurfaceMesh,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<GaussianSurfaceMeshParams>,
        currentProps: PD.Values<GaussianSurfaceMeshParams>,
      ) => {
        state.createGeometry =
          newProps.resolution !== currentProps.resolution ||
          newProps.radiusOffset !== currentProps.radiusOffset ||
          newProps.smoothness !== currentProps.smoothness ||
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
      },
      processValues: (
        values: MeshValues,
        geometry: Mesh,
        props: PD.Values<GaussianSurfaceMeshParams>,
        theme: Theme,
        graphics?: GraphicsContext,
      ) => {
        const { resolution, colorTexture } = geometry.meta as GaussianSurfaceMeta;
        const csp = getColorSmoothingProps(props.smoothColors, theme.color.preferSmoothing, resolution);
        if (csp) {
          applyMeshColorSmoothing(values, csp, graphics, colorTexture);
          (geometry.meta.colorTexture as GaussianSurfaceMeta['colorTexture']) = values.tColorGrid.ref.value;
        }
      },
      dispose: (geometry: Mesh) => {
        (geometry.meta as GaussianSurfaceMeta).colorTexture?.destroy();
      },
    },
    materialId,
  );
}

//

const GaussianSurfaceName = 'gaussian-surface';

function createGaussianSurfaceTextureMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: GaussianSurfaceProps,
  textureMesh?: TextureMesh,
): TextureMesh | Promise<TextureMesh> {
  const graphics = ctx.graphics;
  if (graphics && computeSupport(graphics)) {
    const computeDensity = () =>
      computeUnitGaussianDensityTexture(
        structure,
        unit,
        theme.size,
        props,
        graphics,
        getComputeDensityTexture(graphics),
        true,
      );
    return createComputeGaussianSurface(
      graphics,
      computeDensity,
      props,
      unit.boundary.sphere,
      unit.elements.length,
      textureMesh,
      () => prepareUnitGaussianDensity(structure, unit, theme.size, props, graphics.compute),
    );
  }
  const atlas = graphics && getAtlasIsosurfaceExtraction(graphics);
  if (!graphics || !atlas) {
    throw new Error('compute kernels or fragment-shader marching cubes required to create a gaussian surface');
  }

  const densityTexture = getDensityTexture2d(graphics);

  const axisOrder = Vec3.create(0, 1, 2);
  const groupCount = unit.elements.length;

  const create = (textureMesh?: TextureMesh) => {
    if (isTimingMode) graphics.timer.group('createGaussianSurfaceTextureMesh');
    const densityTextureData = computeUnitGaussianDensityTexture2d(
      structure,
      unit,
      theme.size,
      true,
      props,
      graphics,
      densityTexture,
    );
    const isoLevel = Math.exp(-props.smoothness) / densityTextureData.radiusFactor;

    const buffer = textureMesh?.doubleBuffer.get(graphics);
    const gv = atlas.extract(
      graphics,
      {
        texture: densityTextureData.texture,
        channel: 'alpha',
        gridDim: densityTextureData.gridDim,
        gridTexDim: densityTextureData.gridTexDim,
        gridDataDim: densityTextureData.gridDataDim,
        gridTexScale: densityTextureData.gridTexScale,
        transform: densityTextureData.transform,
        isoValue: isoLevel,
        invert: false,
        packedGroup: true,
        axisOrder: axisOrder,
        constantGroup: true,
      },
      buffer,
    );
    if (isTimingMode) graphics.timer.groupEnd('createGaussianSurfaceTextureMesh');

    const extraRadius = props.radiusOffset * (1 + Math.exp(-props.smoothness));
    const boundingSphere = Sphere3D.expand(
      Sphere3D(),
      getLevelSphere(unit.boundary.sphere, props),
      densityTextureData.maxRadius + extraRadius,
    );
    const surface = TextureMesh.create(
      gv.vertexCount,
      groupCount,
      gv.vertexTexture,
      gv.groupTexture,
      gv.normalTexture,
      boundingSphere,
      textureMesh,
    );
    (surface.meta as GaussianSurfaceMeta).resolution = densityTextureData.resolution;
    surface.meta.vertexBox = TextureMesh.getGridVertexBox(densityTextureData.gridDim, densityTextureData.transform);
    return surface;
  };

  return create(textureMesh);
}

/** As `createLeveledGaussianSurfaceMesh`, of the surface made on the GPU */
function createLeveledGaussianSurfaceTextureMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: PD.Values<GaussianSurfaceMeshParams>,
  textureMesh?: TextureMesh,
) {
  const surface = createGaussianSurfaceTextureMesh(ctx, unit, structure, theme, props, textureMesh);
  return surface instanceof Promise
    ? surface.then((s) => applySurfaceLevel(s, props, 'gaussian'))
    : applySurfaceLevel(surface, props, 'gaussian');
}

export function GaussianSurfaceTextureMeshVisual(materialId: number): UnitsVisual<GaussianSurfaceMeshParams> {
  return UnitsTextureMeshVisual<GaussianSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(GaussianSurfaceMeshParams),
      // its densities batched (`computeArenaGaussianSurface`)
      batched: true,
      createGeometry: createLeveledGaussianSurfaceTextureMesh,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<GaussianSurfaceMeshParams>,
        currentProps: PD.Values<GaussianSurfaceMeshParams>,
      ) => {
        state.createGeometry =
          newProps.resolution !== currentProps.resolution ||
          newProps.radiusOffset !== currentProps.radiusOffset ||
          newProps.smoothness !== currentProps.smoothness ||
          newProps.ignoreHydrogens !== currentProps.ignoreHydrogens ||
          newProps.ignoreHydrogensVariant !== currentProps.ignoreHydrogensVariant ||
          newProps.traceOnly !== currentProps.traceOnly ||
          isSurfaceLevelChanged(newProps, currentProps);

        if (newProps.smoothColors.name !== currentProps.smoothColors.name) {
          state.updateColor = true;
        } else if (newProps.smoothColors.name === 'on' && currentProps.smoothColors.name === 'on') {
          if (newProps.smoothColors.params.resolutionFactor !== currentProps.smoothColors.params.resolutionFactor)
            state.updateColor = true;
          if (newProps.smoothColors.params.sampleStride !== currentProps.smoothColors.params.sampleStride)
            state.updateColor = true;
        }
      },
      processValues: (
        values: TextureMeshValues,
        geometry: TextureMesh,
        props: PD.Values<GaussianSurfaceMeshParams>,
        theme: Theme,
        graphics?: GraphicsContext,
      ) => {
        const { resolution, colorTexture } = geometry.meta as GaussianSurfaceMeta;
        const csp = getColorSmoothingProps(props.smoothColors, theme.color.preferSmoothing, resolution);
        if (csp && graphics) {
          applyTextureMeshColorSmoothing(values, csp, graphics, colorTexture);
          (geometry.meta as GaussianSurfaceMeta).colorTexture = values.tColorGrid.ref.value;
        }
      },
      dispose: (geometry: TextureMesh) => {
        geometry.vertexTexture.ref.value.destroy();
        geometry.groupTexture.ref.value.destroy();
        geometry.normalTexture.ref.value.destroy();
        TextureMesh.destroy(geometry);

        (geometry.meta as GaussianSurfaceMeta).colorTexture?.destroy();
      },
    },
    materialId,
  );
}

//

/** Whether Gaussian surfaces are extracted into the vertex arena (compute kernels): what merges as texture meshes */
export function isGaussianSurfaceComputeSupported(graphics: GraphicsContext | undefined) {
  return !!graphics && computeSupport(graphics);
}

/**
 * The Gaussian surface of `position`s (within `box` and `sphere`, a group each) extracted on the GPU into the vertex
 * arena, as a structure's; nothing where the compute kernels are not supported
 */
export function createPositionGaussianSurfaceTextureMesh(
  graphics: GraphicsContext | undefined,
  /** not called with `packed` */
  getPosition: () => PositionData,
  box: Box3D,
  sphere: Sphere3D,
  radius: (index: number) => number,
  groupCount: number,
  /** with a coarser level's finest grid (`lodFinest`): its bounds out by its offset */
  props: GaussianDensityProps & { readonly lodFinest?: number },
  textureMesh?: TextureMesh,
  /** the arena it is first made in (`computeTextureMeshIsosurface`) */
  beside?: () => VertexArena | undefined,
  /** the same as packed atoms, and their largest radius (`props`' offset in both) */
  packed?: { readonly atoms: PackedAtoms; readonly maxRadius: number; readonly store: PackedAtomStore | undefined },
): Promise<TextureMesh> | undefined {
  if (!graphics || !computeSupport(graphics)) return undefined;
  const computeDensity = () => {
    const texture = getComputeDensityTexture(graphics);
    if (packed) {
      const { atoms, maxRadius, store } = packed;
      return computePackedGaussianDensityTexture(atoms, box, maxRadius, props, graphics, store, texture, true);
    }
    return computePositionGaussianDensityTexture(getPosition(), box, radius, props, graphics, texture, true);
  };
  return createComputeGaussianSurface(
    graphics,
    computeDensity,
    props as GaussianSurfaceProps,
    sphere,
    groupCount,
    textureMesh,
    () =>
      packed
        ? preparePackedGaussianDensity(packed.atoms, box, packed.maxRadius, props, graphics.compute, packed.store)
        : preparePositionGaussianDensity(getPosition(), box, radius, props, graphics.compute),
    beside,
    !!packed,
  );
}

function createStructureGaussianSurfaceTextureMesh(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: GaussianSurfaceProps,
  textureMesh?: TextureMesh,
): TextureMesh | Promise<TextureMesh> {
  const graphics = ctx.graphics;
  if (graphics && computeSupport(graphics)) {
    const computeDensity = () =>
      computeStructureGaussianDensityTexture(
        structure,
        theme.size,
        props,
        graphics,
        getComputeDensityTexture(graphics),
        true,
      );
    return createComputeGaussianSurface(
      graphics,
      computeDensity,
      props,
      structure.boundary.sphere,
      structure.elementCount,
      textureMesh,
    );
  }
  const atlas = graphics && getAtlasIsosurfaceExtraction(graphics);
  if (!graphics || !atlas) {
    throw new Error('compute kernels or fragment-shader marching cubes required to create a gaussian surface');
  }

  const densityTexture = getDensityTexture2d(graphics);

  const axisOrder = Vec3.create(0, 1, 2);
  const groupCount = structure.elementCount;

  const create = (textureMesh?: TextureMesh) => {
    if (isTimingMode) graphics.timer.group('createStructureGaussianSurfaceTextureMesh');
    const densityTextureData = computeStructureGaussianDensityTexture2d(
      structure,
      theme.size,
      true,
      props,
      graphics,
      densityTexture,
    );
    const isoLevel = Math.exp(-props.smoothness) / densityTextureData.radiusFactor;

    const buffer = textureMesh?.doubleBuffer.get(graphics);
    const gv = atlas.extract(
      graphics,
      {
        texture: densityTextureData.texture,
        channel: 'alpha',
        gridDim: densityTextureData.gridDim,
        gridTexDim: densityTextureData.gridTexDim,
        gridDataDim: densityTextureData.gridDataDim,
        gridTexScale: densityTextureData.gridTexScale,
        transform: densityTextureData.transform,
        isoValue: isoLevel,
        invert: false,
        packedGroup: true,
        axisOrder: axisOrder,
        constantGroup: true,
      },
      buffer,
    );
    if (isTimingMode) graphics.timer.groupEnd('createStructureGaussianSurfaceTextureMesh');

    const extraRadius = props.radiusOffset * (1 + Math.exp(-props.smoothness));
    const boundingSphere = Sphere3D.expand(
      Sphere3D(),
      getLevelSphere(structure.boundary.sphere, props),
      densityTextureData.maxRadius + extraRadius,
    );
    const surface = TextureMesh.create(
      gv.vertexCount,
      groupCount,
      gv.vertexTexture,
      gv.groupTexture,
      gv.normalTexture,
      boundingSphere,
      textureMesh,
    );
    (surface.meta as GaussianSurfaceMeta).resolution = densityTextureData.resolution;
    surface.meta.vertexBox = TextureMesh.getGridVertexBox(densityTextureData.gridDim, densityTextureData.transform);
    return surface;
  };

  return create(textureMesh);
}

export function StructureGaussianSurfaceTextureMeshVisual(
  materialId: number,
): ComplexVisual<StructureGaussianSurfaceMeshParams> {
  return ComplexTextureMeshVisual<StructureGaussianSurfaceMeshParams>(
    {
      defaultProps: PD.getDefaultValues(StructureGaussianSurfaceMeshParams),
      createGeometry: createStructureGaussianSurfaceTextureMesh,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<StructureGaussianSurfaceMeshParams>,
        currentProps: PD.Values<StructureGaussianSurfaceMeshParams>,
      ) => {
        state.createGeometry =
          newProps.resolution !== currentProps.resolution ||
          newProps.radiusOffset !== currentProps.radiusOffset ||
          newProps.smoothness !== currentProps.smoothness ||
          newProps.ignoreHydrogens !== currentProps.ignoreHydrogens ||
          newProps.ignoreHydrogensVariant !== currentProps.ignoreHydrogensVariant ||
          newProps.traceOnly !== currentProps.traceOnly ||
          isSurfaceLevelChanged(newProps, currentProps);

        if (newProps.smoothColors.name !== currentProps.smoothColors.name) {
          state.updateColor = true;
        } else if (newProps.smoothColors.name === 'on' && currentProps.smoothColors.name === 'on') {
          if (newProps.smoothColors.params.resolutionFactor !== currentProps.smoothColors.params.resolutionFactor)
            state.updateColor = true;
          if (newProps.smoothColors.params.sampleStride !== currentProps.smoothColors.params.sampleStride)
            state.updateColor = true;
        }
      },
      processValues: (
        values: TextureMeshValues,
        geometry: TextureMesh,
        props: PD.Values<GaussianSurfaceMeshParams>,
        theme: Theme,
        graphics?: GraphicsContext,
      ) => {
        const { resolution, colorTexture } = geometry.meta as GaussianSurfaceMeta;
        const csp = getColorSmoothingProps(props.smoothColors, theme.color.preferSmoothing, resolution);
        if (csp && graphics) {
          applyTextureMeshColorSmoothing(values, csp, graphics, colorTexture);
          (geometry.meta as GaussianSurfaceMeta).colorTexture = values.tColorGrid.ref.value;
        }
      },
      dispose: (geometry: TextureMesh) => {
        geometry.vertexTexture.ref.value.destroy();
        geometry.groupTexture.ref.value.destroy();
        geometry.normalTexture.ref.value.destroy();
        TextureMesh.destroy(geometry);

        (geometry.meta as GaussianSurfaceMeta).colorTexture?.destroy();
      },
    },
    materialId,
  );
}
