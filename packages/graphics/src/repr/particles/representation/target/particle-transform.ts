/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import {
  type ParticleList,
  Particle,
  ParticleValues,
  writeParticleTransform,
} from '@molstar/model/model/particles/particle-list';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  createTransform,
  createPosesTransform,
  type TransformData,
} from '@molstar/graphics/geo/geometry/transform-data';
import { InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import { Interval, OrderedSet, type SortedArray } from '@molstar/core/data/int';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { setInstanceSphereFast, setTransformDataCenters } from '@molstar/graphics/gl/renderable/util';
import { getCulledDrawCount, type GpuCullingValue, resolveGpuCulling } from '@molstar/graphics/geo/geometry/base';
import { canCullOnGpu } from '@molstar/graphics/gl/renderable/merged';

import { type ParticleTargetProps } from './params.js';

// ---- Transform helpers -----------------------------------------------------

/**
 * The instances a target's grid cell holds at least on average where the target is culled on the GPU
 * (`getTargetCellSize`): a target spread over the whole scene (most of a mesoscale model's, a few of each over the cell)
 * has about a cell an instance at the default cell size (the yeast cell: 20 M cells for 31.5 M instances, 551 MB). The
 * GPU culls by the scene's cells (`buildSceneCells`), the grid serving only what the CPU culls while the kernels compile
 * (spheres culled for the raster alone). Not where the CPU culls by the grid: coarse cells cull less (MG_1184 zoomed: the
 * opaque pass 6.3 -> 18.6 ms), though they draw fewer times (whole: 15.7 -> 5.2 ms a frame)
 */
const MinTargetCellInstances = 32;

/**
 * The cell size of a target's grid: `cellSize`, larger where its instances are sparse, so that its cells hold about
 * `MinTargetCellInstances` on average over the box of their spheres' centers (`min`, `max`)
 */
export function getTargetCellSize(cellSize: number, instanceCount: number, min: Vec3, max: Vec3) {
  if (instanceCount <= MinTargetCellInstances || !(max[0] >= min[0])) return cellSize;
  const volume =
    Math.max(max[0] - min[0], cellSize) * Math.max(max[1] - min[1], cellSize) * Math.max(max[2] - min[2], cellSize);
  const perCell = (instanceCount * cellSize ** 3) / volume;
  return perCell >= MinTargetCellInstances ? cellSize : Math.cbrt((volume * MinTargetCellInstances) / instanceCount);
}

/**
 * Who culls a target's object of `type` (`gpuCulling`), its merged object's too (`MergeableEntry.gpuCulling`): tubes the
 * GPU with `auto`, whatever their count. Targets of long chains are objects of their own (`getCartoonTargetFinest`), of a
 * thousand copies of up to two million triangles, and the CPU culls by a grid's cell: it draws every copy of a cell a
 * view reaches into, the vertex stage dropping them all (100 targets' cartoon from inside, 109 copies of 1.5 M triangles
 * out of view: 43 ms a frame, 16 culled on the GPU; a list of 66 targets 6 to 10, 5 to 8 on it)
 */
export function getTargetGpuCulling(type: string, gpuCulling: GpuCullingValue): GpuCullingValue {
  return gpuCulling === 'auto' && type === 'tubes' ? true : gpuCulling;
}

/**
 * Whether a target's visual is drawn in a merged object culled on the GPU by its instances: the merge's rule
 * (`mergeRenderObjectsByType`) applied ahead, the representation's particles over its targets' draws
 * (`getCulledDrawCount`). Not an object merged for the sphere raster alone, which the CPU culls where the raster does not take it
 */
export function isTargetCulledOnGpu(
  particles: ParticleList,
  props: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
  /** its geometry's kind (`getCulledDrawCount`) */
  type = 'mesh',
) {
  if (!canCullOnGpu(graphics)) return false;
  const levels = Math.max(1, Spheres.getLodPixelLevelCount(props.lodPixelSize));
  return resolveGpuCulling(
    getTargetGpuCulling(type, props.gpuCulling),
    particles.count,
    getCulledDrawCount(type, Math.max(1, particles.targetInfo.size), levels),
  );
}

/**
 * Particles of a list from which on its targets' bounding spheres are the box sphere at any count
 * (`instanceSphereFast`): the boundary helper's tighter spheres of a few instances cost more than they cull in a list of
 * millions (the yeast cell's 5,639 targets), and with a pack's bounds they are seeded without a pass
 */
export const LargeParticleListCount = 1_000_000;

const maxRadii = new WeakMap<object, number>();

/** The largest radius of `particles` (1 without radii), kept by them */
export function getMaxParticleRadius({ radii, count }: ParticleList) {
  if (!radii) return 1;
  let max = maxRadii.get(radii);
  if (max === undefined) {
    max = 0;
    for (let i = 0; i < count; ++i) max = Math.max(max, ParticleValues.get(radii, i));
    maxRadii.set(radii, max);
  }
  return max;
}

/**
 * Build per-instance transforms placing the target geometry at each of `indices`.
 *
 * The geometry is built at its actual coordinates, not at the origin. Each particle transform is
 * therefore composed with a pre-translation by `-center` so that the target's `center` (a structure's
 * centroid, a volume's box center, `ParticleTarget.getCenter`; `invariantBoundingSphere.center` when
 * not given) renders at
 * the particle position. When `scaleByRadius`
 * is set (e.g. for shape targets), each instance is additionally scaled by the particle radius;
 * a coarse sample's particles drawn larger too (`ParticleList.scale`, or a run's own: `scales`), as the page store's;
 * the scaling is applied before the center subtraction so the basis already accounts for it.
 * The bounding sphere used for grid/culling purposes is likewise inflated by the largest radius
 * in play, since it is otherwise unaware of the per-instance scale (see `calcInstanceGrid`).
 * `culledOnGpu` (`isTargetCulledOnGpu`): the grid's cells grown where the target is sparse (`getTargetCellSize`).
 * `poses` (`isPosesGeometry`): the instances as the particles' poses, no matrix made (`createPosesTransform`).
 */
export function createTargetParticleTransform(
  particles: ParticleList,
  indices: OrderedSet<number>,
  invariantBoundingSphere: Sphere3D,
  cellSize: number,
  batchSize: number,
  scaleByRadius: boolean,
  transformData?: TransformData,
  center: Vec3 = invariantBoundingSphere.center,
  culledOnGpu = false,
  poses = false,
  /** the same particles posed otherwise (`Particle.withPoses`): a pending grid's cell size kept (what lays them out) */
  posed = false,
): TransformData {
  if (poses) {
    return createTargetParticlePoses(
      particles,
      indices,
      invariantBoundingSphere,
      cellSize,
      batchSize,
      scaleByRadius,
      transformData,
      center,
      culledOnGpu,
      posed,
    );
  }
  const instanceCount = OrderedSet.size(indices);

  // reuse the previous output array when updating in place (createTransform keeps it), a new one handed over; not the
  // grid's one copy (`oneCopy` below: its array the grid's and the merged object's, read until they are rebuilt)
  const prev =
    transformData && transformData.transform.ref.value !== transformData.aTransform.ref.value
      ? transformData.transform.ref.value
      : undefined;
  const transformArray = prev && prev.length >= instanceCount * 16 ? prev : new Float32Array(instanceCount * 16);

  // resolve the OrderedSet union once instead of per-element getAt dispatch in the hot loop
  let sortedIndices: SortedArray | undefined;
  let startIdx = 0;
  if (Interval.is(indices)) startIdx = Interval.start(indices);
  else sortedIndices = indices;

  const radiiArr = scaleByRadius ? particles.radii : undefined;
  const listScales = particles.scales;
  const listScale = getListScale(particles);
  const cx = center[0],
    cy = center[1],
    cz = center[2];
  const hasCenter = cx !== 0 || cy !== 0 || cz !== 0;
  // the box of the instances' spheres' centers, for the grid's cell size (`getTargetCellSize`)
  const [ix, iy, iz] = invariantBoundingSphere.center;
  const boxMin = Vec3.create(Infinity, Infinity, Infinity);
  const boxMax = Vec3.create(-Infinity, -Infinity, -Infinity);

  // each particle's transform written here from its position and rotation (`writeParticleTransform`), not copied from
  // the list's transforms of all particles (`getParticleTransforms`: a copy of them all kept)
  let maxRadius = 1;
  for (let i = 0; i < instanceCount; i++) {
    const pi = sortedIndices ? sortedIndices[i] : startIdx + i;
    const o = i * 16;
    writeParticleTransform(particles, pi, transformArray, o);

    // a run's value read again for the run's next particle (`ParticleValues.get`): no search
    let s = listScales ? ParticleValues.get(listScales, pi) : listScale;
    if (radiiArr) {
      const r = ParticleValues.get(radiiArr, pi);
      if (r > 0) s *= r;
    }
    if (s > maxRadius) maxRadius = s;
    if (s !== 1) for (let j = 0; j < 12; j++) transformArray[o + j] *= s;

    if (hasCenter) {
      transformArray[o + 12] -= transformArray[o + 0] * cx + transformArray[o + 4] * cy + transformArray[o + 8] * cz;
      transformArray[o + 13] -= transformArray[o + 1] * cx + transformArray[o + 5] * cy + transformArray[o + 9] * cz;
      transformArray[o + 14] -= transformArray[o + 2] * cx + transformArray[o + 6] * cy + transformArray[o + 10] * cz;
    }
    const t = transformArray;
    const x = t[o] * ix + t[o + 4] * iy + t[o + 8] * iz + t[o + 12];
    const y = t[o + 1] * ix + t[o + 5] * iy + t[o + 9] * iz + t[o + 13];
    const z = t[o + 2] * ix + t[o + 6] * iy + t[o + 10] * iz + t[o + 14];
    if (x < boxMin[0]) boxMin[0] = x;
    if (y < boxMin[1]) boxMin[1] = y;
    if (z < boxMin[2]) boxMin[2] = z;
    if (x > boxMax[0]) boxMax[0] = x;
    if (y > boxMax[1]) boxMax[1] = y;
    if (z > boxMax[2]) boxMax[2] = z;
  }

  // `calcInstanceGrid` (used inside `createTransform`) builds its grid/culling bounds from
  // `invariantBoundingSphere.radius` alone and does not account for any scale baked into the
  // per-instance transform matrices. Since scaling (by radius, a coarse sample's) applies such a scale above, the
  // sphere passed on for grid/culling purposes must be inflated by the largest scale used,
  // otherwise larger particles get under-sized cells/LOD bounds and can be culled incorrectly.
  const gridBoundingSphere =
    maxRadius !== 1
      ? Sphere3D.create(invariantBoundingSphere.center, invariantBoundingSphere.radius * maxRadius)
      : invariantBoundingSphere;

  const data = createTransform(
    transformArray,
    instanceCount,
    gridBoundingSphere,
    culledOnGpu ? getTargetCellSize(cellSize, instanceCount, boxMin, boxMax) : cellSize,
    batchSize,
    transformData,
    transformArray !== prev,
    // the transforms kept once, in the grid's order (millions of particles)
    true,
  );
  setInstanceSphereFast(data, particles.count >= LargeParticleListCount);
  return data;
}

/** The geometries whose readers take poses: their targets' instances placed by poses */
export function isPosesGeometry(kind: string) {
  return kind === 'spheres' || kind === 'cylinders' || kind === 'tubes' || kind === 'mesh' || kind === 'texture-mesh';
}

/**
 * The scales of the particles `indices` by radius (`InstancePoses`): the radii as they are (an array, a scale an
 * element), the one value of their run where they are runs (a pack's target: a radius a target, `ParticleValues`),
 * the runs as an array where `indices` span several
 */
/** a list's scale for all its particles (`ParticleList.scale`), 1 where none or not positive */
function getListScale(particles: ParticleList) {
  return particles.scale !== undefined && particles.scale > 0 ? particles.scale : 1;
}

/**
 * the instances' scales by poses (`InstanceTransforms.ofPoses`: one for all, or per particle): their radii's where
 * `scaleByRadius`, times a coarse sample's (`ParticleList.scale`, or its runs': `scales`); none where all are 1
 */
function getInstanceScales(
  particles: ParticleList,
  indices: OrderedSet<number>,
  scaleByRadius: boolean,
): { scales?: Float32Array; scale?: number } {
  const radius = scaleByRadius ? getRadiusScales(particles, indices) : {};
  const listScales = particles.scales;
  const listScale = getListScale(particles);
  const n = OrderedSet.size(indices);
  const byRadius = scaleByRadius && !!particles.radii;
  if (listScales && n > 0) {
    if (ParticleValues.isRuns(listScales)) {
      const first = ParticleValues.runOf(listScales, OrderedSet.getAt(indices, 0));
      const last = ParticleValues.runOf(listScales, OrderedSet.getAt(indices, n - 1));
      if (first === last && !radius.scales) return { scale: listScales.values[first] * (radius.scale ?? 1) };
    }
    return { scales: getParticleScales(particles, byRadius) };
  }
  if (listScale === 1) return radius;
  if (radius.scales) return { scales: getParticleScales(particles, byRadius) };
  return { scale: (radius.scale ?? 1) * listScale };
}

/** per list its particles' scales (`getParticleScales`), without and with their radii */
const particleScales = [new WeakMap<ParticleList, Float32Array>(), new WeakMap<ParticleList, Float32Array>()];

/**
 * every particle's scale of `particles` (a coarse sample's: `ParticleList.scales` or `scale`), times its radius where
 * `byRadius`: one array a list (and kind), its targets' poses sharing it. Why: poses read a scale by particle (the
 * list's index), an array a target the list's size each (thousands of targets in a tile view)
 */
function getParticleScales(particles: ParticleList, byRadius: boolean) {
  const cache = particleScales[byRadius ? 1 : 0];
  let out = cache.get(particles);
  if (out) return out;
  const count = particles.count;
  const scales = particles.scales;
  const listScale = getListScale(particles);
  out = new Float32Array(count);
  if (scales) out.set(ParticleValues.toArray(scales, count, Float32Array).subarray(0, count));
  else out.fill(listScale);
  if (byRadius) {
    const radii = ParticleValues.toArray(particles.radii!, count, Float32Array);
    for (let i = 0; i < count; ++i) out[i] *= radii[i];
  }
  cache.set(particles, out);
  return out;
}

function getRadiusScales(
  particles: ParticleList,
  indices: OrderedSet<number>,
): { scales?: Float32Array; scale?: number } {
  const radii = particles.radii;
  if (!radii) return {};
  if (!ParticleValues.isRuns(radii)) return { scales: radii };
  const n = OrderedSet.size(indices);
  if (n === 0) return {};
  const first = ParticleValues.runOf(radii, OrderedSet.getAt(indices, 0));
  const last = ParticleValues.runOf(radii, OrderedSet.getAt(indices, n - 1));
  if (first === last) return { scale: radii.values[first] };
  return { scales: ParticleValues.toArray(radii, particles.count, Float32Array) };
}

/**
 * `createTargetParticleTransform` by poses: the particles' positions, rotations and radii (`scaleByRadius`) read where
 * they are, a coarse sample's scales with them (`getInstanceScales`), the instances' particles the range or the indices
 * of `indices`, no matrix an instance made
 */
function createTargetParticlePoses(
  particles: ParticleList,
  indices: OrderedSet<number>,
  invariantBoundingSphere: Sphere3D,
  cellSize: number,
  batchSize: number,
  scaleByRadius: boolean,
  transformData: TransformData | undefined,
  center: Vec3,
  culledOnGpu: boolean,
  posed = false,
): TransformData {
  const instanceCount = OrderedSet.size(indices);
  const range = Interval.is(indices);
  const instanceScales = getInstanceScales(particles, indices, scaleByRadius);
  const scaled = instanceScales.scales !== undefined || instanceScales.scale !== undefined;
  const poses = InstanceTransforms.ofPoses({
    count: instanceCount,
    positions: particles.coordinates,
    rotations: particles.rotations,
    scales: instanceScales.scales,
    scale: instanceScales.scale,
    first: range ? Interval.start(indices) : undefined,
    indices: range ? undefined : (indices as SortedArray<number>),
    center: Vec3.clone(center),
    // of a copy with other targets the same (`Particle.withTargets`), of one posed otherwise another
    source: particles.movedFrom?.particles ?? particles,
  });
  // the grid's sphere inflated by the largest radius, as the matrices' (`createTargetParticleTransform`)
  const maxScale = scaled ? InstanceTransforms.getMaxScaleOfAll(poses) : 1;
  const maxRadius = Math.max(1, maxScale);
  // the box of the instances' centers from their particles' bounds where they are a target's (a pack's,
  // `Particle.getRangeBounds`): no pass over them. An instance's center is its particle's position moved by its scale
  // times the invariant center's offset from the placed point
  // (a tile-ordered pack's target its runs' united, `getIndicesBounds`)
  const bounds = Particle.getIndicesBounds(particles, indices);
  const offset = maxScale * Vec3.distance(invariantBoundingSphere.center, center);
  const gridBoundingSphere =
    maxRadius !== 1
      ? Sphere3D.create(invariantBoundingSphere.center, invariantBoundingSphere.radius * maxRadius)
      : invariantBoundingSphere;
  let targetCellSize = cellSize;
  if (culledOnGpu && posed && transformData?.instanceGrid.ref.value.pending) {
    // posed otherwise: the cells' size kept, its grid pending as it is (the culler's layout holds)
    targetCellSize = transformData.instanceCellSize.ref.value;
  } else if (culledOnGpu && bounds) {
    const boxMin = Vec3.subScalar(Vec3(), bounds.min, offset);
    const boxMax = Vec3.addScalar(Vec3(), bounds.max, offset);
    targetCellSize = getTargetCellSize(cellSize, instanceCount, boxMin, boxMax);
  } else if (culledOnGpu) {
    const boxMin = Vec3();
    const boxMax = Vec3();
    InstanceTransforms.writePoints(
      poses,
      invariantBoundingSphere.center,
      undefined,
      undefined,
      undefined,
      boxMin,
      boxMax,
    );
    targetCellSize = getTargetCellSize(cellSize, instanceCount, boxMin, boxMax);
  }
  // culled on the GPU: the grid pending, built where a CPU cull needs it
  const data = createPosesTransform(poses, gridBoundingSphere, targetCellSize, batchSize, transformData, culledOnGpu);
  setInstanceSphereFast(data, particles.count >= LargeParticleListCount);
  // no grid's pass over the centers: their sphere from the particles' bounds, the box sphere many instances take
  // (`setTransformDataCenters`): exact where the placed point is the invariant center, else within the offset (an
  // instance's center its particle's position moved by at most its scale times the offset)
  if (culledOnGpu && bounds) {
    const center = Vec3.scale(Vec3(), Vec3.add(Vec3(), bounds.min, bounds.max), 0.5);
    setTransformDataCenters(data, {
      invariantCenter: invariantBoundingSphere.center,
      center,
      distance: bounds.distance + offset,
    });
  }
  return data;
}
