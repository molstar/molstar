/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { PositionData } from '@molstar/core/math/geometry/common';
import { getBlobGridLayout } from '@molstar/core/math/geometry/blob-surface';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { isTimingMode } from '@molstar/core/util/debug';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import { type ComputeBatchTicket, joinComputeBatch } from '@molstar/graphics/gl/compute/batch';
import {
  type BlobClustering,
  BlobClusteringKernels,
  type BlobFieldSegment,
  type BlobGridSegment,
  BlobFieldRecordWords,
  type BlobShShape,
  createBlobClustering,
  getBlobClusteringBytes,
  getBlobClusteringSize,
  readBlobFieldRecord,
} from '@molstar/graphics/gl/compute/blob-surface';
import { getBatchedIsosurfaceKernels, IsosurfaceBrickSize } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { ArenaExtractionResult } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { getSegmentBrickSlack } from '@molstar/graphics/gl/compute/molecular-surface';
import { ScratchIdleMs } from '@molstar/graphics/gl/compute/scratch';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  computeTextureMeshIsosurface,
  extractIsosurfaces,
  type IsosurfaceTarget,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import { type BatchRequestEntry, collectBatchRequest } from './batch-requests.js';

/** The atoms of a blob surface: positions and radii (`x, y, z, r` each), their box, groups where not their indices */
export interface BlobSurfaceAtoms {
  readonly count: number;
  readonly data: Float32Array;
  readonly box: Box3D;
  readonly maxRadius: number;
  /** per atom its group (`Uint32Array`), else its index */
  readonly groups?: Uint32Array;
}

/**
 * The atoms of `position` (`radius` by index), in its order: each atom's group its `id` (the CPU's blob group, by its
 * place in `indices`), kept only where not the place itself
 */
export function getBlobSurfaceAtoms(position: PositionData, box: Box3D, radius: (index: number) => number) {
  const { indices, x, y, z, id } = position;
  const count = OrderedSet.size(indices);
  const data = new Float32Array(count * 4);
  let maxRadius = 0;
  // separate passes over plain arrays: a call a place (`OrderedSet.getAt`) and the groups' checks per atom tripled it
  if (OrderedSet.isInterval(indices)) {
    const first = OrderedSet.start(indices);
    for (let t = 0; t < count; ++t) {
      const i = first + t;
      data[4 * t] = x[i];
      data[4 * t + 1] = y[i];
      data[4 * t + 2] = z[i];
      const r = radius(i);
      data[4 * t + 3] = r;
      if (r > maxRadius) maxRadius = r;
    }
  } else {
    const array = indices as ArrayLike<number>;
    for (let t = 0; t < count; ++t) {
      const i = array[t];
      data[4 * t] = x[i];
      data[4 * t + 1] = y[i];
      data[4 * t + 2] = z[i];
      const r = radius(i);
      data[4 * t + 3] = r;
      if (r > maxRadius) maxRadius = r;
    }
  }
  let groups: Uint32Array | undefined;
  if (id) {
    let t = 0;
    while (t < count && id[t] === t) ++t;
    if (t < count) {
      groups = new Uint32Array(count);
      for (let k = 0; k < count; ++k) groups[k] = id[k];
    }
  }
  return { count, data, box, maxRadius, groups } satisfies BlobSurfaceAtoms;
}

/** Upper limit of the estimate, as the Gaussian surface's */
const MaxVertexEstimate = 8 * 1024 * 1024;

/**
 * Vertex count estimate of a blob surface of atoms in `box` (unindexed, three per triangle): about two triangles a
 * cell of its surface, taken as twice its box's (a blob surface wraps its atoms' envelope, cavities and all); extracted
 * again where more
 */
export function estimateBlobSurfaceVertexCount(box: Box3D, resolution: number) {
  const [x, y, z] = Vec3.sub(Vec3(), box.max, box.min);
  const area = (2 * (x * y + y * z + z * x)) / (resolution * resolution);
  return Math.min(MaxVertexEstimate, Math.ceil(12 * area));
}

/** What the GPU blob surface computes: the CPU's `computeBlobSurface` options */
export interface BlobSurfaceGpuProps {
  readonly blobSize: number;
  readonly method: 'grid' | 'clustering' | 'emeans';
  readonly iterations: number;
  readonly radiusOffset: number;
  readonly smoothness: number;
  readonly resolution: number;
  /** spherical harmonics (`getBlobShMaxDegree` at most, regularized), else ellipsoids */
  readonly sh?: BlobShShape;
}

/** The kernels of the GPU blob surface: the clustering, fits and field, and the extraction from bricks */
export const BlobSurfaceGpuKernels = [...BlobClusteringKernels, ...getBatchedIsosurfaceKernels('triangles')];

/** The most bricks of a surface's grid: their flags and prefix sum. A grid past them fails (the CPU's, step 3.7) */
const MaxBricks = 1 << 22;
/**
 * The most kept bricks of a surface: its field's, 4 KB a brick (values and groups), within a storage buffer (scratch,
 * released once idle; the marching cubes' 2 KB a brick too). Blobs past them are drawn incomplete
 */
function getMaxSlots(compute: ComputeContext) {
  return Math.floor(compute.maxStorageBufferSize / (IsosurfaceBrickSize ** 3 * 8));
}
/** Headroom of a surface's bricks and grid over what its last field marked and reached, so small changes fit */
const Headroom = 1.1;
/**
 * A bound of a blob's semi-axes by `blobSize` (a bin's atoms: `sqrt(3)` times their spread, `blobSize / 2` at most
 * along an axis; clusters a bin and a half), before its radii: its pad, twice its largest, from its centre (within the
 * atoms' box) the first grid's padding
 */
const SemiAxisPerSize = 1.5;
/** Cells of the field's marks beyond its blobs' range below (`blob-field-mark`'s growth) */
const MarkCells = 2;

/**
 * What a geometry's last fields reached and marked, by their props (the last first): its blobs' range in Å (`[beg,
 * end)`, on the world lattice of `resolution`), its blobs' reach bound (`getReach`) and its marked bricks
 */
type Needs = { params: string; resolution: number; reach: number; beg: Vec3; end: Vec3; marked: number };
const lastNeeds = new WeakMap<object, Needs[]>();
/** The props whose needs a geometry keeps: a slider going back and forth finds its values' own */
const KeptNeeds = 4;

/** A grid's needs on the lattice of its resolution: the blobs' range in cells from the origin, the marked bricks */
type CellNeeds = { beg: Vec3; end: Vec3; marked: number };

/** A bound of the blobs' reach beyond their atoms by the props (the first grid's padding, before the radii) */
function getReach({ blobSize, radiusOffset, sh }: BlobSurfaceGpuProps) {
  return 2 * getShapeScale(sh) * (SemiAxisPerSize * blobSize + radiusOffset);
}

/**
 * A spherical-harmonics blob's largest radius its samples' largest by 1.25 (the CPU's clamp of the fit's overshoot):
 * the bound of its reach so much larger than an ellipsoid's
 */
function getShapeScale(sh: BlobShShape | undefined) {
  return sh ? 1.25 : 1;
}

/**
 * The needs of `props` for the geometry of `key`: its own where kept, else the last props' (a change of `blobSize`,
 * `smoothness`, the resolution) grown by the change of the reach bound (never shrunk: a range too small is extracted
 * again by its record), the marked bricks by the grown range's area at the resolution. None before a first field: the
 * first grid
 */
function getNeeds(key: object, props: BlobSurfaceGpuProps): CellNeeds | undefined {
  const list = lastNeeds.get(key);
  if (!list) return;
  const { resolution } = props;
  const params = getParams(props);
  const own = list.find((n) => n.params === params);
  if (own) {
    const beg = Vec3.round(Vec3(), Vec3.scale(Vec3(), own.beg, 1 / resolution));
    const end = Vec3.round(Vec3(), Vec3.scale(Vec3(), own.end, 1 / resolution));
    return { beg, end, marked: own.marked };
  }
  const last = list[0];
  const grow = Math.max(0, getReach(props) - last.reach);
  const beg = Vec3();
  const end = Vec3();
  for (let d = 0; d < 3; ++d) {
    beg[d] = Math.floor((last.beg[d] - grow) / resolution);
    end[d] = Math.ceil((last.end[d] + grow) / resolution);
  }
  // the marks by the area: of the grown range, at the resolution
  const extent = Vec3.sub(Vec3(), last.end, last.beg);
  const area = getBoxArea(extent);
  const grown = getBoxArea(Vec3.addScalar(Vec3(), extent, 2 * grow));
  const scale = (area > 0 ? grown / area : 1) * (last.resolution / resolution) ** 2;
  return { beg, end, marked: Math.ceil(last.marked * scale) };
}

function getBoxArea([x, y, z]: Vec3) {
  return 2 * (x * y + y * z + z * x);
}

/** Keeps `needs` as the last of the geometry of `key`, its props' earlier needs replaced */
function setNeeds(key: object, needs: Needs) {
  const list = (lastNeeds.get(key) ?? []).filter((n) => n.params !== needs.params);
  list.unshift(needs);
  if (list.length > KeptNeeds) list.length = KeptNeeds;
  lastNeeds.set(key, list);
}

/**
 * A context's clustering and its buffers, one stack at a time: used until its extraction is recorded. Its buffers
 * released once no stack ran for a while (`ScratchIdleMs`, as scratch buffers), the clustering's kernels kept
 */
type Shared = {
  clustering: BlobClustering;
  atoms?: StorageBuffer;
  groups?: StorageBuffer;
  queue: Promise<unknown>;
  /** the stacks queued or running */
  pending: number;
  release?: ReturnType<typeof setTimeout>;
};
const shared = new WeakMap<ComputeContext, Shared>();
function getShared(compute: ComputeContext) {
  let s = shared.get(compute);
  if (!s) {
    s = { clustering: createBlobClustering(compute), queue: Promise.resolve(), pending: 0 };
    shared.set(compute, s);
  }
  return s;
}
function runExclusive<T>(s: Shared, fn: () => Promise<T>): Promise<T> {
  clearTimeout(s.release);
  s.release = undefined;
  s.pending += 1;
  const run = s.queue.then(fn, fn).finally(() => {
    s.pending -= 1;
    if (s.pending === 0) armRelease(s);
  });
  s.queue = run.catch(() => {});
  return run;
}
/** The buffers released once idle: destroying waits for the submission of the commands recorded with them */
function armRelease(s: Shared) {
  s.release = setTimeout(() => {
    s.release = undefined;
    if (s.pending > 0) return;
    s.clustering.releaseBuffers();
    s.atoms?.destroy();
    s.groups?.destroy();
    s.atoms = s.groups = undefined;
  }, ScratchIdleMs);
  // not keeping Node (headless rendering, tests) alive: its timers are objects, browsers' numbers
  if (typeof s.release === 'object') s.release.unref();
}

/** A buffer of `shared` holding `data`, grown as needed */
function upload(compute: ComputeContext, s: Shared, key: 'atoms' | 'groups', data: Float32Array | Uint32Array) {
  let b = s[key];
  if (!b || b.byteLength < data.byteLength) {
    b?.destroy();
    b = s[key] = compute.createBuffer(Math.max(16, data.byteLength), `blob surface ${key}`);
  }
  b.write(data);
  return b;
}

function getParams(props: BlobSurfaceGpuProps) {
  const { blobSize, method, iterations, radiusOffset, smoothness, resolution, sh } = props;
  const shape = sh ? `sh ${sh.degree} ${sh.regularization}` : 'ellipsoid';
  return `${blobSize} ${method} ${iterations} ${radiusOffset} ${smoothness} ${resolution} ${shape}`;
}

/**
 * A surface's grid (`getBlobGridLayout`'s lattice) and its bricks: by its fields' needs (`getNeeds`), else by its atoms
 * (in `atoms.box`, radii up to `atoms.maxRadius`)
 */
function getGrid(
  atoms: Pick<BlobSurfaceAtoms, 'box' | 'maxRadius'>,
  props: BlobSurfaceGpuProps,
  needs: CellNeeds | undefined,
  maxSlots: number,
) {
  const { resolution } = props;
  let min: Vec3, dim: Vec3;
  if (needs) {
    // the blobs' range, the marks' cells around and headroom (a trajectory's next frame)
    min = Vec3();
    dim = Vec3();
    for (let d = 0; d < 3; ++d) {
      const margin = MarkCells + 1 + Math.ceil(((Headroom - 1) / 2) * (needs.end[d] - needs.beg[d]));
      min[d] = (needs.beg[d] - margin) * resolution;
      dim[d] = needs.end[d] - needs.beg[d] + 2 * margin;
    }
  } else {
    const reach = SemiAxisPerSize * props.blobSize + atoms.maxRadius + props.radiusOffset;
    const pad = 2 * getShapeScale(props.sh) * reach + (MarkCells + 1) * resolution;
    const box = Box3D.expand(Box3D(), atoms.box, Vec3.create(pad, pad, pad));
    ({ min, dim } = getBlobGridLayout(box, resolution));
  }
  const B = IsosurfaceBrickSize;
  // a cell beyond the grid along z: no other unit's here, but the stacked grid's shape
  const brickDim = Vec3.create(Math.ceil(dim[0] / B), Math.ceil(dim[1] / B), Math.ceil((dim[2] + 1) / B));
  const bricks = brickDim[0] * brickDim[1] * brickDim[2];
  const capacity = Math.min(
    bricks,
    maxSlots,
    needs ? Math.ceil(needs.marked * Headroom) + getSegmentBrickSlack(needs.marked) + 1 : bricks,
  );
  return { min, dim, brickDim, bricks, capacity };
}

/** Whether the GPU blob surface's kernels are supported (the clustering's, the marching cubes' of bricks) */
export function isBlobSurfaceGpuSupported(compute: ComputeContext) {
  return BlobSurfaceGpuKernels.every((k) => compute.isKernelSupported(k.code, k.schema));
}

/**
 * Why the first grid of `atomCount` atoms in `box` (radii up to `maxRadius`) doesn't fit the GPU, if it doesn't: its
 * bricks past the flags' limit, or past the device's slots (a field's marked bricks are nearly all of a dense grid's:
 * past them, drawn incomplete), or its clustering's buffers past a storage buffer
 */
export function getBlobSurfaceGpuGridFit(
  box: Box3D,
  maxRadius: number,
  atomCount: number,
  props: BlobSurfaceGpuProps,
  compute: ComputeContext,
) {
  const maxSlots = getMaxSlots(compute);
  const { bricks } = getGrid({ box, maxRadius }, props, undefined, maxSlots);
  if (bricks > MaxBricks) return `the grid has ${bricks} bricks, at most ${MaxBricks}`;
  if (bricks > maxSlots) return `the grid has ${bricks} bricks, past the device's ${maxSlots} slots`;
  const bytes = getBlobClusteringBytes(getBlobClusteringSize(box, atomCount, props.blobSize), props.sh?.degree);
  if (bytes > compute.maxStorageBufferSize) {
    return `its clustering needs a buffer of ${bytes} bytes, past the device's ${compute.maxStorageBufferSize}`;
  }
}

/** A blob surface past the GPU's limits, found computing it: on the CPU from then on (`markBlobSurfaceGpuUnfit`) */
export class BlobSurfaceGpuLimitError extends Error {}

/** Whether the blobs of a field's record are within its grid, its marks too */
function isWithin(beg: Vec3, end: Vec3, dim: Vec3) {
  for (let d = 0; d < 3; ++d) {
    if (beg[d] > end[d]) return true;
    if (beg[d] < MarkCells || end[d] > dim[d] - 1) return false;
  }
  return true;
}

/** A surface's grid of the field and its bricks (`getGrid`) */
type Grid = ReturnType<typeof getGrid>;

/** Where a surface's last extraction laid out its grid: its vertices' box */
type Holder = { mesh?: TextureMesh; vertexBox?: Box3D };

/** A surface's extraction, alone or in a batch's stack (`extractStacked`) */
interface BlobSurfaceRequest {
  readonly graphics: GraphicsContext & { compute: ComputeContext };
  readonly atoms: BlobSurfaceAtoms;
  readonly props: BlobSurfaceGpuProps;
  /** of its needs (`lastNeeds`) */
  readonly key: object;
  readonly target: IsosurfaceTarget;
  readonly holder: Holder;
}

/** The grid of a request: by what its fields reached (`getNeeds`), else by its atoms */
function getRequestGrid({ graphics, atoms, props, key }: BlobSurfaceRequest) {
  return getGrid(atoms, props, getNeeds(key, props), getMaxSlots(graphics.compute));
}

/**
 * The most cells along z of a batch's stack (its units' grids): its positions within f32's precision of a thousandth
 * of a cell, as the Gaussian batch's
 */
const MaxStackCells = 16384;

/**
 * The surfaces of `requests` (of the same props, `grids` theirs) as one: their atoms grouped and fitted a segment
 * each, their grids stacked along z (a unit's slab its grid's bricks), their field in the stack's bricks and their
 * isosurfaces extracted together. Each unit's record read back with its count: a unit whose blobs leave its grid, or
 * whose bricks fall short, extracted again with the grid its record asks for
 */
async function extractStacked(
  requests: readonly BlobSurfaceRequest[],
  grids: readonly Grid[],
): Promise<ArenaExtractionResult[]> {
  const { graphics, props } = requests[0];
  const { compute } = graphics;
  const s = getShared(compute);
  const params = getParams(props);
  const { resolution, smoothness } = props;
  let bx = 1;
  let by = 1;
  let bz = 0;
  let count = 0;
  let capacity = 0;
  let mapped = false;
  for (let k = 0; k < requests.length; ++k) {
    const { brickDim } = grids[k];
    bx = Math.max(bx, brickDim[0]);
    by = Math.max(by, brickDim[1]);
    bz += brickDim[2];
    capacity += grids[k].capacity;
    count += requests[k].atoms.count;
    if (requests[k].atoms.groups) mapped = true;
  }
  if (bx * by * bz > MaxBricks) throw new BlobSurfaceGpuLimitError('blob surface grid exceeds the GPU limits');
  const size = { cells: 0, atoms: 0 };
  for (const { atoms } of requests) addClusteringSize(size, atoms, props);
  if (getBlobClusteringBytes(size, props.sh?.degree) > compute.maxStorageBufferSize) {
    throw new BlobSurfaceGpuLimitError('blob surface clustering exceeds a storage buffer');
  }

  // a unit's atoms after the previous unit's; groups where any unit's are not their places
  let data = requests[0].atoms.data;
  let groups = requests[0].atoms.groups;
  if (requests.length > 1) {
    data = new Float32Array(4 * count);
    groups = mapped ? new Uint32Array(count) : undefined;
    let first = 0;
    for (const { atoms } of requests) {
      data.set(atoms.data.subarray(0, 4 * atoms.count), 4 * first);
      if (groups) {
        if (atoms.groups) groups.set(atoms.groups.subarray(0, atoms.count), first);
        else for (let t = 0; t < atoms.count; ++t) groups[first + t] = t;
      }
      first += atoms.count;
    }
  }
  const segments: BlobGridSegment[] = [];
  const fieldSegments: BlobFieldSegment[] = [];
  let atomStart = 0;
  let z = 0;
  for (let k = 0; k < requests.length; ++k) {
    const { atoms } = requests[k];
    const { min, dim, brickDim, capacity } = grids[k];
    segments.push({ atomStart, atomCount: atoms.count, box: atoms.box });
    fieldSegments.push({ min, dim, originZ: z, capacity });
    atomStart += atoms.count;
    z += brickDim[2];
  }

  // the commands of the last stack submitted before its buffers are written again
  compute.submit();
  const atomBuffer = upload(compute, s, 'atoms', data);
  const groupBuffer = groups ? upload(compute, s, 'groups', groups) : undefined;
  const { clustering } = s;
  const method = props.method === 'emeans' ? 'emeans' : 'clustering';
  const iterations = props.method === 'grid' ? 0 : props.iterations;
  const layout = { brickDim: Vec3.create(bx, by, bz), segments: fieldSegments, capacity };
  // the clustering's, fits' and field's passes timed (timing mode): recorded without awaiting, in one timer group (a
  // group open across an await takes in the groups others open meanwhile)
  if (isTimingMode) graphics.timer.group('computeBlobSurfaceField');
  let bricks: ReturnType<typeof clustering.field>;
  try {
    if (!clustering.run(atomBuffer, segments, props.blobSize, iterations, method)) {
      throw new BlobSurfaceGpuLimitError('blob surface clustering exceeds the GPU limits');
    }
    clustering.fit(props.radiusOffset, props.sh);
    bricks = clustering.field(layout, resolution, smoothness, groupBuffer);
  } finally {
    if (isTimingMode) graphics.timer.groupEnd('computeBlobSurfaceField');
  }
  if (!bricks) throw new BlobSurfaceGpuLimitError('blob surface field exceeds a storage buffer');

  const units = requests.map(({ holder, target }, k) => {
    const { min, dim } = grids[k];
    const transform = Mat4.fromScaling(Mat4(), Vec3.create(resolution, resolution, resolution));
    Mat4.setTranslation(transform, min);
    holder.vertexBox = TextureMesh.getGridVertexBox(dim, transform);
    // extracted again: its vertices in this grid
    if (holder.mesh) holder.mesh.meta.vertexBox = holder.vertexBox;
    return { segment: k, gridDim: dim, origin: Vec3.create(0, 0, fieldSegments[k].originZ), transform, target };
  });
  const input = {
    kind: 'bricks',
    brickDim: bricks.brickDim,
    capacity: bricks.capacity,
    meta: bricks.meta,
    data: bricks.data,
    args: bricks.args,
    segments: { metaWord: bricks.segments.metaSegments, count: requests.length },
  } as const;
  const extracted = await extractIsosurfaces(
    graphics,
    input,
    bricks.segments.args,
    Math.exp(-smoothness),
    false,
    units,
    { buffer: bricks.records, stride: BlobFieldRecordWords * 4 },
  );
  return extracted.map((e, k) => {
    const { min, dim } = grids[k];
    const { key } = requests[k];
    const complete = e.alsoRead!.then((read) => {
      const { kept, marked, beg, end } = readBlobFieldRecord(new Uint32Array(read, 0, BlobFieldRecordWords));
      // on the lattice, as its origin's cells
      const origin = Vec3.round(Vec3(), Vec3.scale(Vec3(), min, 1 / resolution));
      if (beg[0] <= end[0]) {
        setNeeds(key, {
          params,
          resolution,
          reach: getReach(props),
          beg: Vec3.scale(Vec3(), Vec3.add(Vec3(), beg, origin), resolution),
          end: Vec3.scale(Vec3(), Vec3.add(Vec3(), end, origin), resolution),
          marked,
        });
      }
      return kept === marked && isWithin(beg, end, dim);
    });
    const count = Promise.all([e.count, complete]).then(([c, done]) => (done ? c : { ...c, inputIncomplete: true }));
    return { ...e, count };
  });
}

/** A batch member's extraction: skipped (no longer current) or its part of a stack */
type BatchEntry = BatchRequestEntry<BlobSurfaceRequest, ArenaExtractionResult | undefined>;
const BatchKey = {};

/** A batch's surfaces: those of the same props stacked by as many as a stack holds (`chunkStacks`) */
async function computeBatch(entries: readonly BatchEntry[]) {
  const sets = new Map<string, BatchEntry[]>();
  for (const entry of entries) {
    const { target, props } = entry.request;
    if (target.isCurrent && !target.isCurrent()) entry.resolve(undefined);
    else {
      const params = getParams(props);
      const list = sets.get(params);
      if (list) list.push(entry);
      else sets.set(params, [entry]);
    }
  }
  for (const list of sets.values()) {
    for (const chunk of chunkStacks(list)) {
      let extracted: ArenaExtractionResult[];
      try {
        extracted = await extractStacked(
          chunk.entries.map((e) => e.request),
          chunk.grids,
        );
      } catch (e) {
        for (const entry of chunk.entries) entry.reject(e);
        continue;
      }
      chunk.entries.forEach((entry, k) => entry.resolve(extracted[k]));
    }
  }
}

/** `size` grown by the clustering's of `atoms` (`getBlobClusteringSize`) */
function addClusteringSize(
  size: { cells: number; atoms: number },
  atoms: BlobSurfaceAtoms,
  props: BlobSurfaceGpuProps,
) {
  const { cells } = getBlobClusteringSize(atoms.box, atoms.count, props.blobSize);
  size.cells += cells;
  size.atoms += atoms.count;
  return size;
}

/**
 * `list` in runs whose stack is within `MaxStackCells` along z and `MaxBricks`, whose slots are within the device's
 * (`getMaxSlots`), and whose clustering's buffers within a storage buffer (`getBlobClusteringBytes`)
 */
function chunkStacks(list: readonly BatchEntry[]) {
  const grids = list.map((e) => getRequestGrid(e.request));
  const { compute } = list[0].request.graphics;
  const maxSlots = getMaxSlots(compute);
  const degree = list[0].request.props.sh?.degree;
  let bx = 1;
  let by = 1;
  for (const { brickDim } of grids) {
    bx = Math.max(bx, brickDim[0]);
    by = Math.max(by, brickDim[1]);
  }
  const chunks: { entries: BatchEntry[]; grids: Grid[] }[] = [];
  let chunk: (typeof chunks)[number] = { entries: [], grids: [] };
  let z = 0;
  let slots = 0;
  let size = { cells: 0, atoms: 0 };
  for (let k = 0; k < list.length; ++k) {
    const slab = grids[k].brickDim[2];
    const { atoms, props } = list[k].request;
    const next = addClusteringSize({ ...size }, atoms, props);
    const over =
      (z + slab) * IsosurfaceBrickSize > MaxStackCells ||
      (z + slab) * bx * by > MaxBricks ||
      slots + grids[k].capacity > maxSlots ||
      getBlobClusteringBytes(next, degree) > compute.maxStorageBufferSize;
    if (chunk.entries.length > 0 && over) {
      chunks.push(chunk);
      chunk = { entries: [], grids: [] };
      z = 0;
      slots = 0;
      size = addClusteringSize({ cells: 0, atoms: 0 }, atoms, props);
    } else size = next;
    chunk.entries.push(list[k]);
    chunk.grids.push(grids[k]);
    z += slab;
    slots += grids[k].capacity;
  }
  if (chunk.entries.length > 0) chunks.push(chunk);
  return chunks;
}

/**
 * The blob surface of `atoms` on the GPU (ellipsoids, or spherical harmonics: `props.sh`), as the CPU's
 * `computeBlobSurface` and its marching cubes: the atoms grouped, the blobs fitted, their field in bricks of a grid on
 * the world lattice, the isosurface at `exp(-smoothness)` into the vertex arena; nothing read back before it is drawn.
 * The grid is the atoms' box padded by a bound of the blobs' pads at first, then what the geometry's last field reached
 * (read back with its count): a field whose blobs leave its grid, or whose bricks fall short, is extracted again with
 * the grid its record asks for. `batched`: a member of the open batch (`openComputeBatch`, joined before the first
 * await), its units' surfaces stacked in one field; an extraction again alone. `atoms` none: an empty geometry. Its
 * bounding sphere `boundingSphere`, by the atoms and props (`getBlobSurfaceBoundingSphere`), not the grid
 */
export function computeArenaBlobSurface(
  graphics: GraphicsContext & { compute: ComputeContext },
  atoms: BlobSurfaceAtoms,
  props: BlobSurfaceGpuProps,
  groupCount: number,
  boundingSphere: Sphere3D,
  estimate: number,
  textureMesh?: TextureMesh,
  batched = false,
): Promise<TextureMesh> {
  if (atoms.count === 0) return Promise.resolve(TextureMesh.createEmpty(textureMesh));
  const batch = { ticket: batched ? joinComputeBatch(graphics.compute) : undefined };
  return computeSurface(batch, graphics, atoms, props, groupCount, boundingSphere, estimate, textureMesh).finally(() =>
    batch.ticket?.leave(),
  );
}

async function computeSurface(
  batch: { ticket: ComputeBatchTicket | undefined },
  graphics: GraphicsContext & { compute: ComputeContext },
  atoms: BlobSurfaceAtoms,
  props: BlobSurfaceGpuProps,
  groupCount: number,
  boundingSphere: Sphere3D,
  estimate: number,
  textureMesh: TextureMesh | undefined,
) {
  const { compute } = graphics;
  await compute.prepareKernels(BlobSurfaceGpuKernels);
  const s = getShared(compute);
  const key = (textureMesh?.meta as BlobSurfaceMeta | undefined)?.blobKey ?? {};
  const holder: Holder = {};

  const extract = async (target: IsosurfaceTarget): Promise<ArenaExtractionResult | undefined> => {
    const { ticket } = batch;
    batch.ticket = undefined;
    const request: BlobSurfaceRequest = { graphics, atoms, props, key, target, holder };
    if (ticket) {
      const run = await ticket.wait();
      if (run.size > 1) {
        return collectBatchRequest(run, BatchKey, request, computeBatch, (fn) => runExclusive(s, fn));
      }
    }
    return runExclusive(s, async () => {
      if (target.isCurrent && !target.isCurrent()) return undefined;
      const [extracted] = await extractStacked([request], [getRequestGrid(request)]);
      return extracted;
    });
  };

  const mesh = await computeTextureMeshIsosurface(graphics, extract, groupCount, boundingSphere, textureMesh, estimate);
  holder.mesh = mesh;
  (mesh.meta as BlobSurfaceMeta).blobKey = key;
  mesh.meta.vertexBox = holder.vertexBox;
  return mesh;
}

export type BlobSurfaceMeta = {
  /** the needs of its field (`lastNeeds`), kept across its updates and a trajectory's frames */
  blobKey?: object;
  /** its atoms and what they were gathered of, kept across its updates (`getBlobSurfaceAtoms`): released with it */
  blobAtoms?: unknown;
};
