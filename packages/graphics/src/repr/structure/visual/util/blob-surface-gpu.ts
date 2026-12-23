/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { PositionData } from '@molstar/core/math/geometry/common';
import { getBlobGridLayout } from '@molstar/core/math/geometry/blob-surface';
import { getGridLookup3DLayout } from '@molstar/core/math/geometry/lookup3d/grid';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { isTimingMode } from '@molstar/core/util/debug';
import { ValueCell } from '@molstar/core/util/value-cell';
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
import {
  type ArenaExtractionResult,
  getMaxEstimatedTriangles,
  type VertexArena,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { KeptKernels } from '@molstar/graphics/gl/compute/kept-kernels';
import { getDispatchSize } from '@molstar/graphics/gl/compute/prefix-sum';
import { getSegmentBrickSlack } from '@molstar/graphics/gl/compute/molecular-surface';
import type { PackedAtoms, PackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
import {
  GatherAtomPositionsKernels,
  GatherAtomPositionsSchema,
  GatherAtomsKernel,
  writePackedAtoms,
} from '@molstar/graphics/gl/compute/packed-atoms-gather';
import { getScratchBuffer, ScratchIdleMs } from '@molstar/graphics/gl/compute/scratch';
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

/** As `BlobSurfaceAtoms`, packed (their radii the surface's, their groups their indices): decoded on the GPU */
export interface PackedBlobSurfaceAtoms {
  readonly count: number;
  readonly packed: PackedAtoms;
  readonly box: Box3D;
  readonly maxRadius: number;
  /** where the packed atoms are kept on the GPU, else uploaded for each surface */
  readonly store: PackedAtomStore | undefined;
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

/** The most workgroups of a dispatch along a dimension */
const MaxWorkgroups = 65535;

/** The bins of `size` (Å) that hold atoms: the `grid` method's blobs (`getGridLookup3DLayout`), about the clusterings' */
function getOccupiedBins(atoms: BlobSurfaceAtoms | PackedBlobSurfaceAtoms, size: number) {
  if (!('packed' in atoms)) return countOccupiedBins(atoms, size, atoms.data, NoOrigin, 1);
  // once for a target's levels, all of the same bins: kept with its packed atoms
  const { data, origin, scale } = atoms.packed;
  const kept = packedBins.get(data);
  if (kept && kept.size === size && kept.scale === scale && Box3D.equals(kept.box, atoms.box)) return kept.bins;
  const bins = countOccupiedBins(atoms, size, data, origin, scale);
  packedBins.set(data, { size, scale, box: Box3D.clone(atoms.box), bins });
  return bins;
}
const NoOrigin = Vec3();
const packedBins = new WeakMap<
  Int16Array,
  { size: number; scale: number; box: Box3D; bins: ReturnType<typeof countOccupiedBins> }
>();

/** `getOccupiedBins` of the positions `origin + data * scale`, four values an atom */
function countOccupiedBins(
  { count, box }: Pick<BlobSurfaceAtoms, 'count' | 'box'>,
  size: number,
  data: Float32Array | Int16Array,
  origin: Vec3,
  scale: number,
) {
  const { expandedBox, size: dim, delta } = getGridLookup3DLayout(box, Vec3.create(size, size, size), count);
  const [minX, minY, minZ] = Vec3.sub(Vec3(), expandedBox.min, origin);
  const occupied = new Uint8Array(dim[0] * dim[1] * dim[2]);
  let bins = 0;
  for (let i = 0, il = 4 * count; i < il; i += 4) {
    const x = Math.floor((data[i] * scale - minX) / delta[0]);
    const y = Math.floor((data[i + 1] * scale - minY) / delta[1]);
    const z = Math.floor((data[i + 2] * scale - minZ) / delta[2]);
    const bin = (x * dim[1] + y) * dim[2] + z;
    // (none of an atom outside the box or not finite: undefined)
    if (occupied[bin] === 0) {
      occupied[bin] = 1;
      bins += 1;
    }
  }
  return { bins, delta };
}

/** Vertices of a blob's surface per cell of a face of its bin, its atoms' radii about (`estimateBlobSurfaceVertexCount`) */
const VerticesPerBlobCell = 7;
/** Å the side of a blob is past its bin's: about an atom's radius */
const BlobSidePad = 1.7;

/**
 * Vertex count estimate of a blob surface of `atoms` (unindexed, three per triangle): by its blobs (the bins of
 * `blobSize` that hold atoms), each with about as much surface to itself whatever its neighbours (the gaps and cavities
 * between blobs are drawn too), not by its atoms (a blob of 10 or 1,000) or its box (mostly empty where sparse, many
 * layers of blobs deep where dense). `radiusOffset` closes the gaps narrower than it (larger bins) and grows the
 * whole. Measured over 2,800 surfaces (1cbs to 3j3q, their units, sparse parts, `blobSize` 4 to 60, the methods, shapes
 * and `smoothness`): 0.6 to 1.3 of it, none but a few beyond the arena's triangle headroom (1.5×); with a
 * `radiusOffset` of 1 to 10 0.5 to 1.2, 2% beyond (ions far apart), extracted again. At most what the device's buffers
 * take (`getMaxEstimatedTriangles`). A pass over the atoms (2.4 M: 18 ms)
 */
export function estimateBlobSurfaceVertexCount(
  compute: { readonly maxStorageBufferSize: number },
  atoms: BlobSurfaceAtoms | PackedBlobSurfaceAtoms,
  { blobSize, radiusOffset, resolution }: Pick<BlobSurfaceGpuProps, 'blobSize' | 'radiusOffset' | 'resolution'>,
) {
  if (atoms.count === 0) return 0;
  const { bins, delta } = getOccupiedBins(atoms, blobSize + radiusOffset);
  const extent = Vec3.sub(Vec3(), atoms.box.max, atoms.box.min);
  // a blob's sides: its bin's, less where the atoms' box is thinner
  const side = (k: number) => Math.min(delta[k], extent[k] + 2 * atoms.maxRadius) + BlobSidePad + 0.5 * radiusOffset;
  const [x, y, z] = [side(0), side(1), side(2)];
  const face = (x * y + y * z + z * x) / 3;
  const area = (Math.sqrt(bins * face) + 5 * radiusOffset) ** 2;
  return Math.min(3 * getMaxEstimatedTriangles(compute), Math.ceil((VerticesPerBlobCell * area) / resolution ** 2));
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
/** As `BlobSurfaceGpuKernels`, of packed atoms */
const PackedBlobSurfaceGpuKernels = [...GatherAtomPositionsKernels, ...BlobSurfaceGpuKernels];

/** The most bricks of a surface's grid: their flags and prefix sum. A grid past them fails (`BlobSurfaceGpuLimitError`) */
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
  /** of the packed atoms */
  kernels: KeptKernels;
  queue: Promise<unknown>;
  /** the stacks queued or running */
  pending: number;
  release?: ReturnType<typeof setTimeout>;
};
const shared = new WeakMap<ComputeContext, Shared>();
function getShared(compute: ComputeContext) {
  let s = shared.get(compute);
  if (!s) {
    s = { clustering: createBlobClustering(compute), kernels: new KeptKernels(), queue: Promise.resolve(), pending: 0 };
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

/** A buffer of `shared` of at least `byteLength`, grown as needed */
function getBuffer(compute: ComputeContext, s: Shared, key: 'atoms' | 'groups', byteLength: number) {
  let b = s[key];
  if (!b || b.byteLength < byteLength) {
    b?.destroy();
    b = s[key] = compute.createBuffer(Math.max(16, byteLength), `blob surface ${key}`);
  }
  return b;
}

/**
 * The atoms of `requests` in a buffer, a unit's after the previous unit's, and their groups where any unit's are not
 * their indices: copied there, or packed ones decoded on the GPU (all of one kind, `computeBatch`)
 */
function stackAtoms(compute: ComputeContext, s: Shared, requests: readonly BlobSurfaceRequest[], count: number) {
  const packed: PackedBlobSurfaceAtoms[] = [];
  const plain: BlobSurfaceAtoms[] = [];
  for (const { atoms } of requests) {
    if ('packed' in atoms) packed.push(atoms);
    else plain.push(atoms);
  }
  const buffer = getBuffer(compute, s, 'atoms', count * 16);
  if (packed.length > 0) {
    if (plain.length > 0) throw new Error('expected atoms of one kind in a batch');
    // of several lists: one binding reads one store
    const stores = new Set(packed.map((a) => a.store));
    // where they are: a segment's box places it
    const units = packed.map((a) => ({ atoms: a.packed, min: NoOrigin, z: 0 }));
    const values = {
      ...writePackedAtoms(compute, units, stores.size === 1 ? [...stores][0] : undefined, (byteLength, label) =>
        getScratchBuffer(compute, `blob surface ${label}`, byteLength),
      ),
      dGroups: ValueCell.create(false),
      dQuads: ValueCell.create(false),
      uAtomCount: ValueCell.create(count),
      atoms: ValueCell.create(buffer),
    };
    const gather = s.kernels.get(compute, 'gather', GatherAtomsKernel, GatherAtomPositionsSchema, values);
    const { x, y } = getDispatchSize(Math.ceil(count / GatherAtomsKernel.workgroupSize[0]), MaxWorkgroups);
    compute.beginComputePass({ label: 'blob surface atoms' });
    gather.dispatch(x, y);
    compute.endComputePass();
    return { buffer };
  }
  const mapped = plain.some((a) => a.groups);
  if (plain.length === 1) {
    const { data, groups } = plain[0];
    buffer.write(data);
    if (!groups) return { buffer };
    const groupBuffer = getBuffer(compute, s, 'groups', count * 4);
    groupBuffer.write(groups);
    return { buffer, groups: groupBuffer };
  }
  const data = new Float32Array(4 * count);
  const groups = mapped ? new Uint32Array(count) : undefined;
  let first = 0;
  for (const atoms of plain) {
    data.set(atoms.data.subarray(0, 4 * atoms.count), 4 * first);
    if (groups) {
      if (atoms.groups) groups.set(atoms.groups.subarray(0, atoms.count), first);
      else for (let t = 0; t < atoms.count; ++t) groups[first + t] = t;
    }
    first += atoms.count;
  }
  buffer.write(data);
  if (!groups) return { buffer };
  const groupBuffer = getBuffer(compute, s, 'groups', count * 4);
  groupBuffer.write(groups);
  return { buffer, groups: groupBuffer };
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

/** A blob surface past the GPU's limits, found computing it: its maker's to make at a coarser grid, or on the CPU */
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
  readonly atoms: BlobSurfaceAtoms | PackedBlobSurfaceAtoms;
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
  for (let k = 0; k < requests.length; ++k) {
    const { brickDim } = grids[k];
    bx = Math.max(bx, brickDim[0]);
    by = Math.max(by, brickDim[1]);
    bz += brickDim[2];
    capacity += grids[k].capacity;
    count += requests[k].atoms.count;
  }
  if (bx * by * bz > MaxBricks) throw new BlobSurfaceGpuLimitError('blob surface grid exceeds the GPU limits');
  const size = { cells: 0, atoms: 0 };
  for (const { atoms } of requests) addClusteringSize(size, atoms, props);
  if (getBlobClusteringBytes(size, props.sh?.degree) > compute.maxStorageBufferSize) {
    throw new BlobSurfaceGpuLimitError('blob surface clustering exceeds a storage buffer');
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
  const { buffer: atomBuffer, groups: groupBuffer } = stackAtoms(compute, s, requests, count);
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
    const { target, props, atoms } = entry.request;
    if (target.isCurrent && !target.isCurrent()) entry.resolve(undefined);
    else {
      // packed atoms not with others (`stackAtoms`)
      const params = `${getParams(props)}${'packed' in atoms ? ' packed' : ''}`;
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
  atoms: BlobSurfaceAtoms | PackedBlobSurfaceAtoms,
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
  atoms: BlobSurfaceAtoms | PackedBlobSurfaceAtoms,
  props: BlobSurfaceGpuProps,
  groupCount: number,
  boundingSphere: Sphere3D,
  estimate: number,
  textureMesh?: TextureMesh,
  batched = false,
  /** the arena it is first made in where that has the room (`computeTextureMeshIsosurface`) */
  beside?: VertexArena,
): Promise<TextureMesh> {
  if (atoms.count === 0) return Promise.resolve(TextureMesh.createEmpty(textureMesh));
  const batch = { ticket: batched ? joinComputeBatch(graphics.compute) : undefined };
  return computeSurface(
    batch,
    graphics,
    atoms,
    props,
    groupCount,
    boundingSphere,
    estimate,
    textureMesh,
    beside,
  ).finally(() => batch.ticket?.leave());
}

async function computeSurface(
  batch: { ticket: ComputeBatchTicket | undefined },
  graphics: GraphicsContext & { compute: ComputeContext },
  atoms: BlobSurfaceAtoms | PackedBlobSurfaceAtoms,
  props: BlobSurfaceGpuProps,
  groupCount: number,
  boundingSphere: Sphere3D,
  estimate: number,
  textureMesh: TextureMesh | undefined,
  beside: VertexArena | undefined,
) {
  const { compute } = graphics;
  await compute.prepareKernels('packed' in atoms ? PackedBlobSurfaceGpuKernels : BlobSurfaceGpuKernels);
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

  const mesh = await computeTextureMeshIsosurface(
    graphics,
    extract,
    groupCount,
    boundingSphere,
    textureMesh,
    estimate,
    beside,
  );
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
