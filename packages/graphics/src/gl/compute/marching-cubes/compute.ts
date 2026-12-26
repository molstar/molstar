/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { AllowedContours, TriTable } from '@molstar/core/math/geometry/marching-cubes/tables';
import { type ComputeContext, type KernelRequest, type StorageBuffer, StorageBufferSpec } from '../../compute.js';
import { DefineSpec, TextureSpec, UniformSpec } from '../../renderable/schema.js';
import type { Texture } from '../../texture.js';
import {
  McArenaAllocateKernel,
  McArenaAllocateSegmentsKernel,
  McArenaCountKernel,
  McArenaEmitKernel,
  McArenaFreeKernel,
  McArenaPushKernel,
  McArenaResetSegmentsKernel,
  McArenaTailKernel,
  McArenaTailSegmentsKernel,
} from './kernels.js';
// the kernels' WGSL is registered by what extracts (`geo/geometry/texture-mesh/compute-isosurface.ts`), not here: the
// vertex arenas this module serves are in every bundle (their stats, the updates' announced surfaces)

/**
 * Marching cubes with compute kernels, into pages of a vertex arena (`extractArenaIsosurface`): the inputs, the
 * kernels and the tables they share. Results follow the WebGL isosurface: positions and normals in the space of the
 * transform; indexed, a group per vertex (of the nearer edge end, as the CPU marching cubes), a triangle's of its first.
 */

export {
  isComputeIsosurfaceSupported,
  McArenaAllocateKernel,
  McArenaAllocateSegmentsKernel,
  McArenaCountKernel,
  McArenaEmitKernel,
  McArenaFreeKernel,
  McArenaPushKernel,
  McArenaResetSegmentsKernel,
  McArenaTailKernel,
  McArenaTailSegmentsKernel,
  WorkgroupSize,
} from './kernels.js';

const InputUniforms = {
  uGridDim: UniformSpec('iv3'),
  uIsoValue: UniformSpec('f'),
};

/** Volume data in a storage buffer of f32, cell `(x, y, z)` at `dot((x, y, z), uStrides)`; groups are the data index */
export const McBufferInput = {
  ...InputUniforms,
  uStrides: UniformSpec('iv3'),
  /** points of the data per axis: grid positions past them wrap (periodic volumes, the grid one point larger) */
  uDataDim: UniformSpec('iv3'),
  volume: StorageBufferSpec('f32', 'read'),
  dInput: DefineSpec('string', ['buffer', 'texture', 'bricks']),
};

/** Volume data in a 3d texture, the value in `dChannel`; with `dPackedGroup`, the group packed in rgb */
export const McTextureInput = {
  ...InputUniforms,
  tVolume: TextureSpec('texture', 'rgba', 'float', 'nearest', undefined, { dimension: '3d' }),
  dInput: DefineSpec('string', ['buffer', 'texture', 'bricks']),
  dChannel: DefineSpec('string', ['red', 'alpha']),
  dPackedGroup: DefineSpec('boolean'),
};

/** Values stored by brick of 8³ points, see `IsosurfaceInput` */
export const McBricksInput = {
  ...InputUniforms,
  uBrickDim: UniformSpec('iv3'),
  /** slots reserved: the groups of `brickData` from `uCapacity · 8³` */
  uCapacity: UniformSpec('i'),
  /** two buffers: with the emit kernel's six, the core's 8 a stage (`McArenaEmitOutput`) */
  brickMeta: StorageBufferSpec('u32', 'read'),
  brickData: StorageBufferSpec('u32', 'read'),
  dInput: DefineSpec('string', ['buffer', 'texture', 'bricks']),
};

/** A unit's bricks among a batch's (`IsosurfaceBrickSegment`) */
export const McBrickSegmentInput = {
  ...McBricksInput,
  /** where its first kept slot and its kept bricks are in `brickMeta` */
  uSegment: UniformSpec('i'),
  /** its grid's first brick in the bricks' grid */
  uBrickOrigin: UniformSpec('iv3'),
  dBrickSegment: DefineSpec('boolean'),
};

/**
 * A batch's units' bricks extracted together (`IsosurfaceBrickSegments`): a workgroup's unit that of its slot, its
 * parameters in the table buffer (`IsosurfaceSegment`, from `uTableBase`)
 */
export const McBrickSegmentsInput = {
  ...McBricksInput,
  uSegments: UniformSpec('i'),
  /** where the units' first kept slots and kept bricks are in `brickMeta`, 2 words a unit */
  uMetaSegments: UniformSpec('i'),
  dSegments: DefineSpec('boolean'),
};

/** Points a side of a brick of the `bricks` input */
export const IsosurfaceBrickSize = 8;

/**
 * What the extraction emits: `'triangles'`, or `'lines'`, the segments of the lines marching cubes (`getContourTable`)
 * in the triangles' slots (the third word unused), 6 vertices drawn a line
 */
export type IsosurfacePrimitive = 'triangles' | 'lines';

const PrimitiveDefine = { dPrimitive: DefineSpec('string', ['triangles', 'lines']) };

/** Vertices drawn per triangle or line (a line as two triangles) */
export function getPrimitiveVertices(primitive: IsosurfacePrimitive) {
  return primitive === 'lines' ? 6 : 3;
}

export const McArenaCountOutput = {
  /** per case its triangles; of lines, per case and first axes (`getLineCounts`) its segments */
  triCounts: StorageBufferSpec('u32', 'read'),
  /** the table's first word in `table` (`ArenaAllocation.tableBase`) */
  uTableBase: UniformSpec('i'),
  table: StorageBufferSpec('atomic<u32>', 'read-write'),
  bases: StorageBufferSpec('u32', 'read-write'),
  /** the first vertex of each grid point */
  pointBases: StorageBufferSpec('u32', 'read-write'),
  ...PrimitiveDefine,
};

export const McArenaAllocateSchema = {
  /** vertices drawn per triangle (3, or 6 a line) */
  uItemVertices: UniformSpec('i'),
  /** the box of the surface's quantized positions: its min and its extent per step */
  uBoxMin: UniformSpec('v3'),
  uBoxStep: UniformSpec('v3'),
  /** the vertex pages of the table */
  uVertexCapacity: UniformSpec('i'),
  /** the surface's range of the arena's triangle buffer: its first triangle and its triangles */
  uTriangleBase: UniformSpec('i'),
  uTriangleCapacity: UniformSpec('i'),
  /** log2 of the arena's page size, written into the table (`IsosurfaceTablePageShift`) */
  uPageShift: UniformSpec('i'),
  uTableBase: UniformSpec('i'),
  table: StorageBufferSpec('u32', 'read-write'),
  free: StorageBufferSpec('atomic<u32>', 'read-write'),
  /** per page its index in its surface's table, written where assigned (`VertexArena.pageIndex`) */
  pageIndex: StorageBufferSpec('u32', 'read-write'),
  drawArgs: StorageBufferSpec('u32', 'read-write'),
};

export const McArenaEmitOutput = {
  uInvert: UniformSpec('b'),
  uTransform: UniformSpec('m4'),
  uTransformAdjoint: UniformSpec('m3'),
  /** the box of the quantized positions: its min and the steps per unit */
  uBoxMin: UniformSpec('v3'),
  uBoxScale: UniformSpec('v3'),
  /**
   * per case its triangles' edges, 16 words a case; of lines the contour table (`getContourTable`); then the counts
   * (`triCounts`, from word 4096): one buffer, with the bricks input's two the core's 8 a stage
   */
  triTable: StorageBufferSpec('u32', 'read'),
  bases: StorageBufferSpec('u32', 'read'),
  pointBases: StorageBufferSpec('u32', 'read'),
  uTableBase: UniformSpec('i'),
  table: StorageBufferSpec('u32', 'read'),
  vertices: StorageBufferSpec('u32', 'read-write'),
  /** the triangles of the surface's range (its first in the table), at most `uTriangleCapacity` */
  uTriangleCapacity: UniformSpec('i'),
  triangles: StorageBufferSpec('u32', 'read-write'),
  ...PrimitiveDefine,
};

export const McArenaFreeSchema = {
  uTableBase: UniformSpec('i'),
  table: StorageBufferSpec('u32', 'read-write'),
  free: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const McArenaTailSchema = {
  uTableBase: UniformSpec('i'),
  uTriangleCapacity: UniformSpec('i'),
  table: StorageBufferSpec('u32', 'read'),
  triangles: StorageBufferSpec('u32', 'read-write'),
};

/** The units' parameters in `table` from `uTableBase` (`IsosurfaceSegment`), their records after them */
const SegmentsSchema = {
  uTableBase: UniformSpec('i'),
  uSegments: UniformSpec('i'),
  dSegments: DefineSpec('boolean'),
};

export const McArenaAllocateSegmentsSchema = {
  ...SegmentsSchema,
  uItemVertices: UniformSpec('i'),
  uPageShift: UniformSpec('i'),
  table: StorageBufferSpec('u32', 'read-write'),
  free: StorageBufferSpec('atomic<u32>', 'read-write'),
  pageIndex: StorageBufferSpec('u32', 'read-write'),
};

export const McArenaTailSegmentsSchema = {
  ...SegmentsSchema,
  table: StorageBufferSpec('u32', 'read'),
  triangles: StorageBufferSpec('u32', 'read-write'),
};

export const McArenaResetSegmentsSchema = {
  ...SegmentsSchema,
  table: StorageBufferSpec('u32', 'read-write'),
};

export const McArenaPushSchema = {
  uFirst: UniformSpec('i'),
  uCount: UniformSpec('i'),
  free: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export type IsosurfaceInput =
  | {
      readonly kind: 'buffer';
      /** f32 values */
      readonly volume: StorageBuffer;
      /** data offset per axis step */
      readonly strides: Vec3;
      /** the data's points per axis where the grid wraps around them (one point more per axis); the grid's by default */
      readonly dataDim?: Vec3;
    }
  | {
      readonly kind: 'texture';
      /** a 3d texture */
      readonly texture: Texture;
      readonly channel: 'red' | 'alpha';
      readonly packedGroup: boolean;
    }
  | {
      /**
       * The values of the grid's points in bricks of `IsosurfaceBrickSize`³ (x fastest within a brick and among
       * bricks), only the kept ones stored. `meta` (u32): the kept bricks (at most `capacity`) and one more count,
       * then per brick its slot plus one (0 not kept), then per slot its brick; `data` (u32): per point (slot · 8³
       * plus its index in the brick) its value (f32 bits), then from `capacity · 8³` its group plus one (0 none);
       * `args`: the indirect dispatch of 8 workgroups a kept brick. A kept brick must hold every point a crossed edge
       * or a cell with the surface reads, the normals' too: an edge to a point not kept is taken as not crossed, a cell
       * with such a corner as without the surface
       */
      readonly kind: 'bricks';
      readonly brickDim: Vec3;
      readonly capacity: number;
      readonly meta: StorageBuffer;
      readonly data: StorageBuffer;
      readonly args: StorageBuffer;
      /** a unit's of bricks shared by a batch: its kept bricks alone, its grid at an origin of theirs */
      readonly segment?: IsosurfaceBrickSegment;
      /** a batch's units' together (`extractArenaIsosurfaces`) */
      readonly segments?: IsosurfaceBrickSegments;
    };

/**
 * A unit's bricks among a batch's (`IsosurfaceInput` `bricks`): its kept bricks a range of the slots (its first and
 * its count in `meta` at `metaWord`), its grid (the extraction's `gridDim`, its points' positions) at `origin` (in
 * bricks) of the bricks' grid, its indirect dispatch at `argsOffset` (bytes) of `args`
 */
export interface IsosurfaceBrickSegment {
  readonly metaWord: number;
  readonly origin: Vec3;
  readonly argsOffset: number;
}

/**
 * A batch's units' bricks (`IsosurfaceInput` `bricks`): `count` units, the first kept slot and the kept bricks of
 * each at `metaWord` of `meta` (2 words a unit, in the slots' order); the dispatch `args`' all kept bricks
 */
export interface IsosurfaceBrickSegments {
  readonly metaWord: number;
  readonly count: number;
}

/** Words a case of `getContourTable` (at most 15 segments: 5 triangles of 3 edges) */
export const ContourTableStride = 16;

/**
 * The segments the lines marching cubes draw per case (`MarchingCubesLinesBuilder`): the edges of the case's
 * triangles (`TriTable`) that `AllowedContours` keeps, in the builder's order, one word each: `a | b << 4 | mask << 8`,
 * `a` and `b` the cube edges of its start and end (iso level ≥ 0; below, the ends swapped: the triangles' winding is),
 * `mask` the cube face it is on: 8 an upper face (always drawn), 1, 2 or 4 the lower face along x, y or z (drawn by
 * the first cell along that axis only, the face being the upper face of the cell before). Each segment of the surface
 * cut by the grid's planes is drawn once, the edges within a cube and the doubled ones dropped for a cleaner look
 */
export function getContourTable() {
  const counts = new Uint32Array(256);
  const entries = new Uint32Array(256 * ContourTableStride);
  for (let c = 0; c < 256; ++c) {
    const tris = TriTable[c];
    let n = 0;
    for (let t = 0; t < tris.length; t += 3) {
      const l = tris[t],
        m = tris[t + 1],
        r = tris[t + 2];
      // as `MarchingCubesLinesBuilder.addTriangle`: (l, m), (m, r), (l, r)
      for (const [a, b] of [
        [l, m],
        [m, r],
        [l, r],
      ]) {
        const mask = AllowedContours[a][b];
        if (mask) entries[c * ContourTableStride + n++] = a | (b << 4) | (mask << 8);
      }
    }
    counts[c] = n;
  }
  return { counts, entries };
}

/**
 * The segments of `getContourTable` a cell draws, per case and the axes it is the grid's first cell along (`first`: a
 * bit per axis, x, y, z), at `case * 8 + first`
 */
export function getLineCounts() {
  const { counts, entries } = getContourTable();
  const out = new Uint32Array(256 * 8);
  for (let c = 0; c < 256; ++c) {
    for (let first = 0; first < 8; ++first) {
      let n = 0;
      for (let s = 0; s < counts[c]; ++s) if ((entries[c * ContourTableStride + s] >> 8) & (8 | first)) n += 1;
      out[c * 8 + first] = n;
    }
  }
  return out;
}

type Tables = { triCounts: StorageBuffer; triTable: StorageBuffer };
type Shared = Tables & { lines: Tables };
const shared = new WeakMap<ComputeContext, Shared>();

/** The marching cubes tables per context */
export function getShared(compute: ComputeContext): Shared {
  let s = shared.get(compute);
  if (!s) {
    const triCounts = new Uint32Array(256);
    const triTable = new Uint32Array(256 * 16).fill(255);
    for (let i = 0; i < 256; ++i) {
      triCounts[i] = TriTable[i].length / 3;
      for (let j = 0; j < TriTable[i].length; ++j) triTable[i * 16 + j] = TriTable[i][j];
    }
    const lineCounts = getLineCounts();
    // padded with 0, no segment's word
    const lineTable = getContourTable().entries;
    // the emit kernel's table: the cases, then their counts (`McArenaEmitOutput.triTable`)
    const withCounts = (table: Uint32Array, counts: Uint32Array) => {
      const words = new Uint32Array(table.length + counts.length);
      words.set(table);
      words.set(counts, table.length);
      return words;
    };
    const tables = withCounts(triTable, triCounts);
    const lineTables = withCounts(lineTable, lineCounts);
    s = {
      triCounts: compute.createBuffer(triCounts.byteLength, 'mc tri counts'),
      triTable: compute.createBuffer(tables.byteLength, 'mc tri table'),
      lines: {
        triCounts: compute.createBuffer(lineCounts.byteLength, 'mc line counts'),
        triTable: compute.createBuffer(lineTables.byteLength, 'mc line table'),
      },
    };
    s.triCounts.write(triCounts);
    s.triTable.write(tables);
    s.lines.triCounts.write(lineCounts);
    s.lines.triTable.write(lineTables);
    shared.set(compute, s);
  }
  return s;
}

/** What selects the kernels of an input: its kind and how its values are read */
export type IsosurfaceInputKind =
  | { readonly kind: 'buffer' }
  | { readonly kind: 'texture'; readonly channel: 'red' | 'alpha'; readonly packedGroup: boolean }
  | { readonly kind: 'bricks'; readonly segment?: unknown; readonly segments?: unknown };

export function getInputKernelSchema(input: IsosurfaceInputKind): {
  schema:
    | typeof McBufferInput
    | typeof McTextureInput
    | typeof McBricksInput
    | typeof McBrickSegmentInput
    | typeof McBrickSegmentsInput;
  defines: { [k: string]: string | boolean };
} {
  if (input.kind === 'buffer') {
    return { schema: McBufferInput, defines: { dInput: 'buffer' } };
  }
  if (input.kind === 'bricks') {
    if (input.segments !== undefined) {
      return { schema: McBrickSegmentsInput, defines: { dInput: 'bricks', dSegments: true } };
    }
    return input.segment !== undefined
      ? { schema: McBrickSegmentInput, defines: { dInput: 'bricks', dBrickSegment: true } }
      : { schema: McBricksInput, defines: { dInput: 'bricks' } };
  }
  return {
    schema: McTextureInput,
    defines: { dInput: 'texture', dChannel: input.channel, dPackedGroup: input.packedGroup },
  };
}

export function getInputValues(input: IsosurfaceInput, gridDim: Vec3, isoValue: number) {
  const { schema, defines } = getInputKernelSchema(input);
  const common = { uGridDim: ValueCell.create(Vec3.clone(gridDim)), uIsoValue: ValueCell.create(isoValue) };
  const defineValues = Object.fromEntries(Object.entries(defines).map(([k, v]) => [k, ValueCell.create(v)]));
  if (input.kind === 'buffer') {
    return {
      schema,
      values: {
        ...common,
        uStrides: ValueCell.create(Vec3.clone(input.strides)),
        uDataDim: ValueCell.create(Vec3.clone(input.dataDim ?? gridDim)),
        volume: ValueCell.create(input.volume),
        ...defineValues,
      },
    };
  }
  if (input.kind === 'bricks') {
    return {
      schema,
      values: {
        ...common,
        uBrickDim: ValueCell.create(Vec3.clone(input.brickDim)),
        uCapacity: ValueCell.create(input.capacity),
        brickMeta: ValueCell.create(input.meta),
        brickData: ValueCell.create(input.data),
        ...(input.segment && {
          uSegment: ValueCell.create(input.segment.metaWord),
          uBrickOrigin: ValueCell.create(Vec3.clone(input.segment.origin)),
        }),
        ...(input.segments && {
          uSegments: ValueCell.create(input.segments.count),
          uMetaSegments: ValueCell.create(input.segments.metaWord),
        }),
        ...defineValues,
      },
    };
  }
  return { schema, values: { ...common, tVolume: ValueCell.create(input.texture), ...defineValues } };
}

/** The requests of `getIsosurfaceKernels` by input variant and primitive */
const isosurfaceKernels = new Map<string, readonly KernelRequest[]>();

/**
 * The kernels of `extractArenaIsosurface` for `input`, see `ComputeContext.prepareKernels`: the same requests for the
 * same variant (asked for by every unit's extraction: their keys kept by the request, not computed again)
 */
export function getIsosurfaceKernels(
  input: IsosurfaceInputKind,
  primitive: IsosurfacePrimitive = 'triangles',
): readonly KernelRequest[] {
  const variant =
    input.kind === 'texture'
      ? `texture ${input.channel} ${input.packedGroup}`
      : input.kind === 'bricks'
        ? `bricks ${input.segment !== undefined} ${input.segments !== undefined}`
        : input.kind;
  const key = `${variant} ${primitive}`;
  let kernels = isosurfaceKernels.get(key);
  if (!kernels) isosurfaceKernels.set(key, (kernels = createIsosurfaceKernels(input, primitive)));
  return kernels;
}

/**
 * The kernels of `extractArenaIsosurfaces` (a batch's units extracted together from their stacked bricks, each by its
 * segment where extracted again alone): what a batched visual prepares, before its batch holds the queue
 */
export function getBatchedIsosurfaceKernels(primitive: IsosurfacePrimitive = 'triangles'): readonly KernelRequest[] {
  const key = `batched ${primitive}`;
  let kernels = isosurfaceKernels.get(key);
  if (!kernels) {
    kernels = [
      ...getIsosurfaceKernels({ kind: 'bricks', segments: true }, primitive),
      ...getIsosurfaceKernels({ kind: 'bricks', segment: true }, primitive),
    ];
    isosurfaceKernels.set(key, kernels);
  }
  return kernels;
}

function createIsosurfaceKernels(input: IsosurfaceInputKind, primitive: IsosurfacePrimitive): KernelRequest[] {
  const { schema, defines: inputDefines } = getInputKernelSchema(input);
  const defines = { ...inputDefines, dPrimitive: primitive };
  const kernels: KernelRequest[] = [
    { code: McArenaCountKernel, schema: { ...schema, ...McArenaCountOutput }, defines },
    { code: McArenaAllocateKernel, schema: McArenaAllocateSchema },
    { code: McArenaEmitKernel, schema: { ...schema, ...McArenaEmitOutput }, defines },
    { code: McArenaFreeKernel, schema: McArenaFreeSchema },
    { code: McArenaPushKernel, schema: McArenaPushSchema },
    { code: McArenaTailKernel, schema: McArenaTailSchema },
  ];
  if (input.kind === 'bricks' && input.segments !== undefined) {
    const segments = { dSegments: true };
    kernels.push(
      { code: McArenaAllocateSegmentsKernel, schema: McArenaAllocateSegmentsSchema, defines: segments },
      { code: McArenaTailSegmentsKernel, schema: McArenaTailSegmentsSchema, defines: segments },
      { code: McArenaResetSegmentsKernel, schema: McArenaResetSegmentsSchema, defines: segments },
    );
  }
  return kernels;
}
