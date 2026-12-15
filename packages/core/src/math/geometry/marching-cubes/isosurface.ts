/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The isosurface of a plain array as plain arrays, on any thread: no volume, no task host, no DOM.

import type { RuntimeContext } from '@molstar/core/task/execution/runtime-context';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Scheduler } from '@molstar/core/task/util/scheduler';
import type { NumberArray, TypedArray } from '@molstar/core/util/type-helpers';
import { Mat3 } from '../../linear-algebra/3d/mat3.js';
import { Mat4 } from '../../linear-algebra/3d/mat4.js';
import { Tensor } from '../../linear-algebra/tensor.js';
import { transformDirectionArray, transformPositionArray } from '../../linear-algebra/transform-array.js';
import { computeMarchingCubes, getMarchingCubesInputParams, getMarchingCubesVertexChunkSize } from './algorithm.js';
import { MarchingCubesArraysBuilder } from './arrays-builder.js';

export interface IsosurfaceGrid {
  /** a value a grid point */
  readonly data: TypedArray;
  /** the grid points along x, y and z */
  readonly dimensions: readonly [number, number, number];
  /** the axes (0: x, 1: y, 2: z) from the slowest to the fastest in `data`; `[2, 1, 0]`, x fastest, by default */
  readonly axisOrder?: readonly [number, number, number];
}

export interface IsosurfaceParams {
  readonly isoLevel: number;
  /** grid to result coordinates, column-major (`Mat4`); grid coordinates by default, a unit a cell */
  readonly transform?: NumberArray;
  /** a periodic grid, its surface continued from the last grid points to the first ones */
  readonly wrap?: boolean;
  /** only the cells between these grid points: from `min` up to, not with, `max` */
  readonly box?: { readonly min: readonly [number, number, number]; readonly max: readonly [number, number, number] };
  /** each vertex's grid point as its index into `data`, the nearer one of its edge */
  readonly groups?: boolean;
}

export interface IsosurfaceOptions {
  /** aborted, the computation stops at its next pause and rejects with the signal's reason */
  readonly signal?: AbortSignal;
  /** called at each pause, `done` of `total` cells */
  readonly onProgress?: (done: number, total: number) => void;
}

/** The arrays exactly as long as the counts say, each the whole of its buffer (`getIsosurfaceBuffers`) */
export interface Isosurface {
  /** x, y, z a vertex */
  readonly vertices: Float32Array;
  /** x, y, z a vertex, not normalized */
  readonly normals: Float32Array;
  /** three a triangle, counterclockwise seen from where its normals point, with a mirroring transform too */
  readonly indices: Uint32Array;
  readonly groups?: Uint32Array;
  readonly vertexCount: number;
  readonly triangleCount: number;
  /** around the vertices; none without vertices */
  readonly bounds?: { readonly min: [number, number, number]; readonly max: [number, number, number] };
}

/** The buffers of `surface`, to transfer it to another thread */
export function getIsosurfaceBuffers(surface: Isosurface): ArrayBuffer[] {
  const { vertices, normals, indices, groups } = surface;
  return [vertices, normals, indices, ...(groups ? [groups] : [])].map((a) => a.buffer as ArrayBuffer);
}

/**
 * The surface of `grid` at an iso level by marching cubes, as plain arrays. With options the computation pauses every few
 * milliseconds (an abort is seen, messages are handled), else it runs through
 */
export async function computeIsosurface(
  grid: IsosurfaceGrid,
  params: IsosurfaceParams,
  options?: IsosurfaceOptions,
): Promise<Isosurface> {
  const { dimensions, axisOrder = [2, 1, 0] } = grid;
  const count = dimensions[0] * dimensions[1] * dimensions[2];
  if (grid.data.length < count) {
    throw new Error(`isosurface: ${grid.data.length} values for a grid of ${dimensions.join(' × ')}`);
  }
  options?.signal?.throwIfAborted();

  let field = Tensor.create(Tensor.Space([...dimensions], [...axisOrder]), Tensor.Data1(grid.data));
  if (params.wrap) field = Tensor.createWrapped(field);
  const { space } = field;

  const input = getMarchingCubesInputParams({
    isoLevel: params.isoLevel,
    scalarField: field,
    // an index a grid point, computed as asked for
    idField: params.groups
      ? { space: { ...space, get: (_, x, y, z) => space.dataOffset(x, y, z) }, data: field.data }
      : undefined,
    bottomLeft: params.box?.min.map((v) => Math.max(0, v)),
    topRight: params.box?.max.map((v, i) => Math.min(space.dimensions[i], v)),
  });
  const builder = MarchingCubesArraysBuilder(getMarchingCubesVertexChunkSize(input), undefined, !!params.groups);
  const runtime = options?.signal || options?.onProgress ? new PausingContext(options) : SyncRuntimeContext;
  const arrays = await computeMarchingCubes(runtime, builder, input);

  const { vertexCount, triangleCount } = arrays;
  const vertices = trim(arrays.vertices, 3 * vertexCount);
  const normals = trim(arrays.normals, 3 * vertexCount);
  const indices = trim(arrays.indices, 3 * triangleCount);
  if (params.transform) {
    const t = Mat4.fromArray(Mat4(), params.transform, 0);
    transformPositionArray(t, vertices, 0, vertexCount);
    const isMirroring = Mat4.determinant(t) < 0;
    if (isMirroring || !Mat4.isTranslationAndUniformScaling(t)) {
      transformDirectionArray(Mat3.directionTransform(Mat3(), t), normals, 0, vertexCount);
    }
    // a mirrored triangle turns the other way, from its normals
    if (isMirroring) {
      for (let i = 0, il = 3 * triangleCount; i < il; i += 3) {
        const j = indices[i];
        indices[i] = indices[i + 1];
        indices[i + 1] = j;
      }
    }
  }

  return {
    vertices,
    normals,
    indices,
    ...(params.groups ? { groups: trim(arrays.groups, vertexCount) } : {}),
    vertexCount,
    triangleCount,
    ...(vertexCount ? { bounds: getBounds(vertices) } : {}),
  };
}

function trim<T extends Float32Array | Uint32Array>(array: T, length: number): T {
  return array.length === length ? array : (array.slice(0, length) as T);
}

function getBounds(vertices: Float32Array): Isosurface['bounds'] {
  const min: [number, number, number] = [Infinity, Infinity, Infinity];
  const max: [number, number, number] = [-Infinity, -Infinity, -Infinity];
  for (let i = 0, il = vertices.length; i < il; i += 3) {
    for (let a = 0; a < 3; ++a) {
      const v = vertices[i + a];
      if (v < min[a]) min[a] = v;
      if (v > max[a]) max[a] = v;
    }
  }
  return { min, max };
}

/** How long a computation runs between two pauses, in milliseconds */
const PauseInterval = 10;

/** Pauses by time, letting the thread's other work run: where an abort and the messages of a worker arrive */
class PausingContext implements RuntimeContext {
  readonly isSynchronous = false;
  private last = performance.now();

  constructor(private options: IsosurfaceOptions) {}

  get shouldUpdate() {
    return performance.now() - this.last > PauseInterval;
  }

  async update(progress?: string | Partial<RuntimeContext.ProgressUpdate>) {
    const { signal, onProgress } = this.options;
    if (progress && typeof progress !== 'string') onProgress?.(progress.current ?? 0, progress.max ?? 0);
    await Scheduler.immediatePromise();
    signal?.throwIfAborted();
    this.last = performance.now();
  }
}
