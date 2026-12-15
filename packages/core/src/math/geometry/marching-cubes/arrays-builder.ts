/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ChunkedArray } from '@molstar/core/data/util/chunked-array';
import type { MarchingCubesBuilder } from './algorithm.js';

/** A surface as plain arrays, which may be longer than its counts say */
export interface MarchingCubesArrays {
  /** x, y, z a vertex, in grid coordinates */
  vertices: Float32Array;
  /** x, y, z a vertex, not normalized */
  normals: Float32Array;
  /** one a vertex, empty without `groups` */
  groups: Uint32Array;
  /** three a triangle */
  indices: Uint32Array;
  vertexCount: number;
  triangleCount: number;
}

/**
 * Builds a surface as plain arrays. `reuse`: the arrays of a surface no longer needed, written into where they are large
 * enough; `groups` false keeps none
 */
export function MarchingCubesArraysBuilder(
  vertexChunkSize: number,
  reuse?: Pick<MarchingCubesArrays, 'vertices' | 'normals' | 'groups' | 'indices'>,
  groups = true,
): MarchingCubesBuilder<MarchingCubesArrays> {
  const triangleChunkSize = Math.min(1 << 16, vertexChunkSize * 4);

  const vertexArray = ChunkedArray.create(Float32Array, 3, vertexChunkSize, reuse?.vertices);
  const normalArray = ChunkedArray.create(Float32Array, 3, vertexChunkSize, reuse?.normals);
  const groupArray = ChunkedArray.create(Uint32Array, 1, vertexChunkSize, reuse?.groups);
  const indexArray = ChunkedArray.create(Uint32Array, 3, triangleChunkSize, reuse?.indices);

  let vertexCount = 0;
  let triangleCount = 0;

  return {
    addVertex: (x: number, y: number, z: number) => {
      ++vertexCount;
      return ChunkedArray.add3(vertexArray, x, y, z);
    },
    addNormal: (x: number, y: number, z: number) => {
      ChunkedArray.add3(normalArray, x, y, z);
    },
    addGroup: (group: number) => {
      if (groups) ChunkedArray.add(groupArray, group);
    },
    addTriangle: (vertList: number[], a: number, b: number, c: number) => {
      const i = vertList[a],
        j = vertList[b],
        k = vertList[c];
      // vertex indices <0 mean that the vertex was ignored and is not available
      // and hence we don't add a triangle when this occurs
      if (i >= 0 && j >= 0 && k >= 0) {
        ++triangleCount;
        ChunkedArray.add3(indexArray, i, j, k);
      }
    },
    get: () => ({
      vertices: ChunkedArray.compactTrimmed(vertexArray) as Float32Array,
      normals: ChunkedArray.compactTrimmed(normalArray) as Float32Array,
      groups: ChunkedArray.compactTrimmed(groupArray) as Uint32Array,
      indices: ChunkedArray.compactTrimmed(indexArray) as Uint32Array,
      vertexCount,
      triangleCount,
    }),
  };
}
