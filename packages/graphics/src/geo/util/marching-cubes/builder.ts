/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Fred Ludlow <fred.ludlow@gmail.com>
 */

import { ChunkedArray } from '@molstar/core/data/util';
import { noop } from '@molstar/core/util';
import { Mesh } from '../../geometry/mesh/mesh.js';
import { AllowedContours } from '@molstar/core/math/geometry/marching-cubes/tables';
import type { MarchingCubesBuilder } from '@molstar/core/math/geometry/marching-cubes/algorithm';
import { MarchingCubesArraysBuilder } from '@molstar/core/math/geometry/marching-cubes/arrays-builder';
import { LinesBuilder } from '../../geometry/lines/lines-builder.js';
import type { Lines } from '../../geometry/lines/lines.js';

export type { MarchingCubesBuilder };

export function MarchingCubesMeshBuilder(vertexChunkSize: number, mesh?: Mesh): MarchingCubesBuilder<Mesh> {
  const { get, ...builder } = MarchingCubesArraysBuilder(
    vertexChunkSize,
    mesh && {
      vertices: mesh.vertexBuffer.ref.value,
      normals: mesh.normalBuffer.ref.value,
      groups: mesh.groupBuffer.ref.value as Uint32Array,
      indices: mesh.indexBuffer.ref.value,
    },
  );
  return {
    ...builder,
    get: () => {
      const { vertices, indices, normals, groups, vertexCount, triangleCount } = get();
      return Mesh.create(vertices, indices, normals, groups, vertexCount, triangleCount, mesh);
    },
  };
}

export function MarchingCubesLinesBuilder(vertexChunkSize: number, lines?: Lines): MarchingCubesBuilder<Lines> {
  const vertices = ChunkedArray.create(Float32Array, 3, vertexChunkSize);
  const groups = ChunkedArray.create(Uint32Array, 1, vertexChunkSize);
  // vertex ids, exact past 2^24 (perf-audit-2 08/B4)
  const indices = ChunkedArray.create(Uint32Array, 2, vertexChunkSize);

  let linesCount = 0;

  return {
    addVertex: (x: number, y: number, z: number) => {
      return ChunkedArray.add3(vertices, x, y, z);
    },
    addNormal: () => noop,
    addGroup: (group: number) => {
      ChunkedArray.add(groups, group);
    },
    addTriangle: (vertList: number[], a: number, b: number, c: number, edgeFilter: number) => {
      const i = vertList[a],
        j = vertList[b],
        k = vertList[c];
      // vertex indices <0 mean that the vertex was ignored and is not available
      // and hence we don't add a triangle when this occurs
      if (i >= 0 && j >= 0 && k >= 0) {
        if (AllowedContours[a][b] & edgeFilter) {
          ++linesCount;
          ChunkedArray.add2(indices, vertList[a], vertList[b]);
        }
        if (AllowedContours[b][c] & edgeFilter) {
          ++linesCount;
          ChunkedArray.add2(indices, vertList[b], vertList[c]);
        }
        if (AllowedContours[a][c] & edgeFilter) {
          ++linesCount;
          ChunkedArray.add2(indices, vertList[a], vertList[c]);
        }
      }
    },
    get: () => {
      const vb = ChunkedArray.compactTrimmed(vertices) as Float32Array;
      const ib = ChunkedArray.compactTrimmed(indices) as Uint32Array;
      const gb = ChunkedArray.compactTrimmed(groups) as Uint32Array;

      const builder = LinesBuilder.create(linesCount, linesCount / 10, lines);

      for (let i = 0; i < linesCount; ++i) {
        const la = ib[i * 2],
          lb = ib[i * 2 + 1];
        builder.add(vb[la * 3], vb[la * 3 + 1], vb[la * 3 + 2], vb[lb * 3], vb[lb * 3 + 1], vb[lb * 3 + 2], gb[la]);
      }

      return builder.getLines();
    },
  };
}
