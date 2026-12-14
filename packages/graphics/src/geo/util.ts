/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { NumberArray } from '@molstar/core/util/type-helpers';

export { transformDirectionArray, transformPositionArray } from '@molstar/core/math/linear-algebra/transform-array';

export function normalizeVec3Array<T extends NumberArray>(a: T, count: number) {
  for (let i = 0, il = count * 3; i < il; i += 3) {
    const x = a[i];
    const y = a[i + 1];
    const z = a[i + 2];
    const s = 1 / Math.sqrt(x * x + y * y + z * z);
    a[i] = x * s;
    a[i + 1] = y * s;
    a[i + 2] = z * s;
  }
  return a;
}

const tmpV3 = Vec3();

/** iterate over the entire array and apply the radius to each vertex */
export function appplyRadius(vertices: NumberArray, radius: number) {
  for (let i = 0, il = vertices.length; i < il; i += 3) {
    Vec3.fromArray(tmpV3, vertices, i);
    Vec3.normalize(tmpV3, tmpV3);
    Vec3.scale(tmpV3, tmpV3, radius);
    Vec3.toArray(tmpV3, vertices, i);
  }
}

const a = Vec3();
const b = Vec3();
const c = Vec3();
const cb = Vec3();
const ab = Vec3();

/**
 * indexed vertex normals weighted by triangle areas (reads inline, as the transforms above)
 *      http://www.iquilezles.org/www/articles/normals/normals.htm
 * - normals array must contain only zeros
 */
export function computeIndexedVertexNormals<T extends NumberArray>(
  vertices: NumberArray,
  indices: NumberArray,
  normals: T,
  vertexCount: number,
  triangleCount: number,
) {
  for (let i = 0, il = triangleCount * 3; i < il; i += 3) {
    const ai = indices[i] * 3;
    const bi = indices[i + 1] * 3;
    const ci = indices[i + 2] * 3;

    const bx = vertices[bi],
      by = vertices[bi + 1],
      bz = vertices[bi + 2];
    // cb = c - b, ab = a - b, n = cb x ab, as `Vec3.sub` and `Vec3.cross`
    const cbx = vertices[ci] - bx,
      cby = vertices[ci + 1] - by,
      cbz = vertices[ci + 2] - bz;
    const abx = vertices[ai] - bx,
      aby = vertices[ai + 1] - by,
      abz = vertices[ai + 2] - bz;
    const nx = cby * abz - cbz * aby;
    const ny = cbz * abx - cbx * abz;
    const nz = cbx * aby - cby * abx;

    normals[ai] += nx;
    normals[ai + 1] += ny;
    normals[ai + 2] += nz;

    normals[bi] += nx;
    normals[bi + 1] += ny;
    normals[bi + 2] += nz;

    normals[ci] += nx;
    normals[ci + 1] += ny;
    normals[ci + 2] += nz;
  }

  return normalizeVec3Array(normals, vertexCount);
}

/**
 * vertex normals for unindexed triangle soup
 * - normals array must contain only zeros
 */
export function computeVertexNormals<T extends NumberArray>(vertices: NumberArray, normals: T, vertexCount: number) {
  for (let i = 0, il = vertexCount * 3; i < il; i += 9) {
    Vec3.fromArray(a, vertices, i);
    Vec3.fromArray(b, vertices, i + 3);
    Vec3.fromArray(c, vertices, i + 6);

    Vec3.sub(cb, c, b);
    Vec3.sub(ab, a, b);
    Vec3.cross(cb, cb, ab);

    normals[i] = cb[0];
    normals[i + 1] = cb[1];
    normals[i + 2] = cb[2];

    normals[i + 3] = cb[0];
    normals[i + 4] = cb[1];
    normals[i + 5] = cb[2];

    normals[i + 6] = cb[0];
    normals[i + 7] = cb[1];
    normals[i + 8] = cb[2];
  }

  return normalizeVec3Array(normals, vertexCount);
}

/**
 * Maps groups to data, range for group i is offsets[i] to offsets[i + 1]
 */
export type GroupMapping = {
  /** data indices */
  readonly indices: ArrayLike<number>;
  /** range for group i is offsets[i] to offsets[i + 1] */
  readonly offsets: ArrayLike<number>;
};

/**
 * The `step` parameter allows to skip over repeated values in `groups`; `groupOffset` where the group is within a step (3 in
 * `tPositionGroup`'s xyz and group). The indices are of the groups' array without the offset (multiples of `step`)
 */
export function createGroupMapping(
  groups: ArrayLike<number>,
  dataCount: number,
  step = 1,
  groupOffset = 0,
): GroupMapping {
  let maxId = -Infinity;
  for (let i = groupOffset, il = dataCount * step; i < il; i += step) if (groups[i] > maxId) maxId = groups[i];
  // one bucket per group id, not per item: a shape's group ids may exceed its item count (perf-audit-2 08/B2)
  const groupCount = dataCount > 0 ? maxId + 1 : 0;

  const offsets = new Int32Array(groupCount + 1);
  const bucketFill = new Int32Array(groupCount);
  const bucketSizes = new Int32Array(groupCount);

  for (let i = 0, il = dataCount * step; i < il; i += step) ++bucketSizes[groups[i + groupOffset]];

  let offset = 0;
  for (let i = 0; i < groupCount; i++) {
    offsets[i] = offset;
    offset += bucketSizes[i];
  }
  offsets[groupCount] = offset;

  const indices = new Int32Array(offset);
  for (let i = 0, il = dataCount * step; i < il; i += step) {
    const g = groups[i + groupOffset];
    const og = offsets[g] + bucketFill[g];
    indices[og] = i;
    ++bucketFill[g];
  }

  return { indices, offsets };
}

export function getVolumeTexture2dLayout(dim: Vec3, padding = 0) {
  const area = dim[0] * dim[1] * dim[2];
  const squareDim = Math.sqrt(area);
  const powerOfTwoSize = Math.pow(2, Math.ceil(Math.log(squareDim) / Math.log(2)));

  let width = dim[0] + padding;
  let height = dim[1] + padding;
  let rows = 1;
  let columns = width;
  if (powerOfTwoSize < width * dim[2]) {
    columns = Math.floor(powerOfTwoSize / width);
    rows = Math.ceil(dim[2] / columns);
    width *= columns;
    height *= rows;
  } else {
    width *= dim[2];
  }
  return {
    width,
    height,
    columns,
    rows,
    powerOfTwoSize: height < powerOfTwoSize ? powerOfTwoSize : powerOfTwoSize * 2,
  };
}
