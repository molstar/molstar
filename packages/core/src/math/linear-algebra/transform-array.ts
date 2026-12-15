/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { NumberArray } from '@molstar/core/util/type-helpers';
import type { Mat3 } from './3d/mat3.js';
import type { Mat4 } from './3d/mat4.js';

// The array transforms below read, transform and write inline with the matrix entries hoisted out of the loop: 1.8x
// faster than per element `Vec3.fromFloat32Array`, `Vec3.transformMat4` and `Vec3.toFloat32Array` (1M positions,
// Oct 2026), and the generic `Vec3.fromArray` / `toArray` are megamorphic app-wide. Per-element loops that call other
// code use the typed `Vec3` helpers instead.

/**
 * In place, as `Vec3.transformMat4`; skips the w divide for an affine `t`, where w is exactly 1. `stride`: floats per
 * position (4 where a group follows each, as `tPositionGroup`)
 */
export function transformPositionArray(t: Mat4, array: NumberArray, offset: number, count: number, stride = 3) {
  const m0 = t[0],
    m1 = t[1],
    m2 = t[2],
    m3 = t[3];
  const m4 = t[4],
    m5 = t[5],
    m6 = t[6],
    m7 = t[7];
  const m8 = t[8],
    m9 = t[9],
    m10 = t[10],
    m11 = t[11];
  const m12 = t[12],
    m13 = t[13],
    m14 = t[14],
    m15 = t[15];
  const end = offset + count * stride;
  // two loops: a branch on `affine` inside one is ~3x slower (V8, Oct 2026)
  if (m3 === 0 && m7 === 0 && m11 === 0 && m15 === 1) {
    for (let i = offset; i < end; i += stride) {
      const x = array[i],
        y = array[i + 1],
        z = array[i + 2];
      array[i] = m0 * x + m4 * y + m8 * z + m12;
      array[i + 1] = m1 * x + m5 * y + m9 * z + m13;
      array[i + 2] = m2 * x + m6 * y + m10 * z + m14;
    }
  } else {
    for (let i = offset; i < end; i += stride) {
      const x = array[i],
        y = array[i + 1],
        z = array[i + 2];
      const w = 1 / (m3 * x + m7 * y + m11 * z + m15 || 1.0);
      array[i] = (m0 * x + m4 * y + m8 * z + m12) * w;
      array[i + 1] = (m1 * x + m5 * y + m9 * z + m13) * w;
      array[i + 2] = (m2 * x + m6 * y + m10 * z + m14) * w;
    }
  }
}

/** In place, as `Vec3.transformMat3` */
export function transformDirectionArray(n: Mat3, array: NumberArray, offset: number, count: number) {
  const n0 = n[0],
    n1 = n[1],
    n2 = n[2];
  const n3 = n[3],
    n4 = n[4],
    n5 = n[5];
  const n6 = n[6],
    n7 = n[7],
    n8 = n[8];
  for (let i = offset, il = offset + count * 3; i < il; i += 3) {
    const x = array[i],
      y = array[i + 1],
      z = array[i + 2];
    array[i] = x * n0 + y * n3 + z * n6;
    array[i + 1] = x * n1 + y * n4 + z * n7;
    array[i + 2] = x * n2 + y * n5 + z * n8;
  }
}
