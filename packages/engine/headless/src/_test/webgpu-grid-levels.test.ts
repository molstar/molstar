/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import {
  countGridArea,
  createCoarserGrid,
  getGridArea,
  getGridLevelIsoValue,
  getGridLevels,
  type GridAreaRange,
} from '@molstar/core/math/geometry/grid-levels';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { computeGridLevels, isGridLevelsComputeSupported } from '@molstar/graphics/gl/compute/grid-levels';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** blobs and a wave, z the fastest axis */
function createGrid([nx, ny, nz]: readonly number[]) {
  const data = new Float32Array(nx * ny * nz);
  for (let x = 0, o = 0; x < nx; ++x) {
    for (let y = 0; y < ny; ++y) {
      for (let z = 0; z < nz; ++z, ++o) {
        const a = Math.hypot(x - 12, y - 9, z - 14) / 5;
        const b = Math.hypot(x - 22, y - 16, z - 8) / 3;
        data[o] = 3 * Math.exp(-a * a) - 2 * Math.exp(-b * b) + 0.2 * Math.sin(x * 1.7 + y * 0.9 - z * 1.1) + 0.5;
      }
    }
  }
  return data;
}

describe.skipIf(!WebGPU.module)(
  `a grid's levels on the GPU${WebGPU.skipReason ? ` (${WebGPU.skipReason})` : ''}`,
  () => {
    for (const [periodic, below] of [
      [false, false],
      [true, true],
    ]) {
      it(`are the CPU's, their counts too (${periodic ? 'periodic, below the mean' : 'above the mean'})`, async () => {
        const plugin = await createWebGPUPlugin();
        try {
          const graphics = plugin.canvas3d!.graphics;
          if (!isGridLevelsComputeSupported(graphics)) throw new Error('no kernels');
          const { compute } = graphics;
          const dim = Vec3.create(33, 26, 31);
          const strides = Vec3.create(26 * 31, 31, 1);
          const data = createGrid(dim);
          let mean = 0;
          for (const v of data) mean += v / data.length;
          let sum = 0;
          for (const v of data) sum += (v - mean) ** 2 / data.length;
          const range: GridAreaRange = { mean, sigma: Math.sqrt(sum), below };
          const levels = getGridLevels(dim, periodic, 4);
          expect(levels.length).toBe(4);

          const buffer = compute.createBuffer(data.byteLength, 'test grid');
          buffer.write(data);
          const computed = await computeGridLevels(compute, { buffer, dim, strides }, levels, periodic, range);
          const { takeErrors } = graphics as { takeErrors?: () => string[] };
          expect(takeErrors?.() ?? []).toEqual([]);

          const value = below ? -0.5 : 1.8;
          const finest = countGridArea(data, dim, strides, periodic, range);
          let from: ArrayLike<number> = data;
          let [n, s]: ArrayLike<number>[] = [dim, strides];
          for (let i = 0; i < levels.length; ++i) {
            const m = levels[i].dim;
            if (i > 0) {
              const reference = createCoarserGrid(from, n, s, m, periodic);
              const made = new Float32Array(await computed.grids[i].buffer.readAsync());
              expect(made.length).toBe(reference.length);
              let off = 0;
              for (let j = 0; j < made.length; ++j) off = Math.max(off, Math.abs(made[j] - reference[j]));
              expect(off).toBeLessThan(1e-5);
              [from, n, s] = [reference, m, [1, m[0], m[0] * m[1]]];
            }
            const counts = countGridArea(from, n, s, periodic, range);
            expect(computed.counts[i].reduce((a, b) => a + b, 0)).toBe(counts.reduce((a, b) => a + b, 0));
            for (let d = 0; d < 6; ++d) {
              expect(getGridArea(computed.counts[i], d, value, range)).toBeCloseTo(
                getGridArea(counts, d, value, range),
                3,
              );
            }
            expect(getGridLevelIsoValue(computed.counts[0], computed.counts[i], value, range)).toBeCloseTo(
              getGridLevelIsoValue(finest, counts, value, range)!,
              2,
            );
          }
          expect(computed.byteCount).toBe(levels.slice(1).reduce((b, l) => b + 4 * l.dim[0] * l.dim[1] * l.dim[2], 0));
          computed.destroy();
          expect(buffer.isDestroyed).toBe(false);
          buffer.destroy();
        } finally {
          plugin.dispose();
        }
      });
    }
  },
);
