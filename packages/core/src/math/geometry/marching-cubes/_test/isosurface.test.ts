/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { computeIsosurface, getIsosurfaceBuffers, type IsosurfaceGrid } from '../isosurface.js';

/** `n`³ values falling off from `c`, x fastest: a sphere of radius `r` at `n - r` */
function sphereGrid(n: number, c = (n - 1) / 2): IsosurfaceGrid {
  const data = new Float32Array(n ** 3);
  let i = 0;
  for (let z = 0; z < n; ++z) {
    for (let y = 0; y < n; ++y) for (let x = 0; x < n; ++x) data[i++] = n - Math.hypot(x - c, y - c, z - c);
  }
  return { data, dimensions: [n, n, n] };
}

describe('computeIsosurface', () => {
  it('gives a sphere as arrays alone in their buffers, as long as the counts say', async () => {
    const n = 12;
    const s = await computeIsosurface(sphereGrid(n), { isoLevel: n - 4 });
    expect(s.vertexCount).toBeGreaterThan(100);
    // closed: V - E + F = 2, with 3 edges for 2 triangles
    expect(s.vertexCount - s.triangleCount / 2).toBe(2);
    expect([s.vertices.length, s.normals.length, s.indices.length]).toEqual([
      3 * s.vertexCount,
      3 * s.vertexCount,
      3 * s.triangleCount,
    ]);
    expect(s.groups).toBeUndefined();
    expect(getIsosurfaceBuffers(s)).toEqual([s.vertices.buffer, s.normals.buffer, s.indices.buffer]);
    for (const a of [s.vertices, s.normals, s.indices]) expect(a.byteLength).toBe(a.buffer.byteLength);
    for (let i = 0; i < s.vertices.length; i += 3) {
      const r = Math.hypot(s.vertices[i] - 5.5, s.vertices[i + 1] - 5.5, s.vertices[i + 2] - 5.5);
      expect(Math.abs(r - 4)).toBeLessThan(0.1);
    }
    for (const a of [0, 1, 2]) {
      expect(Math.abs(s.bounds!.min[a] - 1.5)).toBeLessThan(0.1);
      expect(Math.abs(s.bounds!.max[a] - 9.5)).toBeLessThan(0.1);
    }
  });

  it('names the grid point of a vertex by its index into the data, whatever the axis order', async () => {
    // 4 × 5 × 6, one value inside: the surface around (1, 2, 3)
    const dimensions = [4, 5, 6] as const;
    for (const axisOrder of [undefined, [0, 1, 2], [1, 2, 0]] as const) {
      const [s0, s1, s2] = axisOrder ?? [2, 1, 0];
      const p = [1, 2, 3];
      const index = (p[s0] * dimensions[s1] + p[s1]) * dimensions[s2] + p[s2];
      const data = new Float32Array(4 * 5 * 6);
      data[index] = 1;
      // the nearer end of each edge is the one inside
      const s = await computeIsosurface({ data, dimensions, axisOrder }, { isoLevel: 0.75, groups: true });
      expect([s.vertexCount, s.triangleCount]).toEqual([6, 8]);
      expect([...s.groups!]).toEqual(Array(6).fill(index));
      expect(s.bounds).toEqual({ min: [0.75, 1.75, 2.75], max: [1.25, 2.25, 3.25] });
    }
  });

  it('continues a periodic grid, cuts to a box, moves by a transform', async () => {
    const n = 8;
    // a peak on the last points: cut at the faces, closed across them
    const grid = { data: new Float32Array(n ** 3), dimensions: [n, n, n] as const };
    grid.data[n - 1 + (n - 1) * n + 3 * n * n] = 1;
    const cut = await computeIsosurface(grid, { isoLevel: 0.5 });
    const wrapped = await computeIsosurface(grid, { isoLevel: 0.5, wrap: true });
    expect([cut.triangleCount, wrapped.triangleCount]).toEqual([2, 8]);

    const sphere = sphereGrid(12);
    const box = { min: [0, 0, 0], max: [6, 12, 12] } as const;
    const half = await computeIsosurface(sphere, { isoLevel: 8, box });
    expect(half.bounds!.max[0]).toBeLessThanOrEqual(5);
    expect(half.bounds!.max[1]).toBeGreaterThan(9);

    const transform = [2, 0, 0, 0, 0, 3, 0, 0, 0, 0, 4, 0, 10, 20, 30, 1];
    const moved = await computeIsosurface(sphere, { isoLevel: 8, transform });
    const still = await computeIsosurface(sphere, { isoLevel: 8 });
    for (const i of [0, 1, 2]) {
      expect(moved.vertices[i]).toBeCloseTo(still.vertices[i] * (2 + i) + 10 * (i + 1), 4);
      expect(moved.normals[i]).toBeCloseTo(still.normals[i] / (2 + i), 5);
    }
  });

  it('turns its triangles as its normals point, out of the higher values, mirrored or not', async () => {
    const grid = sphereGrid(12);
    const center = [5.5, 5.5, 5.5];
    for (const transform of [
      undefined,
      [2, 0, 0, 0, 0, 3, 0, 0, 0, 0, 4, 0, 1, 2, 3, 1],
      [-2, 0, 0, 0, 0, 3, 0, 0, 0, 0, 4, 0, 1, 2, 3, 1],
      [-1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1],
      // x and y swapped
      [0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1],
    ]) {
      const { vertices, normals, indices, vertexCount } = await computeIsosurface(grid, { isoLevel: 8, transform });
      const t = transform ?? [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1];
      const c = [0, 1, 2].map((a) => t[a] * center[0] + t[4 + a] * center[1] + t[8 + a] * center[2] + t[12 + a]);
      const at = (array: Float32Array, i: number) => [0, 1, 2].map((a) => array[3 * i + a]);
      const dot = (a: number[], b: number[]) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
      const sub = (a: number[], b: number[]) => a.map((v, i) => v - b[i]);
      for (let i = 0; i < vertexCount; ++i) {
        expect(dot(at(normals, i), sub(at(vertices, i), c)), `normal, ${transform}`).toBeGreaterThan(0);
      }
      for (let i = 0; i < indices.length; i += 3) {
        const [p, q, r] = [0, 1, 2].map((k) => at(vertices, indices[i + k]));
        const [u, v] = [sub(q, p), sub(r, p)];
        const turn = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        expect(dot(turn, sub(p, c)), `triangle, ${transform}`).toBeGreaterThan(0);
      }
    }
  });

  it('has no bounds without a surface, and refuses fewer values than grid points', async () => {
    const s = await computeIsosurface(sphereGrid(6), { isoLevel: 100 });
    expect([s.vertexCount, s.triangleCount, s.bounds]).toEqual([0, 0, undefined]);
    await expect(
      computeIsosurface({ data: new Float32Array(7), dimensions: [2, 2, 2] }, { isoLevel: 0 }),
    ).rejects.toThrow('7 values for a grid of 2 × 2 × 2');
  });

  it('stops when aborted, and pauses to let that be seen', async () => {
    await expect(
      computeIsosurface(sphereGrid(6), { isoLevel: 3 }, { signal: AbortSignal.abort(new Error('before')) }),
    ).rejects.toThrow('before');
    // a clock that makes a pause due at every layer
    let now = 0;
    vi.spyOn(performance, 'now').mockImplementation(() => (now += 20));
    // aborted by a message's handler: only a pause lets it run
    const abort = new AbortController();
    const { port1, port2 } = new MessageChannel();
    port1.onmessage = () => abort.abort(new Error('meanwhile'));
    const steps: [number, number][] = [];
    const onProgress = (done: number, total: number) => {
      steps.push([done, total]);
      if (steps.length === 1) port2.postMessage(0);
    };
    const n = 60;
    await expect(
      computeIsosurface(sphereGrid(n), { isoLevel: n - 10 }, { signal: abort.signal, onProgress }),
    ).rejects.toThrow('meanwhile');
    port1.close();
    expect(steps.length).toBeGreaterThan(0);
    expect(steps[0]).toEqual([(n - 1) ** 2, (n - 1) ** 3]);
    expect(steps.at(-1)![0]).toBeLessThan(steps[0][1]);
  });
});
