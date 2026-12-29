/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it, vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { getBoundary } from '@molstar/core/math/geometry/boundary';
import { calcMolecularSurface } from '@molstar/core/math/geometry/molecular-surface';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import {
  BrickSize,
  computeMolecularSurfaceField,
  MolecularSurfaceDenseKernels,
  isComputeMolecularSurfaceSupported,
  MolecularSurfaceKernels,
} from '@molstar/graphics/gl/compute/molecular-surface';
import {
  extractArenaIsosurface,
  destroyArenaAllocation,
  readArenaVertices,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { IsosurfaceInput } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** Deterministic LCG in [0, 1) */
function rng(seed: number) {
  let s = seed >>> 0;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 4294967296;
  };
}

const VdW = [1.52, 1.55, 1.7, 1.8];

/** `count` atoms at least `minDistance` apart in a ball of `extent` Å (`minDistance` 0: clashes and coincident atoms) */
function cluster(count: number, extent: number, minDistance: number, seed: number) {
  const next = rng(seed);
  const atoms: number[][] = [];
  let tries = 0;
  while (atoms.length < count && tries++ < 200_000) {
    const p = [0, 1, 2].map(() => (next() * 2 - 1) * extent);
    if (p[0] ** 2 + p[1] ** 2 + p[2] ** 2 > extent * extent) continue;
    if (atoms.some((a) => (a[0] - p[0]) ** 2 + (a[1] - p[1]) ** 2 + (a[2] - p[2]) ** 2 < minDistance ** 2)) continue;
    atoms.push([...p, VdW[Math.floor(next() * VdW.length)]]);
  }
  if (minDistance === 0) {
    // coincident pairs, of the same and of other radii, and an atom inside another
    for (let i = 0; i < 4; ++i) atoms.push([...atoms[i].slice(0, 3), i < 2 ? atoms[i][3] : 1.2]);
    atoms.push([atoms[4][0] + 0.2, atoms[4][1], atoms[4][2], 0.5]);
  }
  return atoms;
}

/** The heavy atoms of `data/examples/1cbs_updated.cif` (a protein, its ligand and waters), all of radius 1.7 Å */
function load1cbs() {
  const file = path.resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif');
  const lines = fs.readFileSync(file, 'utf8').split('\n');
  let i = lines.findIndex((l) => l.startsWith('_atom_site.'));
  const cols: string[] = [];
  while (lines[i].startsWith('_atom_site.')) cols.push(lines[i++].trim().slice(11));
  const [cx, cy, cz, ct] = ['Cartn_x', 'Cartn_y', 'Cartn_z', 'type_symbol'].map((c) => cols.indexOf(c));
  const atoms: number[][] = [];
  for (; i < lines.length; ++i) {
    const line = lines[i].trim();
    if (!line || line.startsWith('#') || line.startsWith('_') || line.startsWith('loop_')) break;
    const t = line.split(/\s+/);
    if (t[ct] !== 'H') atoms.push([+t[cx], +t[cy], +t[cz], 1.7]);
  }
  return atoms;
}

/** The CPU field and the GPU buffers of `atoms` on the CPU field's grid */
async function fields(
  compute: ComputeContext,
  atoms: number[][],
  probeRadius: number,
  resolution: number,
  options?: { bricks?: boolean; brickSlots?: number; key?: object },
) {
  const n = atoms.length;
  const x = Float32Array.from(atoms, (a) => a[0]);
  const y = Float32Array.from(atoms, (a) => a[1]);
  const z = Float32Array.from(atoms, (a) => a[2]);
  const radius = Float32Array.from(atoms, (a) => a[3] + probeRadius);
  const id = Int32Array.from({ length: n }, (_, i) => i);
  const maxRadius = Math.max(...atoms.map((a) => a[3]));
  const position = { indices: OrderedSet.ofBounds(0, n), x, y, z, id, radius };
  const boundary = getBoundary(position);
  const cpu = await calcMolecularSurface(RuntimeContext.Synchronous, position, boundary, maxRadius, boundary.box, {
    probeRadius,
    resolution,
  });

  const positions = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i) positions.set([x[i], y[i], z[i]], 3 * i);
  const t = cpu.transform;
  const grid = {
    min: Vec3.create(t[12], t[13], t[14]),
    dim: Vec3.clone(cpu.field.space.dimensions as Vec3),
    resolution,
  };
  const groups = Float32Array.from({ length: n }, (_, i) => i);
  // the dense field too: the reference
  await compute.prepareKernels([...MolecularSurfaceKernels, ...MolecularSurfaceDenseKernels]);
  // a key of its own (no needs of another test's atoms), unless given; a field short of brick slots runs again with
  // the count it recorded, as the visual extracts it again
  const key = options?.key ?? {};
  const run = () =>
    computeMolecularSurfaceField(
      compute,
      { count: n, positions, radii: radius, groups },
      grid,
      probeRadius,
      undefined,
      { ...options, key },
    );
  let gpu = await run();
  if (!gpu.ok) throw new Error(gpu.reason);
  let check = await gpu.check;
  // the first run's capacities (estimates, or a large probe's circle kernel) short: again with what it needed
  if (!check.complete && options?.brickSlots === undefined) {
    gpu = await run();
    if (!gpu.ok) throw new Error(gpu.reason);
    check = await gpu.check;
  }
  const read = async (b: { readAsync: () => Promise<ArrayBuffer> }) => new Uint32Array(await b.readAsync());
  return {
    cpu: cpu.field.data as Float32Array,
    cpuIds: cpu.idField.data as Float32Array,
    dim: grid.dim,
    min: grid.min,
    sas: await read(gpu.buffers.sas),
    dist: await read(gpu.buffers.dist),
    owner: await read(gpu.buffers.owner),
    arcCount: check.arcCount,
    pointCount: check.pointCount,
    maxNeighbours: check.maxNeighbours,
    maxHits: check.maxHits,
    complete: check.complete,
    gpu,
    bricks:
      gpu.bricks &&
      (await (async (b) => {
        // the counts, the table (a u32 a brick of the grid), the active list
        const meta = await read(b.meta);
        const bricks = b.brickDim[0] * b.brickDim[1] * b.brickDim[2];
        return {
          dim: b.brickDim,
          count: meta[0],
          marked: meta[1],
          complete: check.complete,
          table: meta.subarray(2, 2 + bricks),
          active: meta.subarray(2 + bricks),
        };
      })(gpu.bricks)),
  };
}

const f32 = new Float32Array(1);
const u32 = new Uint32Array(f32.buffer);
/** as `sasValue` in the kernels */
function sasValue(key: number) {
  const ordered = ~key >>> 0;
  u32[0] = ordered & 0x80000000 ? ordered & 0x7fffffff : ~ordered >>> 0;
  return f32[0];
}
/** as `distValue` in the kernels */
function distValue(key: number) {
  u32[0] = ~key >>> 0;
  return f32[0];
}

/**
 * The GPU field against the CPU one: inside the SAS the same cells, near the surface the same values (the CPU's
 * tensor has z fastest, the GPU's buffers x)
 */
function compare(f: Awaited<ReturnType<typeof fields>>, atoms: number[][], probeRadius: number, resolution: number) {
  // twins (the same centre and radius) tie: either owns the cell
  const sameAtom = (a: number, b: number) => a === b || atoms[a].every((v, k) => v === atoms[b][k]);
  let insideDiffers = 0,
    near = 0,
    missing = 0,
    worst = 0,
    sameOwner = 0,
    owned = 0,
    ownedOutside = 0;
  const [dx, dy, dz] = f.dim;
  for (let c = 0; c < f.cpu.length; ++c) {
    const zi = c % dz,
      yi = Math.floor(c / dz) % dy,
      xi = Math.floor(c / (dz * dy));
    const i = xi + yi * dx + zi * dx * dy;
    const cpuInside = f.cpu[c] > 0;
    const gpuInside = f.sas[i] !== 0 && sasValue(f.sas[i]) < 0;
    if (cpuInside !== gpuInside) {
      ++insideDiffers;
      continue;
    }
    // outside the SAS the owners of its distance where the level is within a cell (a probe below the resolution: the
    // SAS distance's owner pass), against the atom of the nearest SAS sphere (the CPU field keeps no id there)
    if (!cpuInside) {
      const sasD = f.sas[i] !== 0 ? sasValue(f.sas[i]) : Number.POSITIVE_INFINITY;
      if (sasD >= 0 && Math.abs(-sasD - probeRadius) <= 0.99 * resolution) {
        const x = f.min[0] + xi * resolution,
          y = f.min[1] + yi * resolution,
          z = f.min[2] + zi * resolution;
        let nearest = -1,
          best = Number.NEGATIVE_INFINITY;
        for (let k = 0; k < atoms.length; ++k) {
          const [ax, ay, az, r] = atoms[k];
          const v = r + probeRadius - Math.hypot(x - ax, y - ay, z - az);
          if (v > best) {
            best = v;
            nearest = k;
          }
        }
        ++owned;
        ++ownedOutside;
        if (f.owner[i] > 0 && sameAtom(f.owner[i] - 1, nearest)) ++sameOwner;
      }
      continue;
    }
    if (f.cpu[c] > probeRadius + 0.99 * resolution) continue;
    ++near;
    if (f.dist[i] === 0) {
      ++missing;
      continue;
    }
    worst = Math.max(worst, Math.abs(distValue(f.dist[i]) - f.cpu[c]));
    // owners where the marching cubes read groups: within a cell of the level (`ownerMatters` in the kernels)
    if (f.cpuIds[c] >= 0 && Math.abs(f.cpu[c] - probeRadius) <= 0.99 * resolution) {
      ++owned;
      if (f.owner[i] > 0 && sameAtom(f.owner[i] - 1, f.cpuIds[c])) ++sameOwner;
    }
  }
  return { insideDiffers, near, missing, worst, sameOwner: owned ? sameOwner / owned : 1, ownedOutside };
}

async function withCompute(fn: (compute: ComputeContext) => Promise<void>) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 }, { own: true });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    if (!isComputeMolecularSurfaceSupported(graphics.compute)) throw new Error('no molecular surface kernels');
    await fn(graphics.compute);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/** The GPU field the CPU's, near the surface to f32 */
async function expectCpuField(atoms: number[][], probeRadius: number, resolution: number) {
  await withCompute(async (compute) => {
    const f = await fields(compute, atoms, probeRadius, resolution);
    const c = compare(f, atoms, probeRadius, resolution);
    expect(f.arcCount).toBeGreaterThan(0);
    expect(f.pointCount).toBeGreaterThan(0);
    expect(c.insideDiffers).toBe(0);
    expect(c.near).toBeGreaterThan(1000);
    expect(c.missing).toBe(0);
    // f32 against f64
    expect(c.worst).toBeLessThan(1e-3);
    // the owners differ only at ties
    expect(c.sameOwner).toBeGreaterThan(0.98);
    if (probeRadius < resolution) expect(c.ownedOutside).toBeGreaterThan(0);
    expect(f.complete).toBe(true);
    // the large probe: an atom's neighbours beyond 128, a circle meets fewer (the circle kernel sized by those)
    if (probeRadius > 2) {
      expect(f.maxNeighbours).toBeGreaterThan(128);
      expect(f.maxHits).toBeLessThan(f.maxNeighbours);
    }
  });
}

/**
 * The kept bricks against the ideal ones (a cell whose distance, from the dense field, is in the window the marching
 * cubes read): none missed, few more, the table and the active list consistent; the bricked field's values the dense
 * one's at every kept cell
 */
async function expectBricks(atoms: number[][], probeRadius: number, resolution: number, maxRatio: number) {
  await withCompute(async (compute) => {
    const f = await fields(compute, atoms, probeRadius, resolution);
    const g = await fields(compute, atoms, probeRadius, resolution, { bricks: true });
    const b = g.bricks!;
    const [dx, dy, dz] = f.dim;
    const [bx, by, bz] = b.dim;
    expect([bx, by, bz]).toEqual([Math.ceil(dx / BrickSize), Math.ceil(dy / BrickSize), Math.ceil(dz / BrickSize)]);
    const lo = probeRadius - 2.001 * resolution,
      hi = probeRadius + 2.001 * resolution;
    const ideal = new Uint8Array(bx * by * bz);
    for (let z = 0; z < dz; ++z) {
      for (let y = 0; y < dy; ++y) {
        for (let x = 0; x < dx; ++x) {
          const i = x + y * dx + z * dx * dy;
          if (f.sas[i] === 0) continue;
          const s = sasValue(f.sas[i]);
          // outside the SAS its signed distance; inside, beyond the tube, no value (above the window)
          const d = s >= 0 ? -s : f.dist[i] !== 0 ? distValue(f.dist[i]) : Infinity;
          if (d < lo || d > hi) continue;
          const brick =
            Math.floor(x / BrickSize) + Math.floor(y / BrickSize) * bx + Math.floor(z / BrickSize) * bx * by;
          ideal[brick] = 1;
        }
      }
    }
    let idealCount = 0,
      kept = 0,
      missed = 0;
    const slots = new Set<number>();
    for (let i = 0; i < ideal.length; ++i) {
      idealCount += ideal[i];
      if (b.table[i] > 0) {
        ++kept;
        slots.add(b.table[i] - 1);
        expect(b.active[b.table[i] - 1]).toBe(i);
      } else if (ideal[i]) {
        ++missed;
      }
    }
    expect(b.complete).toBe(true);
    expect(missed).toBe(0);
    expect(kept).toBe(b.count);
    expect(b.marked).toBe(b.count);
    // the kept cells' values the dense field's; the owners but at ties
    let cellsCompared = 0,
      keysDiffer = 0,
      ownersDiffer = 0;
    // twins (the same centre and radius) tie: either owns the cell
    const sameOwner = (a: number, b: number) => a > 0 && b > 0 && atoms[a - 1].every((v, k) => v === atoms[b - 1][k]);
    // `ses-write`'s values, as `ses-brick-write` writes them
    const limit = probeRadius + 4 * resolution;
    const fieldValue = (d: typeof f, i: number) => {
      let v = -limit;
      if (d.sas[i] !== 0) {
        const s = sasValue(d.sas[i]);
        v = s < 0 ? (d.dist[i] !== 0 ? distValue(d.dist[i]) - probeRadius : limit) : -s - probeRadius;
      }
      return Math.max(-limit, Math.min(limit, v));
    };
    // the dense grid: the bricks' values where kept, the dense field's elsewhere (for the marching cubes)
    const dense = new Float32Array(dx * dy * dz);
    for (let i = 0; i < dense.length; ++i) dense[i] = fieldValue(f, i);
    for (let z = 0; z < dz; ++z) {
      for (let y = 0; y < dy; ++y) {
        for (let x = 0; x < dx; ++x) {
          const brick =
            Math.floor(x / BrickSize) + Math.floor(y / BrickSize) * bx + Math.floor(z / BrickSize) * bx * by;
          const t = b.table[brick];
          if (t === 0) continue;
          const local = (x % BrickSize) + (y % BrickSize) * BrickSize + (z % BrickSize) * BrickSize * BrickSize;
          const slot = (t - 1) * BrickSize ** 3 + local;
          const i = x + y * dx + z * dx * dy;
          ++cellsCompared;
          // the dense field's value (the same SAS distance; the same field but at a point found from either of two
          // coincident atoms: their intervals tie, the neighbour lists' order varies between runs, another triple
          // rounds otherwise); the group plus one, the atom's index here, so the owner
          if (g.sas[slot] !== f.sas[i] || Math.abs(asFloat(g.dist[slot]) - fieldValue(f, i)) > 1e-5) ++keysDiffer;
          if (g.owner[slot] !== f.owner[i] && !sameOwner(g.owner[slot], f.owner[i])) ++ownersDiffer;
          dense[i] = asFloat(g.dist[slot]);
        }
      }
    }
    expect(cellsCompared).toBeGreaterThan(0);
    expect(keysDiffer).toBe(0);
    expect(ownersDiffer / cellsCompared).toBeLessThan(0.01);
    expect(slots.size).toBe(kept);
    expect(Math.max(...slots)).toBe(kept - 1);
    expect(idealCount).toBeGreaterThan(0);
    expect(kept / idealCount).toBeLessThan(maxRatio);

    // the marching cubes on the bricks: the triangles of the dense grid of the same values (none reaching a brick not
    // kept), a group for every vertex
    const bricksInput: IsosurfaceInput = { kind: 'bricks', ...g.gpu.bricks! };
    const volume = compute.createBuffer(dense.byteLength, 'test dense field');
    volume.write(dense);
    const denseInput: IsosurfaceInput = { kind: 'buffer', volume, strides: Vec3.create(1, dx, dx * dy) };
    const extract = async (input: IsosurfaceInput) => {
      const r = await extractArenaIsosurface(compute, input, f.dim, 0, Mat4.identity(), false);
      const { count, missingPages } = await r.count;
      // all its pages got: else the readback reads pages it never had (an arena too small for it)
      expect(missingPages).toBe(0);
      const chunks = {
        table: r.surface.table,
        tableBase: r.surface.tableBase,
        vertices: () => r.surface.arena.vertices.ref.value,
        triangles: () => r.surface.arena.triangles.ref.value,
      };
      const read = await readArenaVertices(compute, chunks, count);
      destroyArenaAllocation(compute, r.surface);
      // the vertices drawn, by position (the order varies between runs)
      const keys: string[] = [];
      let ungrouped = 0;
      for (let v = 0; v < read.vertexCount; ++v) {
        keys.push([0, 1, 2].map((k) => read.vertices[v * 4 + k].toFixed(3)).join(','));
        if (read.groups[v * 4] + read.groups[v * 4 + 1] + read.groups[v * 4 + 2] === 0) ++ungrouped;
      }
      return { count, keys: keys.sort(), ungrouped };
    };
    const fromBricks = await extract(bricksInput);
    const fromDense = await extract(denseInput);
    volume.destroy();
    expect(fromBricks.count).toBeGreaterThan(0);
    expect(fromBricks.count).toBe(fromDense.count);
    expect(fromBricks.keys).toEqual(fromDense.keys);
    expect(fromBricks.ungrouped).toBe(0);
  });
}

const f32Bits = new Float32Array(1);
const u32Bits = new Uint32Array(f32Bits.buffer);
/** an f32 from its bits */
function asFloat(bits: number) {
  u32Bits[0] = bits;
  return f32Bits[0];
}

describe.skipIf(!WebGPU.module)('the molecular surface field on WebGPU', () => {
  // a protein: a circle met by a sliver (a sphere all but tangent to it) whose interval's ends round onto each other in
  // f32 lost its arc where the length wrapped to a full turn
  it('is the CPU field: 1cbs, resolution 0.5', { tags: ['medium'] }, async () => {
    await expectCpuField(load1cbs(), 1.4, 0.5);
  });

  for (const [name, atoms, probeRadius, resolution] of [
    ['a blob, resolution 0.5', cluster(220, 9, 1.3, 7), 1.4, 0.5],
    ['clashing and coincident atoms, resolution 0.5', cluster(40, 6, 0, 42), 1.4, 0.5],
    ['a large probe, resolution 0.6', cluster(160, 9, 1.3, 11), 3, 0.6],
    // the level within a cell of the SAS: its distance's owners matter outside it
    ['a probe below the resolution, resolution 0.5', cluster(120, 7, 1.3, 7), 0.4, 0.5],
  ] as const) {
    it(`is the CPU field: ${name}`, async () => {
      await expectCpuField(atoms as number[][], probeRadius, resolution);
    });
  }
});

describe.skipIf(!WebGPU.module)('the molecular surface band in bricks on WebGPU', () => {
  it('reports a circle of more gaps than the kernel holds, and refuses the GPU for it after', async () => {
    // two atoms 1.5 Å apart, 32 on a ring each meeting their circle in an interval of its own (probe 1.4 Å)
    const atoms: number[][] = [
      [0, 0, 0, 1.7],
      [0, 0, 1.5, 1.7],
    ];
    for (let i = 0; i < 32; ++i) {
      const t = (2 * Math.PI * i) / 32;
      atoms.push([6.097 * Math.cos(t), 6.097 * Math.sin(t), 0.75, 1.7]);
    }
    await withCompute(async (compute) => {
      const n = atoms.length;
      const positions = Float32Array.from(atoms.flatMap((a) => a.slice(0, 3)));
      const radii = Float32Array.from(atoms, (a) => a[3] + 1.4);
      const groups = Float32Array.from({ length: n }, (_, i) => i);
      const grid = { min: Vec3.create(-10, -10, -8), dim: Vec3.create(40, 40, 36), resolution: 0.5 };
      const key = {};
      await compute.prepareKernels(MolecularSurfaceKernels);
      const run = () =>
        computeMolecularSurfaceField(compute, { count: n, positions, radii, groups }, grid, 1.4, undefined, {
          key,
          bricks: true,
        });
      const first = await run();
      expect(first.ok).toBe(true);
      expect(first.ok && (await first.check).complete).toBe(false);
      const second = await run();
      expect(second.ok).toBe(false);
      expect(!second.ok && second.reason).toMatch(/exposed arcs/);
    });
  });

  it('reports a field short of brick slots, and keeps all with the count it recorded', async () => {
    const atoms = cluster(120, 7, 1.3, 7);
    await withCompute(async (compute) => {
      const key = {};
      const short = await fields(compute, atoms, 1.4, 0.5, { bricks: true, brickSlots: 4, key });
      expect(short.bricks!.complete).toBe(false);
      expect(short.bricks!.count).toBe(4);
      expect(short.bricks!.marked).toBeGreaterThan(4);
      // the next field of the key reserves what this one marked
      const next = await fields(compute, atoms, 1.4, 0.5, { bricks: true, key });
      expect(next.bricks!.complete).toBe(true);
      expect(next.bricks!.count).toBe(short.bricks!.marked);
    });
  });

  it('leaves no failed read unhandled where nobody waits for its check: alone and of a batch', async () => {
    const unhandled = vi.fn();
    process.on('unhandledRejection', unhandled);
    try {
      await withCompute(async (compute) => {
        const atoms = {
          count: 1,
          positions: Float32Array.of(0, 0, 0),
          radii: Float32Array.of(3.1),
          groups: Float32Array.of(0),
        };
        const grid = { min: Vec3.create(-4, -4, -4), dim: Vec3.create(16, 16, 16), resolution: 0.5 };
        await compute.prepareKernels(MolecularSurfaceKernels);
        const lost = () => Promise.reject<ArrayBuffer>(new Error('read lost'));

        const alone = computeMolecularSurfaceField(compute, atoms, grid, 1.4, undefined, {
          bricks: true,
          deferCheckRead: true,
        });
        if (!alone.ok) throw new Error(alone.reason);
        alone.checkRead!.provide(lost());

        const brickEnd = grid.dim.reduce((n, d) => n * Math.ceil(d / BrickSize), 1);
        const batch = computeMolecularSurfaceField(compute, atoms, grid, 1.4, undefined, {
          bricks: true,
          segments: [{ first: 0, count: 1, brickStart: 0, brickEnd }],
        });
        if (!batch.ok) throw new Error(batch.reason);
        batch.segments!.provide(0, lost());

        // unhandled rejections are reported once the microtasks ran, before the next task
        await new Promise((resolve) => setTimeout(resolve));
        expect(unhandled).not.toHaveBeenCalled();
        // who waits still gets it
        await expect(alone.check).rejects.toThrow('read lost');
        await expect(batch.check).rejects.toThrow('read lost');
        await expect(batch.segments!.checks[0]).rejects.toThrow('read lost');
      });
    } finally {
      process.off('unhandledRejection', unhandled);
    }
  });

  it('keeps the bricks the marching cubes read: 1cbs, resolution 0.5', { tags: ['medium'] }, async () => {
    await expectBricks(load1cbs(), 1.4, 0.5, 1.4);
  });

  // the bound on the bricks kept over those needed: about 1.2–1.6 measured; more for a large probe, whose concave
  // patches overlap (a point's cone holds cells another probe is nearer to, which no candidate's own region excludes)
  for (const [name, atoms, probeRadius, resolution, maxRatio] of [
    ['a blob, resolution 0.25', cluster(120, 7, 1.3, 7), 1.4, 0.25, 1.8],
    // 2h above the probe radius: the window reaches outside the SAS, where the faces' signed distance is the value
    ['a blob, resolution 1', cluster(220, 9, 1.3, 7), 1.4, 1, 1.4],
    ['clashing and coincident atoms, resolution 0.5', cluster(40, 6, 0, 42), 1.4, 0.5, 1.4],
    ['a large probe, resolution 0.6', cluster(160, 9, 1.3, 11), 3, 0.6, 2.4],
  ] as const) {
    it(`keeps the bricks the marching cubes read: ${name}`, async () => {
      await expectBricks(atoms as number[][], probeRadius, resolution, maxRatio);
    });
  }
});
