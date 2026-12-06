/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { hashFnv32a } from '@molstar/core/data/util/hash-functions';
import { RuntimeContext } from '@molstar/core/task';
import { Vec3 } from '../../linear-algebra/3d/vec3.js';
import { getBoundary } from '../boundary.js';
import { Box3D } from '../primitives/box3d.js';
import { calcMolecularSurface, type MolecularSurfaceCalculationProps } from '../molecular-surface.js';
import {
  computeMarchingCubes,
  getMarchingCubesInputParams,
  type MarchingCubesBuilder,
} from '../marching-cubes/algorithm.js';

/** Deterministic LCG in [0, 1). */
function rng(seed: number) {
  let s = seed >>> 0;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 4294967296;
  };
}

const VdW = [1.52, 1.55, 1.7, 1.8];

/**
 * A compact blob of `count` atoms (min distance 1.3 Å, inside a sphere of `extent` Å) with gaps in the
 * index set: every fourth slot holds a decoy atom outside `indices`, placed on top of a real one, so a
 * mix-up of ordinal and resolved indices changes the field.
 */
function blob(count: number, extent: number, seed: number, probeRadius: number) {
  const next = rng(seed);
  const pts: number[] = [];
  let tries = 0;
  while (pts.length / 3 < count && tries++ < 200000) {
    const x = (next() * 2 - 1) * extent,
      y = (next() * 2 - 1) * extent,
      z = (next() * 2 - 1) * extent;
    if (x * x + y * y + z * z > extent * extent) continue;
    let ok = true;
    for (let i = 0; i < pts.length; i += 3) {
      const dx = pts[i] - x,
        dy = pts[i + 1] - y,
        dz = pts[i + 2] - z;
      if (dx * dx + dy * dy + dz * dz < 1.3 * 1.3) {
        ok = false;
        break;
      }
    }
    if (ok) pts.push(x, y, z);
  }
  const n = pts.length / 3;
  const slots = n + Math.floor(n / 3) + 2;
  const x = new Float32Array(slots),
    y = new Float32Array(slots),
    z = new Float32Array(slots);
  const radius = new Float32Array(slots);
  const indices: number[] = [];
  let maxRadius = 0;
  for (let s = 1, a = 0; a < n; s++) {
    if (s % 4 === 0) {
      // decoy: big sphere on the previous real atom
      x[s] = x[s - 1];
      y[s] = y[s - 1];
      z[s] = z[s - 1];
      radius[s] = 5;
      continue;
    }
    x[s] = pts[3 * a];
    y[s] = pts[3 * a + 1];
    z[s] = pts[3 * a + 2];
    const r = VdW[Math.floor(next() * VdW.length)];
    if (r > maxRadius) maxRadius = r;
    radius[s] = r + probeRadius;
    indices.push(s);
    a++;
  }
  const id = new Int32Array(n);
  for (let i = 0; i < n; i++) id[i] = 1000 + 3 * i;
  const position = { indices: OrderedSet.ofSortedArray(indices), x, y, z, id, radius };
  return { position, boundary: getBoundary(position), maxRadius };
}

/**
 * Atoms that clash on purpose, over an `Interval` index set: random centres with no minimum distance,
 * coincident pairs (same and different radii), a small atom nested in a big one, and a pair close to
 * external tangency.
 */
function clashes(probeRadius: number) {
  const next = rng(42);
  const xs: number[] = [],
    ys: number[] = [],
    zs: number[] = [],
    rs: number[] = [];
  const add = (x: number, y: number, z: number, r: number) => {
    xs.push(x);
    ys.push(y);
    zs.push(z);
    rs.push(r);
  };
  for (let i = 0; i < 40; i++) {
    add((next() * 2 - 1) * 6, (next() * 2 - 1) * 6, (next() * 2 - 1) * 6, VdW[Math.floor(next() * VdW.length)]);
  }
  for (let i = 0; i < 5; i++) add(xs[i], ys[i], zs[i], i < 2 ? rs[i] : 1.2);
  add(xs[5] + 0.2, ys[5], zs[5], 0.5);
  add(8, 0, 0, 1.5);
  add(8 + 2 * (1.5 + probeRadius), 0, 0, 1.5);
  const n = xs.length;
  const radius = new Float32Array(n);
  let maxRadius = 0;
  for (let i = 0; i < n; i++) {
    if (rs[i] > maxRadius) maxRadius = rs[i];
    radius[i] = rs[i] + probeRadius;
  }
  const id = new Int32Array(n);
  for (let i = 0; i < n; i++) id[i] = Math.floor(next() * 100000);
  const position = {
    indices: OrderedSet.ofBounds(0, n),
    x: Float32Array.from(xs),
    y: Float32Array.from(ys),
    z: Float32Array.from(zs),
    id,
    radius,
  };
  return { position, boundary: getBoundary(position), maxRadius };
}

/** FNV-1a over the bytes (not the values) of a float array, so any bit change shows. */
function hash(a: Float32Array) {
  return hashFnv32a(new Uint8Array(a.buffer, a.byteOffset, a.byteLength))
    .toString(16)
    .padStart(8, '0');
}

type Case = {
  name: string;
  /** atoms of a blob, or the `clashes` input */
  atoms: number | 'clashes';
  props: MolecularSurfaceCalculationProps;
  /** overrides the max VdW radius (also sets the pad, the lookup cell and the update chunk) */
  maxRadius?: number;
  nullBox?: boolean;
  expected: { dim: number[]; field: string; idField: string; inside: number; ids: number };
};

// Pinned on the exact field (arcs and SAS intersection points from the circles' covered intervals): the field and the
// id field must stay bit-identical through rewrites that mean to keep it. `ngPoints > 0` (probeRadius < 2 * resolution)
// is the extended mode.
const Cases: Case[] = [
  {
    name: 'default, res 0.5',
    atoms: 220,
    props: { probeRadius: 1.4, resolution: 0.5 },
    expected: { dim: [56, 55, 55], field: '862fdc7c', idField: '10164891', inside: 44011, ids: 125 },
  },
  {
    name: 'extended, res 1.3',
    atoms: 220,
    props: { probeRadius: 1.4, resolution: 1.3 },
    expected: { dim: [23, 23, 23], field: 'a245ff88', idField: 'af994f91', inside: 2501, ids: 125 },
  },
  {
    name: 'extended, res 0.7, probe 1.2, null box',
    atoms: 220,
    props: { probeRadius: 1.2, resolution: 0.7 },
    nullBox: true,
    expected: { dim: [40, 40, 40], field: '7fa0b0ed', idField: 'a2badbba', inside: 15005, ids: 127 },
  },
  {
    name: 'probe 0, res 0.4',
    atoms: 120,
    props: { probeRadius: 0, resolution: 0.4 },
    expected: { dim: [63, 63, 61], field: '51cf30d3', idField: 'd1588451', inside: 28529, ids: 120 },
  },
  {
    name: 'large probe, res 0.6, max radius 3',
    atoms: 160,
    props: { probeRadius: 3, resolution: 0.6 },
    maxRadius: 3,
    expected: { dim: [56, 56, 55], field: '08e18513', idField: '41cb1218', inside: 38308, ids: 85 },
  },
  {
    name: 'extended, res 1.3, max radius 3.2',
    atoms: 220,
    props: { probeRadius: 1.4, resolution: 1.3 },
    maxRadius: 3.2,
    expected: { dim: [25, 25, 25], field: '1c8c431a', idField: '510e6ce3', inside: 2499, ids: 125 },
  },
  {
    name: 'clashes, res 0.5',
    atoms: 'clashes',
    props: { probeRadius: 1.4, resolution: 0.5 },
    expected: { dim: [61, 45, 46], field: '83ce1342', idField: '6622e23b', inside: 21158, ids: 44 },
  },
  {
    name: 'clashes, extended, res 1, probe 0.6',
    atoms: 'clashes',
    props: { probeRadius: 0.6, resolution: 1 },
    expected: { dim: [29, 22, 22], field: 'b9e7974b', idField: 'f97ccef1', inside: 1398, ids: 44 },
  },
  {
    name: 'two atoms',
    atoms: 2,
    props: { probeRadius: 1.4, resolution: 0.5 },
    expected: { dim: [23, 23, 23], field: 'cb5d6cf8', idField: '20fb81ab', inside: 1251, ids: 2 },
  },
  {
    name: 'one atom, extended',
    atoms: 1,
    props: { probeRadius: 1.4, resolution: 1 },
    expected: { dim: [11, 11, 11], field: '504fed0c', idField: '302f6478', inside: 100, ids: 1 },
  },
];

function input(c: Case) {
  if (c.atoms === 'clashes') return clashes(c.props.probeRadius);
  const extent = c.atoms <= 2 ? 1.2 : 9;
  const b = blob(c.atoms, extent, 7 + c.atoms, c.props.probeRadius);
  return { ...b, maxRadius: c.maxRadius ?? b.maxRadius };
}

async function compute(ctx: RuntimeContext, c: Case) {
  const { position, boundary, maxRadius } = input(c);
  const { field, idField } = await calcMolecularSurface(
    ctx,
    position,
    boundary,
    maxRadius,
    c.nullBox ? null : boundary.box,
    c.props,
  );
  const data = field.data as Float32Array,
    ids = idField.data as Float32Array;
  let inside = 0;
  for (let i = 0; i < data.length; i++) if (data[i] > 0) inside++;
  const seen = new Set<number>();
  for (let i = 0; i < ids.length; i++) if (ids[i] >= 0) seen.add(ids[i]);
  return {
    dim: Array.from(field.space.dimensions),
    field: hash(data),
    idField: hash(ids),
    inside,
    ids: seen.size,
  };
}

/** Yields on every check: concurrent calculations interleave between chunks and passes. */
function yieldingContext(): RuntimeContext {
  return {
    shouldUpdate: true,
    isSynchronous: false,
    update: () => new Promise<void>((resolve) => setTimeout(resolve, 0)),
  };
}

describe('calcMolecularSurface', () => {
  for (const c of Cases) {
    it(c.name, async () => {
      expect(await compute(RuntimeContext.Synchronous, c)).toEqual(c.expected);
    });
  }

  it('projects the circles without the Vec3 helpers', async () => {
    const normalize = vi.spyOn(Vec3, 'normalize');
    const cross = vi.spyOn(Vec3, 'cross');
    try {
      expect(await compute(RuntimeContext.Synchronous, Cases[0])).toEqual(Cases[0].expected);
      expect(normalize).not.toHaveBeenCalled();
      expect(cross).not.toHaveBeenCalled();
    } finally {
      normalize.mockRestore();
      cross.mockRestore();
    }
  });

  it('concurrent calculations with yields give the same fields', async () => {
    const results = await Promise.all(Cases.map((c) => compute(yieldingContext(), c)));
    expect(results).toEqual(Cases.map((c) => c.expected));
  });

  it("reuses a finished calculation's neighbour arrays", async () => {
    // a structure of many small units made its 17 arrays each (64 neighbours at least)
    const c = Cases.find((c) => c.name === 'two atoms')!;
    expect(await compute(RuntimeContext.Synchronous, c)).toEqual(c.expected);
    let made = 0;
    const counting = new Proxy(Float64Array, {
      construct(target, args, newTarget) {
        if (args[0] === 64) ++made;
        return Reflect.construct(target, args, newTarget);
      },
    });
    vi.stubGlobal('Float64Array', counting);
    try {
      expect(await compute(RuntimeContext.Synchronous, c)).toEqual(c.expected);
    } finally {
      vi.unstubAllGlobals();
    }
    expect(made).toBe(0);
  });

  it("a unit deep in its model's atoms gives the field of the same atoms at its start", async () => {
    // the circle pass's marks per atom are of the unit's span of indices, not of the model's up to its last
    const c = Cases[0];
    const { position, boundary, maxRadius } = input(c);
    const shift = 100_000;
    const at = (a: Float32Array) => {
      const s = new Float32Array(shift + a.length);
      s.set(a, shift);
      return s;
    };
    const shifted = {
      indices: OrderedSet.ofSortedArray(OrderedSet.toArray(position.indices).map((i) => i + shift)),
      x: at(position.x as Float32Array),
      y: at(position.y as Float32Array),
      z: at(position.z as Float32Array),
      // by ordinal: unshifted
      id: position.id,
      radius: at(position.radius as Float32Array),
    };
    const ctx = RuntimeContext.Synchronous;
    const a = await calcMolecularSurface(ctx, position, boundary, maxRadius, boundary.box, c.props);
    const b = await calcMolecularSurface(ctx, shifted, boundary, maxRadius, boundary.box, c.props);
    expect(hash(b.field.data as Float32Array)).toBe(c.expected.field);
    expect(hash(b.idField.data as Float32Array)).toBe(hash(a.idField.data as Float32Array));
  });
});

/** Plain arrays of the marching cubes' output */
function arraysBuilder(): MarchingCubesBuilder<{
  vertices: number[];
  normals: number[];
  groups: number[];
  triangles: number[];
}> {
  const vertices: number[] = [];
  const normals: number[] = [];
  const groups: number[] = [];
  const triangles: number[] = [];
  return {
    addVertex: (x, y, z) => vertices.push(x, y, z) / 3 - 1,
    addNormal: (x, y, z) => {
      normals.push(x, y, z);
    },
    addGroup: (g) => {
      groups.push(g);
    },
    addTriangle: (vertList, a, b, c) => {
      triangles.push(vertList[a], vertList[b], vertList[c]);
    },
    get: () => ({ vertices, normals, groups, triangles }),
  };
}

describe('calcMolecularSurface bricks', () => {
  // the pinned cases: the extended mode (2h > r_p: the window outside the SAS), probe 0, a large probe, clashes
  for (const c of Cases) {
    it(`${c.name}: every brick the marching cubes read kept, the same values there, the same surface`, async () => {
      const { position, boundary, maxRadius } = input(c);
      const box = c.nullBox ? null : boundary.box;
      const ctx = RuntimeContext.Synchronous;
      const dense = await calcMolecularSurface(ctx, position, boundary, maxRadius, box, c.props);
      const banded = await calcMolecularSurface(ctx, position, boundary, maxRadius, box, c.props, { bricks: true });
      expect(dense.bricks).toBeUndefined();
      const bricks = banded.bricks!;
      const { probeRadius, resolution } = c.props;
      const [dx, dy, dz] = dense.field.space.dimensions;
      expect(Array.from(bricks.dim)).toEqual([dx, dy, dz].map((d) => Math.ceil(d / 8)));
      // the window the marching cubes read: the corners of crossed edges and their central differences
      const lo = probeRadius - 2 * resolution,
        hi = probeRadius + 2 * resolution;
      const get = dense.field.space.get,
        getBanded = banded.field.space.get;
      let missed = 0,
        differ = 0,
        kept = 0;
      for (let x = 0; x < dx; ++x) {
        for (let y = 0; y < dy; ++y) {
          for (let z = 0; z < dz; ++z) {
            const v = get(dense.field.data, x, y, z);
            const b = (x >> 3) + (y >> 3) * bricks.dim[0] + (z >> 3) * bricks.dim[0] * bricks.dim[1];
            if (bricks.table[b] < 0) {
              if (v >= lo && v <= hi) ++missed;
              continue;
            }
            ++kept;
            if (getBanded(banded.field.data, x, y, z) !== v) ++differ;
            if (getBanded(banded.idField.data, x, y, z) !== get(dense.idField.data, x, y, z)) ++differ;
          }
        }
      }
      expect(missed).toBe(0);
      expect(differ).toBe(0);
      // a band, not the box, where the grid is several bricks a side
      if (Math.min(dx, dy, dz) >= 40) expect(kept).toBeLessThan(0.75 * dx * dy * dz);
      expect(banded.field.data.length).toBe(bricks.count * 512);

      const surface = (d: typeof dense) =>
        computeMarchingCubes(
          ctx,
          arraysBuilder(),
          getMarchingCubesInputParams({
            isoLevel: probeRadius,
            scalarField: d.field,
            idField: d.idField,
            bricks: d.bricks,
          }),
        );
      const a = await surface(dense);
      expect(a.triangles.length).toBeGreaterThan(0);
      expect(await surface(banded)).toEqual(a);
    });
  }

  it("the marching cubes read a kept brick's cells directly, the rest through the space's get", async () => {
    // a call per value boxed it where not inlined: a structure of many small surfaces allocated gigabytes
    const c = Cases[0];
    const { position, boundary, maxRadius } = input(c);
    const ctx = RuntimeContext.Synchronous;
    const banded = await calcMolecularSurface(ctx, position, boundary, maxRadius, boundary.box, c.props, {
      bricks: true,
    });
    const { table, dim } = banded.bricks!;
    let calls = 0,
      keptCalls = 0;
    const counted = (t: typeof banded.field): typeof banded.field => {
      const get = t.space.get;
      const counting: typeof get = (data, x, y, z) => {
        ++calls;
        if (table[(x >> 3) + (y >> 3) * dim[0] + (z >> 3) * dim[0] * dim[1]] >= 0) ++keptCalls;
        return get(data, x, y, z);
      };
      return { ...t, space: { ...t.space, get: counting } };
    };
    const params = (field: typeof banded.field, idField: typeof banded.idField) =>
      getMarchingCubesInputParams({
        isoLevel: c.props.probeRadius,
        scalarField: field,
        idField,
        bricks: banded.bricks,
      });
    const plain = await computeMarchingCubes(ctx, arraysBuilder(), params(banded.field, banded.idField));
    const read = await computeMarchingCubes(
      ctx,
      arraysBuilder(),
      params(counted(banded.field), counted(banded.idField)),
    );
    expect(read).toEqual(plain);
    expect(plain.triangles.length).toBeGreaterThan(0);
    expect(keptCalls).toBe(0);
  });
});

/** `n`³ atoms on a lattice with `spacing` Å, ids = ordinals; with a spacing above 2 · (r + probe) no torus is made */
function lattice(n: number, spacing: number, r: number, probeRadius: number) {
  const count = n * n * n;
  const x = new Float32Array(count),
    y = new Float32Array(count),
    z = new Float32Array(count);
  for (let i = 0; i < count; i++) {
    x[i] = (i % n) * spacing;
    y[i] = (Math.floor(i / n) % n) * spacing;
    z[i] = Math.floor(i / (n * n)) * spacing;
  }
  const radius = new Float32Array(count).fill(r + probeRadius);
  const id = new Int32Array(count);
  for (let i = 0; i < count; i++) id[i] = i;
  const position = { indices: OrderedSet.ofBounds(0, count), x, y, z, id, radius };
  return { position, boundary: getBoundary(position), count };
}

/** Counts the progress updates by message; asks for one at every check */
function countingContext(counts: Map<string, number>): RuntimeContext {
  return {
    shouldUpdate: true,
    isSynchronous: false,
    update: async (p) => {
      const message = typeof p === 'string' ? p : (p?.message ?? '');
      counts.set(message, (counts.get(message) ?? 0) + 1);
    },
  };
}

describe('calcMolecularSurface progress', () => {
  it('yields within a pass for small radii (perf-audit-2 02/B2)', async () => {
    // 15,625 atoms of radius 0.3: 797 atoms of work per chunk at resolution 1 (1e5 / r⁹ gave billions)
    const { position, boundary } = lattice(25, 4, 0.3, 1.4);
    const props = { probeRadius: 1.4, resolution: 1 };
    const counts = new Map<string, number>();
    await calcMolecularSurface(countingContext(counts), position, boundary, 0.3, boundary.box, props);
    expect(counts.get('projecting points')).toBe(20);
  });

  it('counts the per-atom fixed cost at coarse resolution (perf-audit-3 02/B6)', async () => {
    // 8,000 atoms of radius 1.7 with tori at resolution 8: 903 atoms per chunk in both passes (voxels alone: 93.5k,
    // one synchronous chunk of seconds on a 186k-atom structure surface)
    const { position, boundary } = lattice(20, 4, 1.7, 1.4);
    const props = { probeRadius: 1.4, resolution: 8 };
    const counts = new Map<string, number>();
    await calcMolecularSurface(countingContext(counts), position, boundary, 1.7, boundary.box, props);
    expect(counts.get('projecting points')).toBe(9);
    expect(counts.get('finding circles')).toBe(9);
  });
});

/** Atoms `[x, y, z, r]` on a grid with a cell at the origin: the box `±extent` (multiples of `resolution`) */
async function field(atoms: number[][], probeRadius: number, resolution: number, extent: number) {
  const n = atoms.length;
  const x = new Float32Array(n),
    y = new Float32Array(n),
    z = new Float32Array(n),
    radius = new Float32Array(n);
  let maxRadius = 0;
  for (let i = 0; i < n; i++) {
    const [ax, ay, az, r] = atoms[i];
    x[i] = ax;
    y[i] = ay;
    z[i] = az;
    radius[i] = r + probeRadius;
    if (r > maxRadius) maxRadius = r;
  }
  const id = Int32Array.from({ length: n }, (_, i) => i);
  const position = { indices: OrderedSet.ofBounds(0, n), x, y, z, id, radius };
  const box = Box3D.create(Vec3.create(-extent, -extent, -extent), Vec3.create(extent, extent, extent));
  const result = await calcMolecularSurface(
    RuntimeContext.Synchronous,
    position,
    getBoundary(position),
    maxRadius,
    box,
    {
      probeRadius,
      resolution,
    },
  );
  const { field: f, transform } = result;
  const [dx, dy, dz] = f.space.dimensions;
  const data = f.data as Float32Array;
  const min = [transform[12], transform[13], transform[14]];
  /** each voxel inside the SAS: its position and value */
  const each = (cb: (px: number, py: number, pz: number, v: number) => void) => {
    for (let i = 0; i < dx; i++) {
      for (let j = 0; j < dy; j++) {
        for (let k = 0; k < dz; k++) {
          const v = f.space.get(data, i, j, k);
          if (v > 0) cb(min[0] + i * resolution, min[1] + j * resolution, min[2] + k * resolution, v);
        }
      }
    }
  };
  return { data, each };
}

/** The distance to the SAS of two atoms of SAS radius `R` at `(±half, 0, 0)` (Quan & Stamm thm 4.1, 4.2), from inside */
function twoAtomDistance(px: number, py: number, pz: number, R: number, half: number) {
  const rc = Math.sqrt(R * R - half * half);
  const h = Math.abs(px);
  const rho = Math.sqrt(py * py + pz * pz);
  // the double cone over the circle: the triangle (centre, other centre, circle point) in the point's half plane
  if (rho <= rc * (1 - h / half)) return Math.sqrt(h * h + (rho - rc) * (rho - rc));
  return R - Math.sqrt((h - half) * (h - half) + rho * rho);
}

describe('calcMolecularSurface exact distance', () => {
  const probe = 1.4;
  const res = 0.25;

  it('one atom: the distance to its sphere (exact within the tube, inside beyond it)', async () => {
    const { each } = await field([[0, 0, 0, 1.5]], probe, res, 1);
    const tube = probe + 2 * res;
    let count = 0;
    each((x, y, z, v) => {
      const d = 2.9 - Math.sqrt(x * x + y * y + z * z);
      if (d > tube * 1.001) expect(v).toBeGreaterThan(tube);
      else expect(v).toBeCloseTo(d, 5);
      ++count;
    });
    expect(count).toBeGreaterThan(1000);
  });

  for (const [name, half] of [
    ['two atoms: a torus', 1.5],
    ['two atoms: a torus with cusps (circle radius below the probe)', 2.7],
  ] as const) {
    it(name, async () => {
      const R = 1.5 + probe;
      const { each } = await field(
        [
          [-half, 0, 0, 1.5],
          [half, 0, 0, 1.5],
        ],
        probe,
        res,
        3,
      );
      let near = 0;
      each((x, y, z, v) => {
        const d = twoAtomDistance(x, y, z, R, half);
        // exact where the iso level's neighbours read it
        if (d > probe + 0.9 * res) return;
        expect(Math.abs(v - d)).toBeLessThan(1e-5);
        ++near;
      });
      expect(near).toBeGreaterThan(1000);
    });
  }

  it('three atoms: the distance to their SAS intersection point on the axis', async () => {
    // an equilateral triangle of side 4 around the origin; the SAS intersection points at (0, 0, ±H)
    const s = 4,
      R = 1.5 + probe;
    const c = s / Math.sqrt(3);
    const H = Math.sqrt(R * R - c * c);
    const atoms = [0, 1, 2].map((i) => {
      const t = (i * 2 * Math.PI) / 3;
      return [c * Math.cos(t), c * Math.sin(t), 0, 1.5];
    });
    const { each } = await field(atoms, probe, res, 3);
    let onAxis = 0;
    // on the axis inside the tetrahedron (centres, point) the point is the nearest (Quan & Stamm cor. 4.1)
    each((x, y, z, v) => {
      if (x !== 0 || y !== 0 || z < 0 || z >= H) return;
      expect(v).toBeCloseTo(H - z, 5);
      ++onAxis;
    });
    expect(onAxis).toBeGreaterThan(5);
  });

  it('a buried atom leaves the field as it was', async () => {
    const one = await field([[0, 0, 0, 1.5]], probe, res, 1);
    const two = await field(
      [
        [0, 0, 0, 1.5],
        [0.3, 0, 0, 0.5],
      ],
      probe,
      res,
      1,
    );
    expect(hash(two.data)).toBe(hash(one.data));
  });

  it('a cluster: never above, and close to, the distance to sampled SAS points', async () => {
    const next = rng(5);
    const atoms: number[][] = [];
    for (let i = 0; i < 9; i++) {
      atoms.push([(next() * 2 - 1) * 2.5, (next() * 2 - 1) * 2.5, (next() * 2 - 1) * 2.5, VdW[i % VdW.length]]);
    }
    // the exposed points of a Fibonacci sampling of each SAS sphere (about 0.1 Å apart)
    const pts: number[] = [];
    const count = 4000;
    for (const [ax, ay, az, r] of atoms) {
      const R = r + probe;
      for (let k = 0; k < count; k++) {
        const zz = 1 - (2 * (k + 0.5)) / count;
        const rr = Math.sqrt(1 - zz * zz);
        const t = k * Math.PI * (3 - Math.sqrt(5));
        const px = ax + R * rr * Math.cos(t),
          py = ay + R * rr * Math.sin(t),
          pz = az + R * zz;
        let exposed = true;
        for (const [bx, by, bz, br] of atoms) {
          const d2 = (px - bx) ** 2 + (py - by) ** 2 + (pz - bz) ** 2;
          if (d2 < (br + probe) ** 2 - 1e-9) {
            exposed = false;
            break;
          }
        }
        if (exposed) pts.push(px, py, pz);
      }
    }
    const coarse = 0.5;
    const { each } = await field(atoms, probe, coarse, 3);
    let near = 0,
      worst = 0;
    each((x, y, z, v) => {
      let best = Infinity;
      for (let i = 0; i < pts.length; i += 3) {
        const d2 = (x - pts[i]) ** 2 + (y - pts[i + 1]) ** 2 + (z - pts[i + 2]) ** 2;
        if (d2 < best) best = d2;
      }
      const ref = Math.sqrt(best);
      if (ref > probe + 0.9 * coarse) return;
      // every sample is on the SAS: the exact distance is never above one
      expect(v).toBeLessThanOrEqual(ref + 1e-4);
      worst = Math.max(worst, ref - v);
      ++near;
    });
    expect(near).toBeGreaterThan(500);
    // and the samples get within their spacing of the nearest point
    expect(worst).toBeLessThan(0.12);
  });
});
