/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { computeGaussianDensity } from '@molstar/core/math/geometry/gaussian-density';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { computeMarchingCubesMesh } from '../../../../geo/util/marching-cubes/algorithm.js';
import { Mesh } from '../../../../geo/geometry/mesh/mesh.js';
import {
  getMeshNormalSide,
  getMovedPositions,
  getSurfaceLevelOffset,
  measureSurfaceLevelOffset,
  SurfaceLevelError,
} from '../../../structure/visual/util/surface-levels.js';
import {
  capSurfaceLevels,
  createTargetOctahedron,
  getAtomSurface,
  fitSurfaceLevels,
  getAtomSurfaceFit,
  FarOctahedronPixels,
  getTargetFarStart,
  getMeshVolume,
  getSurfaceMaxGrid,
  isMeshClosed,
  setTargetSurfaceLevels,
} from '../target/surface-levels.js';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { PrincipalAxes } from '@molstar/core/math/linear-algebra/matrix/principal-axes';
import {
  getFill,
  getSurfacePointsFill,
  getSurfacePointsReach,
  measureSurfacePoints,
  measureSurfacePointSample,
  type SurfacePoints,
} from '../target/surface-points.js';

/** 3,000 points in a ball of 16 Å, a hash's */
function createBall() {
  const p: number[] = [];
  let seed = 1;
  const next = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  while (p.length < 9000) {
    const [x, y, z] = [(next() * 2 - 1) * 16, (next() * 2 - 1) * 16, (next() * 2 - 1) * 16];
    if (x * x + y * y + z * z < 256) p.push(x, y, z);
  }
  return p;
}

const toPoints = (p: ArrayLike<number>): SurfacePoints => ({
  count: p.length / 3,
  position: (i, out) => Vec3.set(out, p[i * 3], p[i * 3 + 1], p[i * 3 + 2]),
  radius: () => 1.7,
});

const getSurface = (kind: 'gaussian' | 'molecular', offset = 0, scale = 1) => ({ kind, radius: { scale, offset } });
const Gaussian = getSurface('gaussian');
/** a chain of beads 3.8 Å apart, wound wide */
const createChain = () =>
  Array.from({ length: 200 }, (_, i) => [i * 3, 8 * Math.cos(i * 0.293), 8 * Math.sin(i * 0.293)]).flat();

describe('getAtomSurfaceFit', () => {
  it('takes a compact target at the grids its box holds as it is', () => {
    const ball = createBall();
    // as dense as a protein: 1 about a point, half at the side
    const protein = ball.slice(0, 900 * 3);
    for (const p of [ball, protein]) {
      for (const fill of getSurfacePointsFill(toPoints(p), [4, 8])) expect(getFill(fill)).toBeGreaterThan(0.4);
      const fit = getAtomSurfaceFit(toPoints(p), 8, Gaussian);
      expect(fit.maxGrid).toBe(8);
      expect([1, 2, 4, 8].map(fit.getOffset)).toEqual([0, 0, 0, 0]);
    }
  });

  it("offsets a chain's radii by what a grid needs to hold it, more at a coarser one, none at 2 Å", () => {
    const points = toPoints(createChain());
    for (const kind of ['gaussian', 'molecular'] as const) {
      const fit = getAtomSurfaceFit(points, 32, getSurface(kind));
      expect(fit.maxGrid).toBeGreaterThanOrEqual(8);
      expect(fit.getOffset(1)).toBe(0);
      expect(fit.getOffset(2)).toBe(0);
      expect(fit.getOffset(4)).toBeGreaterThan(0);
      expect(fit.getOffset(8)).toBeGreaterThan(fit.getOffset(4));
      for (const grid of [4, 8, 16, 32]) expect(fit.getOffset(grid)).toBeLessThanOrEqual(grid / 4);
    }
    // a molecular surface thins more
    const offset = (kind: 'gaussian' | 'molecular') => getAtomSurfaceFit(points, 32, getSurface(kind)).getOffset(8);
    expect(offset('molecular')).toBeGreaterThan(offset('gaussian'));
  });

  it("offsets less the larger the atoms' radii and the surface's own offset", () => {
    const points = { ...toPoints(createChain()), of: {} };
    const offset = (surface: Parameters<typeof getAtomSurfaceFit>[2]) =>
      getAtomSurfaceFit(points, 32, surface).getOffset(8);
    const none = offset(Gaussian);
    expect(offset(getSurface('gaussian', 1))).toBeCloseTo(none - 1, 1);
    expect(offset(getSurface('gaussian', 0, 1.5))).toBeCloseTo(none - 0.85, 0);
    expect(offset(getSurface('gaussian', 2.3))).toBe(0);
    const theme = { size: { granularity: 'uniform', size: () => 3, props: {} } } as any;
    expect(offset(getAtomSurface('gaussian', theme, { radiusOffset: 1 }))).toBe(0);
    expect(getAtomSurface('molecular', theme, { radiusOffset: 1 }).radius).toMatchObject({ uniform: 3, offset: 0 });
  });

  it('holds atoms far apart at fine grids alone: no offset makes one of them many times its size', () => {
    const fit = getAtomSurfaceFit(toPoints([0, 0, 0]), 32, Gaussian);
    expect(fit.maxGrid).toBe(4);
    expect(fit.getOffset(4)).toBeCloseTo(1, 6);
    expect(getAtomSurfaceFit(toPoints([]), 16, Gaussian).maxGrid).toBe(2);
    // never finer than its box says
    expect(getAtomSurfaceFit(toPoints(createChain()), 1.5, Gaussian).maxGrid).toBe(1.5);
  });

  it('gives the levels of a target the offsets of their grids, the same levels where it needs none', () => {
    const levels = [2, 4, 8, 16].map((resolution) => ({ resolution }));
    const getOffset = (grid: number) => (grid === 4 ? 0.2 : grid === 8 ? 1.4 : 0);
    expect(fitSurfaceLevels(levels, { maxGrid: 100, getOffset: () => 0 })).toBe(levels);
    expect(fitSurfaceLevels(levels, { maxGrid: 10, getOffset })).toEqual([
      { resolution: 2 },
      { resolution: 4, lodRadiusOffset: 0.2 },
      { resolution: 8, lodRadiusOffset: 1.4 },
      { resolution: 8, lodRadiusOffset: 1.4 },
    ]);
  });

  it('offsets no level at or finer than the finest made: drawn near as asked for', () => {
    const levels = [2, 4, 8].map((resolution) => ({ resolution, lodFinest: 4 }));
    const getOffset = (grid: number) => (grid === 4 ? 0.2 : grid === 8 ? 1.4 : 0);
    expect(fitSurfaceLevels(levels, { maxGrid: 100, getOffset }).map((l) => l.lodRadiusOffset)).toEqual([
      undefined,
      undefined,
      1.4,
    ]);
  });

  it("bounds a target's mesh by its coarser levels as drawn, made with their offset", async () => {
    const p = createChain();
    const fit = getAtomSurfaceFit(toPoints(p), 32, Gaussian);
    expect(fit.getOffset(8)).toBeGreaterThan(0.5);
    const mesh = await createSurface(p, 1);
    const finest = mesh.boundingSphere.radius;
    const build = (grid: number) => createSurface(p, grid, fit.getOffset(grid));
    await setTargetSurfaceLevels(mesh, 1, 2, [2, 4, 8], build, fit.maxGrid);
    const { center, radius } = mesh.boundingSphere;
    // every level's vertices as drawn: moved along their normals by its offset
    const v = mesh.vertexBuffer.ref.value;
    const n = mesh.normalBuffer.ref.value;
    const ix = mesh.indexBuffer.ref.value;
    let reach = 0;
    for (const [, , count, , , first = 0, , offset = 0] of mesh.lodLevels.ref.value) {
      for (let k = first; k < first + count; ++k) {
        const i = ix[k] * 3;
        const f = offset / (Math.hypot(n[i], n[i + 1], n[i + 2]) || 1);
        const d = [0, 1, 2].map((c) => v[i + c] + n[i + c] * f - center[c]);
        reach = Math.max(reach, Math.hypot(d[0], d[1], d[2]));
      }
    }
    expect(reach).toBeLessThanOrEqual(radius + 1e-3);
    // its coarser levels reach past the finest's
    expect(radius).toBeGreaterThan(finest + 0.5);
  });

  it('keeps as much of a chain in sight at a coarse grid as at a fine one', async () => {
    const p = createChain();
    const fit = getAtomSurfaceFit(toPoints(p), 32, Gaussian);
    const area = async (grid: number, offset: number) => {
      const mesh = await createSurface(p, grid, offset);
      return mesh.triangleCount === 0 ? 0 : getProjectedArea(mesh, 0, mesh.triangleCount * 3);
    };
    const fine = await area(1, 0);
    for (const grid of [4, 8]) {
      expect(await area(grid, 0)).toBeLessThan(0.6 * fine);
      const own = await area(grid, fit.getOffset(grid));
      expect(own).toBeGreaterThan(0.6 * fine);
      expect(own).toBeLessThan(2 * fine);
    }
  });

  it('finds the neighbors of a large compact target, few of its points looked at', () => {
    // a lattice as dense as a protein's atoms (2.8 Å apart), a million of them, in an order without neighbors
    const n = 1_000_000;
    const points: SurfacePoints = {
      count: n,
      position: (i, out) => {
        const j = (i * 7919) % n;
        return Vec3.set(out, (j % 100) * 2.8, (Math.floor(j / 100) % 100) * 2.8, Math.floor(j / 10000) * 2.8);
      },
      radius: () => 1.7,
    };
    for (const kind of ['gaussian', 'molecular'] as const) {
      const fit = getAtomSurfaceFit(points, 32, getSurface(kind));
      expect(fit.maxGrid).toBeGreaterThanOrEqual(32);
      expect(fit.getOffset(8)).toBeLessThanOrEqual(0.2);
    }
  });
});

/** the Gaussian surface of `p` (an atom's radius 1.7 Å) at `grid` on the CPU */
async function createSurface(p: number[], grid: number, radiusOffset = 0) {
  const n = p.length / 3;
  const [x, y, z] = [0, 1, 2].map((k) => Float32Array.from({ length: n }, (_, i) => p[i * 3 + k]));
  const box = Box3D.fromPositionArray(Box3D(), new Float32Array(p), n);
  const position = { indices: OrderedSet.ofBounds(0, n), x, y, z };
  const density = await computeGaussianDensity(position, box, () => 1.7, {
    resolution: grid,
    radiusOffset,
    smoothness: 1.5,
  }).run();
  const isoLevel = Math.exp(-1.5) / density.radiusFactor;
  const mesh = await computeMarchingCubesMesh({ isoLevel, scalarField: density.field, idField: density.idField }).run();
  Mesh.transform(mesh, density.transform);
  return mesh;
}

/**
 * the area (Å²) a mesh's triangles `first` to `first + count` (indices) cover seen along z, in cells of 0.25 Å, its
 * vertices at `v` (drawn: `getMovedPositions`)
 */
function getProjectedArea(
  mesh: Mesh,
  first = 0,
  count = mesh.triangleCount * 3,
  v: ArrayLike<number> = mesh.vertexBuffer.ref.value,
) {
  const ix = mesh.indexBuffer.ref.value;
  const cell = 0.25;
  const covered = new Set<number>();
  for (let i = first; i < first + count; i += 3) {
    const [a, b, c] = [ix[i] * 3, ix[i + 1] * 3, ix[i + 2] * 3];
    const xs = [v[a], v[b], v[c]];
    const ys = [v[a + 1], v[b + 1], v[c + 1]];
    const d = (xs[1] - xs[0]) * (ys[2] - ys[0]) - (xs[2] - xs[0]) * (ys[1] - ys[0]);
    if (d === 0) continue;
    for (let gx = Math.floor(Math.min(...xs) / cell); gx <= Math.ceil(Math.max(...xs) / cell); ++gx) {
      for (let gy = Math.floor(Math.min(...ys) / cell); gy <= Math.ceil(Math.max(...ys) / cell); ++gy) {
        const [px, py] = [(gx + 0.5) * cell, (gy + 0.5) * cell];
        const s = ((xs[1] - px) * (ys[2] - py) - (xs[2] - px) * (ys[1] - py)) / d;
        const t = ((xs[2] - px) * (ys[0] - py) - (xs[0] - px) * (ys[2] - py)) / d;
        if (s >= 0 && t >= 0 && s + t <= 1) covered.add(gx * 100_003 + gy);
      }
    }
  }
  return covered.size * cell * cell;
}

describe("a target surface's coarser levels", () => {
  it("are drawn offset along their normals to the finest's volume, their projected area within 5 % of the finest's", async () => {
    const ball = createBall();
    const finest = await createSurface(ball, 1);
    const own = getMeshVolume(finest);
    const area = getProjectedArea(finest);
    const level = await createSurface(ball, 4);
    // a coarser grid's Gaussian surface larger (its falloff cut by chords)
    expect(getProjectedArea(level) / area).toBeGreaterThan(1.05);
    const offset = measureSurfaceLevelOffset(level, own.volume);
    expect(offset).toBeLessThan(0);
    // as the vertex stage draws it: along its own normals
    const drawn = getMovedPositions(level, offset * getMeshNormalSide(level));
    expect(getMeshVolume(level, drawn).volume / own.volume).toBeCloseTo(1, 2);
    expect(Math.abs(getProjectedArea(level, 0, level.triangleCount * 3, drawn) / area - 1)).toBeLessThan(0.05);
  });

  it("are offset where drawn, each level's range of the mesh as made and within 5 % of the finest's projected area", async () => {
    const ball = createBall();
    const mesh = await createSurface(ball, 1);
    const area = getProjectedArea(mesh);
    const made = new Map<number, Mesh>();
    await setTargetSurfaceLevels(mesh, 1, 2, [2, 4], async (grid) => {
      made.set(grid, await createSurface(ball, grid));
      return createSurface(ball, grid);
    });
    const levels = mesh.lodLevels.ref.value;
    expect(levels.length).toBe(3);
    const v = mesh.vertexBuffer.ref.value;
    const ix = mesh.indexBuffer.ref.value;
    for (const [j, grid] of [
      [1, 2],
      [2, 4],
    ]) {
      const [first, count, offset] = [levels[j][5]!, levels[j][2], levels[j][7] ?? 0];
      expect(offset, `level ${j}`).not.toBe(0);
      // its vertices as made: the offset the vertex stage's
      const own = made.get(grid)!.vertexBuffer.ref.value;
      const base = Math.min(...Array.from(ix.subarray(first, first + count)));
      expect(Array.from(v.subarray(base * 3, base * 3 + own.length))).toEqual(Array.from(own));
      const drawn = getMovedPositions(mesh, offset);
      expect(Math.abs(getProjectedArea(mesh, first, count, drawn) / area - 1), `level ${j}`).toBeLessThan(0.05);
    }
  });
});

describe("a target surface's coarsest grid", () => {
  it('is its thinnest half extent out by the radius, whatever way it lies', () => {
    // a slab of 20 by 12 by 4 Å, turned
    const positions: number[] = [];
    const [c, s] = [Math.cos(0.7), Math.sin(0.7)];
    for (let x = -10; x <= 10; x += 2) {
      for (let y = -6; y <= 6; y += 2) {
        for (let z = -2; z <= 2; z += 2) positions.push(x * c - z * s, y, x * s + z * c);
      }
    }
    expect(getSurfaceMaxGrid(positions, 1.5)).toBeCloseTo(3.5, 1);
    // a ball's: its radius
    const ball: number[] = [];
    for (let x = -8; x <= 8; x += 2) {
      for (let y = -8; y <= 8; y += 2) {
        for (let z = -8; z <= 8; z += 2) if (x * x + y * y + z * z <= 64) ball.push(x, y, z);
      }
    }
    expect(getSurfaceMaxGrid(ball, 1.5)).toBeGreaterThan(8);
    // of two points or fewer: the radius
    expect(getSurfaceMaxGrid([0, 0, 0, 5, 0, 0], 1.5)).toBe(1.5);
  });

  it('caps the levels of a coarser grid at the coarsest within it, their ranges kept', () => {
    const levels = [1, 2, 4, 8].map((resolution, j) => ({ resolution, lodRange: [j, j + 1] as const }));
    // every grid within: the levels themselves
    expect(capSurfaceLevels(levels, 9)).toBe(levels);
    const capped = capSurfaceLevels(levels, 4.6);
    expect(capped.map((l) => l.resolution)).toEqual([1, 2, 4, 4]);
    expect(capped.map((l) => l.lodRange)).toEqual(levels.map((l) => l.lodRange));
    expect(capped[0]).toBe(levels[0]);
    // none within: the finest for all
    expect(capSurfaceLevels(levels, 0.5).map((l) => l.resolution)).toEqual([1, 1, 1, 1]);
  });

  it('are offset at most half their cell, and only where closed', async () => {
    const ball = createBall();
    const finest = await createSurface(ball, 1);
    // a level shrunk to half its size (parts of it lost): its offset to the finest's volume past half its cell
    const shrunk = async (grid: number) => {
      const level = await createSurface(ball, grid);
      const v = level.vertexBuffer.ref.value;
      for (let i = 0; i < level.vertexCount * 3; ++i) v[i] *= 0.5;
      return level;
    };
    const level = await shrunk(4);
    expect(SurfaceLevelError * 4).toBe(2);
    const measured = measureSurfaceLevelOffset(level, getMeshVolume(finest).volume);
    expect(measured).toBeGreaterThan(2);
    expect(getSurfaceLevelOffset(undefined, 4, 1, measured)).toBeCloseTo(2, 5);
    const radius = finest.boundingSphere.radius;
    await setTargetSurfaceLevels(finest, 1, 2, [4], shrunk);
    expect(finest.boundingSphere.radius).toBeLessThanOrEqual(radius + 2 + 1e-5);

    // a mesh with a hole: no volume, not offset
    const open = await createSurface(ball, 4);
    Mesh.create(
      open.vertexBuffer.ref.value,
      open.indexBuffer.ref.value,
      open.normalBuffer.ref.value,
      open.groupBuffer.ref.value,
      open.vertexCount,
      open.triangleCount - 1,
      open,
    );
    const before = Float32Array.from(open.vertexBuffer.ref.value);
    expect(isMeshClosed(open)).toBe(false);
    expect(measureSurfaceLevelOffset(open, getMeshVolume(finest).volume * 2)).toBe(0);
    expect(Array.from(open.vertexBuffer.ref.value)).toEqual(Array.from(before));
  });

  it('are checked for coverage as offset: a level short of it before its offset and within it after kept', async () => {
    const ball = createBall();
    const finest = await createSurface(ball, 1);
    const box = (mesh: Mesh) => {
      const v = mesh.vertexBuffer.ref.value;
      const min = [Infinity, Infinity, Infinity];
      const max = [-Infinity, -Infinity, -Infinity];
      for (let i = 0; i < mesh.vertexCount * 3; ++i) {
        min[i % 3] = Math.min(min[i % 3], v[i]);
        max[i % 3] = Math.max(max[i % 3], v[i]);
      }
      return { min, max };
    };
    const own = box(finest);
    // at 4 Å: its box 9 Å inside the finest's on every side, past coverage (2 cells, 8 Å); its offset (at most half a
    // cell, 2 Å, outwards: it lost volume) 7 Å inside, within it
    const shrunk = async (grid: number) => {
      const level = await createSurface(ball, grid);
      const b = box(level);
      const v = level.vertexBuffer.ref.value;
      for (let i = 0; i < level.vertexCount * 3; ++i) {
        const k = i % 3;
        const c = (b.min[k] + b.max[k]) / 2;
        const half = (own.max[k] - own.min[k]) / 2 - 9;
        v[i] = (own.min[k] + own.max[k]) / 2 + ((v[i] - c) / ((b.max[k] - b.min[k]) / 2)) * half;
      }
      return level;
    };
    await setTargetSurfaceLevels(finest, 1, 2, [4], shrunk);
    const levels = finest.lodLevels.ref.value;
    expect(levels.length).toBe(2);
    // its own range, after the finest's
    expect(levels[1][5]).toBeGreaterThan(0);
  });
});

/** `p` as a target's points, of an atom's radius 1.7 Å */
function pointsOf(p: number[]): SurfacePoints {
  return {
    count: p.length / 3,
    position: (i, out) => {
      out[0] = p[i * 3];
      out[1] = p[i * 3 + 1];
      out[2] = p[i * 3 + 2];
      return out;
    },
    radius: () => 1.7,
  };
}

describe('isMeshClosed', () => {
  /** counted by a map, an edge by its vertices */
  function isClosed(indices: readonly number[]) {
    const edges = new Map<string, number>();
    for (let i = 0; i < indices.length; ++i) {
      const [a, b] = [indices[i], indices[i % 3 === 2 ? i - 2 : i + 1]];
      const key = `${Math.min(a, b)} ${Math.max(a, b)}`;
      edges.set(key, (edges.get(key) ?? 0) + 1);
    }
    return edges.size > 0 && [...edges.values()].every((n) => n === 2);
  }
  const mesh = (vertexCount: number, indices: readonly number[]) =>
    ({
      vertexCount,
      triangleCount: indices.length / 3,
      indexBuffer: { ref: { value: Uint32Array.from(indices) } },
    }) as unknown as Mesh;

  it('finds every edge of two triangles, by any mesh', () => {
    let seed = 3;
    const random = (n: number) => Math.floor(((seed = (seed * 16807) % 2147483647) / 2147483647) * n);
    // a torus' grid: closed; then a triangle taken, given twice, or with another vertex (of its own too)
    const [nu, nv] = [5, 4];
    const torus: number[] = [];
    for (let u = 0; u < nu; ++u) {
      for (let v = 0; v < nv; ++v) {
        const at = (i: number, j: number) => ((u + i) % nu) * nv + ((v + j) % nv);
        torus.push(at(0, 0), at(1, 0), at(0, 1), at(1, 0), at(1, 1), at(0, 1));
      }
    }
    expect(isMeshClosed(mesh(nu * nv, torus))).toBe(true);
    expect(isMeshClosed(mesh(nu * nv, []))).toBe(false);
    let closed = 0;
    for (let round = 0; round < 500; ++round) {
      const indices = round % 2 ? [...torus] : Array.from({ length: 3 * (1 + random(6)) }, () => random(4));
      if (round % 4 === 1) indices[random(indices.length)] = random(nu * nv);
      if (round % 8 === 3) indices.splice(3 * random(indices.length / 3), 3);
      if (round % 8 === 7) indices.push(...indices.slice(0, 3 * (1 + random(3))));
      const expected = isClosed(indices);
      if (expected) closed += 1;
      expect(isMeshClosed(mesh(nu * nv, indices))).toBe(expected);
    }
    expect(closed).toBeGreaterThan(5);
  });
});

describe("a target surface's far octahedron", () => {
  it('is one octahedron of its points along their axes, closed, of the volume asked for', () => {
    const ball = pointsOf(createBall());
    const octahedron = createTargetOctahedron(ball, 20_000);
    expect(octahedron.vertexCount).toBe(6);
    expect(octahedron.triangleCount).toBe(8);
    expect(isMeshClosed(octahedron)).toBe(true);
    const { volume } = getMeshVolume(octahedron);
    expect(volume).toBeCloseTo(20_000, -1);
    // a rod's: its vertices farther along it than across
    const rod = pointsOf(Array.from({ length: 60 }, (_, i) => [i * 1.5, (i % 3) * 0.5, (i % 5) * 0.3]).flat());
    const v = createTargetOctahedron(rod).vertexBuffer.ref.value;
    const half = (k: number) =>
      Math.hypot(v[k * 6] - v[k * 6 + 3], v[k * 6 + 1] - v[k * 6 + 4], v[k * 6 + 2] - v[k * 6 + 5]);
    expect(half(0)).toBeGreaterThan(4 * half(1));
    expect(half(0)).toBeGreaterThan(4 * half(2));
    expect(getMeshVolume(createTargetOctahedron(rod)).volume).toBeGreaterThan(0);
  });

  it('is of finite vertices where its points have no axes: three, in a line or at one place', () => {
    for (const p of [
      [0, 0, 0, 4, 0, 0, 0, 3, 0],
      [0, 0, 0, 2, 0, 0, 4, 0, 0],
      [1, 2, 3, 1, 2, 3, 1, 2, 3],
    ]) {
      const octahedron = createTargetOctahedron(pointsOf(p));
      expect(Array.from(octahedron.vertexBuffer.ref.value.subarray(0, 18)).every(Number.isFinite)).toBe(true);
      expect(octahedron.boundingSphere.radius).toBeGreaterThan(0);
      expect(getMeshVolume(octahedron).volume).toBeGreaterThan(0);
    }
  });

  it('is of the volume asked for where its points are flat or in a line, along any axes', () => {
    const dirs = [
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
      [0, 1, 1],
      [1, 0, 1],
      [1, -1, 0],
      [1, 2, 3],
      [-3, 1, 0.1],
    ];
    const line = (d: number[]) => Array.from({ length: 20 }, (_, i) => d.map((v) => v * 2 * (i - 4))).flat();
    const sheet = (d: number[], e: number[]) =>
      Array.from({ length: 60 }, (_, i) => d.map((v, k) => v * 2 * (i % 10) + e[k] * 1.5 * Math.floor(i / 10))).flat();
    const all = dirs.map((d) => ({ name: `line ${d}`, p: line(d) }));
    for (const d of dirs) {
      for (const e of dirs) if (d !== e) all.push({ name: `sheet ${d} by ${e}`, p: sheet(d, e) });
    }
    for (const { name, p } of all) {
      const octahedron = createTargetOctahedron(pointsOf(p), 5000);
      expect(getMeshVolume(octahedron).volume / 5000, name).toBeCloseTo(1, 3);
    }
  });

  it('is the coarsest level from where its bounds cover the far pixels on, its own start, none of a grid after it', async () => {
    // a lipid's few atoms: its far start (a few Å over 16 pixels) before its grids' (half their cell over 2)
    const lipid = [0, 0, 0, 1.5, 0, 0, 3, 0, 0, 4.5, 0, 0, 6, 0, 0, 7.5, 0, 0];
    const finest = await createSurface(lipid, 1);
    const far = getTargetFarStart(pointsOf(lipid), 16);
    await setTargetSurfaceLevels(
      finest,
      1,
      2,
      [2, 4, 8],
      (grid) => createSurface(lipid, grid),
      8,
      { lodFarPixels: 16 },
      pointsOf(lipid),
    );
    const levels = finest.lodLevels.ref.value;
    expect(levels.own).toBe(true);
    // the finest, two grids' levels (none of a range: past the far start) and the octahedron
    expect(levels.length).toBe(4);
    expect(levels[3][0]).toBeCloseTo(far, 5);
    expect(levels[3][2]).toBe(24);
    for (const j of [1, 2]) expect(levels[j][1] - levels[j][0]).toBeCloseTo(0, 5);
    // a ball's (16 Å): its first grid's level its own, the far start after it
    const ball = createBall();
    const surface = await createSurface(ball, 1);
    await setTargetSurfaceLevels(surface, 1, 2, [2, 4, 8], (grid) => createSurface(ball, grid), 8, {}, pointsOf(ball));
    const own = surface.lodLevels.ref.value;
    expect(own[1][0]).toBeCloseTo(0.5, 5);
    expect(own[1][1]).toBeGreaterThan(own[1][0]);
    expect(own[3][0]).toBeCloseTo(getTargetFarStart(pointsOf(ball)), 5);
    // fewer pixels (`lodFarPixels`) than the default: a later start, by as many times
    const fewer = await createSurface(ball, 1);
    await setTargetSurfaceLevels(
      fewer,
      1,
      2,
      [2, 4, 8],
      (grid) => createSurface(ball, grid),
      8,
      { lodFarPixels: 4 },
      pointsOf(ball),
    );
    expect(fewer.lodLevels.ref.value[3][0]).toBeCloseTo((own[3][0] * FarOctahedronPixels) / 4, 5);
  });
});

describe("the measures of a target's points", () => {
  it('are those of the points one by one, packed or not, far from the origin too', () => {
    const count = 5000;
    const origin = Vec3.create(900, -4000, 70);
    const scale = 0.01;
    const typeRadii = Float32Array.of(1.2, 1.7, 2.4);
    const data = new Int16Array(count * 4);
    for (let i = 0; i < count; ++i) {
      const t = i * 2.4;
      data[4 * i] = 9000 * Math.sin(t) * Math.cos(i);
      data[4 * i + 1] = 4000 * Math.cos(t) + data[4 * i] / 2;
      data[4 * i + 2] = 1500 * Math.sin(i * 0.7) - 300;
      data[4 * i + 3] = i % 3;
    }
    const at = (i: number, out: Vec3) =>
      Vec3.set(
        out,
        origin[0] + data[4 * i] * scale,
        origin[1] + data[4 * i + 1] * scale,
        origin[2] + data[4 * i + 2] * scale,
      );
    const plain: SurfacePoints = { count, position: at, radius: (i) => typeRadii[i % 3] };
    const packed: SurfacePoints = {
      ...plain,
      position: () => {
        throw new Error('read one by one');
      },
      packed: { data, origin, scale, radii: typeRadii, mask: 0xffff },
    };
    const positions = new Float32Array(count * 3);
    const p = Vec3();
    const mean = Vec3();
    for (let i = 0; i < count; ++i) {
      Vec3.toArray(at(i, p), positions, i * 3);
      Vec3.scaleAndAdd(mean, mean, p, 1 / count);
    }
    let reach = 0;
    for (let i = 0; i < count; ++i) reach = Math.max(reach, Vec3.distance(at(i, p), mean) + typeRadii[i % 3]);
    const { boxAxes } = PrincipalAxes.ofPositions(positions);
    for (const points of [plain, packed]) {
      const m = measureSurfacePoints(points);
      expect(Vec3.distance(m.mean, mean)).toBeLessThan(1e-3);
      expect(m.reach).toBeCloseTo(reach, 3);
      expect(m.maxRadius).toBeCloseTo(2.4, 5);
      expect(Vec3.distance(m.boxAxes!.origin, boxAxes.origin)).toBeLessThan(0.01);
      for (const k of ['dirA', 'dirB', 'dirC'] as const) {
        expect(Math.abs(Vec3.magnitude(m.boxAxes![k]) - Vec3.magnitude(boxAxes[k]))).toBeLessThan(0.01);
        expect(Math.abs(Vec3.dot(m.boxAxes![k], boxAxes[k])) / Vec3.squaredMagnitude(boxAxes[k])).toBeCloseTo(1, 3);
      }
      expect(getSurfacePointsReach(points, mean)).toBeCloseTo(reach, 3);
      // every 7th, a last one past the last whole step among them
      const every: SurfacePoints = {
        count: Math.ceil(count / 7),
        position: (i, out) => at(i * 7, out),
        radius: (i) => typeRadii[(i * 7) % 3],
      };
      const sample = measureSurfacePointSample(points, 7);
      const expected = measureSurfacePoints(every);
      for (const k of ['mean', 'min', 'max'] as const) {
        expect(Vec3.distance(sample[k], expected[k])).toBeLessThan(1e-6);
      }
      expect(sample.radii).toBeCloseTo(expected.radii, 3);
      expect(sample.reach).toBeCloseTo(expected.reach, 6);
    }
  });
});
