/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { Vec3 } from '../../linear-algebra/3d/vec3.js';
import { intersectMesh, MeshRayHit, MeshRayLookup, type TriangleMesh } from '../mesh-ray.js';
import { Ray3D } from '../primitives/ray3d.js';

const vertexOf = (mesh: TriangleMesh, i: number) => Vec3.fromArray(Vec3(), mesh.vertices, 3 * i);
const cornersOf = (mesh: TriangleMesh, t: number) => [0, 1, 2].map((k) => vertexOf(mesh, mesh.indices[3 * t + k]));

/**
 * The nearest distance by the plane of each triangle and the side of each edge its point is on: another way than the
 * one checked, good away from the edges
 */
function nearestByPlanes(mesh: TriangleMesh, { origin, direction }: Ray3D) {
  let nearest = Infinity;
  let triangle = -1;
  for (let i = 0; i < mesh.triangleCount; ++i) {
    const corners = cornersOf(mesh, i);
    const [a, b, c] = corners;
    const n = Vec3.cross(Vec3(), Vec3.sub(Vec3(), b, a), Vec3.sub(Vec3(), c, a));
    const t = Vec3.dot(Vec3.sub(Vec3(), a, origin), n) / Vec3.dot(direction, n);
    if (!(t >= 0 && t < nearest)) continue;
    const p = Vec3.scaleAndAdd(Vec3(), origin, direction, t);
    const isInside = corners.every((from, k) => {
      const edge = Vec3.sub(Vec3(), corners[(k + 1) % 3], from);
      return Vec3.dot(Vec3.cross(Vec3(), edge, Vec3.sub(Vec3(), p, from)), n) >= 0;
    });
    if (!isInside) continue;
    nearest = t;
    triangle = i;
  }
  return { nearest, triangle };
}

/** Triangles of a size, anywhere in a box of `side` about the origin */
function soup(count: number, side: number, size: number, seed: number): TriangleMesh {
  const rng = new PCG(seed);
  const vertices = new Float32Array(9 * count);
  for (let i = 0; i < count; ++i) {
    const at = [0, 1, 2].map(() => side * (rng.float() - 0.5));
    for (let k = 0; k < 9; ++k) vertices[9 * i + k] = at[k % 3] + size * (rng.float() - 0.5);
  }
  return { vertices, indices: Uint32Array.from({ length: 3 * count }, (_, i) => i), triangleCount: count };
}

/** A closed sphere of `rows` by `columns` quads, wound outwards; the triangles at its poles have no area */
function sphere(rows: number, columns: number, radius: number): TriangleMesh {
  const vertices: number[] = [];
  const indices: number[] = [];
  for (let r = 0; r <= rows; ++r) {
    for (let c = 0; c < columns; ++c) {
      const theta = (Math.PI * r) / rows;
      const phi = (2 * Math.PI * c) / columns;
      // the poles are points
      const s = r === 0 || r === rows ? 0 : Math.sin(theta);
      vertices.push(radius * s * Math.cos(phi), radius * s * Math.sin(phi), radius * Math.cos(theta));
      if (r === rows) continue;
      const right = (c + 1) % columns;
      const [a, b, d, e] = [r * columns + c, r * columns + right, (r + 1) * columns + c, (r + 1) * columns + right];
      indices.push(a, d, e, a, e, b);
    }
  }
  return { vertices, indices, triangleCount: indices.length / 3 };
}

function randomRay(rng: PCG, side: number): Ray3D {
  const at = () => side * (rng.float() - 0.5);
  // not a unit vector: a distance is in its lengths
  return Ray3D.create(Vec3.create(at(), at(), at()), Vec3.create(at(), at(), at()));
}

/** Through the lookup and by the pass, which agree to the bit */
function intersectBoth(mesh: TriangleMesh, lookup: MeshRayLookup, ray: Ray3D): MeshRayHit | undefined {
  const a = MeshRayHit();
  const b = MeshRayHit();
  const isHit = intersectMesh(a, ray, mesh);
  expect(lookup.intersect(b, ray)).toBe(isHit);
  expect(b).toEqual(a);
  return isHit ? a : undefined;
}

describe('a ray against a mesh', () => {
  for (const count of [1, 4, 5, 37, 600]) {
    it(`finds the nearest hit of ${count} triangles, by a pass and through the lookup`, () => {
      const mesh = soup(count, 10, count < 10 ? 12 : 3, count);
      const lookup = new MeshRayLookup(mesh);
      const rng = new PCG(2);
      const seen = [0, 0];
      for (let i = 0; i < 300; ++i) {
        const ray = randomRay(rng, 16);
        // every other ray at the middle of a triangle
        if (i % 2 === 0) {
          const [a, b, c] = cornersOf(mesh, rng.int() % count);
          const middle = Vec3.scale(Vec3(), Vec3.add(Vec3(), Vec3.add(Vec3(), a, b), c), 1 / 3);
          Vec3.sub(ray.direction, middle, ray.origin);
        }
        const { nearest, triangle } = nearestByPlanes(mesh, ray);
        const hit = intersectBoth(mesh, lookup, ray);
        seen[+(hit !== undefined)]++;
        expect(hit?.triangle ?? -1).toBe(triangle);
        if (!hit) continue;
        expect(hit.distance).toBeCloseTo(nearest, 8);
        const [a, b, c] = cornersOf(mesh, triangle);
        expect(Vec3.distance(hit.position, Vec3.scaleAndAdd(Vec3(), ray.origin, ray.direction, nearest))).toBeLessThan(
          1e-7,
        );
        const n = Vec3.cross(Vec3(), Vec3.sub(Vec3(), b, a), Vec3.sub(Vec3(), c, a));
        expect(Vec3.distance(hit.normal, Vec3.normalize(n, n))).toBeLessThan(1e-9);
      }
      expect(Math.min(...seen)).toBeGreaterThan(10);
    });
  }

  it('lets no ray out of a closed mesh through an edge or a vertex', () => {
    const mesh = sphere(12, 16, 5);
    const lookup = new MeshRayLookup(mesh);
    const origins = [Vec3.create(0, 0, 0), Vec3.create(0.3, -1.1, 0.7), Vec3.create(2, 2, 1)];
    for (const origin of origins) {
      for (let t = 0; t < mesh.triangleCount; ++t) {
        const corners = cornersOf(mesh, t);
        corners.forEach((a, k) => {
          const b = corners[(k + 1) % 3];
          for (const at of [0, 0.5, 0.37]) {
            const target = Vec3.lerp(Vec3(), a, b, at);
            const hit = intersectBoth(mesh, lookup, Ray3D.create(origin, Vec3.sub(Vec3(), target, origin)));
            expect(hit).toBeDefined();
            // at the target, or just before it
            expect(hit!.distance).toBeCloseTo(1, 9);
            // the front is outwards, so from inside the normal is along the ray
            expect(Vec3.dot(hit!.normal, hit!.position)).toBeGreaterThan(0);
          }
        });
      }
    }
  });

  it('hits a flat mesh along its axes: faces, edges and corners', () => {
    // a 4 by 4 square of cells at z = 0, wound to face up
    const vertices: number[] = [];
    const indices: number[] = [];
    for (let y = 0; y <= 4; ++y) for (let x = 0; x <= 4; ++x) vertices.push(x, y, 0);
    for (let y = 0; y < 4; ++y) {
      for (let x = 0; x < 4; ++x) {
        const a = 5 * y + x;
        indices.push(a, a + 1, a + 6, a, a + 6, a + 5);
      }
    }
    const mesh = { vertices, indices, triangleCount: indices.length / 3 };
    const lookup = new MeshRayLookup(mesh);
    for (let x = -0.5; x <= 4.5; x += 0.25) {
      for (let y = -0.5; y <= 4.5; y += 0.25) {
        const isOver = x >= 0 && x <= 4 && y >= 0 && y <= 4;
        for (const z of [3, 0, -3]) {
          const hit = intersectBoth(mesh, lookup, Ray3D.create(Vec3.create(x, y, z), Vec3.create(0, 0, -2)));
          expect(hit !== undefined).toBe(isOver && z >= 0);
          if (!hit) continue;
          expect(hit.distance).toBe(z / 2);
          expect(hit.normal).toEqual([0, 0, 1]);
        }
      }
    }
    // in the plane: edge-on, no hit
    expect(intersectBoth(mesh, lookup, Ray3D.create(Vec3.create(-1, 1.5, 0), Vec3.create(1, 0, 0)))).toBeUndefined();
  });

  it('gives the first of the triangles hit at one distance', () => {
    const { vertices } = soup(1, 1, 5, 7);
    const copies = 40;
    const mesh = { vertices, indices: Array.from({ length: 3 * copies }, (_, i) => i % 3), triangleCount: copies };
    const [a, b, c] = cornersOf(mesh, 0);
    const center = Vec3.scale(Vec3(), Vec3.add(Vec3(), Vec3.add(Vec3(), a, b), c), 1 / 3);
    const origin = Vec3.create(20, 30, 40);
    const ray = Ray3D.create(origin, Vec3.sub(Vec3(), center, origin));
    expect(intersectBoth(mesh, new MeshRayLookup(mesh), ray)?.triangle).toBe(0);
  });

  it('hits where the ray starts, at 0', () => {
    const mesh = sphere(12, 16, 5);
    const lookup = new MeshRayLookup(mesh);
    const rng = new PCG(8);
    for (let i = 0; i < mesh.vertices.length / 3; ++i) {
      const direction = Vec3.create(rng.float() - 0.5, rng.float() - 0.5, rng.float() - 0.5);
      expect(intersectBoth(mesh, lookup, Ray3D.create(vertexOf(mesh, i), direction))?.distance).toBe(0);
    }
  });

  it('passes over a triangle of no area, and hits the one behind', () => {
    const vertices = [0, 0, 1, 1, 0, 1, 3, 0, 1, -5, -5, 0, 5, -5, 0, 0, 9, 0];
    // a point, an edge there and back, three points of a line, then a triangle
    const mesh = { vertices, indices: [0, 0, 0, 0, 1, 0, 0, 1, 2, 3, 4, 5], triangleCount: 4 };
    const lookup = new MeshRayLookup(mesh);
    const ray = Ray3D.create(Vec3.create(0.5, 0, 3), Vec3.create(0, 0, -1));
    expect(intersectBoth(mesh, lookup, ray)).toMatchObject({ distance: 3, triangle: 3 });
    const slanted = Ray3D.create(Vec3.create(0.1, 0.4, 4), Vec3.create(0.3, -0.4, -3));
    expect(intersectBoth(mesh, lookup, slanted)?.triangle).toBe(3);

    // corners on one line but for a rounding, which the ray meets
    const rng = new PCG(6);
    const at = () => Vec3.create(rng.float(), rng.float(), rng.float());
    for (let i = 0; i < 200; ++i) {
      const [p, q, origin] = [at(), at(), at()];
      const line = [...p, ...q, ...Vec3.lerp(Vec3(), p, q, rng.float())];
      const sliver = { vertices: line, indices: [0, 1, 2], triangleCount: 1 };
      const direction = Vec3.sub(Vec3(), Vec3.lerp(Vec3(), p, q, rng.float()), origin);
      expect(intersectBoth(sliver, new MeshRayLookup(sliver), Ray3D.create(origin, direction))).toBeUndefined();
    }
  });

  it('hits a needle or not whichever of its corners is first', () => {
    const tip = [0, 0, 0];
    // its short edge a share of its length, on both sides of what counts as no area
    for (const [width, isHit] of [
      [1e-13, false],
      [1e-11, true],
    ] as const) {
      const corners = [tip, [1, 0, 0], [1, width, 0]];
      for (const order of [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [0, 2, 1],
        [2, 1, 0],
        [1, 0, 2],
      ]) {
        const mesh = { vertices: order.flatMap((k) => corners[k]), indices: [0, 1, 2], triangleCount: 1 };
        const ray = Ray3D.create(Vec3.create(0.999, width / 2, 1), Vec3.create(0, 0, -1));
        expect(intersectBoth(mesh, new MeshRayLookup(mesh), ray) !== undefined).toBe(isHit);
      }
    }
  });

  it('holds on to no mesh after a ray, with or without a direction', () => {
    // a mesh that counts the reads of its buffers: one kept is read before the check that refuses the direction
    let reads = 0;
    const { vertices, indices, triangleCount } = sphere(4, 6, 1);
    const mesh: TriangleMesh = {
      get vertices() {
        reads++;
        return vertices;
      },
      indices,
      triangleCount,
    };
    const hit = MeshRayHit();
    expect(intersectMesh(hit, Ray3D.create(Vec3(), Vec3()), mesh)).toBe(false);
    expect(reads).toBe(0);
    expect(intersectMesh(hit, Ray3D.create(Vec3.create(0.1, 0.1, 3), Vec3.create(0, 0, -1)), mesh)).toBe(true);
    expect(reads).toBeGreaterThan(0);
  });

  it('leaves the hit as it was when there is none: nothing there, no mesh, no direction', () => {
    const mesh = { ...sphere(4, 6, 1), triangleCount: 0 };
    const full = sphere(4, 6, 1);
    const away = Ray3D.create(Vec3.create(0, 0, 3), Vec3.create(0, 0, 1));
    const at = Ray3D.create(Vec3.create(0.1, 0.1, 3), Vec3.create(0, 0, -1));
    const still = Ray3D.create(Vec3(), Vec3());
    const unknown = Ray3D.create(Vec3(), Vec3.create(0, NaN, 1));
    expect(intersectBoth(full, new MeshRayLookup(full), at)).toBeDefined();
    for (const [m, ray] of [
      [mesh, at],
      [full, away],
      [full, still],
      [full, unknown],
    ] as const) {
      const out = MeshRayHit();
      const before = structuredClone(out);
      expect(intersectMesh(out, ray, m)).toBe(false);
      expect(new MeshRayLookup(m).intersect(out, ray)).toBe(false);
      expect(out).toEqual(before);
    }
  });

  itWithin('answers rays on a large mesh', (within) => {
    const isTimed = isBounded(within);
    const mesh = isTimed ? sphere(224, 224, 50) : sphere(12, 12, 50);
    if (isTimed) expect(mesh.triangleCount).toBeGreaterThan(100_000);
    const lookup = new MeshRayLookup(mesh);
    const rng = new PCG(4);
    const rays = Array.from({ length: isTimed ? 100_000 : 200 }, () => randomRay(rng, 120));
    const out = MeshRayHit();
    const count = () => rays.reduce((n, ray) => n + +lookup.intersect(out, ray), 0);
    if (isTimed) count();
    const hits = within(RaysMs, count);
    expect(hits).toBeGreaterThan(rays.length / 10);
    expect(hits).toBeLessThan(rays.length);
    for (const ray of rays.slice(0, 50)) intersectBoth(mesh, lookup, ray);
  });
});

/** The bound on 100,000 rays against 100,000 triangles, in milliseconds, with headroom for a slower machine */
const RaysMs = 1000;
