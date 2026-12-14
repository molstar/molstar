/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mortonOrder3d } from '@molstar/core/data/util/hash-functions';
import { radixSortIndices } from '@molstar/core/data/util/sort';
import { Vec3 } from '../linear-algebra/3d/vec3.js';
import type { Ray3D } from './primitives/ray3d.js';

// The nearest hit of a ray on a triangle mesh, by a pass over every triangle (`intersectMesh`) or through a tree of
// boxes (`MeshRayLookup`). The two give the same hit to the bit: they share the triangle's test, the boxes are widened
// by more than its rounding, and of triangles hit at one distance the first by index wins. The one exception is a
// triangle edge-on to the ray within a double's rounding, hit at some distance between its corners'.

/** Triangles as flat buffers, which may hold more than `triangleCount` of them */
export interface TriangleMesh {
  /** x, y, z of each vertex */
  readonly vertices: ArrayLike<number>;
  /** The three vertices of each triangle */
  readonly indices: ArrayLike<number>;
  readonly triangleCount: number;
}

export interface MeshRayHit {
  /** In lengths of the ray's direction, which need not be a unit vector */
  distance: number;
  triangle: number;
  position: Vec3;
  /** The triangle's unit normal, by its winding: against the direction where the ray meets the front */
  normal: Vec3;
}

export function MeshRayHit(): MeshRayHit {
  return { distance: 0, triangle: -1, position: Vec3(), normal: Vec3() };
}

/** The height of a triangle over its longest side, as a share of it, up to which its corners are on one line */
const DegenerateHeight = 1e-12;
/** The share of the coordinates' size by which a box is widened: far over a double's rounding, far under a detail */
const BoxSlack = 1e-12;
const NoBuffer: ArrayLike<number> = [];

/**
 * A ray against triangles one at a time, keeping the nearest hit: the watertight test of Woop, Benthin and Wald
 * ("Watertight Ray/Triangle Intersection", JCGT 2013). The vertices are sheared so that the ray is the z axis; the
 * edge tests of two triangles that share an edge are then exact negatives, so a ray on the edge hits one of them.
 */
class TriangleTest {
  /** The nearest hit so far: its distance, `Infinity` for none, and its triangle */
  distance = Infinity;
  triangle = -1;
  private vertices = NoBuffer;
  private indices = NoBuffer;
  /** The axis the direction is longest along and the two others */
  private kx = 0;
  private ky = 1;
  private kz = 2;
  private ox = 0;
  private oy = 0;
  private oz = 0;
  private sx = 0;
  private sy = 0;
  private sz = 0;

  /** Starts a ray; false if its direction has no length or a component that is not finite */
  start(mesh: TriangleMesh, ray: Ray3D): boolean {
    const { origin, direction } = ray;
    this.distance = Infinity;
    this.triangle = -1;
    const ax = Math.abs(direction[0]);
    const ay = Math.abs(direction[1]);
    const az = Math.abs(direction[2]);
    const kz = ax > ay ? (ax > az ? 0 : 2) : ay > az ? 1 : 2;
    const kx = (kz + 1) % 3;
    const ky = (kz + 2) % 3;
    this.kx = kx;
    this.ky = ky;
    this.kz = kz;
    this.ox = origin[kx];
    this.oy = origin[ky];
    this.oz = origin[kz];
    this.sz = 1 / direction[kz];
    this.sx = direction[kx] * this.sz;
    this.sy = direction[ky] * this.sz;
    if (!(Number.isFinite(this.sx) && Number.isFinite(this.sy) && Number.isFinite(this.sz) && this.sz !== 0))
      return false;
    this.vertices = mesh.vertices;
    this.indices = mesh.indices;
    return true;
  }

  test(triangle: number): void {
    const { vertices, indices, kx, ky, kz, ox, oy, oz, sx, sy, sz } = this;
    const a = 3 * indices[3 * triangle];
    const b = 3 * indices[3 * triangle + 1];
    const c = 3 * indices[3 * triangle + 2];
    const az = vertices[a + kz] - oz;
    const bz = vertices[b + kz] - oz;
    const cz = vertices[c + kz] - oz;
    const ax = vertices[a + kx] - ox - sx * az;
    const ay = vertices[a + ky] - oy - sy * az;
    const bx = vertices[b + kx] - ox - sx * bz;
    const by = vertices[b + ky] - oy - sy * bz;
    const cx = vertices[c + kx] - ox - sx * cz;
    const cy = vertices[c + ky] - oy - sy * cz;

    // the ray's side of each edge: all of one sign, or on an edge
    const u = cx * by - cy * bx;
    const v = ax * cy - ay * cx;
    const w = bx * ay - by * ax;
    if ((u < 0 || v < 0 || w < 0) && (u > 0 || v > 0 || w > 0)) return;
    const det = u + v + w;
    if (det === 0) return;

    const t = ((u * az + v * bz + w * cz) / det) * sz;
    if (!(t >= 0)) return;
    if (t > this.distance || (t === this.distance && triangle > this.triangle)) return;
    if (!triangleNormal(tmpNormal, vertices, a, b, c)) return;
    this.distance = t;
    this.triangle = triangle;
  }

  /** Writes the nearest hit, if there is one */
  finish(out: MeshRayHit, ray: Ray3D): boolean {
    const { vertices, indices, triangle, distance } = this;
    // the mesh is not held on to
    this.vertices = this.indices = NoBuffer;
    if (triangle < 0) return false;
    // a hit at the origin is at 0, whichever way the axis runs, not -0
    out.distance = distance + 0;
    out.triangle = triangle;
    Vec3.scaleAndAdd(out.position, ray.origin, ray.direction, distance);
    const k = 3 * triangle;
    triangleNormal(out.normal, vertices, 3 * indices[k], 3 * indices[k + 1], 3 * indices[k + 2]);
    return true;
  }
}

const tmpNormal = Vec3();

/**
 * The unit normal of the triangle whose vertices start at `a`, `b` and `c`; false if it has no area. The area is
 * measured by the longest side, so it does not matter which corner comes first: a needle's is as small from each, where
 * the sine of a corner's angle is small at its tip and 1 at its short edge.
 */
function triangleNormal(out: Vec3, vertices: ArrayLike<number>, a: number, b: number, c: number): boolean {
  const px = vertices[b] - vertices[a];
  const py = vertices[b + 1] - vertices[a + 1];
  const pz = vertices[b + 2] - vertices[a + 2];
  const qx = vertices[c] - vertices[a];
  const qy = vertices[c + 1] - vertices[a + 1];
  const qz = vertices[c + 2] - vertices[a + 2];
  const nx = py * qz - pz * qy;
  const ny = pz * qx - px * qz;
  const nz = px * qy - py * qx;
  const n = Math.sqrt(nx * nx + ny * ny + nz * nz);
  const rx = qx - px;
  const ry = qy - py;
  const rz = qz - pz;
  const longestSq = Math.max(px * px + py * py + pz * pz, qx * qx + qy * qy + qz * qz, rx * rx + ry * ry + rz * rz);
  if (!(n > DegenerateHeight * longestSq)) return false;
  Vec3.set(out, nx / n, ny / n, nz / n);
  return true;
}

/** One for all rays: a ray is tested from start to finish in a call */
const tester = new TriangleTest();

/**
 * The nearest triangle in front of the ray, either side of it, by a pass over all of them. Returns false and leaves
 * `out` as it is when there is none. A triangle of no area is never hit, as it has no normal. For many rays on a large
 * mesh make a `MeshRayLookup`.
 *
 * A hit at the origin counts, but only where the arithmetic is exact: an origin computed to be on a triangle is off it
 * by a rounding, on either side. So a ray that leaves a surface starts off it, moved along the normal by more than the
 * rounding, or it may hit where it starts.
 */
export function intersectMesh(out: MeshRayHit, ray: Ray3D, mesh: TriangleMesh): boolean {
  if (!tester.start(mesh, ray)) return false;
  for (let i = 0; i < mesh.triangleCount; ++i) tester.test(i);
  return tester.finish(out, ray);
}

/** Triangles in a leaf: a test of a box costs about what one of a triangle does */
const LeafSize = 4;
/** Cells an axis of the Morton order the triangles are sorted by: three axes of 10 bits fit an integer's 32 */
const MortonCells = 1024;

/**
 * `intersectMesh` for a large mesh: the same hit, through a tree of boxes over the triangles sorted along a Morton
 * curve. The tree is complete and has no links (the children of node `i` are `2i + 1` and `2i + 2`), so it is made in
 * a few passes and never deeper than the logarithm of the triangles. It is of the mesh as it is when made: a mesh
 * edited in place needs another. A query allocates nothing.
 */
export class MeshRayLookup {
  /** The triangles in the order of the leaves */
  private readonly order: Int32Array;
  /** The nodes before the first leaf */
  private readonly inner: number;
  /** min and max x, y, z of each node; a node with no triangle has its min above its max */
  private readonly boxes: Float64Array;
  /** The largest coordinate, what the boxes' rounding is measured by */
  private readonly extent: number;
  // A ray's own, in typed arrays as a double returned or passed by a call that is not inlined is an allocation
  private readonly invDirection = new Float64Array(3);
  /** The origin moved up by the boxes' slack, and down by it: what their min and max are measured from */
  private readonly originMax = new Float64Array(3);
  private readonly originMin = new Float64Array(3);
  /** The nodes to visit and the distances their boxes start at: at most one more than the tree is deep */
  private readonly stack = new Int32Array(33);
  private readonly stackDistance = new Float64Array(33);

  constructor(readonly mesh: TriangleMesh) {
    const { vertices, indices, triangleCount } = mesh;
    let leaves = 1;
    while (leaves * LeafSize < triangleCount) leaves *= 2;
    this.inner = leaves - 1;
    const boxes = new Float64Array(6 * (2 * leaves - 1));
    for (let i = 0; i < boxes.length; ++i) boxes[i] = i % 6 < 3 ? Infinity : -Infinity;
    this.boxes = boxes;

    // the triangles' centers (three times them, which orders the same), and their box
    const centers = new Float64Array(3 * triangleCount);
    const min = [Infinity, Infinity, Infinity];
    const max = [-Infinity, -Infinity, -Infinity];
    for (let i = 0; i < triangleCount; ++i) {
      for (let c = 0; c < 3; ++c) {
        let sum = 0;
        for (let k = 0; k < 3; ++k) sum += vertices[3 * indices[3 * i + k] + c];
        centers[3 * i + c] = sum;
        if (sum < min[c]) min[c] = sum;
        if (sum > max[c]) max[c] = sum;
      }
    }
    const size = Math.max(max[0] - min[0], max[1] - min[1], max[2] - min[2]);
    const scale = size > 0 ? (MortonCells - 1) / size : 0;
    const keys = new Uint32Array(triangleCount);
    for (let i = 0; i < triangleCount; ++i) {
      const x = Math.floor((centers[3 * i] - min[0]) * scale);
      const y = Math.floor((centers[3 * i + 1] - min[1]) * scale);
      const z = Math.floor((centers[3 * i + 2] - min[2]) * scale);
      keys[i] = mortonOrder3d(x, y, z);
    }
    this.order = radixSortIndices(keys, MortonCells ** 3 - 1);

    let extent = 0;
    for (let i = 0; i < triangleCount; ++i) {
      const node = 6 * (this.inner + Math.floor(i / LeafSize));
      for (let k = 0; k < 3; ++k) {
        const vertex = 3 * indices[3 * this.order[i] + k];
        for (let c = 0; c < 3; ++c) {
          const x = vertices[vertex + c];
          if (x < boxes[node + c]) boxes[node + c] = x;
          if (x > boxes[node + 3 + c]) boxes[node + 3 + c] = x;
          if (Math.abs(x) > extent) extent = Math.abs(x);
        }
      }
    }
    this.extent = extent;
    for (let i = this.inner - 1; i >= 0; --i) {
      const a = 6 * (2 * i + 1);
      const b = a + 6;
      for (let c = 0; c < 3; ++c) {
        boxes[6 * i + c] = Math.min(boxes[a + c], boxes[b + c]);
        boxes[6 * i + 3 + c] = Math.max(boxes[a + 3 + c], boxes[b + 3 + c]);
      }
    }
  }

  /** As `intersectMesh` */
  intersect(out: MeshRayHit, ray: Ray3D): boolean {
    const { mesh, order, inner, stack, stackDistance } = this;
    const { origin, direction } = ray;
    if (mesh.triangleCount === 0 || !tester.start(mesh, ray)) return false;
    const pad = BoxSlack * (this.extent + Math.max(Math.abs(origin[0]), Math.abs(origin[1]), Math.abs(origin[2])));
    for (let c = 0; c < 3; ++c) {
      this.invDirection[c] = 1 / direction[c];
      this.originMax[c] = origin[c] + pad;
      this.originMin[c] = origin[c] - pad;
    }

    this.put(0, 0);
    let depth = 0;
    while (depth >= 0) {
      const node = stack[depth];
      const start = stackDistance[depth];
      --depth;
      // a box that starts where the nearest hit is may hold one at the same distance with a smaller index
      if (start > tester.distance || start === Infinity) continue;
      if (node >= inner) {
        const from = (node - inner) * LeafSize;
        const to = Math.min(from + LeafSize, order.length);
        for (let i = from; i < to; ++i) tester.test(order[i]);
        continue;
      }
      // the nearer of the two on top
      const a = depth + 1;
      const b = depth + 2;
      this.put(a, 2 * node + 2);
      this.put(b, 2 * node + 1);
      if (stackDistance[a] < stackDistance[b]) {
        const distance = stackDistance[a];
        stackDistance[a] = stackDistance[b];
        stackDistance[b] = distance;
        stack[a] = 2 * node + 1;
        stack[b] = 2 * node + 2;
      }
      depth = b;
    }
    return tester.finish(out, ray);
  }

  /**
   * Puts a node at `at` of the stack with the distance at which the ray is first in its box, widened: 0 from inside,
   * `Infinity` for a miss
   */
  private put(at: number, node: number): void {
    const { boxes, invDirection, originMax, originMin, stack, stackDistance } = this;
    stack[at] = node;
    stackDistance[at] = Infinity;
    let t0 = 0;
    let t1 = Infinity;
    for (let c = 0; c < 3; ++c) {
      const lo = boxes[6 * node + c] - originMax[c];
      const hi = boxes[6 * node + 3 + c] - originMin[c];
      if (lo > hi) return;
      const inv = invDirection[c];
      if (Math.abs(inv) === Infinity) {
        // along the box's faces on this axis: between them or never
        if (lo > 0 || hi < 0) return;
        continue;
      }
      const a = lo * inv;
      const b = hi * inv;
      t0 = Math.max(t0, Math.min(a, b));
      t1 = Math.min(t1, Math.max(a, b));
    }
    if (t0 <= t1) stackDistance[at] = t0;
  }
}
