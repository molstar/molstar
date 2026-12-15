/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** The levels of cells; a sphere too large for the last one's cell lies in it all the same */
const LevelCount = 32;
/** Cell indices are exact integers below this, and their wrapped 32 bits apart from those of any cell near them */
const MaxCellIndex = 2 ** 31;
/** Widens a query's box by more than the rounding of the distances, so that the box never leaves out an overlap */
const Slack = 1 + 1e-9;

/**
 * A cell's hash. Cells next to one another must not share a bucket, so each index has a large odd factor of its own
 * and the high bits are folded in: `hash4`'s small factors give `(x, y, z)` and `(x, y + 1, z - 31)` one value.
 */
function cellHash(level: number, x: number, y: number, z: number): number {
  const h =
    Math.imul(x, 0x8da6b343) ^ Math.imul(y, 0xd8163841) ^ Math.imul(z, 0xcb1ab31f) ^ Math.imul(level, 0x9e3779b1);
  return h ^ (h >>> 15);
}

/**
 * A uniform grid of spheres that takes inserts: whether a sphere overlaps one added before, with a gap to keep. For
 * spheres placed one after another, each tested against those placed; `GridLookup3D` is built once over all of its
 * positions.
 *
 * - The cells are hashed, so there is no box to know up front. A bucket holds the spheres of every cell hashed to it:
 *   the test of the distances is exact, so a sphere of another cell costs a test and never an answer.
 * - A sphere lies, by its center, in the level whose cell (`cellSize * 2^level`) holds its diameter, and a query
 *   reaches in each level as far as that level's largest radius: one large sphere widens no search among small ones.
 * - A query of more cells than there are spheres reads the spheres instead.
 * - A query allocates nothing; an insert does only when the arrays double.
 */
export class SphereGrid {
  private size = 0;
  /** x, y, z and radius of each sphere */
  private spheres: Float64Array;
  /** The hash of each sphere's cell, what a larger table files it by */
  private hashes: Int32Array;
  /** The sphere after each in its bucket, and the first of each bucket, as index + 1 (0 for none) */
  private next: Int32Array;
  private heads: Int32Array;
  private readonly invCell = new Float64Array(LevelCount);
  /** The largest radius of each level, negative for a level with no sphere */
  private readonly maxRadius = new Float64Array(LevelCount).fill(-1);

  /**
   * @param cellSize the smallest cell's size: about the usual diameter and gap is fastest, any gives the same answers
   * @param capacity the spheres to make room for (0: an empty list's length does)
   */
  constructor(
    readonly cellSize: number,
    capacity = 64,
  ) {
    if (!(cellSize > 0 && cellSize < Infinity)) throw new RangeError(`SphereGrid: the cell size is ${cellSize}`);
    if (!(capacity >= 0 && capacity < Infinity)) throw new RangeError(`SphereGrid: the capacity is ${capacity}`);
    for (let level = 0; level < LevelCount; ++level) this.invCell[level] = 1 / (cellSize * 2 ** level);
    const n = Math.max(1, Math.ceil(capacity));
    this.spheres = new Float64Array(4 * n);
    this.hashes = new Int32Array(n);
    this.next = new Int32Array(n);
    this.heads = new Int32Array(bucketCount(n));
  }

  /** The number of spheres */
  get count(): number {
    return this.size;
  }

  /** Adds a sphere, whatever it overlaps; returns its index, counted from 0 in the order added */
  add(x: number, y: number, z: number, radius: number): number {
    if (!(Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z) && radius >= 0 && radius < Infinity)) {
      throw new RangeError(`SphereGrid: a sphere at ${x}, ${y}, ${z} of radius ${radius}`);
    }
    const i = this.size;
    if (i === this.hashes.length) this.grow();
    let level = 0;
    while (level < LevelCount - 1 && 2 * radius * this.invCell[level] > 1) ++level;
    if (radius > this.maxRadius[level]) this.maxRadius[level] = radius;
    const { spheres, hashes, next, heads } = this;
    spheres[4 * i] = x;
    spheres[4 * i + 1] = y;
    spheres[4 * i + 2] = z;
    spheres[4 * i + 3] = radius;
    const inv = this.invCell[level];
    const hash = cellHash(level, Math.floor(x * inv), Math.floor(y * inv), Math.floor(z * inv));
    const bucket = hash & (heads.length - 1);
    hashes[i] = hash;
    next[i] = heads[bucket];
    heads[bucket] = i + 1;
    this.size = i + 1;
    return i;
  }

  /**
   * Whether a sphere of the grid is nearer than `gap` to this one, surface to surface. Spheres exactly `gap` apart do
   * not overlap; a negative gap lets them sink into one another by that much.
   */
  overlaps(x: number, y: number, z: number, radius: number, gap = 0): boolean {
    const { size, invCell, maxRadius, heads } = this;
    if (size === 0) return false;
    let budget = size;
    for (let level = 0; level < LevelCount; ++level) {
      if (maxRadius[level] < 0) continue;
      const reach = (radius + maxRadius[level] + gap) * Slack;
      if (reach <= 0) continue;

      const inv = invCell[level];
      const loX = Math.floor((x - reach) * inv);
      const loY = Math.floor((y - reach) * inv);
      const loZ = Math.floor((z - reach) * inv);
      const hiX = Math.floor((x + reach) * inv);
      const hiY = Math.floor((y + reach) * inv);
      const hiZ = Math.floor((z + reach) * inv);
      budget -= (hiX - loX + 1) * (hiY - loY + 1) * (hiZ - loZ + 1);
      const exact = Math.min(loX, loY, loZ) > -MaxCellIndex && Math.max(hiX, hiY, hiZ) < MaxCellIndex;
      if (!(budget >= 0 && exact)) return this.overlapsAny(x, y, z, radius, gap);

      for (let ix = loX; ix <= hiX; ++ix) {
        for (let iy = loY; iy <= hiY; ++iy) {
          for (let iz = loZ; iz <= hiZ; ++iz) {
            let i = heads[cellHash(level, ix, iy, iz) & (heads.length - 1)];
            while (i !== 0) {
              if (this.isOverlap(i - 1, x, y, z, radius, gap)) return true;
              i = this.next[i - 1];
            }
          }
        }
      }
    }
    return false;
  }

  /** Removes every sphere, keeping the memory */
  clear() {
    this.size = 0;
    this.heads.fill(0);
    this.maxRadius.fill(-1);
  }

  private overlapsAny(x: number, y: number, z: number, radius: number, gap: number): boolean {
    for (let i = 0; i < this.size; ++i) if (this.isOverlap(i, x, y, z, radius, gap)) return true;
    return false;
  }

  private isOverlap(i: number, x: number, y: number, z: number, radius: number, gap: number): boolean {
    const { spheres } = this;
    const limit = radius + spheres[4 * i + 3] + gap;
    const dx = spheres[4 * i] - x;
    const dy = spheres[4 * i + 1] - y;
    const dz = spheres[4 * i + 2] - z;
    return limit > 0 && dx * dx + dy * dy + dz * dz < limit * limit;
  }

  /** Doubles the arrays and files the spheres again by their hashes */
  private grow() {
    const n = 2 * this.hashes.length;
    const spheres = new Float64Array(4 * n);
    spheres.set(this.spheres);
    this.spheres = spheres;
    const hashes = new Int32Array(n);
    hashes.set(this.hashes);
    this.hashes = hashes;
    const next = new Int32Array(n);
    const heads = new Int32Array(bucketCount(n));
    for (let i = 0; i < this.size; ++i) {
      const bucket = hashes[i] & (heads.length - 1);
      next[i] = heads[bucket];
      heads[bucket] = i + 1;
    }
    this.next = next;
    this.heads = heads;
  }
}

/** Two buckets a sphere or more, a power of two so that a hash is masked to one */
function bucketCount(capacity: number) {
  let n = 2;
  while (n < 2 * capacity) n *= 2;
  return n;
}
