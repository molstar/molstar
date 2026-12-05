/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * Exact nearest-point queries over a small set of points that moves often (cluster centres
 * between passes): a uniform grid rebuilt in place by `build` (O(count), no allocation once
 * sized). A query scans the query point's cell, then shells of cells around it, skipping cells
 * farther than the best so far, and stops once the scanned block holds every point nearer than
 * the best.
 *
 * Written for the one-query-per-point-per-pass loop of clustering, where `GridLookup3D` does not
 * fit: `find` collects every point within a radius into a `Result` before the nearest can be
 * picked, and `approxNearest` takes the nearest point of the first non-empty cell, and none
 * beyond its radius.
 */
/** queries farther outside the grid than this, in cells, scan the points */
const FarQueryCells = 1 << 24;

export class NearestGrid3D {
  private cell = 1;
  private inv = 1;
  private minX = 0;
  private minY = 0;
  private minZ = 0;
  private sx = 0;
  private sy = 0;
  private sz = 0;
  private cellStart = new Int32Array(1);
  /** the points placed by the last `build` (those with finite coordinates) */
  private placed = 0;
  /** point ids and coordinates in cell order */
  private readonly ids: Int32Array;
  private readonly px: Float64Array;
  private readonly py: Float64Array;
  private readonly pz: Float64Array;
  private readonly cellOf: Int32Array;
  /** each point's position in cell order */
  private readonly slotOf: Int32Array;

  /**
   * @param count the number of points `build` takes
   * @param cellSize the grid's cell size; by default (or when not positive and finite) about one
   * point per cell. It is coarsened past `8 * count + 4096` cells (a sparse spread would make a
   * huge, mostly empty grid). Any cell size gives the exact nearest; a size near the typical
   * nearest distance is fastest.
   */
  constructor(
    readonly count: number,
    private readonly cellSize?: number,
  ) {
    this.ids = new Int32Array(count);
    this.px = new Float64Array(count);
    this.py = new Float64Array(count);
    this.pz = new Float64Array(count);
    this.cellOf = new Int32Array(count);
    this.slotOf = new Int32Array(count);
  }

  /**
   * (re)builds the grid over the first `count` points of `x`, `y`, `z`. A point with a non-finite
   * coordinate is left out: no query returns it.
   */
  build(x: ArrayLike<number>, y: ArrayLike<number>, z: ArrayLike<number>) {
    const k = this.count;
    this.placed = 0;
    if (k === 0) return;
    let minX = Infinity,
      minY = Infinity,
      minZ = Infinity,
      maxX = -Infinity,
      maxY = -Infinity,
      maxZ = -Infinity;
    let placed = 0;
    for (let c = 0; c < k; ++c) {
      if (!(Number.isFinite(x[c]) && Number.isFinite(y[c]) && Number.isFinite(z[c]))) continue;
      ++placed;
      if (x[c] < minX) minX = x[c];
      if (x[c] > maxX) maxX = x[c];
      if (y[c] < minY) minY = y[c];
      if (y[c] > maxY) maxY = y[c];
      if (z[c] < minZ) minZ = z[c];
      if (z[c] > maxZ) maxZ = z[c];
    }
    if (placed === 0) {
      this.ids.fill(0);
      this.slotOf.fill(-1);
      return;
    }
    const ex = maxX - minX,
      ey = maxY - minY,
      ez = maxZ - minZ;
    const given = this.cellSize;
    const cellSize =
      given !== undefined && given > 0 && Number.isFinite(given)
        ? given
        : Math.max(Math.cbrt((ex * ey * ez) / placed), Math.max(ex, ey, ez) / placed) || 1;
    const maxCells = 8 * k + 4096;
    const volume = (ex + cellSize) * (ey + cellSize) * (ez + cellSize);
    let cell = Math.max(cellSize, Math.cbrt(volume / maxCells));
    // a flat or linear spread has one cell along its thin axes whatever the volume says: coarsen
    // until the cell counts themselves are under the cap
    while ((Math.floor(ex / cell) + 1) * (Math.floor(ey / cell) + 1) * (Math.floor(ez / cell) + 1) > maxCells) {
      cell *= 1.25;
    }
    const inv = 1 / cell;
    const sx = Math.floor(ex * inv) + 1,
      sy = Math.floor(ey * inv) + 1,
      sz = Math.floor(ez * inv) + 1;
    const cells = sx * sy * sz;
    if (this.cellStart.length < cells + 1) this.cellStart = new Int32Array(cells + 1);
    const cellStart = this.cellStart;
    cellStart.fill(0, 0, cells + 1);
    const cellOf = this.cellOf;
    for (let c = 0; c < k; ++c) {
      if (!(Number.isFinite(x[c]) && Number.isFinite(y[c]) && Number.isFinite(z[c]))) {
        cellOf[c] = -1;
        continue;
      }
      const ix = Math.floor((x[c] - minX) * inv),
        iy = Math.floor((y[c] - minY) * inv),
        iz = Math.floor((z[c] - minZ) * inv);
      const id = (ix * sy + iy) * sz + iz;
      cellOf[c] = id;
      cellStart[id + 1]++;
    }
    for (let i = 0; i < cells; ++i) cellStart[i + 1] += cellStart[i];
    // place by advancing each cell's start, then shift the starts back by one cell
    for (let c = 0; c < k; ++c) {
      if (cellOf[c] < 0) {
        this.slotOf[c] = -1;
        continue;
      }
      const p = cellStart[cellOf[c]]++;
      this.ids[p] = c;
      this.slotOf[c] = p;
      this.px[p] = x[c];
      this.py[p] = y[c];
      this.pz[p] = z[c];
    }
    for (let i = cells; i > 0; --i) cellStart[i] = cellStart[i - 1];
    cellStart[0] = 0;

    this.placed = placed;
    this.cell = cell;
    this.inv = inv;
    this.minX = minX;
    this.minY = minY;
    this.minZ = minZ;
    this.sx = sx;
    this.sy = sy;
    this.sz = sz;
  }

  /**
   * The index of the point nearest to `(x, y, z)`, -1 if there are none. `hint`, a point likely
   * near (the query's previous nearest, in clustering), starts the search: its distance prunes the
   * scan from the first cell on. On a tie, the hint, else the point the scan meets first. A query
   * with a non-finite coordinate has no nearest: it returns `hint` as it is.
   */
  nearest(x: number, y: number, z: number, hint = -1): number {
    if (!(Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z))) return hint;
    if (this.placed === 0) return -1;
    if (hint >= 0 && this.slotOf[hint] < 0) hint = -1;
    const { cell, sx, sy, sz, cellStart, ids, px, py, pz } = this;
    const fx = (x - this.minX) * this.inv,
      fy = (y - this.minY) * this.inv,
      fz = (z - this.minZ) * this.inv;
    // unclamped: a point outside the grid still has the block guarantee (cells outside are empty)
    const ix = Math.floor(fx),
      iy = Math.floor(fy),
      iz = Math.floor(fz);
    // distances to the own cell's lower and upper faces, per axis
    const lx = (fx - ix) * cell,
      ux = cell - lx,
      ly = (fy - iy) * cell,
      uy = cell - ly,
      lz = (fz - iz) * cell,
      uz = cell - lz;

    let best = -1,
      bestSq = Infinity;
    if (hint >= 0) {
      const p = this.slotOf[hint];
      const ex = px[p] - x,
        ey = py[p] - y,
        ez = pz[p] - z;
      best = hint;
      bestSq = ex * ex + ey * ey + ez * ez;
    }
    // a query outside the grid starts at its distance to it in cells: every cell of the grid is at
    // least that far (Chebyshev), so the rounds before it would scan nothing
    const ox = ix < 0 ? -ix : ix > sx - 1 ? ix - (sx - 1) : 0,
      oy = iy < 0 ? -iy : iy > sy - 1 ? iy - (sy - 1) : 0,
      oz = iz < 0 ? -iz : iz > sz - 1 ? iz - (sz - 1) : 0;
    const r0 = Math.max(ox, oy, oz);
    // past about 16M cells (or at Infinity) the rounds' counter would stop counting (`++r` at 2^53)
    // and the block would need more than that many rounds to cover the grid: scan the points
    if (!(r0 < FarQueryCells)) return this.nearestByScan(x, y, z, best, bestSq);
    for (let r = r0; ; ++r) {
      const x0 = Math.max(0, ix - r),
        x1 = Math.min(sx - 1, ix + r);
      const y0 = Math.max(0, iy - r),
        y1 = Math.min(sy - 1, iy + r);
      const z0 = Math.max(0, iz - r),
        z1 = Math.min(sz - 1, iz + r);
      for (let gx = x0; gx <= x1; ++gx) {
        const dx = gx - ix;
        const gapX = dx < 0 ? lx + (-dx - 1) * cell : dx > 0 ? ux + (dx - 1) * cell : 0;
        const gapXSq = gapX * gapX;
        if (gapXSq > bestSq) continue;
        const adx = dx < 0 ? -dx : dx;
        for (let gy = y0; gy <= y1; ++gy) {
          const dy = gy - iy;
          const gapY = dy < 0 ? ly + (-dy - 1) * cell : dy > 0 ? uy + (dy - 1) * cell : 0;
          const gapXYSq = gapXSq + gapY * gapY;
          if (gapXYSq > bestSq) continue;
          const ady = dy < 0 ? -dy : dy;
          const rowOffset = (gx * sy + gy) * sz;
          // the shell only (the inner block was scanned for a smaller `r`): with `gx`, `gy` inside
          // it, only its two `z` faces
          const zStep = adx < r && ady < r ? 2 * r : 1;
          const zFrom = zStep === 1 ? z0 : iz - r,
            zTo = zStep === 1 ? z1 : iz + r;
          for (let gz = zFrom; gz <= zTo; gz += zStep) {
            if (gz < z0 || gz > z1) continue;
            const dz = gz - iz;
            const gapZ = dz < 0 ? lz + (-dz - 1) * cell : dz > 0 ? uz + (dz - 1) * cell : 0;
            if (gapXYSq + gapZ * gapZ > bestSq) continue;
            const id = rowOffset + gz;
            for (let p = cellStart[id], end = cellStart[id + 1]; p < end; ++p) {
              const ex = px[p] - x,
                ey = py[p] - y,
                ez = pz[p] - z;
              const dSq = ex * ex + ey * ey + ez * ez;
              if (dSq < bestSq) {
                bestSq = dSq;
                best = ids[p];
              }
            }
          }
        }
      }
      // the block of cells within `r` of the own cell holds every point within `r * cell`
      const reach = r * cell;
      if (best >= 0 && bestSq <= reach * reach) return best;
      if (ix - r <= 0 && iy - r <= 0 && iz - r <= 0 && ix + r >= sx - 1 && iy + r >= sy - 1 && iz + r >= sz - 1) {
        return best;
      }
    }
  }

  /** the nearest by a scan of every placed point (a query far outside the grid), from `best` */
  private nearestByScan(x: number, y: number, z: number, best: number, bestSq: number) {
    const { ids, px, py, pz } = this;
    for (let p = 0; p < this.placed; ++p) {
      const ex = px[p] - x,
        ey = py[p] - y,
        ez = pz[p] - z;
      const dSq = ex * ex + ey * ey + ez * ez;
      if (dSq < bestSq) {
        bestSq = dSq;
        best = ids[p];
      }
    }
    return best;
  }
}
