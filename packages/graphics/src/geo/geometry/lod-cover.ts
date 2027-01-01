/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * How large levels of every `stride`-th item are drawn for as much of a view covered as by all of them. Why not by the
 * volume of all (`stride^(1/3)`): that is as much where items hide each other, less where they are apart
 */
export interface LodCover {
  /** the radius of each level's items over that of all, `radius` */
  getScales(strides: readonly number[], radius: number): readonly number[];
}

/** The lines of sight counted: as many squared at most along each of `Directions` */
const Lines = 96;
/** The lines across all items at least, where lines as far apart as the items' radius would be fewer */
const LeastLines = 24;
/**
 * The lines covered from which their count tells: of fewer (items far apart) a level's share is chance. The items then
 * hide none of each other, as far as is known
 */
const LeastCovered = 300;
/** The items from which one direction is measured, not all: 20 to 30 ms a million and direction, in one piece */
const ManyItems = 2_000_000;
/** Oblique to each other and to the axes: items of a grid stand behind each other along those */
const Directions = [
  [0.36, 0.48, 0.8],
  [0.81, -0.36, 0.46],
  [-0.47, 0.83, 0.3],
].map(([x, y, z]) => {
  const l = Math.hypot(x, y, z);
  const d = [x / l, y / l, z / l];
  const m = Math.hypot(d[0], d[1]);
  const u = [d[1] / m, -d[0] / m, 0];
  return { u, v: [-d[2] * u[1], d[2] * u[0], d[0] * u[1] - d[1] * u[0]] };
});

/** Where in its square of a view each line is: all at one place would be in step with items of a grid */
const lineOffsets = new Float32Array(2 * Lines * Lines);
for (let l = 0; l < Lines * Lines; ++l) {
  lineOffsets[l * 2] = (l * 0.7548776662466927) % 1;
  lineOffsets[l * 2 + 1] = (l * 0.5698402909980532) % 1;
}

/** Lines of sight along a direction: `nx` by `ny`, from `x0`, `y0` in its plane, `sx`, `sy` apart */
interface LodView {
  readonly u: readonly number[];
  readonly v: readonly number[];
  readonly x0: number;
  readonly y0: number;
  readonly sx: number;
  readonly sy: number;
  readonly nx: number;
  readonly ny: number;
}

/**
 * Of `count` items of one size at `positions` (xyz and another float each), measured when asked for. Along lines of
 * sight through and about them: the distance of each line to the item next to it. All items cover the lines within
 * their radius, and a level's radius is the distance as many lines have at most to one of its own. So a level's items
 * past the outline count as those that close its gaps do
 */
export function createLodCover(positions: ArrayLike<number>, count: number): LodCover {
  /** the squares of the lines' distances, `Infinity` past `within` */
  function getDistances(views: readonly LodView[], stride: number, within: number) {
    const out = new Float32Array(views.reduce((n, { nx, ny }) => n + nx * ny, 0)).fill(Infinity);
    const most = within * within;
    let first = 0;
    for (const { u, v, x0, y0, sx, sy, nx, ny } of views) {
      const view = out.subarray(first, (first += nx * ny));
      for (let i = 0; i < count * 4; i += stride * 4) {
        const px = positions[i];
        const py = positions[i + 1];
        const pz = positions[i + 2];
        const x = (px * u[0] + py * u[1] + pz * u[2] - x0) / sx;
        const y = (px * v[0] + py * v[1] + pz * v[2] - y0) / sy;
        const a0 = Math.max(0, Math.floor(x - within / sx));
        const a1 = Math.min(nx - 1, Math.floor(x + within / sx));
        const b1 = Math.min(ny - 1, Math.floor(y + within / sy));
        for (let b = Math.max(0, Math.floor(y - within / sy)); b <= b1; ++b) {
          for (let a = a0; a <= a1; ++a) {
            const l = b * nx + a;
            const dx = (a + lineOffsets[l * 2] - x) * sx;
            const dy = (b + lineOffsets[l * 2 + 1] - y) * sy;
            const d = dx * dx + dy * dy;
            if (d <= most && d < view[l]) view[l] = d;
          }
        }
      }
    }
    return out;
  }

  /** the views, `margin` past the items: lines about `radius` apart or more (nearer ones cost large items more each) */
  function getViews(radius: number, margin: number): LodView[] {
    return Directions.slice(0, count > ManyItems ? 1 : undefined).map(({ u, v }) => {
      const [x0, x1] = getExtent(u);
      const [y0, y1] = getExtent(v);
      const w = x1 - x0 + 2 * margin;
      const h = y1 - y0 + 2 * margin;
      const apart = Math.min(radius, (Math.max(x1 - x0, y1 - y0) + 2 * radius) / LeastLines);
      const nx = Math.min(Lines, Math.ceil(w / apart));
      const ny = Math.min(Lines, Math.ceil(h / apart));
      return { u, v, x0: x0 - margin, y0: y0 - margin, sx: w / nx, sy: h / ny, nx, ny };
    });
  }

  const extents = new Map<readonly number[], readonly [min: number, max: number]>();
  function getExtent(axis: readonly number[]) {
    let extent = extents.get(axis);
    if (!extent) {
      let min = Infinity;
      let max = -Infinity;
      for (let i = 0; i < count * 4; i += 4) {
        const d = positions[i] * axis[0] + positions[i + 1] * axis[1] + positions[i + 2] * axis[2];
        if (d < min) min = d;
        if (d > max) max = d;
      }
      extents.set(axis, (extent = [min, max]));
    }
    return extent;
  }

  /** how many items each of a level's stands for: all of them where it has one alone */
  const getShare = (stride: number) => (count > 0 ? count / Math.ceil(count / Math.max(1, stride)) : 1);

  function measure(strides: readonly number[], radius: number) {
    const shares = strides.map(getShare);
    const largest = Math.max(...shares);
    if (!(largest > 1)) return shares;
    // at most as where none hides another: as much area in all
    const views = getViews(radius, radius * Math.sqrt(largest));
    let covered = 0;
    for (const d of getDistances(views, 1, radius)) if (d < Infinity) covered += 1;
    return shares.map((share, j) => {
      const most = Math.sqrt(share);
      if (share <= 1 || covered < LeastCovered) return most;
      const distance = getDistances(views, strides[j], radius * most).sort()[covered - 1];
      return Math.min(most, Math.sqrt(distance) / radius);
    });
  }

  let last: { key: string; scales: readonly number[] } | undefined;
  return {
    getScales(strides, radius) {
      if (!(radius > 0)) return strides.map((s) => Math.cbrt(getShare(s)));
      const key = `${radius} ${strides}`;
      if (last?.key !== key) last = { key, scales: measure(strides, radius) };
      return last.scales;
    },
  };
}
