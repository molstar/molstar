/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';

/**
 * Which representations show together and how they overlap, by distance from the camera plane (Å): each
 * representation's `lod` param (min, max, overlap; `BaseGeometry.Params`) written from layers, and read back by a
 * mirror of the shaders' fade (`fadeLod`), so an app and a test know what a frame will show without drawing one.
 *
 * The fade is a dither of 16 thresholds a 4×4 block of pixels: a pixel in a band's overlap is drawn by a representation
 * where its threshold is past the fade's share. Two bands hand over exactly, every pixel by one of them, only where the
 * finer one's max less its overlap is the coarser one's min and both have the same overlap: `handOver` writes them so.
 */
export namespace VisualBands {
  /** a layer at every distance: no band (`lod` all 0) */
  export const Always: Readonly<Vec3> = Vec3.create(0, 0, 0);

  /**
   * the min of a layer drawn from the camera on: far behind it. Why: by instances (`lodFadeBy`) a copy is drawn by its
   * center, one centered behind the camera is in view by its size
   */
  export const BehindCamera = -1e6;

  /** the dither's thresholds, in order (the 4×4 matrix's values: `ditherThresholdAt`) */
  export const Thresholds: readonly number[] = Array.from({ length: 16 }, (_, k) => (k + 1) / 17);

  /**
   * The bands of `boundaries.length + 1` layers handing over at `boundaries` (ascending, above `overlap / 2`), each
   * hand-over `overlap` wide around its boundary: the first layer from the camera on, the last to any distance, or to
   * `until` (faded out over the overlap before it: nothing past it). Every pixel up to `until` is drawn by exactly one
   * layer (`check`)
   */
  export function handOver(boundaries: readonly number[], overlap: number, until?: number): Vec3[] {
    // an end of 0 or below would read as none (a max of 0: no max)
    if (until !== undefined && until <= 0) throw new Error(`an end (${until}) at or before the camera`);
    const last = boundaries.length ? boundaries[boundaries.length - 1] : 0;
    if (until !== undefined && until - Math.max(overlap, 0) < last + Math.max(overlap, 0) / 2) {
      throw new Error(`the end (${until}) closer to the last boundary than the overlap`);
    }
    if (boundaries.length === 0) {
      return [until === undefined ? Vec3.clone(Always) : Vec3.create(BehindCamera, until, Math.max(overlap, 0))];
    }
    const half = Math.max(overlap, 0) / 2;
    for (let i = 0; i < boundaries.length; ++i) {
      if (boundaries[i] - half <= 0) throw new Error(`a boundary (${boundaries[i]}) at or within half the overlap`);
      if (i > 0 && boundaries[i] - half < boundaries[i - 1] + half) {
        throw new Error(`boundaries ${boundaries[i - 1]} and ${boundaries[i]} closer than the overlap`);
      }
    }
    const bands: Vec3[] = [];
    for (let i = 0; i <= boundaries.length; ++i) {
      // the first from before the camera: no fade in at its near end (a min of 0 with an overlap would fade there)
      const min = i === 0 ? BehindCamera : boundaries[i - 1] - half;
      // the last to `until`, else unbounded (a max of 0)
      const max = i === boundaries.length ? (until ?? 0) : boundaries[i] + half;
      bands.push(Vec3.create(min, max, Math.max(overlap, 0)));
    }
    return bands;
  }

  function smoothstep(e0: number, e1: number, x: number) {
    const t = Math.min(Math.max((x - e0) / (e1 - e0), 0), 1);
    return t * t * (3 - 2 * t);
  }

  /** whether a band draws a pixel of dither threshold `at` (`Thresholds`) at distance `d`: `fadeLod`'s mirror */
  export function draws(lod: Readonly<Vec3>, d: number, at: number): boolean {
    const [min, max, overlap] = lod;
    if (min === 0 && max === 0) return true;
    const bounded = max > 0;
    if (d < min || (bounded && d > max)) return false;
    if (overlap <= 0) return true;
    // fading in after its min: dropped where the threshold is at or past the share (`isOtherLevel(at, 1 + t)`)
    if (d < min + overlap && at >= smoothstep(min, min + overlap, d)) return false;
    // fading out before its max: dropped where the threshold is below the share (`isOtherLevel(at, -1 - t)`)
    if (bounded && d > max - overlap && at < smoothstep(max - overlap, max, d)) return false;
    return true;
  }

  /** the share of pixels a band draws at distance `d` (of 16, the dither's) */
  export function share(lod: Readonly<Vec3>, d: number): number {
    let n = 0;
    for (const at of Thresholds) if (draws(lod, d, at)) n += 1;
    return n / Thresholds.length;
  }

  /** at a distance, of the dither's 16 thresholds: those no layer draws (holes), those several do (doubles) */
  export interface Coverage {
    d: number;
    shares: number[];
    holes: number;
    doubles: number;
  }

  /** each layer's share at distance `d`, and the thresholds no layer and several layers draw */
  export function coverage(lods: readonly Readonly<Vec3>[], d: number): Coverage {
    let holes = 0;
    let doubles = 0;
    for (const at of Thresholds) {
      let n = 0;
      for (const lod of lods) if (draws(lod, d, at)) n += 1;
      if (n === 0) holes += 1;
      else if (n > 1) doubles += 1;
    }
    return { d, shares: lods.map((lod) => share(lod, d)), holes, doubles };
  }

  /**
   * The distances from `from` to `to` (every `step` off the band ends, and just inside and outside each) where layers
   * meant to draw every pixel once (a hand-over) do not: a pixel no layer draws or several do. Empty where they hand
   * over exactly. A band end itself is left out: two bands meeting there with no overlap both draw at that one distance
   */
  export function check(lods: readonly Readonly<Vec3>[], from: number, to: number, step = 1): Coverage[] {
    const ds = new Set<number>();
    const ends = lods.flatMap(([min, max, overlap]) => [min, max, min + overlap, max - overlap]);
    for (let d = from; d <= to; d += step) if (!ends.includes(d)) ds.add(d);
    const eps = 1e-3;
    for (const [min, max, overlap] of lods) {
      for (const end of [min, max, min + overlap, max - overlap]) {
        if (end <= 0) continue;
        for (const d of [end - eps, end + eps]) if (d >= from && d <= to) ds.add(d);
      }
    }
    const out: Coverage[] = [];
    for (const d of [...ds].sort((a, b) => a - b)) {
      const c = coverage(lods, d);
      if (c.holes > 0 || c.doubles > 0) out.push(c);
    }
    return out;
  }
}
