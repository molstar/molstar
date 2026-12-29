/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { getLodFadeWidths, getLodShare, type LodUnit } from '../gl/lod-range.js';

/**
 * Which representations show together and how they overlap, by distance from the camera plane (Å) or by size on
 * screen (`LodUnit`, `handOverScreen`): each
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

  /** a layer at no distance: from past any scene on */
  export const Never: Readonly<Vec3> = Vec3.create(1e30, 0, 0);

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

  /**
   * `handOver` by size on screen (`lodUnit` screen): `boundaries` in Å a CSS pixel (`toScreen`), `overlap` a share of
   * each, up to 1: 0.4 fades from a fifth before a boundary to a fifth past it. By share, not by width, as a boundary far out is
   * passed as fast by a zoom as a near one
   */
  export function handOverScreen(boundaries: readonly number[], overlap: number, until?: number): Vec3[] {
    const share = Math.max(overlap, 0);
    const lower = 1 - share / 2;
    const upper = 1 + share / 2;
    if (share > 1) throw new Error(`an overlap (${overlap}) of more than the boundary`);
    boundaries.forEach((b, i) => {
      if (!(b > 0)) throw new Error(`a boundary (${b}) at or before the camera`);
      if (i > 0 && b * lower < boundaries[i - 1] * upper) {
        throw new Error(`boundaries ${boundaries[i - 1]} and ${b} closer than the overlap`);
      }
    });
    if (until !== undefined) {
      if (!(until > 0)) throw new Error(`an end (${until}) at or before the camera`);
      const last = boundaries.length ? boundaries[boundaries.length - 1] : 0;
      if ((until * lower) / upper < last * upper) {
        throw new Error(`the end (${until}) closer to the last boundary than the overlap`);
      }
    }
    if (boundaries.length === 0) {
      return [until === undefined ? Vec3.clone(Always) : Vec3.create(BehindCamera, until, share)];
    }
    return Array.from({ length: boundaries.length + 1 }, (_, i) =>
      Vec3.create(
        i === 0 ? BehindCamera : boundaries[i - 1] * lower,
        i === boundaries.length ? (until ?? 0) : boundaries[i] * upper,
        share,
      ),
    );
  }

  /** Whether a band is at every distance, whatever its overlap (`Always`) */
  export function isEndlessBand(lod: ArrayLike<number>) {
    return lod[0] === 0 && lod[1] === 0;
  }

  /** a band's ends and how wide it fades there; from the camera on: `BehindCamera`, to any distance: `Infinity` */
  function getEnds([min, max, overlap]: Readonly<Vec3>, unit: LodUnit) {
    const isAlways = isEndlessBand([min, max]);
    const [fadeIn, fadeOut] = isAlways ? [0, 0] : getLodFadeWidths(min, max, overlap, unit);
    return {
      min: isAlways ? BehindCamera : min,
      max: max > 0 ? max : Infinity,
      fadeIn,
      fadeOut,
    };
  }

  /**
   * What of the band `lod` none of `bands` draws: the band of what stands in where no other layer shows. It hands over
   * to each of them as layers do (`handOver`), every pixel by one of the two where their overlaps are the same; where
   * they are not some pixels by both, never by none. `Never` where they draw all of it. One band: where another draws
   * only a middle part of it, that part stays
   */
  export function without(lod: Readonly<Vec3>, bands: readonly Readonly<Vec3>[], unit: LodUnit = 'distance'): Vec3 {
    const others = bands.filter((o) => o[0] < Never[0]);
    const getOverlap = (l: Readonly<Vec3>) => (unit === 'screen' ? getLodShare(l[2]) : Math.max(l[2], 0));
    let { min, max } = getEnds(lod, unit);
    // of no ends none of its own: the others', to hand over to them exactly
    const isEndless = min === BehindCamera && max === Infinity;
    const overlap = getOverlap((isEndless && others.find((o) => !isEndlessBand(o))) || lod);
    // where a fade over the overlap ends that starts at `d`, and the other way
    const ratio = (1 + overlap / 2) / (1 - overlap / 2);
    const fadeFrom = (d: number) => (unit === 'screen' ? d * ratio : d + overlap);
    const fadeTo = (d: number) => (unit === 'screen' ? d / ratio : d - overlap);
    let isCut = false;
    // again until none cuts more: what one leaves another may draw
    for (let changed = true; changed; ) {
      changed = false;
      for (const other of others) {
        const o = getEnds(other, unit);
        // of the same overlap, in as the other goes out; of another, only what the other draws whole counts
        const isAlike = Math.abs(getOverlap(other) - overlap) < 1e-6;
        const oMin = o.min === BehindCamera || isAlike ? o.min : o.min + o.fadeIn;
        const oMax = isAlike ? o.max : o.max - o.fadeOut;
        // each end's own: none at one there is not (`BehindCamera`, `Infinity`)
        const near = min === BehindCamera ? min : min + Math.abs(min) * 1e-6;
        const far = max === Infinity ? max : max * (1 - 1e-6);
        const fromNear = oMin <= near;
        const toFar = oMax >= far;
        if (fromNear && toFar) return Vec3.clone(Never);
        if (fromNear && oMax > min) {
          const from = fadeTo(oMax);
          if (from > near) {
            min = from;
            changed = isCut = true;
          }
        } else if (toFar && oMin < max) {
          const to = fadeFrom(oMin);
          if (to < far) {
            max = to;
            changed = isCut = true;
          }
        }
      }
      if (min >= max) return Vec3.clone(Never);
    }
    if (!isCut) return Vec3.clone(lod);
    // from 0 to any distance would read as `Always`, faded in nowhere
    return max === Infinity ? Vec3.create(min || 1e-6, 0, overlap) : Vec3.create(min, max, overlap);
  }

  /** The Å a CSS pixel covers at distance `d` (Å) of a view of `fov` (radians) on a canvas `height` CSS pixels high */
  export function toScreen(d: number, fov: number, height: number) {
    return (d * 2 * Math.tan(fov / 2)) / height;
  }

  function smoothstep(e0: number, e1: number, x: number) {
    const t = Math.min(Math.max((x - e0) / (e1 - e0), 0), 1);
    return t * t * (3 - 2 * t);
  }

  /**
   * whether a band draws a pixel of dither threshold `at` (`Thresholds`) at `d`, both in `unit`: `fadeLod`'s mirror
   */
  export function draws(lod: Readonly<Vec3>, d: number, at: number, unit: LodUnit = 'distance'): boolean {
    const [min, max, overlap] = lod;
    if (min === 0 && max === 0) return true;
    const bounded = max > 0;
    if (d < min || (bounded && d > max)) return false;
    if (overlap <= 0) return true;
    // fading in after its min: dropped where the threshold is at or past the share (`isOtherLevel(at, 1 + t)`)
    const [fadeIn, fadeOut] = getLodFadeWidths(min, max, overlap, unit);
    if (d < min + fadeIn && at >= smoothstep(min, min + fadeIn, d)) return false;
    // fading out before its max: dropped where the threshold is below the share (`isOtherLevel(at, -1 - t)`)
    if (bounded && d > max - fadeOut && at < smoothstep(max - fadeOut, max, d)) return false;
    return true;
  }

  /** the share of pixels a band draws at `d` (of 16, the dither's) */
  export function share(lod: Readonly<Vec3>, d: number, unit?: LodUnit): number {
    let n = 0;
    for (const at of Thresholds) if (draws(lod, d, at, unit)) n += 1;
    return n / Thresholds.length;
  }

  /**
   * The shares of a group's color at `size` (Å a CSS pixel) by levels of color ending at `ends` (near to far, each mixed
   * into the next over `overlap`, a share of its end), then of the color after them: they sum to 1. `has` whether a level
   * has a color for it (else the next one's). The mirror of the shaders' `siteColorLevels`: a mix, not the bands' dither,
   * by one curve with them, so a level and a band given one end and overlap change together
   */
  export function colorShares(
    ends: readonly number[],
    overlap: number,
    size: number,
    has?: readonly boolean[],
  ): number[] {
    const half = Math.max(Math.min(Math.max(overlap, 0), 1) / 2, 1e-4);
    let rest = 1;
    const out = ends.map((end, i) => {
      const own = has && !has[i] ? 0 : rest * (1 - smoothstep(end * (1 - half), end * (1 + half), size));
      rest -= own;
      return own;
    });
    out.push(rest);
    return out;
  }

  /** at a distance, of the dither's 16 thresholds: those no layer draws (holes), those several do (doubles) */
  export interface Coverage {
    d: number;
    shares: number[];
    holes: number;
    doubles: number;
  }

  /** each layer's share at `d`, and the thresholds no layer and several layers draw */
  export function coverage(lods: readonly Readonly<Vec3>[], d: number, unit?: LodUnit): Coverage {
    let holes = 0;
    let doubles = 0;
    for (const at of Thresholds) {
      let n = 0;
      for (const lod of lods) if (draws(lod, d, at, unit)) n += 1;
      if (n === 0) holes += 1;
      else if (n > 1) doubles += 1;
    }
    return { d, shares: lods.map((lod) => share(lod, d, unit)), holes, doubles };
  }

  /**
   * The distances from `from` to `to` (every `step` off the band ends, and just inside and outside each) where layers
   * meant to draw every pixel once (a hand-over) do not: a pixel no layer draws or several do. Empty where they hand
   * over exactly. A band end itself is left out: two bands meeting there with no overlap both draw at that one distance. In `unit`; by
   * size on screen ends of two bands may differ in their last digits, a rounding no pixel shows
   */
  export function check(
    lods: readonly Readonly<Vec3>[],
    from: number,
    to: number,
    step = 1,
    unit: LodUnit = 'distance',
  ): Coverage[] {
    const ds = new Set<number>();
    const ends = lods.flatMap(([min, max, overlap]) => {
      const [fadeIn, fadeOut] = getLodFadeWidths(min, max, overlap, unit);
      return [min, max, min + fadeIn, max - fadeOut];
    });
    for (let d = from; d <= to; d += step) if (!ends.includes(d)) ds.add(d);
    const eps = 1e-3;
    for (const end of ends) {
      if (end <= 0) continue;
      const e = unit === 'screen' ? end * eps : eps;
      for (const d of [end - e, end + e]) if (d >= from && d <= to) ds.add(d);
    }
    const out: Coverage[] = [];
    for (const d of [...ds].sort((a, b) => a - b)) {
      const c = coverage(lods, d, unit);
      if (c.holes > 0 || c.doubles > 0) out.push(c);
    }
    return out;
  }
}
