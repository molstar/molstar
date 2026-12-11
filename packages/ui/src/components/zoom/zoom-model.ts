/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { clamp } from '@molstar/core/math/interpolate';
import { type ReadonlyState, State } from '@molstar/core/reactive';

// A drawing's view (zoom §1), DOM-free: a translation and a scale over a box, so the same math serves a view, a test
// and a headless host.

/** A rectangle: the content's bounds (the drawing's units), or a view box. */
export interface ZoomRect {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

/** A point in the box, in pixels from its top left corner. */
export interface ZoomPoint {
  readonly x: number;
  readonly y: number;
}

/** A box's size, in pixels. */
export interface ZoomSize {
  readonly width: number;
  readonly height: number;
}

/**
 * The transform from the drawing's units to the box's pixels: a point `p` of the drawing is at `p * k + (x, y)` in the
 * box.
 */
export interface ZoomTransform {
  readonly x: number;
  readonly y: number;
  readonly k: number;
}

/** The scales a view keeps to, as multiples of the scale that fits the content (`fit`). */
export interface ZoomRange {
  readonly min: number;
  readonly max: number;
}

/** 0.1 to 8 times the fit (zoom § Configuration). */
export const DefaultZoomRange: ZoomRange = { min: 0.1, max: 8 };

/** The room `fit` leaves around the content, in pixels on each side (zoom § Configuration). */
export const ZoomFitPadding = 16;

/** A rectangle the view box is written into, number by number (an `SVGRect`: the `<svg>`'s `viewBox.baseVal`). */
export interface ZoomRectTarget {
  x: number;
  y: number;
  width: number;
  height: number;
}

/** A drawing's view (`zoomModel`). */
export interface ZoomModel {
  /**
   * The transform, told at every change. Its value is the model's own record, changed in place (a pan allocates
   * nothing): read its fields when told, copy it to keep it.
   */
  readonly transform: ReadonlyState<ZoomTransform>;
  /** The scale (`transform`'s `k`), told when it changes: what a pan leaves alone. */
  readonly scale: ReadonlyState<number>;
  /** The box's size (pixels); 0 by 0 until it is given. */
  readonly box: ZoomSize;
  /** The scale that fits the content's last bounds in the box: what `range` is a multiple of (1 before a fit). */
  readonly fitScale: number;
  /** The scales kept to, as multiples of `fitScale`; a new range clamps the scale to it, about the box's centre. */
  range: ZoomRange;
  /**
   * The box's size changed: the point at its centre stays at its centre, the scale stays; the fit scale follows (the
   * last bounds fitted in the new box) and the scale is clamped to the range it gives, about the centre. A box that
   * goes empty and comes back (a pane folded, a tab hidden) keeps the view; only a fit that waits for a box fits then.
   */
  resize(width: number, height: number): void;
  /**
   * Frames `bounds` in `box` (default the current box) with `padding` pixels around (default `ZoomFitPadding`): the
   * content centred at the largest scale that fits, which becomes the fit scale. Kept for when the box is empty: the
   * first `resize` to a size fits then. Bounds that are not finite or have a negative size (an empty drawing) are
   * ignored: the transform stays (at the first fit, the drawing's origin centred at scale 1).
   */
  fit(bounds: ZoomRect, box?: ZoomSize, padding?: number): void;
  /**
   * Scales by `factor` about `point` (box pixels), kept within the range: the drawing's point under it stays. Returns
   * whether the scale changed (false at the range's limit).
   */
  zoomAt(point: ZoomPoint, factor: number): boolean;
  /** Scales by `factor` about the box's centre; whether the scale changed. */
  zoomBy(factor: number): boolean;
  /** Moves the drawing by (`dx`, `dy`) box pixels. */
  panBy(dx: number, dy: number): void;
  /** The view box (`x y width height`, the drawing's units) for an `<svg>`'s `viewBox` attribute. */
  viewBox(): string;
  /** Writes the view box into `rect` number by number: no string made (an `SVGRect`, the `<svg>`'s `viewBox.baseVal`). */
  writeViewBox(rect: ZoomRectTarget): void;
}

/** The drawing's view over a box (zoom §1): pan, zoom about a point within `range`, fit. */
export function zoomModel(options: { range?: ZoomRange } = {}): ZoomModel {
  // The transform's one record, written in place: told by a state that never compares (a pan allocates nothing).
  const t = { x: 0, y: 0, k: 1 };
  const transform = new State<ZoomTransform>(t, () => false);
  const scale = new State(1);
  const box = { width: 0, height: 0 };
  let fitScale = 1;
  let range = options.range ?? DefaultZoomRange;
  /** The last bounds fitted and their padding: the fit scale follows the box; a fit waits for a box. */
  let fitted: { bounds: ZoomRect; padding: number } | undefined;
  let fitWaits = false;

  const tell = () => {
    transform.set(t);
    scale.set(t.k);
  };
  const scaleFor = (bounds: ZoomRect, size: ZoomSize, padding: number) => {
    const w = Math.max(1, size.width - 2 * padding);
    const h = Math.max(1, size.height - 2 * padding);
    // a point or a line has no size to fit: its other side, or 1
    const bw = bounds.width > 0 ? bounds.width : 0;
    const bh = bounds.height > 0 ? bounds.height : 0;
    if (!bw && !bh) return 1;
    return Math.min(bw ? w / bw : Infinity, bh ? h / bh : Infinity);
  };
  const clampScale = (k: number) => clamp(k, range.min * fitScale, range.max * fitScale);

  const fitNow = (bounds: ZoomRect, padding: number) => {
    fitScale = scaleFor(bounds, box, padding);
    t.k = fitScale;
    t.x = box.width / 2 - (bounds.x + bounds.width / 2) * t.k;
    t.y = box.height / 2 - (bounds.y + bounds.height / 2) * t.k;
    tell();
  };

  const zoomAt = (px: number, py: number, factor: number) => {
    const k = clampScale(t.k * factor);
    if (k === t.k || !Number.isFinite(k) || k <= 0) return false;
    // the drawing's point under (px, py) before and after: (p - t) / k the same
    t.x = px - ((px - t.x) / t.k) * k;
    t.y = py - ((py - t.y) / t.k) * k;
    t.k = k;
    tell();
    return true;
  };
  /** The scale back within the range (a smaller box, a new range), about the box's centre. */
  const clampNow = () => {
    if (!(box.width > 0 && box.height > 0) || clampScale(t.k) === t.k) return false;
    return zoomAt(box.width / 2, box.height / 2, clampScale(t.k) / t.k);
  };
  /** Bounds a fit can frame: finite, no negative size. */
  const framable = (b: ZoomRect) =>
    Number.isFinite(b.x) &&
    Number.isFinite(b.y) &&
    Number.isFinite(b.width) &&
    Number.isFinite(b.height) &&
    b.width >= 0 &&
    b.height >= 0;
  const Origin: ZoomRect = { x: 0, y: 0, width: 0, height: 0 };

  return {
    transform: transform.asReadonly,
    scale: scale.asReadonly,
    box,
    get fitScale() {
      return fitScale;
    },
    get range() {
      return range;
    },
    set range(r: ZoomRange) {
      range = r;
      clampNow();
    },
    resize(width, height) {
      if (width === box.width && height === box.height) return;
      // the drawing's point at the centre stays there
      t.x += (width - box.width) / 2;
      t.y += (height - box.height) / 2;
      box.width = width;
      box.height = height;
      if (!(width > 0 && height > 0)) return;
      // only a fit that waits for a box fits now: a box back from empty keeps the person's view
      if (fitted && fitWaits) {
        fitWaits = false;
        fitNow(fitted.bounds, fitted.padding);
        return;
      }
      if (fitted) fitScale = scaleFor(fitted.bounds, box, fitted.padding);
      if (!clampNow()) tell();
    },
    fit(bounds, size, padding = ZoomFitPadding) {
      if (!framable(bounds)) {
        // an empty drawing: the view stays; the first fit centres the drawing's origin
        if (fitted) return;
        bounds = Origin;
      }
      fitted = { bounds, padding };
      if (size) {
        box.width = size.width;
        box.height = size.height;
      }
      if (!(box.width > 0 && box.height > 0)) {
        fitWaits = true;
        return;
      }
      fitWaits = false;
      fitNow(bounds, padding);
    },
    zoomAt: (point, factor) => zoomAt(point.x, point.y, factor),
    zoomBy: (factor) => zoomAt(box.width / 2, box.height / 2, factor),
    panBy(dx, dy) {
      if (!dx && !dy) return;
      t.x += dx;
      t.y += dy;
      transform.set(t);
    },
    viewBox() {
      const k = t.k;
      return `${-t.x / k} ${-t.y / k} ${box.width / k} ${box.height / k}`;
    },
    writeViewBox(rect) {
      const k = t.k;
      rect.x = -t.x / k;
      rect.y = -t.y / k;
      rect.width = box.width / k;
      rect.height = box.height / k;
    },
  };
}
