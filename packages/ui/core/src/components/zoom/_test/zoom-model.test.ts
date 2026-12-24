/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { DefaultZoomRange, zoomModel } from '../zoom-model.js';

// The drawing's view (zoom §1), DOM-free: a translation and a scale over a box; zoom about a point keeps the point;
// the range is a multiple of the fit; fit frames the bounds; pan moves; the view box follows.

/** A small deterministic generator (mulberry32). */
function random(seed: number) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** The drawing's point under a box point, by the transform. */
const under = (m: ReturnType<typeof zoomModel>, px: number, py: number) => {
  const t = m.transform.value;
  return { x: (px - t.x) / t.k, y: (py - t.y) / t.k };
};

describe('zoomModel', () => {
  it('fit centres the bounds at the largest scale that fits, padding around', () => {
    const m = zoomModel();
    m.fit({ x: 100, y: 50, width: 200, height: 100 }, { width: 432, height: 432 }, 16);
    // 400 px across for 200 units: 2 px a unit (the height leaves room)
    expect(m.scale.value).toBe(2);
    expect(m.fitScale).toBe(2);
    expect(under(m, 216, 216)).toEqual({ x: 200, y: 100 });
    expect(m.viewBox()).toBe('92 -8 216 216');
  });

  it('fit waits for a box: the first size fits', () => {
    const m = zoomModel();
    m.fit({ x: 0, y: 0, width: 10, height: 10 });
    expect(m.scale.value).toBe(1);
    m.resize(132, 132);
    expect(m.scale.value).toBe(10);
    expect(under(m, 66, 66)).toEqual({ x: 5, y: 5 });
  });

  it('zoomAt keeps the point under it (a seeded property)', () => {
    const rnd = random(17);
    const m = zoomModel();
    m.fit({ x: -50, y: -20, width: 300, height: 120 }, { width: 640, height: 360 });
    for (let i = 0; i < 500; i++) {
      const p = { x: rnd() * 640, y: rnd() * 360 };
      const before = under(m, p.x, p.y);
      m.zoomAt(p, 0.25 + rnd() * 3.75);
      const after = under(m, p.x, p.y);
      expect(after.x).toBeCloseTo(before.x, 6);
      expect(after.y).toBeCloseTo(before.y, 6);
      if (i % 7 === 0) m.panBy((rnd() - 0.5) * 100, (rnd() - 0.5) * 100);
      const k = m.scale.value / m.fitScale;
      expect(k).toBeGreaterThanOrEqual(DefaultZoomRange.min - 1e-9);
      expect(k).toBeLessThanOrEqual(DefaultZoomRange.max + 1e-9);
    }
  });

  it('the scale is clamped to the range, a multiple of the fit; the range is the caller’s', () => {
    const m = zoomModel();
    m.fit({ x: 0, y: 0, width: 100, height: 100 }, { width: 132, height: 132 });
    m.zoomBy(1000);
    expect(m.scale.value).toBe(8);
    m.zoomBy(1e-6);
    expect(m.scale.value).toBeCloseTo(0.1, 12);
    const own = zoomModel({ range: { min: 0.5, max: 2 } });
    own.fit({ x: 0, y: 0, width: 100, height: 100 }, { width: 132, height: 132 });
    own.zoomBy(10);
    expect(own.scale.value).toBe(2);
    own.range = { min: 1, max: 4 };
    own.zoomBy(10);
    expect(own.scale.value).toBe(4);
  });

  it('panBy moves the drawing; the scale stays and is not told', () => {
    const m = zoomModel();
    m.fit({ x: 0, y: 0, width: 100, height: 100 }, { width: 132, height: 132 });
    let scales = 0;
    let transforms = 0;
    const s1 = m.scale.subscribe(() => scales++);
    const s2 = m.transform.subscribe(() => transforms++);
    scales = transforms = 0;
    const before = under(m, 10, 10);
    m.panBy(5, -3);
    const after = under(m, 15, 7);
    expect(after).toEqual(before);
    expect(transforms).toBe(1);
    expect(scales).toBe(0);
    // the same record, changed in place
    const record = m.transform.value;
    m.panBy(1, 1);
    expect(m.transform.value).toBe(record);
    expect(transforms).toBe(2);
    s1.unsubscribe();
    s2.unsubscribe();
  });

  it('a resize keeps the centre and the scale; the fit scale follows the box', () => {
    const m = zoomModel();
    m.fit({ x: 0, y: 0, width: 100, height: 100 }, { width: 132, height: 132 });
    m.zoomBy(2);
    const centre = under(m, 66, 66);
    m.resize(232, 132);
    expect(m.scale.value).toBe(2);
    expect(under(m, 116, 66)).toEqual(centre);
    m.resize(232, 232);
    expect(m.fitScale).toBe(2);
  });

  it('writeViewBox writes the numbers viewBox() says', () => {
    const m = zoomModel();
    m.fit({ x: 10, y: 20, width: 30, height: 40 }, { width: 300, height: 200 });
    m.zoomAt({ x: 40, y: 70 }, 1.7);
    m.panBy(11, -7);
    const rect = { x: 0, y: 0, width: 0, height: 0 };
    m.writeViewBox(rect);
    expect(`${rect.x} ${rect.y} ${rect.width} ${rect.height}`).toBe(m.viewBox());
  });

  it('a box that goes empty and comes back keeps the view; only a waiting fit fits then', () => {
    const m = zoomModel();
    m.fit({ x: 0, y: 0, width: 100, height: 100 }, { width: 132, height: 132 });
    m.zoomBy(2);
    m.panBy(13, -7);
    const mine = { ...m.transform.value };
    m.resize(0, 0);
    m.resize(132, 132);
    expect({ ...m.transform.value }).toEqual(mine);
  });

  it('a smaller box clamps the scale about its centre, so a zoom in never zooms out; a new range clamps too', () => {
    const m = zoomModel();
    m.fit({ x: 0, y: 0, width: 100, height: 100 }, { width: 232, height: 232 });
    m.zoomBy(100);
    expect(m.scale.value).toBe(16);
    m.resize(132, 132);
    // fit 1: at most 8, the centre kept
    expect(m.scale.value).toBe(8);
    expect(under(m, 66, 66).x).toBeCloseTo(50, 9);
    const k = m.scale.value;
    m.zoomBy(1.5);
    expect(m.scale.value).toBeGreaterThanOrEqual(k);
    m.range = { min: 0.5, max: 2 };
    expect(m.scale.value).toBe(2);
    expect(under(m, 66, 66).x).toBeCloseTo(50, 9);
  });

  it('bounds not finite or of a negative size are ignored: the transform stays; at the first fit, the origin centred', () => {
    const m = zoomModel();
    m.fit({ x: Infinity, y: -Infinity, width: -Infinity, height: Number.NaN }, { width: 200, height: 100 });
    expect({ ...m.transform.value }).toEqual({ x: 100, y: 50, k: 1 });
    m.fit({ x: 0, y: 0, width: 168, height: 68 });
    const fitted = { ...m.transform.value };
    expect(fitted.k).toBe(1);
    m.fit({ x: 0, y: 0, width: -1, height: 5 });
    m.fit({ x: Number.NaN, y: 0, width: 1, height: 5 });
    expect({ ...m.transform.value }).toEqual(fitted);
    expect(Number.isFinite(m.transform.value.x)).toBe(true);
  });
});
