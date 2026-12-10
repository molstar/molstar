/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A ring beside the linear section it leads (_spec/README.md "Render", Section layouts, Beside; Rings layout, Beside):
// the ring's square at the start of its follower's band, its diameter the follower's tracks' height (or px), the
// follower's label column and tracks after it and the gap, the stacking skipping the ring; its hits the rings layout's
// through the warp, its window over the rings' band (EC-113: the follower shows the ring's window; EC-114: the ring
// leads only through its window); drawn alike by the canvas's lists and the SVG export.

import type { Node } from '@molstar/core/repr/tree';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { beforeAll, describe, expect, it } from 'vitest';
import { type Frame, hitView, loadBeside, PlacePoint, type RingPlacement, recordDrawLists } from '../index.js';
import { renderSvg } from '../render-svg.js';
import { settle } from './helpers.js';
import { RingFeatures, RingLength, ringLetters } from './rings-fixtures.js';

const Size = { width: 640, height: 400 };
const Ring = '/views/v/ring';
const Viewports = { [Ring]: { start: 100, end: 200 } };

/** A ring beside its detail (features, letters, values-free); `ring` its params over `beside: start`. */
function besideSpec(ring: Record<string, unknown> = {}, beside = true): Node {
  const b = createSeqSpec({ title: 'beside' });
  const c = b.data.sequence('construct', { alphabet: 'dna', letters: ringLetters(), cyclic: true });
  const f = b.data.ranges('features', { target: c, rows: RingFeatures });
  b.views.view('v', (v) => {
    const r = v.section('ring', { of: c, layout: 'rings', ...(beside ? { beside: 'start' as const } : {}), ...ring });
    r.track('features').layer('features', { type: 'ranges', data: f });
    const d = v.section('detail', { of: c, follow: r });
    d.track('features').layer('features', { type: 'ranges', data: f });
    d.track('letters').layer('letters', { type: 'letters' });
    d.track('ruler').layer('ruler', { type: 'ruler' });
  });
  return b.build();
}

const sectionOf = (f: Frame, address: string) => f.layout.sections.find((s) => s.section.address === address)!;

/** The page point of a unit on the ring, `y` px into its rings. */
function onRing(p: RingPlacement, unit: number, y: number) {
  p.warp.map(p.frameX(unit), y);
  return { x: p.warp.px, y: p.warp.py };
}

describe('a ring beside the linear section it leads', () => {
  beforeAll(() => loadBeside());

  it('lies in its follower’s band at its start, its diameter the band’s; the label column and tracks after it', async () => {
    const s = await settle(besideSpec());
    const f = await s.frame({ size: Size, viewports: Viewports });
    const ring = sectionOf(f, Ring);
    const detail = sectionOf(f, '/views/v/detail');
    const p = ring.placement as RingPlacement;
    const inset = f.layout.config.inset;
    const tracks = detail.tracks;
    const bandTop = tracks[0].well.y;
    const last = tracks[tracks.length - 1].well;
    const band = last.y + last.height - bandTop;
    // the ring's square: the follower's band's height, at the view's inset, on the band
    expect(ring.beside).toBe(true);
    expect(p.box.width).toBeCloseTo(band, 6);
    expect(p.box.height).toBeCloseTo(band, 6);
    expect(p.box.x).toBe(inset);
    expect(p.box.y).toBeCloseTo(bandTop, 6);
    expect(p.r * 2).toBeCloseTo(band, 6);
    expect(p.cx).toBeCloseTo(inset + band / 2, 6);
    expect(p.cy).toBeCloseTo(bandTop + band / 2, 6);
    // the follower's label column after the ring and the gap; its tracks after the column, to the view's right edge
    expect(detail.config.inset).toBeCloseTo(inset + band + 4, 6);
    const stacked = await (await settle(besideSpec({}, false))).frame({ size: Size, viewports: Viewports });
    const own = sectionOf(stacked, '/views/v/detail').tracks[0].box;
    expect(tracks[0].box.x).toBeCloseTo(own.x + band + 4, 6);
    expect(tracks[0].box.x).toBeGreaterThan(p.box.x + p.box.width + 4);
    expect(tracks[0].box.x + tracks[0].box.width).toBeCloseTo(own.x + own.width, 6);
    expect(detail.axis!.x0).toBeCloseTo(tracks[0].box.x, 6);
    // the stacking skipped the ring: the follower first at the top, the ring after it in the layout's sections
    expect(f.layout.sections.map((x) => x.section.address)).toEqual(['/views/v/detail', Ring]);
    expect(detail.y).toBe(inset);
    // no title, no labels unless the section says so
    expect(p.title).toBe('');
    expect(p.labels.m).toBe(0);
    expect(f.layout.issues.filter((i) => i.severity !== 'info')).toEqual([]);
  });

  it('takes a px `height` as given, and the section’s `center` and `labels`', async () => {
    const s = await settle(besideSpec({ height: 40, center: 'title' }));
    const f = await s.frame({ size: Size, viewports: Viewports });
    const p = sectionOf(f, Ring).placement as RingPlacement;
    expect(p.box.width).toBe(40);
    expect(p.r).toBe(20);
    expect(p.title).toBe('construct');
    expect(sectionOf(f, '/views/v/detail').config.inset).toBe(f.layout.config.inset + 44);
  });

  it('EC-113, EC-114: the follower shows the ring’s window, which it leads only through; the ring is stacked without `beside`', async () => {
    const s = await settle(besideSpec());
    const f = await s.frame({ size: Size, viewports: Viewports });
    const detail = sectionOf(f, '/views/v/detail');
    expect(detail.axis!.u0).toBeCloseTo(100, 6);
    expect(detail.axis!.u1).toBeCloseTo(200, 6);
    const stacked = await settle(besideSpec({}, false));
    const g = await stacked.frame({ size: Size, viewports: Viewports });
    expect(g.layout.sections.map((x) => x.section.address)).toEqual([Ring, '/views/v/detail']);
    expect(sectionOf(g, Ring).beside).toBeUndefined();
  });

  it('hits through the rings layout offset into the band: the arc’s parts, the rest of the band `outside`', async () => {
    const s = await settle(besideSpec());
    const f = await s.frame({ size: Size, viewports: Viewports });
    const p = sectionOf(f, Ring).placement as RingPlacement;
    const mid = p.depth / 2;
    const at = (unit: number) => {
      const q = onRing(p, unit, mid);
      return hitView(f.layout, q.x, q.y);
    };
    expect(at(150)).toMatchObject({ target: 'window', part: 'body', section: 'ring', layer: Ring });
    expect(at(100)).toMatchObject({ target: 'window', part: 'start' });
    expect(at(200)).toMatchObject({ target: 'window', part: 'end' });
    expect(at(400)).toMatchObject({ target: 'window', part: 'outside', section: 'ring' });
    // the placement's own inverse: `at` the strip and band by angle, `offsetAt` the unit
    const q = onRing(p, 400, mid);
    const pt = new PlacePoint();
    expect(p.at([q.x, q.y], pt)).toBe(true);
    expect(pt.kind).toBe('data');
    expect(p.offsetAt(q.x, q.y)).toBeCloseTo(400, 0);
    expect(p.blockAt(q.x, q.y)).toBe(0);
    // the hole is nothing's; the follower's data is the follower's
    expect(hitView(f.layout, p.cx, p.cy)).toBeUndefined();
    const detail = sectionOf(f, '/views/v/detail');
    const box = detail.tracks[1].box;
    expect(hitView(f.layout, box.x + box.width / 2, box.y + box.height / 2)?.layer).toContain('/views/v/detail');
    expect(RingLength).toBe(600);
  });

  it('is drawn alike by the canvas’s lists and the SVG export, the window an arc only with `window`', async () => {
    const spec = besideSpec();
    const out = await renderSvg(spec, { size: Size, viewports: Viewports, window: true });
    const s = await settle(spec);
    const f = await s.frame({ size: Size, viewports: Viewports, figure: true, settled: true, windows: true });
    expect(recordDrawLists(out.lists)).toBe(recordDrawLists(f.lists));
    expect(out.lists.passes.window.opCount).toBeGreaterThan(0);
    expect(out.svg).toContain('<path');
    const live = await s.frame({ size: Size, viewports: Viewports });
    expect(live.lists.passes.window.opCount).toBeGreaterThan(0);
  });
});
