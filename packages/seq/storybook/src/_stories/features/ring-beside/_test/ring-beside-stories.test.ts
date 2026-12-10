/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Passes, type RingPlacement } from '@molstar/seq-core/render';
import type { SeqViewer } from '@molstar/seq-viewer/viewer';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { openExample } from '../../../examples/_test/draw-checks.js';
import { BesideBandConfig, BesideBlocks, BesideRegion, BesideRing, openRegion, RingBesideView } from '../view.js';

// Features › Ring beside its region, headless on a fake clock, composed as its story composes it (the view, the band's
// config, the opening): the 72 px ring at the band's start and the region's three tracks after it, a press on the ring
// moving the region's window there, the export drawing both. The layout's own tests are
// `core/src/render/_test/rings-beside.test.ts`; the viewer's `viewer/src/_test/ring-beside.test.ts`.

let viewer: SeqViewer | undefined;

afterEach(() => {
  viewer?.retire();
  viewer = undefined;
  vi.useRealTimers();
});

async function open(): Promise<SeqViewer> {
  viewer = await openExample(RingBesideView, { delayMs: 0, config: BesideBandConfig });
  viewer.resize(720);
  await vi.advanceTimersByTimeAsync(100);
  openRegion(viewer);
  await vi.advanceTimersByTimeAsync(100);
  viewer.draw();
  return viewer;
}

const sectionOf = (v: SeqViewer, address: string) =>
  v.frame!.layout.sections.find((s) => s.section.address === address)!;

describe('Features › Ring beside its region', () => {
  it('Short band: a 72 px ring of 24 blocks at the band’s start, the region’s three tracks after it', async () => {
    const v = await open();
    expect(v.frame!.layout.issues.filter((i) => i.severity === 'error')).toEqual([]);
    const ring = sectionOf(v, BesideRing);
    const region = sectionOf(v, BesideRegion);
    const p = ring.placement as RingPlacement;
    expect(ring.beside).toBe(true);
    expect(p.strips.n).toBe(24);
    expect(p.box.width).toBe(72);
    expect(p.box.x).toBe(0);
    expect(region.tracks.length).toBe(3);
    expect(region.config.inset).toBe(76);
    expect(region.tracks[0].box.x).toBeGreaterThan(76);
    expect(v.frame!.layout.height).toBe(72);
    // the region's three tracks (a ruler, genes, a density of values drawn), wholly in the band
    expect(region.tracks.map((t) => t.labelText)).toEqual(['ruler', 'Genes', 'Density']);
    expect(v.frame!.layout.issues).toEqual([]);
    // the density drawn: marks in its well, its values read over the assembly
    const well = region.tracks[2].well;
    const data = v.frame!.lists.passes.data;
    let marks = 0;
    for (let i = 0; i < data.rects.n; i++)
      if (data.rects.y[i] >= well.y && data.rects.y[i] < well.y + well.height) marks++;
    for (let i = 0; i < data.paths.pointCount; i++) {
      const y = data.paths.points[2 * i + 1];
      if (data.paths.points[2 * i] > well.x && y >= well.y && y <= well.y + well.height) marks++;
    }
    expect(marks).toBeGreaterThan(10);
    // the region's three tracks wholly in the band
    const last = region.tracks[2].well;
    expect(last.y + last.height).toBeLessThanOrEqual(72);
    // the region shows the ring's window: 40 Mb of the third block
    const w = v.view.get(BesideRegion)!;
    expect(w.end - w.start).toBeCloseTo(40e6, -3);
  });

  it('the ring is drawn whole inside the band: every primitive of it, in the canvas’s lists and in the SVG', async () => {
    const v = await open();
    const region = sectionOf(v, BesideRegion);
    const right = region.config.inset;
    const inside = (ys: number[]) => {
      expect(ys.length).toBeGreaterThan(100);
      for (const y of ys) {
        expect(y).toBeGreaterThanOrEqual(-0.5);
        expect(y).toBeLessThanOrEqual(72.5);
      }
    };
    // the canvas's lists: every path point at the ring's side (left of the region's column), every pass
    const canvas: number[] = [];
    const lists = v.frame!.lists;
    for (const pass of Passes) {
      const l = lists.passes[pass].paths;
      for (let i = 0; i < l.pointCount; i++) if (l.points[2 * i] < right) canvas.push(l.points[2 * i + 1]);
    }
    inside(canvas);
    const out = await v.renderSvg({ size: { width: 720, height: 72 }, window: true });
    const svg: number[] = [];
    for (const m of out.svg.matchAll(/<path d="([^"]*)"/g)) {
      const n = (m[1].match(/-?[\d.]+(?:e-?\d+)?/g) ?? []).map(Number);
      for (let i = 0; i + 1 < n.length; i += 2) if (n[i] < right) svg.push(n[i + 1]);
    }
    inside(svg);
  });

  it('a press on the ring moves the region’s window there', async () => {
    const v = await open();
    const p = sectionOf(v, BesideRing).placement as RingPlacement;
    let at = 0;
    for (let i = 0; i < 12; i++) at += BesideBlocks[i].length;
    const unit = at + BesideBlocks[12].length / 2;
    p.warp.map(p.frameX(unit), p.depth / 2);
    expect(v.input.down(p.warp.px, p.warp.py)).toBe(true);
    v.input.up();
    v.input.click(p.warp.px, p.warp.py);
    await vi.advanceTimersByTimeAsync(100);
    v.draw();
    const w = v.view.get(BesideRing)!;
    expect((w.start + w.end) / 2).toBeCloseTo(unit, -5);
    const region = sectionOf(v, BesideRegion);
    expect(region.axis!.u0).toBeCloseTo(w.start, -3);
    expect(v.selection.value.value.shown.parts.length).toBe(0);
  });

  it('the export draws the ring and the region', async () => {
    const v = await open();
    const out = await v.renderSvg({ size: { width: 720, height: 'auto' } });
    expect(out.svg).toContain('<path');
    expect(out.svg).toContain('Genes');
  });
});
