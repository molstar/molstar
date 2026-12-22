/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A ring's ruler (_spec/render-layer-types.md, `ruler`): at every size its labels are upright, clear of the ticks and
// of each other, and inside the ruler's own ring; its ring's depth comes from the hole before the data's rings.

import { describe, expect, it } from 'vitest';
import { type Frame, recordDrawLists, renderConfig, type RingPlacement, type RulerLay } from '../index.js';
import { settle } from './helpers.js';
import { plasmidRingSpec } from './rings-fixtures.js';

interface Box {
  readonly text: string;
  readonly x0: number;
  readonly x1: number;
  readonly y0: number;
  readonly y1: number;
}

/** The ruler's labels as drawn: each its text's box on the page (figures: 0.7 em tall over the baseline). */
function drawn(f: Frame): Box[] {
  const out: Box[] = [];
  for (const line of recordDrawLists(f.lists, ['labels']).split('\n')) {
    const m = /^text "(\d+)" ([-\d.]+) ([-\d.]+) \w+ "10px mono"/.exec(line);
    if (!m) continue;
    const [x, y, w] = [Number(m[2]), Number(m[3]), 6 * m[1].length];
    out.push({ text: m[1], x0: x - w / 2, x1: x + w / 2, y0: y - 7, y1: y });
  }
  return out;
}

/** The least and the greatest distance of a box's points from the ring's middle. */
function radii(b: Box, p: RingPlacement): [number, number] {
  const near = (lo: number, hi: number, c: number) => Math.max(lo - c, 0, c - hi);
  const far = (lo: number, hi: number, c: number) => Math.max(Math.abs(lo - c), Math.abs(hi - c));
  return [
    Math.hypot(near(b.x0, b.x1, p.cx), near(b.y0, b.y1, p.cy)),
    Math.hypot(far(b.x0, b.x1, p.cx), far(b.y0, b.y1, p.cy)),
  ];
}

const overlap = (a: Box, b: Box) => a.x0 < b.x1 && a.x1 > b.x0 && a.y0 < b.y1 && a.y1 > b.y0;

describe('a ring’s ruler', () => {
  it('its labels clear of its ticks, of each other and inside its ring, small rings and large', async () => {
    const s = await settle(plasmidRingSpec(), []);
    const counts: number[] = [];
    for (const width of [340, 380, 430, 480, 540, 600, 760, 1000]) {
      const f = await s.frame({ size: { width, height: 1200 } });
      const section = f.layout.sections[0];
      const p = section.placement as RingPlacement;
      const lay = section.lays.flat().find((l) => l.type.name === 'ruler')!.lay as RulerLay;
      // the ruler's ring: its inner edge, where its ticks stand 6 px out, and its outer edge
      const inner = p.r - lay.box.y - lay.box.height;
      const labels = drawn(f);
      counts.push(labels.length);
      for (const b of labels) {
        const [near, far] = radii(b, p);
        expect(near, `${b.text} off the ticks at ${width}`).toBeGreaterThan(inner + 6);
        expect(far, `${b.text} in its ring at ${width}`).toBeLessThanOrEqual(inner + lay.box.height + 1.5);
      }
      for (let i = 0; i < labels.length; i++)
        for (let j = i + 1; j < labels.length; j++)
          expect(overlap(labels[i], labels[j]), `${labels[i].text} × ${labels[j].text} at ${width}`).toBe(false);
    }
    // numbered all the way round from a ring of 230 px on
    for (const n of counts.slice(3)) expect(n).toBeGreaterThanOrEqual(5);
  });

  it('every ring’s height follows the radius with no step, and a ruler with no label soon gives its room back', async () => {
    const s = await settle(plasmidRingSpec(), []);
    let before: { r: number; heights: number[] } | undefined;
    // the radii whose ruler has a label, and those with a ring deeper than a line's ruler and none
    const labelled: number[] = [];
    const wasted: number[] = [];
    for (let width = 340; width <= 1000; width += 2) {
      const f = await s.frame({ size: { width, height: 1200 } });
      const section = f.layout.sections[0];
      const p = section.placement as RingPlacement;
      const heights = Array.from(p.strips.bandH.slice(0, p.strips.bands));
      const ruler = section.tracks.findIndex((t) => t.track.layers.some((l) => l.type === 'ruler'));
      if (before) {
        // a px of radius moves a ring of data by less than one, and the ruler's (its labels' room given back) by few
        const dr = p.r - before.r;
        for (let j = 0; j < heights.length; j++)
          expect(Math.abs(heights[j] - before.heights[j]), `ring ${j} at ${width}`).toBeLessThanOrEqual(
            (j === ruler ? 2.5 : 1) * dr + 1e-6,
          );
      }
      before = { r: p.r, heights };
      if (drawn(f).length) labelled.push(p.r);
      else if (heights[ruler] > renderConfig({}).heights.ruler) wasted.push(p.r);
    }
    // numbered under 480 px too (a radius of 116), down to where its ring is whole; below, few radii waste room
    expect(labelled[0]).toBeLessThan(95);
    expect(new Set(labelled).size).toBe(360 - labelled[0] + 1);
    expect(wasted.length).toBeLessThanOrEqual(10);
  });
});
