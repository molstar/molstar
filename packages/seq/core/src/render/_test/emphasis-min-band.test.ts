/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A band's least width (_spec/README.md "Render", Emphasis, A band's least width): with `emphasis.minBandPx` the
// selection's tint and outline and a highlight's band over a narrow range are at least that wide, about its middle and
// inside the axis; at 0 (the default) a range's own extent; on a ring in its strip's frame, warped as the band is.

import { rangesLocation } from '@molstar/seq-core/query';
import { describe, expect, it } from 'vitest';
import { type Emphasis, recordDrawLists } from '../index.js';
import { renderSvg } from '../render-svg.js';
import { p53TracksSpec } from './fixtures.js';
import { ringSpec } from './rings-fixtures.js';

const P53 = '/data/p53';

/** A pass's rects: `[x, y, w, h]`. */
function marks(lists: Parameters<typeof recordDrawLists>[0], pass: 'selection' | 'highlight') {
  const lines = recordDrawLists(lists, [pass]).split('\n');
  const rects = lines
    .filter((l) => l.startsWith('rect '))
    .map((l) => l.split(' ').slice(1, 5).map(Number) as [number, number, number, number]);
  return rects;
}

async function track(emphasis: Emphasis, minBandPx?: number) {
  const r = await renderSvg(p53TracksSpec({ heights: 'fixed' }), {
    size: { width: 800, height: 240 },
    viewport: { start: 0, end: 393 },
    emphasis,
    ...(minBandPx !== undefined ? { config: { emphasis: { minBandPx } } } : {}),
  });
  return r.lists;
}

describe('a band’s least width', () => {
  it('the selection over one residue: its own extent by default, at least `minBandPx` wide about its middle', async () => {
    const selection = rangesLocation(P53, [100, 101]);
    const own = marks(await track({ selection }), 'selection');
    const wide = marks(await track({ selection }, 8), 'selection');
    expect(own.length).toBeGreaterThan(0);
    expect(wide.length).toBe(own.length);
    for (let i = 0; i < own.length; i++) {
      expect(own[i][2]).toBeLessThan(4);
      expect(wide[i][2]).toBeGreaterThanOrEqual(8 - 2.5);
      // about the residue's middle
      expect(Math.abs(wide[i][0] + wide[i][2] / 2 - (own[i][0] + own[i][2] / 2))).toBeLessThanOrEqual(1.5);
    }
    // a range wider than the least keeps its extent
    const range = rangesLocation(P53, [100, 140]);
    expect(marks(await track({ selection: range }, 8), 'selection')).toEqual(
      marks(await track({ selection: range }), 'selection'),
    );
  });

  it('a highlight’s band too; a residue at the axis’s start stays inside it', async () => {
    const highlights = [{ location: rangesLocation(P53, [0, 1]), color: 0xff0000ff }];
    const own = marks(await track({ highlights }), 'highlight');
    const wide = marks(await track({ highlights }, 10), 'highlight');
    expect(own[0][2]).toBeLessThan(4);
    expect(wide[0][2]).toBe(10);
    expect(wide[0][0]).toBe(own[0][0]);
  });

  it('on a ring: the selection’s sector widened in its strip’s frame', async () => {
    const at = async (minBandPx?: number) => {
      const r = await renderSvg(ringSpec({ detail: false }), {
        size: { width: 600, height: 600 },
        emphasis: { selection: rangesLocation('/data/construct', [100, 101]) },
        ...(minBandPx !== undefined ? { config: { emphasis: { minBandPx } } } : {}),
      });
      // the sectors' points: their spread along the rim
      const pts = recordDrawLists(r.lists, ['selection'])
        .split('\n')
        .filter((l) => l.startsWith('path '))
        .flatMap((l) => (l.slice(0, l.indexOf(' Z')).match(/-?[\d.]+/g) ?? []).map(Number));
      const xs = pts.filter((_, k) => k % 2 === 0);
      const ys = pts.filter((_, k) => k % 2 === 1);
      return Math.hypot(Math.max(...xs) - Math.min(...xs), Math.max(...ys) - Math.min(...ys));
    };
    expect(await at(12)).toBeGreaterThan((await at()) + 4);
  });
});
