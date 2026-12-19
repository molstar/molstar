/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createSeqSpec, theme } from '@molstar/seq-core/lang';
import { describe, expect, it } from 'vitest';
import type { RenderConfigOverrides } from '../config.js';
import { type RangesLay, viewLegends } from '../index.js';
import { settle } from './helpers.js';

// A dense ranges layer keeps its colours (_spec/render-layer-types.md "Render", Layer types, `ranges`): more items than its box's
// pixels at the density step is one strip, in the theme's colours where the layer reads its items' colour (a column
// the colour most of its items take, or of their mean value on a continuous palette), the count's heat strip where it
// is one colour or the config says `count`.

const Size = { width: 720, height: 300 };
const N = 100_000;
const Red = 0xff0000ff;
const Blue = 0x0000ffff;

/**
 * 2,500 items of 20 positions over 100,000 (below 1/64 device px a position: the density step): the first half `a`
 * (score 0), the second `b` (score 1), every tenth of the first half a `b`.
 */
function spec(color: unknown) {
  const b = createSeqSpec();
  const s = b.data.sequence('s', { alphabet: 'dna', letters: 'A'.repeat(N) });
  const start: number[] = [];
  const category: string[] = [];
  const score: number[] = [];
  for (let p = 0; p < N; p += 40) {
    const second = p >= N / 2;
    // every tenth item of the first half is a `b`: a column's majority stays `a`
    const b = second || p % 400 === 0;
    start.push(p);
    category.push(b ? 'b' : 'a');
    score.push(second ? 1 : 0);
  }
  const items = b.data.ranges('items', {
    target: s,
    rows: { start, end: start.map((p) => p + 20), category, score } as never,
  });
  b.views.view('main', (v) =>
    v
      .section('s', { of: s })
      .track('t')
      .layer('items', { type: 'ranges', data: items, color: color as never }),
  );
  return b.build();
}

async function dense(color: unknown, config: RenderConfigOverrides = {}) {
  const s = await settle(spec(color), [], config);
  const f = await s.frame({ size: Size, settled: true });
  const lay = f.layout.sections[0].tracks[0].layers[0].lay as RangesLay;
  /** A column's RGBA at a share of the strip's width. */
  const at = (share: number) => {
    const img = lay.density!;
    const c = Math.floor(share * img.width);
    const d = img.data;
    return ((d[4 * c] << 24) | (d[4 * c + 1] << 16) | (d[4 * c + 2] << 8) | d[4 * c + 3]) >>> 0;
  };
  return { lay, at, legends: viewLegends(f.layout as never).legends };
}

const Categories = theme.field('category', {
  palette: theme.categorical({ values: ['a', 'b'], colors: ['#ff0000', '#0000ff'] }),
});

describe('a dense ranges layer in its theme’s colours', () => {
  it('a categorical colour: a column the colour most of its items take; its legend the values', async () => {
    const { lay, at, legends } = await dense(Categories);
    expect(lay.items).toBeGreaterThan(720);
    expect(lay.mode).toBe('density');
    expect(lay.themed).toBe(true);
    expect(at(0.25)).toBe(Red);
    expect(at(0.75)).toBe(Blue);
    expect(legends.map((l) => l.field)).toEqual(['category']);
  });

  it('a continuous colour: a column the colour of its items’ mean value', async () => {
    const ramp = theme.field('score', {
      domain: [0, 1],
      palette: theme.continuous({ colors: ['#000000', '#ffffff'] }),
    });
    const { lay, at, legends } = await dense(ramp);
    expect(lay.themed).toBe(true);
    expect(at(0.25)).toBe(0x000000ff);
    expect(at(0.75)).toBe(0xffffffff);
    expect(legends.map((l) => [l.field, l.entries.kind])).toEqual([['score', 'ramp']]);
  });

  it('one colour, or `ranges.density: count`: the count strip, no legend', async () => {
    const one = await dense('#ff0000');
    expect([one.lay.mode, one.lay.themed]).toEqual(['density', false]);
    expect(one.legends).toEqual([]);
    const count = await dense(Categories, { ranges: { density: 'count' } });
    expect([count.lay.mode, count.lay.themed]).toEqual(['density', false]);
    // the heat strip's ramp, never the palette's red
    expect(count.at(0.25)).not.toBe(Red);
  });
});
