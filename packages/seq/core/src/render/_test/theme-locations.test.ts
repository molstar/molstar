/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `in` and `within` (_spec/themes-and-queries.md "Themes", Forms): the marks colored by where they are, the location any
// address names, on the layer's own system or carried onto it by the spec's maps.

import { createSeqSpec, theme } from '@molstar/seq-core/lang';
import { describe, expect, it } from 'vitest';
import { BuiltInLayerTypes, BuiltInLayouts } from '../built-ins.js';
import { exportSvg } from '../export.js';

const Marked = '#aa1100';
const Letters = 'MKVLAAGIVG';

type Build = (at: { p: string; q: string; site: string }) => {
  readonly where: string;
  readonly layer: Record<string, unknown>;
  readonly within?: boolean;
};

/** The marked cells or bars of a layer over `p`, each its place in a tenth of the axis; and what was said. */
async function marked(build: Build) {
  const b = createSeqSpec();
  const p = b.data.sequence('p', { alphabet: 'protein', letters: Letters });
  const q = b.data.sequence('q', { alphabet: 'protein', letters: `GG${Letters}` });
  b.data.map('m', { from: q, to: p, method: 'offset', by: -2 });
  const site = b.data.ranges('site', { target: p, rows: { start: [2, 7], end: [4, 8] } });
  b.data.ranges('items', { target: p, rows: { start: [0, 2, 3, 8], end: [1, 4, 6, 9] } });
  b.data.alignment('aln', { alphabet: 'protein', rows: { label: ['x'], letters: [Letters] } });
  b.data.ranges('columns', { target: '/data/aln', rows: { start: [5], end: [6] } });
  const { where, layer, within } = build({ p, q, site });
  const color = theme.rules([theme.rule([within ? theme.within(where) : theme.in(where)], Marked)], '#dddddd');
  b.views.view('v', (v) => {
    const s = v.section('s', { of: layer.type === 'rows' ? '/data/aln' : p });
    s.track('t', { label: '' }).layer('l', { color, ...layer } as never);
  });
  const { svg, issues } = await exportSvg(b.build(), {
    size: { width: 1200, height: 'auto' },
    types: BuiltInLayerTypes,
    layouts: BuiltInLayouts,
  });
  return { marks: svg.split(`fill="${Marked}"`).length - 1, codes: issues.map((i) => i.code) };
}

describe('a color by where a mark is', () => {
  it('a ranges node, a query, a place on another system by the map between them: the letters there', async () => {
    const letters = { type: 'letters' };
    const site = await marked(({ site }) => ({ where: site, layer: letters }));
    expect(site.codes).toEqual([]);
    expect(site.marks).toBeGreaterThan(0);
    const same: Build[] = [
      // the same three residues, spelled on the other sequence, two further on
      () => ({ where: '/data/q/(range :from 5 :to 6)', layer: letters }),
      () => ({ where: '/data/p/(range :from 3 :to 4)', layer: letters }),
    ];
    const [mapped, own] = await Promise.all(same.map(marked));
    expect(mapped).toEqual(own);
    expect(own.marks).toBeGreaterThan(0);
    expect(own.codes).toEqual([]);
  });

  it('ranges: one that overlaps is in, one that ends outside is not within', async () => {
    const layer = { type: 'ranges', data: '/data/items' };
    const over = await marked(({ site }) => ({ where: site, layer }));
    const within = await marked(({ site }) => ({ where: site, layer, within: true }));
    expect([over.codes, within.codes]).toEqual([[], []]);
    expect(over.marks).toBe(2);
    expect(within.marks).toBe(1);
  });

  it('an alignment’s rows: by its columns', async () => {
    const rows = await marked(() => ({
      where: '/data/columns',
      layer: { type: 'rows', data: '/data/aln', height: 1 },
    }));
    expect(rows).toEqual({ marks: 1, codes: [] });
  });

  it('a place nothing leads to is said, and marks nothing', async () => {
    const lost = await marked(() => ({ where: '/data/columns', layer: { type: 'letters' } }));
    expect(lost).toEqual({ marks: 0, codes: ['seq.render.theme.measure'] });
  });
});
