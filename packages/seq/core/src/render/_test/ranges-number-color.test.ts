/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { assembly, checkSeqSpec, createSeqSpec, genome, theme } from '@molstar/seq-core/lang';
import { loadGenome } from '@molstar/seq-core/resolve';
import { beforeAll, describe, expect, it } from 'vitest';
import { type RangesLay, viewLegends } from '../index.js';
import { settle } from './helpers.js';

// Ranges coloured by a number (_spec/language.md "Language", a `ranges` node's `rows`; "Themes", Forms): a column of the
// rows the language does not name rides along, and a `field` form over it with a `continuous` palette colours each item
// by its number and keys a ramp, on a sequence and over an assembly.

beforeAll(async () => {
  await loadGenome();
});

const Size = { width: 720, height: 300 };
const color = theme.field('score', { palette: theme.continuous({ colors: 'viridis' }) });

/** Each drawn ranges layer's fills, in its items' order, and the view's legends' kinds. */
async function drawn(root: ReturnType<ReturnType<typeof createSeqSpec>['build']>) {
  const s = await settle(root);
  const f = await s.frame({ size: Size, settled: true });
  const fills: number[][] = [];
  for (const band of f.layout.sections[0].lays)
    for (const l of band) {
      const lay = l.lay as RangesLay;
      if (lay.fills) fills.push([...lay.fills.slice(0, lay.items)]);
    }
  const legends = viewLegends(f.layout as never).legends;
  return { fills, legends };
}

describe('ranges coloured by a number through a continuous palette', () => {
  it('on a sequence: three items three colours of the ramp, low to high; a ramp keyed over the numbers', async () => {
    const b = createSeqSpec();
    const s = b.data.sequence('s', { alphabet: 'dna', letters: 'ACGT'.repeat(25) });
    const items = b.data.ranges('items', {
      target: s,
      rows: { start: [0, 20, 40], end: [10, 30, 50], score: [0, 5, 10] } as never,
    });
    b.views.view('main', (v) =>
      v.section('s', { of: s }).track('t').layer('items', { type: 'ranges', data: items, color }),
    );
    const root = b.build();
    expect(checkSeqSpec(root)).toEqual([]);
    const { fills, legends } = await drawn(root);
    expect(new Set(fills[0]).size).toBe(3);
    expect(legends.map((l) => [l.field, l.entries.kind])).toEqual([['score', 'ramp']]);
    const ramp = legends[0].entries as { kind: 'ramp'; stops: readonly { color: number; at: number }[] };
    expect(fills[0][0]).toBe(ramp.stops[0].color);
    expect(fills[0][2]).toBe(ramp.stops.at(-1)!.color);
  });

  it('over an assembly: each block’s items by their numbers, one ramp', async () => {
    const b = createSeqSpec();
    const g = b.data.assembly(
      'toy',
      assembly('Toy', [
        { name: 'chr1', length: 100 },
        { name: 'chr2', length: 60 },
      ]),
    );
    const items = b.data.ranges('items', {
      target: g,
      rows: { target: ['chr1', 'chr1', 'chr2'], start: [0, 20, 40], end: [10, 30, 50], score: [0, 5, 10] } as never,
    });
    b.views.view('main', (v) =>
      genome(v, 'genome', g, {}, (s) => s.track('t').layer('items', { type: 'ranges', data: items, color })),
    );
    const { fills, legends } = await drawn(b.build());
    expect(fills.map((f) => f.length)).toEqual([2, 1]);
    expect(new Set(fills.flat()).size).toBe(3);
    expect(legends.map((l) => [l.field, l.entries.kind])).toEqual([['score', 'ramp']]);
  });
});
