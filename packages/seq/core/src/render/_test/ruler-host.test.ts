/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The host's ruler numbering (`FrameInput.rulerNumbering`, _spec/render-layer-types.md "Render", Layer types, `ruler`):
// a ruler that names none counts by it, each of its ticks over the position with that number; a jump is never counted
// across, an insertion code has no tick, a system without it keeps its ordinals. By runs: any length costs its ticks.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { describe, expect, it } from 'vitest';
import type { RulerLay, TextPlacement } from '../index.js';
import { settle } from './helpers.js';
import { layerLay } from './small-helpers.js';

interface Run {
  start: number;
  end: number;
  first: number;
  insertion?: string;
}

function spec(length: number, runs: readonly Run[], options: { own?: string; text?: boolean } = {}) {
  const b = createSeqSpec({ title: 'host' });
  const letters = 'A'.repeat(length);
  const s = b.data.sequence('s', { alphabet: 'protein', letters }, (q) => {
    q.numbering('author', {
      method: 'segments',
      segments: {
        start: runs.map((r) => r.start),
        end: runs.map((r) => r.end),
        first: runs.map((r) => r.first),
        insertion: runs.map((r) => r.insertion ?? ''),
      },
    } as never);
  });
  const plain = b.data.sequence('plain', { alphabet: 'protein', letters });
  b.views.view('main', options.text ? { layout: 'text' } : {}, (v) => {
    for (const [id, of] of [
      ['a', s],
      ['b', plain],
    ] as const) {
      const section = v.section(id, { of, ...(options.text ? { numbers: 'start' } : {}) } as never);
      if (options.text) section.track('l', { label: '' }).layer('l', { type: 'letters' });
      else
        section
          .track('r', { label: '' })
          .layer('r', { type: 'ruler', ...(options.own ? { numbering: options.own } : {}) });
    }
  });
  return b.build();
}

/** Every tick, drawn or not, as `position:label`. */
const ticks = (lay: RulerLay) =>
  Array.from({ length: lay.n }, (_, j) => `${lay.axis.positionAt(lay.x[j])}:${lay.labels[j]}`);

const Size = { width: 1000, height: 120 };
const laid = async (runs: readonly Run[], length: number, input: object = {}, options = {}) => {
  const s = await settle(spec(length, runs, options));
  const f = await s.frame({ size: Size, rulerNumbering: 'author', ...input });
  return { s, f, a: layerLay<RulerLay>(f, 0, 0, 0), b: layerLay<RulerLay>(f, 0, 0, 1) };
};

describe('the host’s ruler numbering', () => {
  it('an offset: round numbers of the host’s, over the positions that have them; ordinals where a system has none', async () => {
    const { s, f, a, b } = await laid([{ start: 0, end: 100, first: 94 }], 100);
    expect(ticks(a).slice(0, 3)).toEqual(['6:100', '16:110', '26:120']);
    expect(ticks(b).slice(0, 2)).toEqual(['9:10', '19:20']);
    expect(f.layout.issues).toEqual([]);
    // put back: ordinals again, a new layout
    const back = await s.frame({ size: Size });
    expect(ticks(layerLay<RulerLay>(back, 0, 0, 0)).slice(0, 2)).toEqual(['9:10', '19:20']);
  });

  it('a jump is not counted across, negative numbers count up to 0, an insertion code has no tick', async () => {
    // -5 … 9, then 48 … 52, 52A, 52B, 53 …; positions 30 to 39 have no number
    const runs = [
      { start: 0, end: 15, first: -5 },
      { start: 15, end: 20, first: 48 },
      { start: 20, end: 21, first: 52, insertion: 'A' },
      { start: 21, end: 22, first: 52, insertion: 'B' },
      { start: 22, end: 30, first: 53 },
      { start: 40, end: 60, first: 71 },
    ];
    const { a } = await laid(runs, 60);
    // a step of 5 at this width
    expect(ticks(a)).toEqual([
      '0:-5', '5:0', '10:5', '17:50', '24:55', '29:60', '44:75', '49:80', '54:85', '59:90',
    ]); // biome-ignore format: one line
    // close in, still no code of its own
    const near = await laid(runs, 60, { viewport: { start: 14, end: 26 } });
    expect(ticks(near.a).join(' ')).not.toMatch(/[AB]/);
    expect(ticks(near.a)).toContain('19:52');
    expect(ticks(near.a)).toContain('22:53');
  });

  it('a ruler that names its numbering keeps it', async () => {
    const { a } = await laid([{ start: 0, end: 100, first: 94 }], 100, {}, { own: 'ordinal' });
    expect(ticks(a)[0]).toBe('9:10');
  });

  it('a tail with no number: the note names the host’s numbering', async () => {
    const { a } = await laid([{ start: 0, end: 50, first: 1 }], 100);
    expect(a.nruns).toBe(1);
    expect(a.note).toBe('not numbered by author');
  });

  it('past the span walked a position at a time: the same ticks, by run, a jump included', async () => {
    const { a } = await laid(
      [
        { start: 10, end: 40_000, first: 101 },
        { start: 40_000, end: 100_000, first: 1 },
      ],
      100_000,
    );
    const got = ticks(a);
    // every tick over the position with its number (the center of a cell under a px: within one)
    for (const t of got) {
      const [p, n] = t.split(':').map(Number);
      const at = n + (p < 40_000 ? 10 - 101 : 40_000 - 1);
      expect(Math.abs(p - at), t).toBeLessThanOrEqual(1);
    }
    expect(got.length).toBeGreaterThan(8);
    expect(got.map((t) => t.split(':')[1]).filter((l) => l === '10000').length).toBe(2);
  });

  it('a text’s numbers follow it too', async () => {
    const s = await settle(spec(200, [{ start: 0, end: 200, first: 94 }], { text: true }));
    const first = async (input: object) => {
      const f = await s.frame({ size: Size, ...input });
      return f.layout.sections.map((x) => (x.placement as TextPlacement).marks.find((m) => /^\d+$/.test(m.text))?.text);
    };
    expect(await first({})).toEqual(['1', '1']);
    expect(await first({ rulerNumbering: 'author' })).toEqual(['94', '1']);
  });
});
