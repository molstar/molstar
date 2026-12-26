/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A linear section of a cyclic system whose window passes the origin (_spec/render-tracks.md "Render", Tracks layout): its
// ruler ticked and its letters read and drawn in both turns, each position where the turn in view has it.

import { inlineSeq, SeqRuntime, seqToValue } from '@molstar/seq-core/data';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { describe, expect, it } from 'vitest';
import { AxisTransform, type RulerLay, type LettersLay } from '../index.js';
import { settle } from './helpers.js';

// long enough that the two turns' letters are in tiles of their own
const N = 40_000;
const Letters = 'ACGTTGCA'.repeat(N / 8);

describe('a window over a cyclic origin', () => {
  for (const dir of [1, -1] as const)
    it(`a position is where the turn in view has it (${dir === 1 ? 'forward' : 'reversed'})`, () => {
      const a = new AxisTransform(
        's',
        [0, N, 0, N],
        0,
        400,
        1,
        { start: N - 20, end: N + 20 },
        { dir, cyclic: true, length: N },
      );
      const seen = new Set<number>();
      for (let x = 5; x < 400; x += 10) {
        const p = a.positionAt(x);
        seen.add(p);
        expect(a.cell(p)).toBe(true);
        expect([a.sx0, a.sx1]).toEqual([x - 5, x + 5]);
        expect((a.x(p) + a.x(p + 1)) / 2).toBeCloseTo(x);
      }
      expect(seen.size).toBe(40);
      expect([...seen].filter((p) => p < 20).length).toBe(20);
    });

  it('its ruler is ticked and its letters read past the origin', async () => {
    const b = createSeqSpec();
    const file = b.data.source('file', {
      format: 'seq',
      value: seqToValue(
        inlineSeq(
          { name: 'ring', length: N, alphabet: 'dna', cyclic: true },
          { letters: { form: 'letters', start: 0, letters: Letters } },
        ),
      ),
    });
    const s = b.data.sequence('ring', { alphabet: 'dna', source: file, cyclic: true });
    b.views.view('main', (v) => {
      const a = v.section('a', { of: s });
      a.track('ruler').layer('ruler', { type: 'ruler' });
      a.track('letters').layer('letters', { type: 'letters' });
    });
    const settled = await settle(b.build(), [SeqRuntime]);
    const frame = await settled.frame({
      size: { width: 720, height: 400 },
      settled: true,
      viewports: { '/views/main/a': { start: N - 20, end: N + 20 } },
    });
    expect(frame.layout.issues).toEqual([]);
    const [ruler, letters] = frame.layout.sections[0].tracks.map((t) => t.layers[0].lay) as [RulerLay, LettersLay];
    const mid = (ruler.box.x * 2 + ruler.box.width) / 2;
    const xs = [...ruler.x.subarray(0, ruler.n)];
    expect(xs.some((x) => x < mid)).toBe(true);
    expect(xs.some((x) => x > mid && x < ruler.box.x + ruler.box.width)).toBe(true);
    expect([...letters.pos.subarray(0, letters.n)].sort((p, q) => p - q)).toEqual([
      ...Array.from({ length: 20 }, (_, i) => i),
      ...Array.from({ length: 20 }, (_, i) => N - 20 + i),
    ]);
  });
});
