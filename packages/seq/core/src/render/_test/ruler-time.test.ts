/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ruler over 100,000 positions by the host's numbering (`rulerNumbering`, _spec/render-layer-types.md "Render",
// Layer types, `ruler`): 1,000 runs with a jump and an insertion between them cost a pan frame what ordinals do. The
// bound is the heavy lane's (`itWithin`, best of three); the quick lane runs it unbounded.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import type { FrameInput } from '../index.js';
import { settle } from './helpers.js';

const Length = 100_000;
const Frames = 60;

function spec() {
  const start: number[] = [];
  const end: number[] = [];
  const first: number[] = [];
  const insertion: (string | null)[] = [];
  const run = (s: number, e: number, n: number, code: string | null) => {
    start.push(s);
    end.push(e);
    first.push(n);
    insertion.push(code);
  };
  // each hundred: 99 that count on, 7 past the last hundred's, then the last one's insertion
  for (let s = 0, n = -50; s < Length; s += 100, n += 106) {
    run(s, s + 99, n, null);
    run(s + 99, s + 100, n + 98, 'A');
  }
  const b = createSeqSpec({ title: 'ruler' });
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'A'.repeat(Length) }, (s) =>
    s.numbering('author', { method: 'segments', segments: { start, end, first, insertion } } as never),
  );
  b.views.view('v', (v) => v.section('p', { of: p }).track('r').layer('r', { type: 'ruler' }));
  return b.build();
}

/** The median time of a pan frame (laid out again and drawn), ms. */
async function pans(rulerNumbering: string | undefined, span: number) {
  const s = await settle(spec());
  const input = (k: number): FrameInput => ({
    size: { width: 1200, height: 60 },
    viewport: { start: k, end: k + span },
    ...(rulerNumbering ? { rulerNumbering } : {}),
  });
  await s.frame(input(0));
  return () => {
    const t: number[] = [];
    for (let k = 1; k <= Frames; k++) {
      const next = input((k * 7) % 100);
      const t0 = performance.now();
      const f = s.renderer.frame(next);
      t.push(performance.now() - t0);
      if (!f.rebuilt) throw new Error('a pan lays out again');
    }
    t.sort((a, b) => a - b);
    return t[t.length >> 1];
  };
}

describe('the ruler over 100,000 positions', () => {
  for (const span of [Length - 100, 2_000, 60])
    itWithin(`the host’s numbering costs a pan of ${span} positions what ordinals do`, async (within) => {
      const [ordinal, author] = [await pans(undefined, span), await pans('author', span)];
      let ms = [0, 0];
      within(2 * Frames * 2, () => (ms = [ordinal(), author()]));
      console.info(`${span} positions: ordinals ${ms[0].toFixed(3)} ms, author ${ms[1].toFixed(3)} ms a frame`);
      expect(ms[1]).toBeGreaterThan(0);
    });
});
