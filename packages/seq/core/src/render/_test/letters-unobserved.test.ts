/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A unit's unobserved positions (_spec/README.md "Render", Configuration: `letters.unobserved`): drawn as the others by
// default; with `missing` their cells in `seq-missing`, the letters kept, the observed ones in their scheme's colors.

import { createSeqSpec } from '@molstar/seqx-core/lang';
import { describe, expect, it } from 'vitest';
import { DarkTokens, type Frame, type LettersLay, LightTokens } from '../index.js';
import { settle } from './helpers.js';

function spec() {
  const b = createSeqSpec({ title: 'a unit modeled 2 to 7' });
  const seq = b.data.sequence('p', { alphabet: 'protein', letters: 'ACDEFGHIKL' });
  const complex = b.data.complex('c', { name: 'c' }, (c) => {
    c.unit('u0', { of: seq, chain: 'A', observed: { start: [2], end: [7] } });
  });
  b.views.view('main', (v) => v.section('s', { of: complex }, (s) => s.track('r').layer('l', { type: 'letters' })));
  return b.build();
}

function fills(f: Frame): Map<number, number> {
  const s = f.layout.sections[0];
  const out = new Map<number, number>();
  for (const list of s.lays)
    for (const l of list ?? [])
      if (l.type.name === 'letters') {
        const lay = l.lay as LettersLay;
        for (let j = 0; j < lay.n; j++) out.set(lay.pos[j], lay.fill[j]);
      }
  return out;
}

describe('a unit’s unobserved positions', () => {
  it('plain by default: no cell in the no-data grey', async () => {
    const s = await settle(spec());
    const f = fills(await s.frame({ size: { width: 600, height: 120 } }));
    expect(f.size).toBe(10);
    expect([...f.values()]).not.toContain(LightTokens.colors['seq-missing']);
  });

  for (const tokens of [LightTokens, DarkTokens])
    it(`missing: the unobserved cells grey, the observed in their colors (${tokens === LightTokens ? 'light' : 'dark'})`, async () => {
      const s = await settle(spec(), [], { letters: { unobserved: 'missing' } });
      s.renderer.tokens = tokens;
      const f = fills(await s.frame({ size: { width: 600, height: 120 } }));
      const grey = tokens.colors['seq-missing'];
      const off = [...f].filter(([, c]) => c === grey).map(([p]) => p);
      expect(off.sort((a, b) => a - b)).toEqual([0, 1, 7, 8, 9]);
    });
});
