/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A ring's ruler in bases over a range far along a chromosome (_spec/render-layer-types.md, `ruler`): its ring is deep
// enough for the labels its ticks read (`117.65 Mb`), so they are drawn all the way round.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { SeqRuntime, seqToValue } from '@molstar/seq-core/data';
import { describe, expect, it } from 'vitest';
import type { RulerLay } from '../index.js';
import { settle } from './helpers.js';

function spec(start: number, end: number, block: boolean) {
  const b = createSeqSpec({ title: 'range' });
  const source = b.data.source('s', {
    format: 'seq',
    value: seqToValue({
      coverage: {
        systems: [{ name: 'chr7', length: 159_345_973 }],
        shapes: [{ system: 'chr7', shape: 'letters' }],
        levels: [1],
      },
      pairs: [],
    }),
  });
  const chr = b.data.sequence('chr', { alphabet: 'dna', source, name: 'chr7' });
  const at = { of: chr, range: [start, end] as [number, number] };
  b.views.view('v', (v) => {
    const s = v.section('ring', (block ? { layout: 'rings' } : { ...at, layout: 'rings' }) as never);
    if (block) s.block('a', at as never);
    s.track('ruler').layer('ruler', { type: 'ruler', units: 'bases' });
  });
  return b.build();
}

describe('a ring’s ruler in bases', () => {
  for (const block of [false, true])
    it(`far along a chromosome: its labels drawn beside the middle too${block ? ' (a block)' : ''}`, async () => {
      const s = await settle(spec(117_480_001, 117_960_000, block), [SeqRuntime]);
      const heights = new Set<number>();
      for (const width of [600, 760, 1000]) {
        const f = await s.frame({ size: { width, height: 1200 } });
        const lay = f.layout.sections[0].lays.flat().find((l) => l.type.name === 'ruler')!.lay as RulerLay;
        heights.add(Math.round(lay.box.height * 1000));
        // beside the middle a label lies along the radius: one the ring is not deep enough for is skipped there (at
        // the top and the foot, side by side, some give way to their neighbours)
        let sides = 0;
        for (let j = 0; j < lay.n; j++) {
          if (!lay.labels[j]) continue;
          expect(lay.labels[j]).toMatch(/^117\.\d\d Mb$/);
          const turn = (lay.x[j] - lay.box.x) / lay.box.width;
          if (Math.abs(Math.sin(2 * Math.PI * turn)) < Math.SQRT1_2) continue;
          sides++;
          expect(lay.shown[j], `${lay.labels[j]} at ${width}`).toBe(1);
        }
        expect(sides).toBeGreaterThanOrEqual(4);
      }
      expect(heights.size).toBe(1);
    });
});
