/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ruler over a complex's row (_spec/render-layer-types.md, `ruler`): a part of one position has no number.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { expect, it } from 'vitest';
import type { RulerLay } from '../index.js';
import { settle } from './helpers.js';

it('a chain is numbered, a ligand’s chip of one position beside it is not', async () => {
  const b = createSeqSpec();
  const s = b.data.sequence('s', { alphabet: 'protein', letters: 'ACDEFGHIKLMNPQRSTVWYACDEFGHIKL' });
  const rea = b.data.molecule('rea', { residues: ['REA'] });
  b.data.complex('c', {}, (c) => {
    c.unit('A', { of: s, chain: 'A' });
    c.unit('B', { of: rea, chain: 'B' });
  });
  b.views.view('v', (v) => {
    v.section('s', { of: '/data/c' as never, copies: 'each', classes: ['polymer', 'ligand'] })
      .track('ruler')
      .layer('ruler', { type: 'ruler' });
  });
  const f = await (await settle(b.build())).frame({ size: { width: 900, height: 200 } });
  const lays = f.layout.sections[0].lays.flatMap((ls) => (ls ?? []).map((l) => l.lay as RulerLay));
  const ticks = (system: string) => lays.filter((l) => l.system === system).map((l) => l.n);
  expect(ticks('/data/c/A')[0]).toBeGreaterThan(1);
  expect(ticks('/data/c/B')).toEqual([0]);
});
