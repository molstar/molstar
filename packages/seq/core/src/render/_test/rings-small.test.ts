/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A small ring on its own (_spec/README.md "Render", Rings layout): a genome's rings section at a px `height` with no
// labels and no title, the size an application gives a ring it lays beside another view, lies inside its box.

import { assembly, createSeqSpec } from '@molstar/seq-core/lang';
import { loadGenome } from '@molstar/seq-core/resolve';
import { beforeAll, describe, expect, it } from 'vitest';
import type { RingPlacement } from '../index.js';
import { toyGenome } from './genome-fixtures.js';
import { settle } from './helpers.js';

beforeAll(async () => {
  await loadGenome();
});

function smallRing(height: number) {
  const b = createSeqSpec({ title: 'small ring' });
  b.data.assembly('g', assembly('toy', toyGenome(24, 0), { order: 'source' } as never));
  b.views.view('v', (v) =>
    v.section('ring', { of: '/data/g', layout: 'rings', height, labels: 'none', center: 'none' }, (s) =>
      s.track('ruler').layer('ruler', { type: 'ruler', units: 'bases' }),
    ),
  );
  return b.build();
}

describe('a small ring on its own', () => {
  it('a 72 px ring is 72 px across, inside its section, with no title', async () => {
    const s = await settle(smallRing(72));
    const f = await s.frame({ size: { width: 400, height: 200 } });
    const p = f.layout.sections[0].placement as RingPlacement;
    // `height` is the rings' diameter; the section adds a margin and the window's rim each side
    expect(2 * p.r).toBe(72);
    expect(p.cx - p.r).toBeGreaterThanOrEqual(p.box.x);
    expect(p.cx + p.r).toBeLessThanOrEqual(p.box.x + p.box.width);
    expect(p.cy - p.r).toBeGreaterThanOrEqual(p.box.y);
    expect(p.cy + p.r).toBeLessThanOrEqual(p.box.y + p.box.height);
    expect(p.title).toBe('');
  });
});
