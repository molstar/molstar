/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A small ring on its own (_spec/render-layout.md "Render", Rings layout): a genome's rings section at a px `height` with no
// labels and no title, the size an application gives a ring it lays beside another view, lies inside its box.

import type { Node } from '@molstar/core/repr/tree';
import { assembly, createSeqSpec, genome } from '@molstar/seq-core/lang';
import { loadGenome } from '@molstar/seq-core/resolve';
import { beforeAll, describe, expect, it } from 'vitest';
import type { RingPlacement } from '../index.js';
import { RingMetrics } from '../layout/rings.js';
import { toyGenome } from './genome-fixtures.js';
import { settle } from './helpers.js';

beforeAll(async () => {
  await loadGenome();
});

/** A genome's ring of 24 blocks at a px `height`, no labels, no title; with `follower`, a tracks section following it. */
function smallRing(height: number, follower = false) {
  const b = createSeqSpec({ title: 'small ring' });
  b.data.assembly('g', assembly('toy', toyGenome(24, 0), { order: 'source' } as never));
  b.views.view('v', (v) => {
    genome(v, 'ring', '/data/g', { layout: 'rings', height, labels: 'none', center: 'none' });
    if (follower) genome(v, 'region', '/data/g');
  });
  const spec = b.build();
  if (follower) {
    // the region follows the ring through the section's `follow`
    const view = spec.children!.find((c) => c.kind === 'views')!.children![0];
    const region = view.children!.find((c) => c.id === 'region')!;
    (region as { params?: Node['params'] }).params = { ...region.params, follow: '/views/v/ring' };
  }
  return spec;
}

describe('a small ring on its own', () => {
  it('a 72 px ring through genome() is 72 px across, its box only a margin more, with no title', async () => {
    const s = await settle(smallRing(72));
    const f = await s.frame({ size: { width: 400, height: 200 } });
    const p = f.layout.sections[0].placement as RingPlacement;
    // `height` is the rings' diameter; with no window to show, the box is the diameter and a margin each side
    expect(2 * p.r).toBe(72);
    expect(p.box.height).toBe(72 + 2 * RingMetrics.margin);
    expect(p.cx - p.r).toBeGreaterThanOrEqual(p.box.x);
    expect(p.cx + p.r).toBeLessThanOrEqual(p.box.x + p.box.width);
    expect(p.cy - p.r).toBeGreaterThanOrEqual(p.box.y);
    expect(p.cy + p.r).toBeLessThanOrEqual(p.box.y + p.box.height);
    expect(p.title).toBe('');
  });

  it('a ring is no taller than the most its host may give, and as large again when there is more', async () => {
    const s = await settle(smallRing(400));
    const at = async (mostHeight?: number) => {
      const f = await s.frame({ size: { width: 700, height: 700 }, mostHeight });
      // (a frame's layout is written over by the next)
      const { r, box } = f.layout.sections[0].placement as RingPlacement;
      return { r, foot: box.y + box.height };
    };
    const whole = await at();
    const cut = await at(200);
    expect(whole.r).toBe(200);
    expect(cut.r).toBeLessThan(whole.r);
    expect(cut.foot).toBeLessThanOrEqual(200);
    expect((await at(900)).r).toBe(whole.r);
  });

  it('a ring a section follows keeps the window’s rim', async () => {
    const s = await settle(smallRing(72, true));
    const f = await s.frame({ size: { width: 400, height: 400 } });
    const p = f.layout.sections.find((x) => x.section.address === '/views/v/ring')!.placement as RingPlacement;
    expect(2 * p.r).toBe(72);
    expect(p.box.height).toBe(72 + 2 * (RingMetrics.margin + RingMetrics.rim));
  });
});
