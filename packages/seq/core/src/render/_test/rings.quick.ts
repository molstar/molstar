/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The rings layout's allocation targets: a warm
// draw of the plasmid-sized ring and its detail (every pass, the ring through the polar warp), a warm hover over the
// ring (the emphasis redraw through the warp, the window lit), the selection and cursor walking on it. By hand, never
// in CI: `pnpm -C packages/seq/core test:perf`. A row of blocks hovered the same. A 24-block ring beside its follower's
// three tracks (Section layouts, Beside): a warm frame and its hover on the ring's window allocate as a stacked ring's.

import { rangesLocation } from '@molstar/seq-core/query';
import { quickCase } from '@molstar/test-harness/quick';
import { loadGenome } from '@molstar/seq-core/resolve';
import { describe, expect, inject, it } from 'vitest';
import {
  type BlockPlacement,
  drawView,
  type FrameInput,
  type Hit,
  hitView,
  loadBeside,
  type RingPlacement,
} from '../index.js';
import { settle } from './helpers.js';
import { besideGenomeSpec, blocksSpec, plasmidRingSpec } from './rings-fixtures.js';
import { reusedHover } from './scenarios.js';

const Input: FrameInput = {
  size: { width: 1200, height: 1200 },
  dpr: 2,
  viewports: { '/views/v/ring': { start: 2500, end: 2800 } },
};

async function ring() {
  const s = await settle(plasmidRingSpec());
  const f = await s.frame(Input);
  return { s, f, p: f.layout.sections[0].placement as RingPlacement };
}

describe('a ring draws and hovers with nothing allocated once warm', () => {
  it('the plasmid ring: draw', async ({ task }) => {
    const { f } = await ring();
    const { r } = quickCase(task, 'ring draw', () => drawView(f.layout, f.lists), {});
    console.info(`ring draw: ${r.bytesPerStep.toFixed(0)} bytes a frame (${r.note})`);
    expect(r.bytesPerStep, r.note).toBeLessThanOrEqual(inject('perfThreshold'));
  });

  it('the plasmid ring: hover', async ({ task }) => {
    const { s, f, p } = await ring();
    const hits: Hit[] = [];
    for (let u = 0; u < p.total; u += 11) {
      p.warp.map(p.frameX(u + 0.5), p.strips.bandY[0] + 3);
      const h = hitView(f.layout, p.warp.px, p.warp.py);
      if (h) hits.push(h);
    }
    const hover = reusedHover(hits);
    const at = { ...Input, emphasis: hover.emphasis };
    const { r } = quickCase(
      task,
      'ring hover',
      (i) => {
        hover.set(i);
        s.renderer.frame(at);
      },
      {},
    );
    console.info(`ring hover: ${r.bytesPerStep.toFixed(0)} bytes a frame (${r.note})`);
    expect(r.bytesPerStep, r.note).toBeLessThanOrEqual(inject('perfThreshold'));
  });

  it('the plasmid ring: selection and cursor', async ({ task }) => {
    const { s, p } = await ring();
    const system = p.strips.axes[0].system;
    const selections = [0, 1, 2, 3].map((k) => rangesLocation(system, [2600 - 100 * k, 2650 + 10 * k]));
    const cursor = { system, position: 0 };
    const emphasis: { selection?: (typeof selections)[number]; cursor?: typeof cursor } = { cursor };
    const at = { ...Input, emphasis };
    const { r } = quickCase(
      task,
      'ring selection',
      (i) => {
        emphasis.selection = selections[i & 3];
        cursor.position = i % 2686;
        s.renderer.frame(at);
      },
      {},
    );
    console.info(`ring selection and cursor: ${r.bytesPerStep.toFixed(0)} bytes a frame (${r.note})`);
    expect(r.bytesPerStep, r.note).toBeLessThanOrEqual(inject('perfThreshold'));
  });

  it('blocks in a row: hover', async ({ task }) => {
    const s = await settle(blocksSpec());
    const input: FrameInput = { size: { width: 1200, height: 600 }, dpr: 2 };
    const f = await s.frame(input);
    const p = f.layout.sections[0].placement as BlockPlacement;
    const st = p.strips;
    const hits: Hit[] = [];
    for (let i = 0; i < st.n; i++)
      for (let x = st.axes[i].x0; x < st.axes[i].x0 + st.axes[i].width; x += 7)
        for (let j = 0; j < st.bands; j++) {
          const h = hitView(f.layout, x, st.bandY[i * st.bands + j] + 2);
          if (h) hits.push(h);
        }
    expect(hits.some((h) => h.block === 1)).toBe(true);
    const hover = reusedHover(hits);
    const at = { ...input, emphasis: hover.emphasis };
    const { r } = quickCase(
      task,
      'blocks hover',
      (i) => {
        hover.set(i);
        s.renderer.frame(at);
      },
      {},
    );
    console.info(`blocks hover: ${r.bytesPerStep.toFixed(0)} bytes a frame (${r.note})`);
    expect(r.bytesPerStep, r.note).toBeLessThanOrEqual(inject('perfThreshold'));
  });
});

describe('a ring beside its follower allocates as a stacked ring', () => {
  /** A warm frame with a hover on the ring's window (its body, its end, then nothing), its bytes a frame. */
  async function warmFrame(task: Parameters<typeof quickCase>[0], beside: boolean): Promise<number> {
    await Promise.all([loadGenome(), loadBeside()]);
    const s = await settle(besideGenomeSpec(beside));
    const emphasis: { hover?: Hit } = {};
    const input: FrameInput = {
      size: { width: 1200, height: beside ? 120 : 900 },
      dpr: 2,
      settled: true,
      viewports: { '/views/v/ring': { start: 500e6, end: 540e6 } },
      emphasis,
    };
    const f = await s.frame(input);
    const ring = f.layout.sections.find((x) => x.section.address === '/views/v/ring')!;
    expect(ring.beside === true).toBe(beside);
    const p = ring.placement as RingPlacement;
    expect(p.strips.n).toBe(24);
    // on the arc over the rings beside, on the rim stacked
    const hits: (Hit | undefined)[] = [];
    for (const u of [520e6, 540e6]) {
      p.warp.map(p.frameX(u), beside ? p.depth / 2 : -5);
      hits.push(hitView(f.layout, p.warp.px, p.warp.py));
    }
    expect(hits.map((h) => h?.target)).toEqual(['window', 'window']);
    hits.push(undefined);
    const name = `ring ${beside ? 'beside' : 'stacked'} warm frame`;
    const { r } = quickCase(
      task,
      name,
      (i) => {
        emphasis.hover = hits[i % 3];
        s.renderer.frame(input);
      },
      {},
    );
    console.info(`${name}: ${r.bytesPerStep.toFixed(0)} bytes a frame (${r.note})`);
    return r.bytesPerStep;
  }

  it('a 24-block ring beside three tracks: a warm frame and a hover on its window, as the ring stacked above them', async ({
    task,
  }) => {
    // measured 2026-12-10: 0 B each (16 B each in a run whose warm-up was capped): the beside chunk adds none
    const stacked = await warmFrame(task, false);
    const beside = await warmFrame(task, true);
    expect(beside).toBeLessThanOrEqual(stacked + inject('perfThreshold'));
  });
});
