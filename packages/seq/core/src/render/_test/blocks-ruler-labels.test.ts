/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A row's block labels on its ruler's line (`blocks.labels: ruler`): no label row, each label at its block's start on
// the first track's ruler, the ruler's numbers clear of it; the default keeps the label row; a row whose first track
// draws no ruler keeps it too.

import { createSeqSpec } from '@molstar/seqx-core/lang';
import { describe, expect, it } from 'vitest';
import type { BlockPlacement, RulerLay } from '../index.js';
import { settle } from './helpers.js';
import { layerLay } from './small-helpers.js';

const Size = { width: 800, height: 400 };

function spec(rulerFirst = true) {
  const b = createSeqSpec({ title: 'chains' });
  const a = b.data.sequence('a', { alphabet: 'protein', letters: 'ACDEFGHIKL'.repeat(30) });
  const c = b.data.sequence('c', { alphabet: 'protein', letters: 'MNPQRSTVWY'.repeat(20) });
  b.views.view('v', (v) => {
    const s = v.section('complex', {});
    s.block('a', { of: a, label: 'Heavy chain' });
    s.block('c', { of: c, label: 'Light chain' });
    if (rulerFirst) s.track('ruler').layer('ruler', { type: 'ruler' });
    s.track('letters').layer('letters', { type: 'letters' });
    if (!rulerFirst) s.track('ruler').layer('ruler', { type: 'ruler' });
  });
  return b.build();
}

/** The x spans of the labels a ruler draws. */
function tickLabels(lay: RulerLay): [number, number][] {
  const out: [number, number][] = [];
  for (let j = 0; j < lay.n; j++)
    if (lay.shown[j]) out.push([lay.x[j] - lay.widths[j] / 2, lay.x[j] + lay.widths[j] / 2]);
  return out;
}

describe('block labels on the ruler line', () => {
  it('the default: a label row above the tracks, none on the ruler', async () => {
    const f = await (await settle(spec())).frame({ size: Size });
    const p = f.layout.sections[0].placement as BlockPlacement;
    expect(p.labelRow).toBeGreaterThan(0);
    expect(p.rulerLabelN).toBe(0);
    expect(Number.isNaN(p.rulerLabelY)).toBe(true);
  });

  it('`ruler`: no label row, each label at its block start on the ruler, the numbers clear of it; the row shorter', async () => {
    const row = await (await settle(spec())).frame({ size: Size });
    const f = await (await settle(spec(), [], { blocks: { labels: 'ruler' } })).frame({ size: Size });
    const p = f.layout.sections[0].placement as BlockPlacement;
    expect(p.labelRow).toBe(0);
    expect(p.rulerLabelY).toBe(p.strips.bandY[0]);
    expect(p.rulerLabelN).toBe(2);
    expect(p.rulerLabels[0]).toBeGreaterThanOrEqual(p.strips.axes[0].x0);
    expect(p.rulerLabels[2]).toBeGreaterThanOrEqual(p.strips.axes[1].x0);
    // the first block's numbers clear its label (and still number it)
    const ticks = tickLabels(layerLay<RulerLay>(f, 0));
    expect(ticks.length).toBeGreaterThan(0);
    for (const [a] of ticks) expect(a).toBeGreaterThan(p.rulerLabels[1]);
    const before = row.layout.sections[0].placement as BlockPlacement;
    expect(p.contentHeight).toBeLessThan(before.contentHeight);
  });

  it('`ruler` with a first track that draws no ruler: the label row kept', async () => {
    const f = await (await settle(spec(false), [], { blocks: { labels: 'ruler' } })).frame({ size: Size });
    const p = f.layout.sections[0].placement as BlockPlacement;
    expect(p.labelRow).toBeGreaterThan(0);
    expect(p.rulerLabelN).toBe(0);
  });
});
