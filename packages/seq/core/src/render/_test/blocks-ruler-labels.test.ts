/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A row's block labels on its ruler's line (`blocks.labels: ruler`): no label row, each label at its block's start on
// the first track's ruler, the ruler's numbers clear of it; the default keeps the label row; a row whose first track
// draws no ruler keeps it too.

import { SeqRuntime, seqToValue } from '@molstar/seq-core/data';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { describe, expect, it } from 'vitest';
import { type BlockPlacement, type Frame, recordDrawLists, type RulerLay } from '../index.js';
import { genomeSpec, toyGenome, twoGenomesSpec } from './genome-fixtures.js';
import { settle } from './helpers.js';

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

/** Every strip's ruler lay (the first band's first layer), in strip order. */
function rulerLays(f: Frame): RulerLay[] {
  const s = f.layout.sections[0];
  const bands = s.placement.strips.bands;
  return s.lays.filter((_, k) => k % bands === 0).map((l) => l[0].lay as RulerLay);
}

/** The labels pass's texts: `[text, y, font]`. */
const texts = (f: Frame): [string, number, string][] =>
  recordDrawLists(f.lists, ['labels'])
    .split('\n')
    .filter((l) => l.startsWith('text '))
    .map((l) => {
      const m = /^text "((?:[^"\\]|\\.)*)" ([-\d.]+) ([-\d.]+) \w+ "([^"]*)"/.exec(l)!;
      return [m[1], Number(m[3]), m[4]];
    });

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
    // each clear of its ruler well's rounded corner, as a letter sits inside its cell: never on the well's edge
    for (const i of [0, 1]) {
      const inset = p.rulerLabels[2 * i] - p.strips.axes[i].x0;
      expect(inset).toBeCloseTo(p.rulerInset, 6);
      expect(inset).toBeGreaterThan(4);
    }
    // each block's numbers clear its label (and still number it): both blocks
    const lays = rulerLays(f);
    expect(lays).toHaveLength(2);
    lays.forEach((lay, i) => {
      const ticks = tickLabels(lay);
      expect(ticks.length).toBeGreaterThan(0);
      for (const [a] of ticks) expect(a).toBeGreaterThan(p.rulerLabels[2 * i + 1]);
    });
    // each label drawn on the ruler's line, at its block's start
    const drawn = texts(f).filter(([t]) => t === 'Heavy chain' || t === 'Light chain');
    expect(drawn.map(([t]) => t)).toEqual(['Heavy chain', 'Light chain']);
    expect(new Set(drawn.map(([, y]) => y)).size).toBe(1);
    // on the numbers' baseline, in their size and bold: one line of names and numbers, the names the stronger (the
    // baseline was shared before: its line guards it; the size and the weight are what changed)
    const numbers = texts(f).filter(([t]) => /^\d+$/.test(t));
    expect(numbers.length).toBeGreaterThan(0);
    expect(drawn[0][1]).toBe(numbers[0][1]);
    expect(drawn.map(([, , font]) => font)).toEqual(['bold 10px sans', 'bold 10px sans']);
    expect(numbers[0][2]).toMatch(/^10px /);
    const before = row.layout.sections[0].placement as BlockPlacement;
    expect(p.contentHeight).toBeLessThan(before.contentHeight);
  });

  it('a chip’s label: in its pill at any slot, else on the line in its slot’s middle, no tick or number under it', async () => {
    const chips = (letters: boolean) => {
      const b = createSeqSpec({ title: 'ligand' });
      const a = b.data.sequence('a', { alphabet: 'protein', letters: 'ACDEFGHIKL'.repeat(13) });
      const l = b.data.sequence('l', { alphabet: 'protein', letters: 'X' });
      b.views.view('v', (v) => {
        const s = v.section('complex', {});
        s.block('a', { of: a, label: 'A' });
        s.block('l', { of: l, label: 'REA' });
        s.track('ruler').layer('ruler', { type: 'ruler' });
        if (letters) s.track('letters').layer('letters', { type: 'letters' });
      });
      return settle(b.build(), [], { blocks: { labels: 'ruler' }, labelWidth: 0 });
    };
    const pills = await chips(true);
    const lines = await chips(false);
    // every width: a slot is its label's width and its pads, taken apart again to a rounding
    for (let width = 700; width < 1400; width += 23) {
      const size = { width, height: 400 };
      const names = (f: Frame) => texts(f).filter(([t]) => t === 'REA');
      const f = await pills.frame({ size });
      expect(names(f), `in the pill at ${width}`).toEqual([]);
      const g = await lines.frame({ size });
      expect(names(g)).toHaveLength(1);
      const p = g.layout.sections[0].placement as BlockPlacement;
      const chip = p.strips.axes[1];
      const [x0, x1] = [p.rulerLabels[2], p.rulerLabels[3]];
      const lay = rulerLays(g)[1];
      expect((x0 + x1) / 2).toBeCloseTo(chip.x0 + chip.width / 2, 3);
      expect(lay.n).toBe(0);
      expect(x0).toBeGreaterThanOrEqual(chip.x0);
      expect(x1).toBeLessThanOrEqual(chip.x0 + chip.width);
      expect(tickLabels(lay)).toEqual([]);
    }
  });

  it('a chip with a letters track and no letter (none, or its tile pending): on the line, no number under it', async () => {
    const chips = (source: 'none' | 'pending') => {
      const b = createSeqSpec({ title: 'ligand' });
      const a = b.data.sequence('a', { alphabet: 'protein', letters: 'ACDEFGHIKL'.repeat(13) });
      // a source that serves no letters, or one whose letters are read by region
      const letters = source === 'pending';
      const file = b.data.source('s', {
        format: 'seq',
        value: seqToValue({
          coverage: {
            systems: [{ name: 'l', length: 1 }],
            shapes: letters ? [{ system: 'l', shape: 'letters' }] : [],
            levels: [1],
          },
          pairs: letters
            ? [
                {
                  request: { system: 'l', start: 0, end: 1, level: 1, shapes: ['letters'] },
                  answer: { ok: true, tables: { letters: { form: 'letters', start: 0, letters: 'X' } } },
                },
              ]
            : [],
        }),
      });
      const l = b.data.sequence('l', { alphabet: 'protein', name: 'l', source: file });
      b.views.view('v', (v) => {
        const s = v.section('complex', {});
        s.block('a', { of: a, label: 'A' });
        s.block('l', { of: l, label: 'REA' });
        s.track('ruler').layer('ruler', { type: 'ruler' });
        s.track('letters').layer('letters', { type: 'letters' });
      });
      return settle(b.build(), [SeqRuntime], { blocks: { labels: 'ruler' }, labelWidth: 0 });
    };
    const size = { width: 800, height: 400 };
    const onLine = (f: Frame) => {
      const p = f.layout.sections[0].placement as BlockPlacement;
      const slot = p.strips.axes[1];
      const drawn = recordDrawLists(f.lists, ['labels'])
        .split('\n')
        .filter((l) => l.startsWith('text "REA" '));
      expect(drawn).toHaveLength(1);
      const width = p.rulerLabels[3] - p.rulerLabels[2];
      expect(Number(drawn[0].split(' ')[2])).toBeCloseTo(slot.x0 + (slot.width - width) / 2, 1);
      expect(tickLabels(rulerLays(f)[1])).toEqual([]);
    };
    onLine(await (await chips('none')).frame({ size }));
    const s = await chips('pending');
    // the first frame, its tiles not asked for yet; then held: in the pill, not on the line too
    onLine(s.renderer.frame({ size }));
    const held = await s.frame({ size });
    expect(texts(held).filter(([t]) => t === 'REA')).toEqual([]);
    expect((held.layout.sections[0].placement as BlockPlacement).rulerLabelN).toBe(1);
  });

  it('`ruler` with a first track that draws no ruler: the label row kept', async () => {
    const f = await (await settle(spec(false), [], { blocks: { labels: 'ruler' } })).frame({ size: Size });
    const p = f.layout.sections[0].placement as BlockPlacement;
    expect(p.labelRow).toBeGreaterThan(0);
    expect(p.rulerLabelN).toBe(0);
  });

  it('`ruler` with runs and groups: the runs’ labels on the ruler’s line, the brackets and their names in the foot', async () => {
    const runs = await (await settle(genomeSpec(toyGenome(25, 3000)), [], { blocks: { labels: 'ruler' } })).frame({
      size: { width: 1200, height: 300 },
    });
    const p = runs.layout.sections[0].placement as BlockPlacement;
    expect(p.labelRow).toBe(0);
    expect(p.runN).toBeGreaterThan(0);
    const run = p.runText.slice(0, p.runN).find((t) => /contigs$/.test(t))!;
    const line = texts(runs).find(([t]) => t === run);
    expect(line).toBeDefined();
    // on the ruler band (its top to its foot)
    expect(line![1]).toBeGreaterThan(p.rulerLabelY);
    expect(line![1]).toBeLessThanOrEqual(p.rulerLabelY + p.rulerLabelH);
    const groups = await (await settle(twoGenomesSpec(), [], { blocks: { labels: 'ruler' } })).frame({
      size: { width: 1200, height: 300 },
    });
    const g = groups.layout.sections[0].placement as BlockPlacement;
    expect(g.footRow).toBeGreaterThan(0);
    const names = texts(groups).map(([t]) => t);
    expect(names).toContain('peach');
    expect(names).toContain('grape');
  });
});
