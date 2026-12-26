/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The click model (plugin › Events › Bindings, plugin › Sequence › Link): one gesture for the canvas and the band. A
// click adds what it picks, a click on what is all selected removes it in one click, Shift extends from the last pick,
// Cmd/Ctrl toggles. Its two consumers run the same clicks: the canvas (the pointer input's click on atoms, Select
// mode) and the band (Seq*'s select behavior's click on a residue, told to the side as a pick); each ends on the same
// residues, and the band shows the plugin's selection back.

import { readFileSync } from 'node:fs';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties } from '@molstar/model/model/structure/structure/properties';
import { type SeqViewer, structureFacts } from '@molstar/seq-viewer/headless';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import type { StructTargetReader } from '../../../selection/reader.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { DescribedComplex } from '../describe.js';
import { Sequence } from '../index.js';
import { FocusChannel } from '../structure-side.js';

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);

type Mods = { shift?: boolean; mod?: boolean };
/** A click on the residue `i` positions into the chain's observed run, with its modifiers. */
type Click = readonly [i: number, mods?: Mods];

let q: StructPluginInternals;
let ref: string;
let v: SeqViewer;
let chain: { address: string; chain: string; first: number };

beforeAll(async () => {
  q = (await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] })) as StructPluginInternals;
  const bytes = new Uint8Array(readFileSync(new URL('1tup.bcif', Examples)));
  const r = await q.commands.run('data.load-files', { files: [{ name: '1tup.bcif', bytes }] });
  if (!r.ok) throw new Error(r.message);
  ref = (r.value as LoadResult).structures[0];
  await q.settle();
  v = q.models.sequence.current as SeqViewer;
  const model = v.spec.model.value;
  const facts = structureFacts({ model, overlay: v.store.currentOverlay(model) }, DescribedComplex)!;
  const a = [...facts.units].sort((x, y) => (y.length ?? 0) - (x.length ?? 0))[0];
  chain = { address: a.address, chain: a.chain, first: a.observed[0] + 20 };
});
afterAll(() => q.dispose());

const reader = () => q.targets as StructTargetReader;

/** The selected residues' label_seq_id on the chain, in order. */
function selected(): number[] {
  const l = q.models.selection.lociOf(ref);
  const out = new Set<number>();
  if (l)
    StructureElement.Loci.forEachLocation(l, (loc) => {
      if (StructureProperties.chain.label_asym_id(loc) === chain.chain)
        out.add(StructureProperties.residue.label_seq_id(loc));
    });
  return [...out].sort((x, y) => x - y);
}

/** The canvas: the pointer input's click on one atom of the residue (made a residue at the select level). */
function clickCanvas(i: number, m: Mods = {}, count: 1 | 2 = 1) {
  const address = `${chain.chain}:${chain.first + i + 1}`;
  const residue = reader()
    .resolveLoci({ select: { address, numbering: 'label' } })
    .loci.get(ref)!;
  const loci = StructureElement.Loci.firstElement(residue);
  q.input.gesture({
    surface: 'canvas',
    gesture: 'click',
    loci,
    modifiers: { shift: !!m.shift, control: !!m.mod, meta: false, alt: false },
    count,
  });
}

/** The band: Seq*'s select behavior's click on the residue's cell (what its input does with the pixel's hit). */
function clickBand(i: number, m: Mods = {}, count: 1 | 2 = 1) {
  const select = v.behaviors.get('select');
  const hit = { system: chain.address, position: chain.first + i + 0.5, section: 'structure', layer: 'letters' };
  const mods = { shift: !!m.shift, mod: !!m.mod, alt: false, space: false };
  expect(select.click('structure', hit, mods, count)).toBe(true);
}

async function run(click: (i: number, m?: Mods) => void, clicks: readonly Click[]) {
  await q.commands.run('selection.clear');
  await q.settle();
  const after: number[][] = [];
  for (const [i, m] of clicks) {
    click(i, m);
    await q.settle();
    after.push(selected());
  }
  return after;
}

describe('the click model: the canvas and the band', () => {
  const n = (i: number) => (chain ? chain.first + i + 1 : i);
  // each click, then the residues selected after it
  const steps = (): { clicks: Click[]; expected: number[][] } => ({
    clicks: [[0], [2], [0], [4, { shift: true }], [3, { mod: true }], [3]],
    expected: [
      // a click adds
      [n(0)],
      // another adds too: additive by default
      [n(0), n(2)],
      // a click on a selected residue removes it, in one click
      [n(2)],
      // Shift extends from the last pick (the removal's residue, v5's) to it
      [n(0), n(1), n(2), n(3), n(4)],
      // Cmd/Ctrl toggles
      [n(0), n(1), n(2), n(4)],
      // a click on an unselected residue adds it back
      [n(0), n(1), n(2), n(3), n(4)],
    ],
  });

  it('the canvas, in Select mode', async () => {
    await q.commands.run('selection.set-mode', { mode: 'select' });
    const { clicks, expected } = steps();
    expect(await run(clickCanvas, clicks)).toEqual(expected);
  });

  it('the band, in either mode: the same residues, and Seq*’s own selection never the decider', async () => {
    const { clicks, expected } = steps();
    for (const mode of ['select', 'interact'] as const) {
      await q.commands.run('selection.set-mode', { mode });
      expect(await run(clickBand, clicks)).toEqual(expected);
    }
    // the band shows the plugin's selection back: one range of five residues on the chain
    const shown = v.selection.value.value.shown;
    expect(shown.parts.map((p) => [p.system, [...p.ranges]])).toEqual([
      [chain.address, [chain.first, chain.first + 5]],
    ]);
  });

  for (const [name, click] of [
    ['the canvas', clickCanvas],
    ['the band', clickBand],
  ] as const)
    it(`a double click (${name}): its two clicks toggle in and out, then \`dblclick\` focuses`, async () => {
      await q.commands.run('selection.set-mode', { mode: 'select' });
      await q.commands.run('selection.clear');
      await q.commands.run('focus.clear');
      await q.settle();
      const said: string[] = [];
      const off = q.events.command.subscribe((e) => !e.quiet && said.push(e.id));
      click(7);
      click(7, {}, 2);
      await q.settle();
      off.unsubscribe();
      // what it did last is what is said: the taking back of the first click's toggle is quiet
      expect(said).toEqual(['selection.toggle', 'focus.set']);
      expect(selected()).toEqual([]);
      const f = reader().resolveLoci(q.models.focus.current.value!.target).loci.get(ref)!;
      expect(StructureProperties.residue.label_seq_id(StructureElement.Loci.getFirstLocation(f)!)).toBe(n(7));
    });

  it('a click on nothing in the band: the focus ends and its zoom goes back; the selection on the next', async () => {
    const empty = () => {
      const mods = { shift: false, mod: false, alt: false, space: false };
      expect(v.behaviors.get('select').click('structure', undefined, mods, 1)).toBe(true);
    };
    await q.commands.run('selection.set-mode', { mode: 'interact' });
    await q.commands.run('focus.clear');
    await q.settle();
    v.resize(1000);
    v.draw();
    v.view.fit(v.frame!.layout.sections[0].section.address);
    expect(q.models.sequence.zoomed).toBe(false);
    clickBand(3);
    clickCanvas(9);
    await q.settle();
    expect(q.models.focus.current.value).toBeDefined();
    expect(q.models.sequence.zoomed).toBe(true);
    // what is focused is marked in the band while it is
    const mark = () => v.highlight.get(FocusChannel);
    expect(mark()?.label).toBe('Focused');
    expect([...mark()!.shown.parts[0].ranges]).toEqual([chain.first + 9, chain.first + 10]);
    empty();
    await q.settle();
    expect(q.models.focus.current.value).toBeUndefined();
    expect(mark()?.shown.parts.length ?? 0).toBe(0);
    expect(q.models.sequence.zoomed).toBe(false);
    expect(selected()).toEqual([n(3)]);
    empty();
    await q.settle();
    expect(selected()).toEqual([]);
    expect(v.selection.value.value.shown.parts).toEqual([]);
  });

  it("the band's own double click on a residue is unbound: the plugin's decides it, once", () => {
    for (const target of ['cell', 'item'] as const)
      expect(v.bindings.resolve('double-click', { shift: false, mod: false, alt: false, space: false }, target)).toBe(
        undefined,
      );
  });

  it("the selection's level: a band click at the chain level selects the chain, as the canvas's", async () => {
    await q.commands.run('selection.set-mode', { mode: 'select' });
    await q.commands.run('selection.set-granularity', { level: 'chain' });
    try {
      const counts: number[] = [];
      for (const click of [clickCanvas, clickBand]) {
        await q.commands.run('selection.clear');
        await q.settle();
        click(3);
        await q.settle();
        counts.push(q.models.selection.summary.value.count.residues);
      }
      expect(counts[0]).toBeGreaterThan(50);
      expect(counts[1]).toBe(counts[0]);
    } finally {
      await q.commands.run('selection.set-granularity', { level: 'residue' });
    }
  });

  it('a range selected: one click on a residue in it removes that residue, the rest kept', async () => {
    await q.commands.run('selection.clear');
    const address = `${chain.chain}:${n(0)}-${n(5)}`;
    await q.commands.run('selection.set', { target: { select: { address, numbering: 'label' } } });
    await q.settle();
    clickBand(2);
    await q.settle();
    expect(selected()).toEqual([n(0), n(1), n(3), n(4), n(5)]);
  });
});

describe('the band’s menu', () => {
  it('the residue under a point; nothing off the letters', async () => {
    v.resize(4000);
    v.draw();
    const seen = new Set<string>();
    for (let y = 0; y < v.height; y += 4)
      for (let x = 0; x < 4000; x += 400) {
        const t = q.models.sequence.targetAt(x, y);
        if (t) seen.add(`${reader().resolve(t.target).count.residues} ${t.label !== ''}`);
      }
    // a row stands for the chain's copies: a residue, or that residue of each copy
    expect([...seen]).toEqual(['1 true']);
    expect(q.models.sequence.targetAt(-50, -50)).toBeUndefined();
  });

  it('`sequence.fit`: back to the whole, greyed while it is shown', async () => {
    const view = v.view;
    const section = v.frame!.layout.sections[0].section.address;
    // (the double clicks above zoomed to what they focused)
    view.fit(section);
    expect(q.commands.describe('sequence.fit')).toMatchObject({ available: false });
    view.zoom(section, 4);
    v.draw();
    expect(q.models.sequence.zoomed).toBe(true);
    expect((await q.commands.run('sequence.fit')).ok).toBe(true);
    expect(q.models.sequence.zoomed).toBe(false);
  });
});
