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
import { type SeqViewer, structureFacts } from '@molstar/seqx-viewer/headless';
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
function clickCanvas(i: number, m: Mods = {}) {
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
  });
}

/** The band: Seq*'s select behavior's click on the residue's cell (what its input does with the pixel's hit). */
function clickBand(i: number, m: Mods = {}) {
  const select = v.behaviors.get('select');
  const hit = { system: chain.address, position: chain.first + i + 0.5, section: 'structure', layer: 'letters' };
  expect(select.click('structure', hit, { shift: !!m.shift, mod: !!m.mod, alt: false, space: false })).toBe(true);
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
