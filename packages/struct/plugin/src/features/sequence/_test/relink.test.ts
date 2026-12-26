/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band linked again (plugin › Sequence, Link; Seq*'s Host link, Clearing): another assembly, another model, the
// band closed and opened end a link and make one. The person's selection and focus stay, and the new link shows them.

import { printJson } from '@molstar/core/repr/codecs/json';
import { location } from '@molstar/seq-viewer/headless';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { testStructPlugin } from '../../../testing.js';
import { assemblyCif } from './copies.js';

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function run(id: string, args: object = {}) {
  const r = await p!.commands.run(id as never, args as never, { origin: 'person' });
  if (!r.ok) throw new Error(r.message);
  await p!.settle();
  // a selection message of the band waits for a frame
  await new Promise((f) => setTimeout(f, 20));
  await p!.settle();
  return r;
}
/** Two assemblies of one chain, two copies and one, in two models. */
function cif() {
  const one = assemblyCif(2, 40)
    .replace("1 'author_defined_assembly'", "1 'author_defined_assembly'\n2 'author_defined_assembly'")
    .replace("1 '(1-2)' A", "1 '(1-2)' A\n2 '(1)' A");
  const atoms = one.split('\n').filter((l) => l.startsWith('ATOM'));
  return `${one}${atoms.map((l, i) => l.replace(/^ATOM \d+/, `ATOM ${41 + i}`).replace(/ 1$/, ' 2')).join('\n')}\n`;
}

/** Residues 5 to 8 selected and residue 20 focused, by a person; the selection's and focus's commands from then on. */
async function made(band = true) {
  const features = DefaultStructPluginSpec().features!.filter((f) => band || f.id !== 'sequence');
  p = (await testStructPlugin({ features, replace: true })) as StructPluginInternals;
  const r = await p.api.data.loadData({ data: cif(), format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  const structure = (r.value as LoadResult).structures[0];
  if (band) await run('sequence.set-chains', { structure, chains: 'all', apart: true });
  await run('selection.set', { target: { structures: [structure], select: { address: 'A:5-8' } } });
  await run('focus.set', { target: { structures: [structure], select: { address: 'A:20' } } });
  const ran: string[] = [];
  p.events.command.subscribe((e) => void (/^(selection|focus)\./.test(e.id) && ran.push(e.id)));
  return { structure, ran };
}
const state = () => ({
  selected: p!.models.selection.summary.value.label,
  focused: (p!.models.focus.state?.target as any)?.select,
});
/** The residues the band shows selected, over its rows. */
const inBand = () =>
  p!.models.sequence.current!.selection.value.value.shown.parts.map((x) => [x.system.slice(-2), ...x.ranges]);

type Change = (structure: string) => Promise<unknown>;
const Changes: Record<string, { change: Change; rows: number }> = {
  'another assembly': {
    change: (structure) => run('structure.set-assembly', { structure, assembly: '2' }),
    rows: 1,
  },
  'another assembly and back': {
    change: async (structure) => {
      await run('structure.set-assembly', { structure, assembly: '2' });
      await run('structure.set-assembly', { structure, assembly: '1' });
    },
    // the first copy's, all that the one between had
    rows: 1,
  },
  'another model': { change: (structure) => run('structure.set-model', { structure, model: 1 }), rows: 2 },
};

describe('the band linked again leaves the selection and the focus as they are without a band, and shows them', () => {
  for (const [name, { change, rows }] of Object.entries(Changes))
    it(name, async () => {
      await change((await made(false)).structure);
      const without = state();
      await p!.dispose();
      const { structure, ran } = await made();
      const reveal = vi.spyOn(p!.models.sequence.current!.addresses, 'revealLocation');
      await change(structure);
      expect(ran).toEqual([]);
      expect(state()).toEqual(without);
      expect(inBand()).toHaveLength(rows);
      expect(reveal).not.toHaveBeenCalled();
    });

  it('a switch that ends the focus gives the band its zoom back', async () => {
    const { structure } = await made();
    const { view } = p!.models.sequence.current!;
    const range = () => {
      const r = view.get(view.resolved.value!.sections[0].address)!;
      return [Math.round(r.start), Math.round(r.end)];
    };
    await run('focus.clear');
    const before = range();
    await run('focus.set', { target: { structures: [structure], select: { address: 'A:20' } } });
    expect(range()).not.toEqual(before);
    await run('structure.set-assembly', { structure, assembly: 'model' });
    expect(p!.models.focus.state).toBeUndefined();
    expect(range()).toEqual(before);
  });

  it('the band closed and opened', async () => {
    const { structure, ran } = await made();
    const before = [state(), inBand()];
    await run('sequence.show', { structure: null });
    expect(ran).toEqual([]);
    await run('sequence.show', { structure });
    expect(ran).toEqual([]);
    expect([state(), inBand()]).toEqual(before);
    // cleared while the band is closed: nothing selected in it when it opens
    await run('sequence.show', { structure: null });
    await run('selection.clear');
    await run('sequence.show', { structure });
    expect(inBand()).toEqual([]);
  });

  it('a selection made in the band in the frame of a switch is the plugin’s', async () => {
    const { structure } = await made();
    await run('selection.clear');
    const { selection } = p!.models.sequence.current!;
    const loc = location({ parts: [{ system: '/data/structure/u0', ranges: [9, 12] }] });
    selection.set({ elements: selection.value.value.elements, location: loc, shown: loc });
    await run('structure.set-assembly', { structure, assembly: '2' });
    expect(state().selected).toContain('10–12');
    expect(inBand()).toEqual([['u0', 9, 12]]);
  });

  it('a selection made in the band in the frame another entry comes is sent to none', async () => {
    const { structure, ran } = await made();
    await run('selection.clear');
    ran.length = 0;
    const { selection } = p!.models.sequence.current!;
    const loc = location({ parts: [{ system: '/data/structure/u0', ranges: [9, 12] }] });
    selection.set({ elements: selection.value.value.elements, location: loc, shown: loc });
    const { data } = p!.host.engine.state;
    const raw = [...data.cells.values()].find((c) => typeof (c.transform.params as any)?.data === 'string')!;
    const params = {
      ...(raw.transform.params as object),
      data: cif().replaceAll('ASM', 'BSM').replaceAll('ALA', 'GLY'),
    };
    await p!.host.engine.runTask(data.updateTree(data.build().to(raw.transform.ref).update(params)));
    await p!.settle();
    await new Promise((f) => setTimeout(f, 20));
    await p!.settle();
    expect(p!.models.scene.structureData(structure)?.model.entryId).toBe('BSM');
    expect(ran.filter((id) => id === 'selection.set')).toEqual([]);
    expect(p!.models.selection.isEmpty).toBe(true);
  });

  it('a SeqViewSpec whose structure is gone keeps no selection of it', async () => {
    const { structure } = await made();
    await run('data.load-svs', { data: printJson(p!.models.sequence.current!.spec.root.value) });
    expect([p!.models.sequence.structure.value, inBand().length]).toEqual([structure, 2]);
    const { data } = p!.host.engine.state;
    await p!.host.engine.runTask(data.updateTree(data.build().delete(structure)));
    await p!.settle();
    expect(p!.models.sequence.source.value).toBe('svs');
    expect(inBand()).toEqual([]);
  });

  it('a link that ends leaves nothing on the viewer’s signal', async () => {
    const { structure } = await made();
    const signal = p!.models.sequence.current!.retiredSignal;
    const added = vi.spyOn(signal, 'addEventListener');
    const removed = vi.spyOn(signal, 'removeEventListener');
    for (const assembly of ['2', '1', '2', '1']) await run('structure.set-assembly', { structure, assembly });
    expect(added.mock.calls.length).toBeGreaterThan(0);
    expect(removed.mock.calls.length).toBe(added.mock.calls.length);
  });
});
