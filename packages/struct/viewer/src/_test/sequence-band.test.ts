/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { SceneTreeModel } from '../views/scene/scene-tree.js';
import {
  bandContentHeight,
  sequenceBandHeight,
  sequenceBandRoom,
  sequenceBandShown,
} from '../views/sequence/sequence-band.js';
import { SequenceInspectorModel } from '../views/sequence/sequence-inspector-model.js';
import { bandShownFor } from '../views/sequence/sequence-menu.js';
import { crowdedCif, defaultPlugin, ligandsCif, load1cbs, submenu } from './fixture.js';

// The sequence band and the Sequence node, headless (viewer › Sequence): when the band shows (EC-44, EC-124), the
// Sequence row's facts and menu, the inspector's model over a real plugin (its chains through the search, 1,000 of
// them; its tracks; every edit a command, the document's on the one undo stack).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

const disposers: (() => void)[] = [];
afterEach(async () => {
  for (const d of disposers.splice(0)) d();
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const run = (id: string, args: object = {}) =>
  (plugin.commands as unknown as { run(id: string, args: object): Promise<never> }).run(id, args);

async function loadData(data: string) {
  const r = await plugin.api.data.loadData({ data, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  return r.value.structures[0];
}

const structureOf = () => plugin.models.scene.resolveStructures().refs[0];

async function tree() {
  const m = new SceneTreeModel({ plugin, run });
  disposers.push(() => m.dispose());
  await plugin.settle();
  await new Promise((r) => setTimeout(r, 0));
  return m;
}

describe('the band shows', () => {
  it('for the followed structure with polymers; style none, chains none (EC-124): none; a chain again: shown', async () => {
    const shown = sequenceBandShown(plugin);
    expect(shown.value).toBe(false);
    await load1cbs(plugin);
    expect(plugin.models.sequence.structure.value).toBe(structureOf());
    expect(shown.value).toBe(true);
    await run('sequence.set-style', { style: 'none' });
    expect(shown.value).toBe(false);
    await run('sequence.set-style', { style: 'tracks' });
    await run('sequence.set-chains', { chains: [] });
    await plugin.settle();
    expect(shown.value).toBe(false);
    await run('history.undo');
    await plugin.settle();
    expect(shown.value).toBe(true);
  });

  it('has its room from the moment a load builds the structure, and keeps it as the band comes', async () => {
    const room = sequenceBandRoom(plugin);
    const told: string[] = [];
    disposers.push(
      room.listen(() => told.push(`${room.value} ${plugin.models.loads.state.value.at(-1)?.state ?? 'landed'}`)),
    );
    await load1cbs(plugin);
    expect(told).toEqual(['true building']);
    expect(sequenceBandShown(plugin).value).toBe(true);
    await run('sequence.set-style', { style: 'none' });
    expect(room.value).toBe(false);
    await run('sequence.set-style', { style: 'tracks' });
  });

  it('has the height of the tracks to come from the moment a load builds the structure, then its content’s', async () => {
    const more = { id: 'test.more', label: 'More', auto: () => true, layer: () => ({ type: 'ruler' }) };
    const own = await testStructPlugin({
      features: [...DefaultStructPluginSpec().features, { id: 'test', title: 'Test', sequenceTracks: [more] }],
      replace: true,
    });
    disposers.push(() => void own.dispose());
    const height = sequenceBandHeight(own);
    const told: string[] = [];
    disposers.push(
      height.listen(() => told.push(`${height.value} ${own.models.loads.state.value.at(-1)?.state ?? 'landed'}`)),
    );
    await load1cbs(own);
    expect(told).toEqual(['134 building']);
    bandContentHeight(own).set(120);
    expect(height.value).toBe(120);
    bandContentHeight(own).set(undefined);
    await own.commands.run('sequence.set-chains', { chains: 'all', apart: true });
    expect(height.value).toBeUndefined();
  });

  it('EC-44: a structure with no polymer has no band and no Sequence node', async () => {
    // a polymer of one residue and ligands: the Sequence node shows; the same file's ligands alone have none
    await loadData(ligandsCif(2));
    const m = await tree();
    expect(m.rows.value.some((r) => r.group === 'sequence')).toBe(true);
    await plugin.commands.run('session.clear', { confirm: true });
    await plugin.settle();
    const ligandsOnly = ligandsCif(2)
      .split('\n')
      .filter((l) => !l.startsWith('ATOM'))
      .join('\n');
    await loadData(ligandsOnly);
    const n = await tree();
    expect(n.rows.value.some((r) => r.group === 'structure' || r.type === 'node')).toBe(true);
    expect(n.rows.value.some((r) => r.group === 'sequence')).toBe(false);
    expect(sequenceBandShown(plugin).value).toBe(false);
  });
});

describe('the Sequence node', () => {
  it('its eye while the band’s chunk loads: on, pressed off at once, and the band never appears; on again, once', async () => {
    // a plugin of its own: the viewer not made yet
    const own = await defaultPlugin();
    const seq = own.models.sequence;
    const model = seq as unknown as { make(): Promise<unknown> };
    const make = model.make.bind(model);
    let open!: () => void;
    let gate = new Promise<void>((r) => (open = r));
    const spy = vi.spyOn(model, 'make').mockImplementation(() => gate.then(make));
    const drawn: unknown[] = [];
    disposers.push(
      () => open(),
      () => spy.mockRestore(),
      () => void own.dispose(),
      seq.structure.listen((v) => void drawn.push(v)),
    );
    const r = await own.api.data.loadData({ data: ligandsCif(2), format: 'mmcif' }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    const structure = r.value.structures[0];
    const m = new SceneTreeModel({
      plugin: own,
      run: (id, args = {}) => (own.commands as unknown as { run: typeof run }).run(id, args),
    });
    disposers.push(() => m.dispose());
    await new Promise((f) => setTimeout(f, 0));
    const row = m.rows.value.find((x) => x.group === 'sequence')!;
    const eye = m.visible(row)!;
    // the inspector's reads the same
    const inspector = bandShownFor(seq, structure);
    expect([eye.value, inspector.value]).toEqual([true, true]);
    const off = m.toggleVisible(row);
    expect(eye.value).toBe(false);
    await off;
    expect(inspector.value).toBe(false);
    open();
    await own.settle();
    expect([eye.value, inspector.value, sequenceBandShown(own).value, drawn]).toEqual([false, false, false, []]);
    // on, off and on again while it is made
    gate = new Promise<void>((f) => (open = f));
    const sent = [m.toggleVisible(row), m.toggleVisible(row), m.toggleVisible(row)];
    expect(eye.value).toBe(true);
    open();
    await Promise.all(sent);
    await own.settle();
    expect([eye.value, inspector.value, drawn]).toEqual([true, true, [structure]]);
  });

  it('its row: "3 tracks · auto", the eye the band, a pick its inspector; its menu every F-SEQ-3 action', async () => {
    await load1cbs(plugin);
    const m = await tree();
    const row = m.rows.value.find((r) => r.group === 'sequence')!;
    expect(m.facts(row).value).toBe('3 tracks · auto');
    await run('sequence.follow', { on: false });
    expect(m.facts(row).value).toBe('3 tracks');
    expect(m.visible(row)!.value).toBe(true);
    m.toggleVisible(row);
    await plugin.settle();
    expect(m.visible(row)!.value).toBe(false);
    m.pick(row);
    expect(m.picked.value).toBe(`${structureOf()}/sequence`);
    expect(m.familyTarget('styles')).toBe(`@${structureOf()}`);
    expect(m.hasMenu(row)).toBe(true);
    expect(m.menu(row).map((i) => i.label)).toEqual([
      'Add track',
      'Style',
      'Letter colors',
      'Chains',
      'Ligands and water',
      'Follow automatically',
      'Legend',
      'Numbers',
      'Lens',
    ]);
    // what the ruler counts by: the file's by default
    const numbers = () => submenu(m.menu(row).find((x) => x.id === 'core.sequence.numbers'));
    expect(numbers().map((x) => [x.label, x.on])).toEqual([
      ['Sequence', true],
      ['Author', false],
    ]);
    numbers()[1].run();
    await plugin.settle();
    expect(plugin.models.sequence.numbering.value).toBe('auth');
    expect(numbers().map((x) => x.on)).toEqual([false, true]);
    await run('sequence.set-numbering', { numbering: 'label' });
    // the lens: on by default, at the pointer, its values with it; each its command, live
    const lens = () => submenu(m.menu(row).find((x) => x.id === 'core.sequence.lens'));
    expect(
      lens()
        .filter((x) => x.on)
        .map((x) => x.label),
    ).toEqual(['Show', 'Values', 'Automatic', 'At the pointer']);
    lens()
      .find((x) => x.label === '61 residues')!
      .run();
    await plugin.settle();
    expect(plugin.models.sequence.lens.value.positions).toBe(61);
    await run('sequence.set-lens', { positions: 'auto' });
    await run('sequence.follow', { on: true });
  });

  it('its inspector: style, letters, chains, follow, legend, tracks (their names, "1 hidden"); each a command, undone', async () => {
    await load1cbs(plugin);
    const s = structureOf();
    const i = new SequenceInspectorModel({ plugin, run }, s);
    expect(i.chains.value.map((c) => c.id)).toEqual(['A']);
    expect(i.chainsMode.value).toBe('all');
    expect(i.tracks.value.map((t) => [t.id, t.label, t.shown])).toEqual([
      ['ruler', 'Ruler', true],
      ['letters', 'Residues', true],
      ['secondary', 'Secondary structure', true],
    ]);
    expect(i.hidden.value).toBe(0);
    await i.toggleTrack('ruler');
    expect(i.hidden.value).toBe(1);
    const steps = plugin.models.history.steps.value.length;
    await i.toggleTrack('ruler');
    expect(i.hidden.value).toBe(0);
    expect(i.facts.value).toBe('3 tracks · auto');
    await i.setColors('hydrophobicity');
    expect(i.colors.value).toBe('hydrophobicity');
    await i.setChainsMode('none');
    expect(i.chainsMode.value).toBe('none');
    expect(plugin.models.history.steps.value.length).toBe(steps + 3);
    await run('history.undo');
    expect(i.chainsMode.value).toBe('all');
    // the view's: no step
    await i.setStyle('text');
    await i.setLegend(false);
    expect([i.style.value, i.legend.value]).toEqual(['text', false]);
    expect(plugin.models.history.steps.value.length).toBe(steps + 2);
    await i.setStyle('tracks');
    await i.setLegend(true);
    await i.setLens({ values: false });
    expect(i.lens.value.values).toBe(false);
    await i.setLens({ values: true });
  });

  it('the kinds: the ligands by default; a switch each and the menu’s toggles one step each, undone', async () => {
    await loadData(ligandsCif(2));
    const s = structureOf();
    const i = new SequenceInspectorModel({ plugin, run }, s);
    expect(i.kinds.value).toEqual(['ligands']);
    expect(i.everything.value).toBe(false);
    const steps = plugin.models.history.steps.value.length;
    await i.toggleKind('water');
    await plugin.settle();
    expect(i.kinds.value).toEqual(['ligands', 'water']);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    await run('history.undo');
    expect(i.kinds.value).toEqual(['ligands']);
    // the row's menu: a toggle a kind (menuitemcheckbox), then Everything
    const m = await tree();
    const row = m.rows.value.find((r) => r.group === 'sequence')!;
    const kinds = () => submenu(m.menu(row).find((x) => x.id === 'core.sequence.kinds'));
    expect(kinds().map((x) => [x.label, x.choice, x.on])).toEqual([
      ['Ligands', undefined, true],
      ['Ions', undefined, false],
      ['Water', undefined, false],
      ['Sugars', undefined, false],
      ['Everything', undefined, false],
    ]);
    kinds()[0].run();
    await plugin.settle();
    expect(i.kinds.value).toEqual([]);
    // v5's Everything: every kind, one step; off: none
    kinds()[4].run();
    await plugin.settle();
    expect([i.kinds.value, i.everything.value]).toEqual([['ligands', 'ions', 'water', 'sugars'], true]);
    expect(kinds()[4].on).toBe(true);
    await i.setEverything(false);
    await plugin.settle();
    expect(i.kinds.value).toEqual([]);
  });

  it('EC-37: the followed structure removed: no band, the Sequence row unpicked, its chains let go', async () => {
    await load1cbs(plugin);
    const s = structureOf();
    const shown = sequenceBandShown(plugin);
    const m = await tree();
    m.pick(m.rows.value.find((r) => r.group === 'sequence')!);
    const i = new SequenceInspectorModel({ plugin, run }, s);
    expect([shown.value, m.picked.value, i.chains.value.length]).toEqual([true, `${s}/sequence`, 1]);
    await run('structure.remove', { structure: s });
    await plugin.settle();
    await new Promise((r) => setTimeout(r, 0));
    expect(plugin.models.sequence.structure.value).toBeUndefined();
    expect(shown.value).toBe(false);
    expect(m.picked.value).toBeUndefined();
    expect(i.chains.value).toEqual([]);
  });

  it("a chain unticked in the checklist, undone: the checklist's state says it is shown again", async () => {
    const s = await loadData(crowdedCif(3));
    const i = new SequenceInspectorModel({ plugin, run }, s);
    await i.toggleChain('C1');
    expect([...i.shown.value]).toEqual(['C0', 'C2']);
    expect(i.chainsCount.value).toBe('2 of 3');
    await run('history.undo');
    await plugin.settle();
    expect(i.chainsMode.value).toBe('all');
    expect([...i.shown.value]).toEqual(['C0', 'C1', 'C2']);
    expect(i.chainsCount.value).toBe('');
  });

  it('Show all: every hidden track in one step, undone as one', async () => {
    await load1cbs(plugin);
    const s = structureOf();
    const i = new SequenceInspectorModel({ plugin, run }, s);
    await i.toggleTrack('letters');
    await i.toggleTrack('secondary');
    expect(i.hidden.value).toBe(2);
    const steps = plugin.models.history.steps.value.length;
    await i.showAllTracks();
    expect(i.hidden.value).toBe(0);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    await run('history.undo');
    expect(i.hidden.value).toBe(2);
  });

  it('1,000 chains: the search by chain id keeps the matches; a pick runs one set-chains, "1 of 1,000" said', async () => {
    const s = await loadData(crowdedCif(1000));
    const i = new SequenceInspectorModel({ plugin, run }, s);
    expect(i.chains.value).toHaveLength(1000);
    i.search('c99');
    expect(i.rows.value.map((c) => c.id)).toEqual([
      'C99',
      'C990',
      'C991',
      'C992',
      'C993',
      'C994',
      'C995',
      'C996',
      'C997',
      'C998',
      'C999',
    ]);
    i.search('C512');
    expect(i.rows.value.map((c) => c.id)).toEqual(['C512']);
    const ran: string[] = [];
    const sub = plugin.events.command.subscribe((e) => ran.push(e.id));
    await i.toggleChain('C512');
    sub.unsubscribe();
    expect(ran.filter((id) => id === 'sequence.set-chains')).toHaveLength(1);
    expect(i.chainsMode.value).toBe('some');
    expect(i.chainsCount.value).toBe('999 of 1,000');
    await i.setChainsMode('none');
    await i.toggleChain('C7');
    expect(plugin.models.sequence.band(s).chains).toEqual(['C7']);
    expect(i.chainsCount.value).toBe('1 of 1,000');
  });
});
