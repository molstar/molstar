/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import {
  FocusKey,
  FocusOptionsModel,
  FocusSurroundingsModel,
  focusLabel,
  SurroundingsBehavior,
} from '../views/scene/scene-focus.js';
import { type SceneRow, SceneTreeModel } from '../views/scene/scene-tree.js';
import { defaultPlugin, ligandsCif, load1cbs } from './fixture.js';

// Scene's Focus group (viewer › Scene › Focus), headless: a real plugin. F-FOCUS-*: the group while structures are
// loaded, closed until opened (or something is focused); open, v5's entries (`focus.entries`) and the polymer chains,
// each a `focus.set` (Shift adds), the recent foci (Focus again), the focused row (Frame again, Keep this view,
// Unfocus, Unfocus and reset the camera), its options in the inspector (`focus.set` of the same target).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

let model: SceneTreeModel | undefined;
let ran: { id: string; args: Record<string, unknown> }[] = [];
afterEach(async () => {
  model?.dispose();
  model = undefined;
  ran = [];
  await plugin.commands.run('focus.clear', {});
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const tick = async () => {
  await plugin.settle();
  for (let i = 0; i < 6; i++) await Promise.resolve();
};

const host = {
  get plugin() {
    return plugin;
  },
  run: (id: string, args: object = {}) => {
    ran.push({ id, args: args as Record<string, unknown> });
    return (plugin.commands as unknown as { run(id: string, a: object): Promise<never> }).run(id, args);
  },
};

function make() {
  model = new SceneTreeModel(host);
  return model;
}

const section = (m: SceneTreeModel) => m.rows.value.find((r) => r.key === 'section:focus');
const focusRows = (m: SceneTreeModel) => {
  const rows = m.rows.value;
  const at = rows.findIndex((r) => r.key === 'section:focus');
  return at < 0 ? [] : rows.slice(at + 1).filter((r) => r.level === 1);
};
const text = (m: SceneTreeModel, r: SceneRow) => m.label(r).value;
const REA = /^RETINOIC ACID: REA/;
/** What can be focused (the recent foci aside: the plugin's history outlives a test). */
const offers = (m: SceneTreeModel) => focusRows(m).filter((r) => r.focus === 'offer');
const rea = (m: SceneTreeModel) => offers(m).find((r) => REA.test(text(m, r)))!;

/** The group opened, its entries read. */
async function open(m: SceneTreeModel) {
  m.setOpen(section(m)!, true);
  await tick();
}

async function loadCif(cif: string, label: string) {
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif', label } as never, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
}

describe("Scene's Focus group", () => {
  it('nothing loaded: no Focus group', () => {
    const m = make();
    expect(section(m)).toBeUndefined();
  });

  it("loaded: closed, nothing focused says so; open: v5's entries and the polymer chains", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    expect(m.label(section(m)!).value).toBe('Focus');
    expect(m.facts(section(m)!).value).toBe('nothing focused');
    expect(m.isOpen(section(m)!)).toBe(false);
    expect(focusRows(m)).toEqual([]);
    await open(m);
    const labels = offers(m).map((r) => text(m, r));
    expect(labels).toEqual([expect.stringMatching(REA), 'Chain A']);
    expect(m.facts(rea(m)).value).toBe('ligand');
    expect(m.menu(rea(m)).map((i) => i.id)).toEqual(['focus', 'add']);
  });

  it('an entry focuses its own atoms; the focused row comes first, named by the entry', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await open(m);
    const row = rea(m);
    m.pick(row);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.set', args: { target: row.offer!.target } });
    expect(row.offer!.target.select).toHaveProperty('bundle');
    const first = focusRows(m)[0];
    expect(first).toMatchObject({ key: FocusKey, focus: 'current' });
    expect(text(m, first)).toMatch(REA);
    expect(m.facts(first).value).toMatch(/Å around/);
    expect(m.menu(first).map((i) => i.id)).toEqual(['frame', 'keep', 'unfocus']);
  });

  it('Shift adds to the focus (one union in the structure)', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await open(m);
    m.pick(rea(m));
    await tick();
    m.pick(offers(m).find((r) => text(m, r) === 'Chain A')!, true);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.set', args: { add: true } });
    expect(plugin.models.focus.current.value?.target.select).toMatchObject({ combine: 'union' });
  });

  it('the recent foci are rows: Focus again', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await open(m);
    m.pick(rea(m));
    await tick();
    m.pick(offers(m).find((r) => text(m, r) === 'Chain A')!);
    await tick();
    // newest first: what this test focused before Chain A
    const recent = focusRows(m).filter((r) => r.focus === 'recent');
    expect(text(m, recent[0])).toMatch(REA);
    expect(m.icon(recent[0]).value).toBe('history');
    m.pick(recent[0]);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.again', args: { index: 1 } });
    expect(text(m, focusRows(m)[0])).toMatch(REA);
  });

  it('the focused row picked: its options in the inspector, the camera to it again; Unfocus ends both', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await open(m);
    m.pick(rea(m));
    await tick();
    m.pick(focusRows(m)[0]);
    expect(m.picked.value).toBe(FocusKey);
    expect(ran.at(-1)).toMatchObject({ id: 'camera.frame' });
    m.menu(focusRows(m)[0])
      .find((i) => i.id === 'unfocus')!
      .run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.clear' });
    expect(plugin.models.focus.current.value).toBeUndefined();
    expect(focusRows(m).some((r) => r.focus === 'current')).toBe(false);
    expect(m.picked.value).toBeUndefined();
  });

  it("v5's Reset with a view: Unfocus and reset the camera", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await open(m);
    m.pick(rea(m));
    await tick();
    const describe = plugin.commands.describe.bind(plugin.commands);
    const spy = vi
      .spyOn(plugin.commands, 'describe')
      .mockImplementation((id: string) =>
        id === 'camera.reset' ? { ...describe(id), available: true } : describe(id),
      );
    const reset = m.menu(focusRows(m)[0]).find((i) => i.id === 'reset')!;
    spy.mockRestore();
    reset.run();
    await tick();
    expect(ran.slice(-2).map((r) => r.id)).toEqual(['focus.clear', 'camera.reset']);
    expect(plugin.models.focus.current.value).toBeUndefined();
  });

  it('Keep this view runs focus.keep: the focus a component', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await open(m);
    m.pick(rea(m));
    await tick();
    m.menu(focusRows(m)[0])
      .find((i) => i.id === 'keep')!
      .run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.keep' });
    const structure = plugin.models.scene.roots.value[0].id;
    expect(plugin.models.scene.children(structure, 'components').value.some((c) => c.label === 'Focus')).toBe(true);
  });

  it('two structures: each row says whose ("Name · …")', async () => {
    const m = make();
    await load1cbs(plugin);
    await loadCif(ligandsCif(2), 'heme');
    await tick();
    await open(m);
    const names = plugin.models.scene.roots.value.map((n) => n.label);
    expect(names).toHaveLength(2);
    const facts = offers(m).map((r) => m.facts(r).value);
    for (const name of names) expect(facts.some((f) => f.startsWith(`${name} · `))).toBe(true);
    expect(facts.every((f) => names.some((n) => f.startsWith(`${n} · `)))).toBe(true);
  });
});

describe("Scene's Focus group at scale", () => {
  it('hundreds of ligands: a closed group reads nothing; open, a Loading row, then the first few and Show all', async () => {
    await loadCif(ligandsCif(400), 'crowded');
    const read = vi.spyOn(plugin.commands, 'run');
    const m = make();
    await tick();
    expect(section(m)).toBeDefined();
    expect(read.mock.calls.filter(([id]) => id === 'focus.entries')).toEqual([]);
    m.setOpen(section(m)!, true);
    const listed = () => focusRows(m).filter((r) => r.focus !== 'recent');
    expect(listed().map((r) => r.type)).toEqual(['loading']);
    await tick();
    expect(read.mock.calls.filter(([id]) => id === 'focus.entries')).toHaveLength(1);
    const rows = listed();
    expect(rows.at(-1)).toMatchObject({ type: 'show-all', count: 401 });
    expect(rows.filter((r) => r.focus === 'offer')).toHaveLength(8);
    m.showAll(rows.at(-1)!.list!);
    expect(offers(m)).toHaveLength(401);
    // read once per structure version: closing and opening again reads nothing new
    m.setOpen(section(m)!, false);
    m.setOpen(section(m)!, true);
    await tick();
    expect(read.mock.calls.filter(([id]) => id === 'focus.entries')).toHaveLength(1);
    read.mockRestore();
  });
});

describe("Scene's Focus group's words", () => {
  it("a focus made elsewhere (the selection's, a click) shows too, named by its target", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await tick();
    expect(m.isOpen(section(m)!)).toBe(true);
    const first = focusRows(m)[0];
    expect(first.key).toBe(FocusKey);
    // named as v5 named it, never the keyword it was asked by
    expect(text(m, first)).toMatch(/^REA 200/);
    expect(text(m, first)).not.toContain('ligand');
  });

  it("a retarget: the same atoms focused from elsewhere later show their own words, not the row's", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await open(m);
    const row = rea(m);
    m.pick(row);
    await tick();
    expect(text(m, focusRows(m)[0])).toMatch(REA);
    await plugin.commands.run('focus.set', { target: 'A:5' });
    await plugin.commands.run('focus.set', { target: row.offer!.target });
    await tick();
    expect(text(m, focusRows(m)[0])).not.toMatch(REA);
  });

  it('the focused structure removed: no throw, the focus gone; undone, the recent row reads again', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await open(m);
    m.pick(rea(m));
    await tick();
    const structure = plugin.models.scene.roots.value[0].id;
    const removed = await plugin.commands.run('structure.remove', { structure });
    expect(removed.ok).toBe(true);
    await tick();
    expect(plugin.models.focus.current.value).toBeUndefined();
    expect(section(m)).toBeUndefined();
    // a label of a target whose structure is gone reads, never throws
    const recent = plugin.models.focus.history.value[0];
    expect(() => focusLabel(plugin, recent)).not.toThrow();
    await plugin.commands.run('history.undo', {});
    await tick();
    await open(m);
    expect(
      focusRows(m)
        .filter((r) => r.focus === 'recent')
        .map((r) => text(m, r)),
    ).toContainEqual(expect.stringMatching(REA));
  });

  it("the focus's options: focus.set's own params; a change focuses the same target with it, the camera stays", async () => {
    await load1cbs(plugin);
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await tick();
    const options = new FocusOptionsModel(host);
    expect(Object.keys(options.form.params)).toEqual(['surroundings', 'showInteractions', 'frame']);
    expect(options.form.values.value).toMatchObject({ surroundings: 5 });
    options.form.setAt('surroundings', 8);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.set', args: { surroundings: 8 } });
    expect(plugin.models.focus.current.value?.options.surroundings).toBe(8);
    options.form.setAt('showInteractions', true);
    await tick();
    expect(plugin.models.focus.current.value?.options).toMatchObject({ surroundings: 8, showInteractions: true });
    options.dispose();
  });
});

describe("Scene's Focus inspector: the surroundings", () => {
  it('on: its switch and v5’s params as a form (behavior.update); off: said, Turn on through behavior.set-enabled', async () => {
    await load1cbs(plugin);
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await tick();
    const s = new FocusSurroundingsModel(host);
    await tick();
    expect(s.on.value).toBe(true);
    expect(Object.keys(s.form.value!.params)).toContain('targetParams');
    s.form.value!.setAt('ignoreLight', true);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'behavior.update', args: { params: { ignoreLight: true } } });
    expect(plugin.behaviors.list().find((b) => b.id === SurroundingsBehavior)?.params).toMatchObject({
      ignoreLight: true,
    });
    await s.set(false);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'behavior.set-enabled', args: { on: false } });
    expect(s.on.value).toBe(false);
    await s.set(true);
    await tick();
    expect(s.on.value).toBe(true);
    await plugin.commands.run('behavior.reset', { id: SurroundingsBehavior });
    s.dispose();
  });
});
