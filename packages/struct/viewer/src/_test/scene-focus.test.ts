/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { entitiesCif } from '@molstar/struct-plugin/testing';
import { FocusKey, focusLabel, RecentLimit } from '../views/scene/scene-focus.js';
import { FocusOptionsModel, FocusSurroundingsModel, SurroundingsBehavior } from '../views/scene/scene-focus-view.js';
import { type SceneRow, SceneTreeModel } from '../views/scene/scene-tree.js';
import { defaultPlugin, ligandsCif, load1cbs } from './fixture.js';

// Scene's Focus group (viewer › Scene › Focus), headless: a real plugin. The group holds what is focused (its name,
// Keep this view, Clear focus; picked, its options in the inspector) and a folded Recent of distinct names, nothing else;
// what is focused is picked in Entities (a row's Focus, a double-click; Add to the focus) or on the canvas.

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
  await new Promise((r) => setTimeout(r, 0));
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
  return at < 0 ? [] : rows.slice(at + 1).filter((r) => r.type === 'focus');
};
const text = (m: SceneTreeModel, r: SceneRow) => m.label(r).value;
const fold = (m: SceneTreeModel) => focusRows(m).find((r) => r.focus === 'recent-fold');
const recent = (m: SceneTreeModel) => focusRows(m).filter((r) => r.focus === 'recent');

async function loadCif(cif: string, label: string) {
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif', label } as never, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
}

/** The structure's Entities opened, each entity too: its rows by label. */
async function entities(m: SceneTreeModel) {
  m.setOpen(m.rows.value.find((r) => r.group === 'entities')!, true);
  await tick();
  for (const r of m.rows.value.filter((r) => r.kind === 'entity')) m.setOpen(r, true);
  await tick();
  return (label: string) => m.rows.value.find((r) => r.type === 'node' && text(m, r) === label)!;
}

const menuItem = (m: SceneTreeModel, r: SceneRow, id: string) => m.menu(r).find((i) => i.id === id);

describe("Scene's Focus group", () => {
  it('nothing loaded, or loaded with nothing focused: no Focus group (nothing to offer)', async () => {
    const m = make();
    expect(section(m)).toBeUndefined();
    await load1cbs(plugin);
    await tick();
    expect(section(m)).toBeUndefined();
    // focus.entries is no longer read: focusing is Entities' and the canvas'
    const read = vi.spyOn(plugin.commands, 'run');
    await entities(m);
    expect(read.mock.calls.filter(([id]) => id === 'focus.entries')).toEqual([]);
    read.mockRestore();
  });

  it("focused from Entities' row menu: the group holds the focused row only, named by the row", async () => {
    const m = make();
    await loadCif(entitiesCif(), 'entities');
    await tick();
    const row = await entities(m);
    const hem = row('HEM 508 | A [B in the file]');
    expect(hem.kind).toBe('residue');
    menuItem(m, hem, 'core.node.focus')!.run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.set', args: { target: `@${hem.id}` } });
    expect(plugin.models.focus.current.value).toBeDefined();
    expect(m.isOpen(section(m)!)).toBe(true);
    const rows = focusRows(m);
    expect(rows.map((r) => r.focus)).toEqual(['current']);
    expect(rows[0].key).toBe(FocusKey);
    expect(text(m, rows[0])).toBe('HEM 508 | A [B in the file]');
    expect(m.facts(rows[0]).value).toMatch(/^\d+ Å around$/);
    expect(m.menu(rows[0]).map((i) => i.id)).toEqual(['core.focus.frame', 'core.focus.keep', 'core.focus.clear']);
  });

  it('a double-click (activate) on an entity or chain row focuses it, named by its words', async () => {
    const m = make();
    await loadCif(entitiesCif(), 'entities');
    await tick();
    const row = await entities(m);
    m.activate(row('Cytochrome P450 3A4'));
    await tick();
    expect(text(m, focusRows(m)[0])).toBe('Cytochrome P450 3A4');
    expect(plugin.targets.resolve(plugin.models.focus.current.value!.target).count.residues).toBe(3);
    m.activate(row('B [G in the file]'));
    await tick();
    expect(text(m, focusRows(m)[0])).toBe('B [G in the file] · water');
  });

  it('Add to the focus (Entities, while something is focused): one union in the structure', async () => {
    const m = make();
    await loadCif(entitiesCif(), 'entities');
    await tick();
    const row = await entities(m);
    expect(menuItem(m, row('HEM 508 | A [B in the file]'), 'core.node.add-focus')).toBeUndefined();
    menuItem(m, row('HEM 508 | A [B in the file]'), 'core.node.focus')!.run();
    await tick();
    menuItem(m, row('HEM 509 | B [F in the file]'), 'core.node.add-focus')!.run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.set', args: { add: true } });
    expect(plugin.models.focus.current.value?.target.select).toMatchObject({ combine: 'union' });
  });

  it('the recent foci: a closed Recent fold of distinct names, at most a few; a click picks, Focus again acts', async () => {
    const m = make();
    await loadCif(entitiesCif(), 'entities');
    await tick();
    const row = await entities(m);
    const names = ['HEM 508 | A [B in the file]', 'HEM 509 | B [F in the file]', 'Man3GlcNAc2', 'xylosylated glycan'];
    for (const n of [...names, 'Cytochrome P450 3A4', 'water', names[0]]) {
      m.activate(row(n));
      await tick();
    }
    expect(text(m, focusRows(m)[0])).toBe(names[0]);
    const f = fold(m)!;
    expect(text(m, f)).toBe('Recent');
    expect(m.isOpen(f)).toBe(false);
    expect(recent(m)).toEqual([]);
    m.pick(f);
    const labels = recent(m).map((r) => text(m, r));
    expect(labels).toHaveLength(RecentLimit);
    expect(new Set(labels).size).toBe(labels.length);
    expect(labels).not.toContain(names[0]);
    expect(labels[0]).toBe('water');
    expect(m.facts(f).value).toBe(String(RecentLimit));
    const water = recent(m)[0];
    expect(m.icon(water).value).toBe('history');
    // a click picks only (its facts in the inspector): nothing runs
    const before = ran.length;
    m.pick(water);
    await tick();
    expect(m.picked.value).toBe(water.key);
    expect(ran.slice(before)).toEqual([]);
    // a second click keeps it, as on every row
    m.pick(water);
    expect(m.picked.value).toBe(water.key);
    // Focus again: its menu, a double-click (activate); the focused row then picked in its place
    expect(menuItem(m, water, 'core.focus.again')).toBeTruthy();
    m.activate(water);
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.again' });
    expect(text(m, focusRows(m)[0])).toBe('water');
    expect(m.picked.value).toBe(FocusKey);
  });

  it('Focus again goes by the recent target, never by the index it was read at: a focus between shifts nothing', async () => {
    const m = make();
    await loadCif(entitiesCif(), 'entities');
    await tick();
    const row = await entities(m);
    for (const n of ['water', 'Man3GlcNAc2', 'Cytochrome P450 3A4']) {
      m.activate(row(n));
      await tick();
    }
    m.pick(fold(m)!);
    // the row as read now, then a new focus shifts the history under it
    const water = recent(m).find((r) => text(m, r) === 'water')!;
    m.pick(water);
    m.activate(row('xylosylated glycan'));
    await tick();
    menuItem(m, water, 'core.focus.again')!.run();
    await tick();
    // the target focused is water's own (not the entry now at its old index), and named by it
    const norm = (t: object) => JSON.stringify(plugin.targets.normalize(t as never));
    expect(norm(plugin.models.focus.current.value!.target)).toBe(norm(water.recent!.target));
    expect(text(m, focusRows(m)[0])).toBe('water');
  });

  it('a picked recent row goes when it is no longer recent; Focus again from its menu', async () => {
    const m = make();
    await loadCif(entitiesCif(), 'entities');
    await tick();
    const row = await entities(m);
    for (const n of ['water', 'Man3GlcNAc2']) {
      m.activate(row(n));
      await tick();
    }
    m.pick(fold(m)!);
    const water = recent(m)[0];
    m.pick(water);
    expect(m.picked.value).toBe(water.key);
    menuItem(m, water, 'core.focus.again')!.run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.again' });
    expect(m.picked.value).toBe(FocusKey);
    await plugin.commands.run('focus.clear', {});
    await tick();
    expect(m.picked.value).toBeUndefined();
  });

  it('two recent targets of one name: both kept, told apart as copies are ("Name (2)")', async () => {
    const m = make();
    await loadCif(entitiesCif(), 'entities');
    await tick();
    const row = await entities(m);
    await m.focus!.focus(`@${row('HEM 508 | A [B in the file]').id}`, 'heme');
    await m.focus!.focus(`@${row('HEM 509 | B [F in the file]').id}`, 'heme');
    m.activate(row('Cytochrome P450 3A4'));
    await tick();
    m.pick(fold(m)!);
    const labels = recent(m).map((r) => text(m, r));
    expect(labels.slice(0, 2)).toEqual(['heme', 'heme (2)']);
    // the older one stays reachable: Focus again by its own index
    m.activate(recent(m)[1]);
    await tick();
    expect(plugin.targets.resolve(plugin.models.focus.current.value!.target).count.residues).toBe(1);
    expect(plugin.models.focus.current.value!.label).toMatch(/HEM 508/);
  });

  it('the focused row picked: its options in the inspector, the camera stays; Frame again by its menu or a double-click; Clear focus ends both', async () => {
    const m = make();
    await load1cbs(plugin);
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await tick();
    const before = ran.length;
    m.pick(focusRows(m)[0]);
    expect(m.picked.value).toBe(FocusKey);
    // a click picks only: no frame
    expect(ran.slice(before)).toEqual([]);
    menuItem(m, focusRows(m)[0], 'core.focus.frame')!.run();
    expect(ran.at(-1)).toMatchObject({ id: 'camera.frame' });
    ran = [];
    m.activate(focusRows(m)[0]);
    expect(ran.at(-1)).toMatchObject({ id: 'camera.frame' });
    m.menu(focusRows(m)[0])
      .find((i) => i.id === 'core.focus.clear')!
      .run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.clear' });
    expect(plugin.models.focus.current.value).toBeUndefined();
    expect(focusRows(m).some((r) => r.focus === 'current')).toBe(false);
    expect(m.picked.value).toBeUndefined();
  });

  it('Clear focus (Esc, the pill, the row): the group goes with the focus, never "nothing focused"', async () => {
    const m = make();
    await load1cbs(plugin);
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await plugin.commands.run('focus.set', { target: 'A:10' });
    await tick();
    // a recent focus remains, yet the group is the focus's own
    expect(plugin.models.focus.history.value.length).toBeGreaterThan(1);
    expect(section(m)).toBeDefined();
    await plugin.commands.run('focus.clear', {});
    await tick();
    expect(section(m)).toBeUndefined();
    expect(focusRows(m)).toEqual([]);
  });

  it("v5's Reset with a view: Clear focus and reset camera", async () => {
    const m = make();
    await load1cbs(plugin);
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await tick();
    const describe = plugin.commands.describe.bind(plugin.commands);
    const spy = vi
      .spyOn(plugin.commands, 'describe')
      .mockImplementation((id: string) =>
        id === 'camera.reset' ? { ...describe(id), available: true } : describe(id),
      );
    const reset = m.menu(focusRows(m)[0]).find((i) => i.id === 'core.focus.reset')!;
    spy.mockRestore();
    reset.run();
    await tick();
    expect(ran.slice(-2).map((r) => r.id)).toEqual(['focus.clear', 'camera.reset']);
    expect(plugin.models.focus.current.value).toBeUndefined();
  });

  it('Keep this view runs focus.keep: the focus a component', async () => {
    const m = make();
    await load1cbs(plugin);
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await tick();
    m.menu(focusRows(m)[0])
      .find((i) => i.id === 'core.focus.keep')!
      .run();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'focus.keep' });
    const structure = plugin.models.scene.roots.value[0].id;
    expect(plugin.models.scene.children(structure, 'components').value.some((c) => c.label === 'Focus')).toBe(true);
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
    await loadCif(entitiesCif(), 'entities');
    await tick();
    const row = await entities(m);
    m.activate(row('Cytochrome P450 3A4'));
    await tick();
    const target = plugin.models.focus.current.value!.target;
    await plugin.commands.run('focus.set', { target: 'A:24' });
    await plugin.commands.run('focus.set', { target });
    await tick();
    expect(text(m, focusRows(m)[0])).not.toBe('Cytochrome P450 3A4');
  });

  it("the options' refocus keeps the row's name", async () => {
    const m = make();
    await loadCif(entitiesCif(), 'entities');
    await tick();
    const row = await entities(m);
    m.activate(row('HEM 508 | A [B in the file]'));
    await tick();
    const c = plugin.models.focus.current.value!;
    await plugin.commands.run('focus.set', { target: c.target, surroundings: 8 });
    await tick();
    expect(text(m, focusRows(m)[0])).toBe('HEM 508 | A [B in the file]');
  });

  it('the focused structure removed: no throw, the group gone; undone, the recent one reads again', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    await plugin.commands.run('focus.set', { target: 'ligand' });
    await tick();
    const structure = plugin.models.scene.roots.value[0].id;
    const removed = await plugin.commands.run('structure.remove', { structure });
    expect(removed.ok).toBe(true);
    await tick();
    expect(plugin.models.focus.current.value).toBeUndefined();
    expect(section(m)).toBeUndefined();
    // a label of a target whose structure is gone reads, never throws
    const last = plugin.models.focus.history.value[0];
    expect(() => focusLabel(plugin, last)).not.toThrow();
    await plugin.commands.run('history.undo', {});
    await plugin.commands.run('focus.set', { target: 'A:10' });
    await tick();
    m.setOpen(section(m)!, true);
    m.pick(fold(m)!);
    expect(recent(m).map((r) => text(m, r))).toContainEqual(expect.stringMatching(/^REA 200/));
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

describe('Entities at scale', () => {
  it('hundreds of ligand copies: a row each under their entity, the first few and Show all', async () => {
    const m = make();
    await loadCif(ligandsCif(400), 'crowded');
    await tick();
    const row = await entities(m);
    const heme = row('HEME');
    const under = m.rows.value.filter((r) => r.level === heme.level + 1 && r.key.startsWith(`${heme.key}/`));
    expect(under.filter((r) => r.kind === 'residue')).toHaveLength(8);
    const all = m.rows.value.find((r) => r.type === 'show-all' && r.list === heme.id)!;
    expect(all.count).toBe(400);
  });
});

describe("Scene's Focus inspector: the surroundings", () => {
  it('on: its switch and v5’s params as a form (behavior.update); off and on again through behavior.set-enabled', async () => {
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
    s.switch.setAt('on', false);
    expect(s.on.value).toBe(false);
    await plugin.commands.transactions.idle();
    await tick();
    expect(ran.at(-1)).toMatchObject({ id: 'behavior.set-enabled', args: { on: false } });
    expect(s.on.value).toBe(false);
    s.switch.setAt('on', true);
    expect(s.on.value).toBe(true);
    await plugin.commands.transactions.idle();
    await tick();
    expect(s.on.value).toBe(true);
    await plugin.commands.run('behavior.reset', { id: SurroundingsBehavior });
    s.dispose();
  });
});
