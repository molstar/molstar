/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import type { SceneNode, StructPlugin } from '@molstar/struct-plugin';
import { type SceneRow, type SceneTreeHost, SceneTreeModel } from '../views/scene/scene-tree.js';
import { kindWord } from '../views/scene/scene-inspector.js';
import { crowdedCif, defaultPlugin, load1cbs } from './fixture.js';

// Scene's tree model (viewer › Scene › Tree), headless: no DOM, a real plugin. F-SCENE-1 (the tree), F-SCENE-2 (eyes),
// F-SCENE-3 (lazy Entities, EC-36), F-SCENE-4 (search), F-SCENE-6 (the picked row: the view's state), F-COMP-* (rename,
// remove), EC-32 (same names), EC-35 (the crowded case: 2,000 chains).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

let model: SceneTreeModel | undefined;
let ran: { id: string; args: object }[] = [];
afterEach(async () => {
  model?.dispose();
  model = undefined;
  ran = [];
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const tick = async () => {
  await plugin.settle();
  await new Promise((r) => setTimeout(r, 0));
};

function make(showAllAfter?: number, rows?: SceneTreeHost['rows']) {
  model = new SceneTreeModel({
    plugin,
    showAllAfter,
    rows,
    run: (id, args = {}) => {
      ran.push({ id, args });
      return (plugin.commands as unknown as { run(id: string, args: object): Promise<never> }).run(id, args);
    },
  });
  return model;
}

/** A shape drawn (a unit cell's) as a node of `kind`, as an extension's scene kind makes one; the kind's removal. */
async function addShape(kind: 'shape' | 'ext:test') {
  const { scene } = plugin.models;
  const off = scene.registerKind({
    kind,
    match: (c) => c.objectType === 'Shape 3D',
    parent: () => undefined,
    label: () => 'Test',
  });
  await load1cbs(plugin);
  await plugin.commands.run('structure.show-unit-cell', { structure: scene.roots.value[0].id, visible: true });
  await tick();
  return { ref: scene.roots.value.find((n) => n.kind === kind)!.id, off };
}

/** The rows as "level label · facts" lines. */
const lines = (m: SceneTreeModel) =>
  m.rows.value.map((r) => {
    const facts = m.facts(r).value;
    return `${'  '.repeat(r.level)}${m.label(r).value}${facts ? ` · ${facts}` : ''}`;
  });
const find = (m: SceneTreeModel, label: string) => m.rows.value.find((r) => m.label(r).value === label) as SceneRow;

describe('the scene tree', () => {
  it('nothing loaded: no rows, the empty state', () => {
    const m = make();
    expect(m.rows.value).toEqual([]);
    expect(m.empty.value).toBe('nothing');
  });

  it('F-SCENE-1: a structure with Entities, Sequence, Components and their representations; its facts', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const l = lines(m);
    expect(l[0]).toMatch(/^1CBS · 1,\d{3} atoms · \d chains?$/);
    expect(l).toContain('  Entities');
    expect(l).toContain('  Sequence · 3 tracks · auto');
    expect(l.some((x) => /^ {2}Components · \d+$/.test(x))).toBe(true);
    // each component open with its representations under it
    const polymer = m.rows.value.find((r) => r.kind === 'component')!;
    const under = m.rows.value[m.rows.value.indexOf(polymer) + 1];
    expect(under).toMatchObject({ kind: 'representation', level: polymer.level + 1 });
    expect(m.expanded.value.has(polymer.key)).toBe(true);
    expect(m.empty.value).toBeUndefined();
  });

  it('F-SCENE-3, EC-36: Entities is lazy: a Loading row, then its entities with their chains', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const entities = find(m, 'Entities');
    m.setOpen(entities, true);
    const next = m.rows.value[m.rows.value.indexOf(entities) + 1];
    // computed off the frame: Loading in place meanwhile (or the entities when it was quick)
    expect(['loading', 'node']).toContain(next.type);
    await tick();
    const kinds = m.rows.value.filter((r) => r.level === entities.level + 1 && r.key.includes('/entities/'));
    expect(kinds.length).toBeGreaterThan(0);
    expect(kinds[0].kind).toBe('entity');
  });

  it("F-SCENE-6: a click picks the node, the view's own state (no command, no step); Escape unpicks", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const repr = m.rows.value.find((r) => r.kind === 'representation')!;
    const steps = plugin.models.history.steps.value.length;
    m.pick(repr);
    await tick();
    expect(ran).toEqual([]);
    expect(m.picked.value).toBe(repr.id);
    expect(plugin.models.history.steps.value.length).toBe(steps);
    m.unpick();
    expect(m.picked.value).toBeUndefined();
  });

  it('F-SCENE-2: the eye of a node and of Components runs scene.set-visibility', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comp = m.rows.value.find((r) => r.kind === 'component')!;
    const eye = m.visible(comp)!;
    expect(eye.value).toBe(true);
    m.toggleVisible(comp);
    await tick();
    // a parent's press reaches what is under it (the eyes' cascade: scene-eyes.test.ts)
    expect(plugin.models.scene.get(comp.id!)!.visible).toBe(false);
    expect(eye.value).toBe(false);
    const group = find(m, 'Components');
    expect(m.visible(group)!.value).toBe(false);
    m.toggleVisible(group);
    await tick();
    expect(m.visible(group)!.value).toBe(true);
    expect(m.visible(comp)!.value).toBe(true);
    // a row with no eye
    expect(m.visible(find(m, 'Entities'))).toBeUndefined();
  });

  it('the Other group has no eye: showing all would start fetches (EC-45)', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const structure = m.rows.value.find((r) => r.kind === 'structure')!;
    const other = {
      type: 'group',
      group: 'other',
      structure: structure.id,
      key: 'other',
      level: 1,
    } as unknown as SceneRow;
    expect(m.visible(other)).toBeUndefined();
    // the groups with an eye are the Components' and the sequence's
    expect(m.visible(find(m, 'Components'))).toBeDefined();
    expect(m.visible(find(m, 'Entities'))).toBeUndefined();
  });

  it('an eye at work (ui’s `Pending`): a row’s entry kept while it shows, released when the row goes', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comp = m.rows.value.find((r) => r.kind === 'component')!;
    const busy = m.pending.busy(comp.key);
    expect(m.pending.busy(comp.key)).toBe(busy);
    // Components folded: its rows go, their entries with them
    m.setOpen(find(m, 'Components'), false);
    await tick();
    expect(m.rows.value.some((r) => r.key === comp.key)).toBe(false);
    expect(m.pending.busy(comp.key)).not.toBe(busy);
  });

  it('F-SCENE-4: a search lists the matches; none says so', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comp = plugin.models.scene.get(m.rows.value.find((r) => r.kind === 'component')!.id!)!;
    m.search(comp.label.slice(0, 3).toLowerCase());
    expect(m.rows.value.map((r) => r.id)).toContain(comp.id);
    expect(m.rows.value.every((r) => r.level === 0 && r.type === 'node')).toBe(true);
    m.search('nothing-like-this');
    expect(m.empty.value).toBe('no-match');
    m.closeSearch();
    expect(m.rows.value[0].kind).toBe('structure');
  });

  it('the hover of a row lights its target on the scene surface; leaving clears it', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const repr = m.rows.value.find((r) => r.kind === 'representation')!;
    m.hover(repr);
    expect(ran.at(-1)).toEqual({
      id: 'hover.set',
      args: { target: `@${plugin.models.scene.get(repr.id!)!.parent}`, surface: 'scene' },
    });
    m.hover(undefined);
    expect(ran.at(-1)).toEqual({ id: 'hover.clear', args: { surface: 'scene' } });
  });

  it('F-COMP-*: the menus run their commands: a component renamed, a representation removed, a structure removed', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comp = m.rows.value.find((r) => r.kind === 'component')!;
    expect(m.menu(comp).map((i) => i.id)).toEqual([
      'focus',
      'select',
      'add-representation',
      'color',
      'modify:union',
      'modify:subtract',
      'modify:intersect',
      'clip',
      'slab',
      'rename',
      'remove',
    ]);
    // Clip this…: a plane through what the component draws, active, shown in Selection's Clipping
    await m.clipThis(comp.id!);
    await tick();
    expect(ran.filter((r) => ['clipping.add', 'tool.set', 'view.show-section'].includes(r.id))).toEqual([
      { id: 'clipping.add', args: { node: comp.id } },
      { id: 'tool.set', args: { tool: 'clip', args: { ref: expect.stringMatching(/^clip-/) } } },
      { id: 'view.show-section', args: { view: 'core.tab.selection', section: 'clipping' } },
    ]);
    expect(plugin.models.tool.value?.id).toBe('clip');
    await plugin.api.tool.clear();
    await plugin.api.clipping.clear();
    m.menu(comp)
      .find((i) => i.id === 'rename')!
      .run();
    expect(m.renaming.value).toBe(comp.id);
    await m.rename(comp.id!, 'Protein');
    await tick();
    expect(m.renaming.value).toBeUndefined();
    expect(m.label(comp).value).toBe('Protein');
    const structure = m.rows.value[0];
    const menu = m.menu(structure);
    expect(menu.map((i) => i.id)).toEqual([
      'preset',
      'focus',
      'select',
      'add-component',
      'move',
      // 1CBS has a density map: its streaming is offered (viewer › Volume › Rows)
      'stream-density',
      'reset-transform',
      'remove',
    ]);
    expect(menu[0].items!.length).toBeGreaterThan(0);
    // Move…: the move tool on the structure, Selection's Move asked for
    expect(menu.find((i) => i.id === 'move')!.label).toBe('Move…');
    menu.find((i) => i.id === 'move')!.run();
    await tick();
    expect(ran.filter((r) => r.id === 'tool.set').at(-1)?.args).toEqual({ tool: 'move', args: { ref: structure.id } });
    expect(ran.filter((r) => r.id === 'view.show-section').at(-1)?.args).toEqual({
      view: 'core.tab.selection',
      section: 'move',
    });
    await plugin.commands.run('tool.clear', {});
    menu.at(-1)!.run();
    await tick();
    expect(m.rows.value).toEqual([]);
  });

  it("a representation's Show legend: an on-off row; a press runs representation.set-legend, no step", async () => {
    const m = make();
    await load1cbs(plugin);
    await plugin.commands.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    // no viewer here, so no default: the corner is on while the person's choice says so
    await plugin.commands.run('settings.set', { area: 'layout', values: { legends: true } });
    await tick();
    const repr = m.rows.value.find((r) => r.kind === 'representation')!;
    const item = () => m.menu(repr).find((i) => i.id === 'legend')!;
    expect(item()).toMatchObject({ label: 'Show legend', on: true });
    const legends = () => plugin.models.lookMenu.legends.value.map((l) => l.theme);
    expect(legends()).toContain('element-symbol');
    const steps = plugin.models.history.steps.value.length;
    item().run!();
    await tick();
    expect(ran.at(-1)).toEqual({ id: 'representation.set-legend', args: { ref: repr.id, show: false } });
    expect(item().on).toBe(false);
    expect(plugin.models.lookMenu.legends.value.some((l) => l.representations.includes(repr.id!))).toBe(false);
    item().run!();
    await tick();
    expect(item().on).toBe(true);
    expect(ran.at(-1)).toEqual({ id: 'representation.set-legend', args: { ref: repr.id, show: true } });
    expect(plugin.models.history.steps.value.length).toBe(steps);
  });

  it('EC-32: same names are told apart ("1CBS", "1CBS (2)"), never stored', async () => {
    const m = make();
    await load1cbs(plugin);
    const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
    const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif', copy: true }, { origin: 'host' });
    expect(r.ok, r.message).toBe(true);
    await tick();
    const roots = m.rows.value.filter((r) => r.level === 0 && r.type === 'node');
    expect(roots.map((r) => m.label(r).value)).toEqual(['1CBS', '1CBS (2)']);
    expect(plugin.models.scene.roots.value.map((n) => n.label)).toEqual(['1CBS', '1CBS']);
  });

  it('EC-35, the crowded case: 2,000 chains list their first 8 and "Show all (2,000)"; Show all lists them, Show fewer folds them back', async () => {
    const m = make();
    const r = await plugin.api.data.loadData({ data: crowdedCif(2000), format: 'mmcif' }, { origin: 'host' });
    expect(r.ok, r.message).toBe(true);
    await tick();
    m.setOpen(find(m, 'Entities'), true);
    await tick();
    const entity = m.rows.value.find((x) => x.kind === 'entity')!;
    m.setOpen(entity, true);
    const chains = m.rows.value.filter((x) => x.kind === 'chain');
    expect(chains.length).toBe(8);
    const more = m.rows.value.find((x) => x.type === 'show-all' && x.list !== 'section:focus')!;
    expect(m.label(more).value).toBe('Show all (2,000)');
    m.pick(more);
    expect(m.rows.value.filter((x) => x.kind === 'chain').length).toBe(2000);
    const fewer = m.rows.value.find((x) => x.type === 'show-all' && x.list !== 'section:focus')!;
    expect(m.label(fewer).value).toBe('Show fewer');
    // after the last chain
    expect(m.rows.value.indexOf(fewer)).toBeGreaterThan(m.rows.value.findLastIndex((x) => x.kind === 'chain'));
    m.pick(fewer);
    expect(m.rows.value.filter((x) => x.kind === 'chain').length).toBe(8);
    expect(m.label(m.rows.value.find((x) => x.type === 'show-all' && x.list !== 'section:focus')!).value).toBe(
      'Show all (2,000)',
    );
  });

  it('EC-37: the picked node goes, the pick goes with it', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const repr = m.rows.value.find((r) => r.kind === 'representation')!;
    m.pick(repr);
    await plugin.commands.run('representation.remove', { ref: repr.id });
    await tick();
    expect(m.picked.value).toBeUndefined();
  });

  it("a double-click (activate) runs focus.set on the row's target; the menu has Select (selection.set)", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comp = m.rows.value.find((r) => r.kind === 'component')!;
    m.activate(comp);
    expect(ran.at(-1)).toEqual({ id: 'focus.set', args: { target: `@${comp.id}` } });
    m.menu(comp)
      .find((i) => i.id === 'select')!
      .run();
    expect(ran.at(-1)).toEqual({ id: 'selection.set', args: { target: `@${comp.id}` } });
    // "…" is decided by the kind, the same answer as the menu (without making it)
    for (const r of m.rows.value) expect(m.hasMenu(r)).toBe(m.menu(r).length > 0);
  });

  it("a shape's menu: Move… and Remove, which takes it away", async () => {
    const m = make();
    const { ref, off } = await addShape('shape');
    try {
      const row = m.rows.value.find((r) => r.id === ref)!;
      expect(m.menu(row).map((i) => i.id)).toEqual(['move', 'remove']);
      expect(m.hasMenu(row)).toBe(true);
      m.menu(row).at(-1)!.run();
      await tick();
      expect(ran.at(-1)).toEqual({ id: 'shape.remove', args: { ref } });
      expect(plugin.models.scene.get(ref)).toBeUndefined();
    } finally {
      off();
    }
  });

  it('an extension\'s node: a "…" while the extensions add rows to its menu, the rows a right-click opens', async () => {
    let added = false;
    const m = make(undefined, () => (added ? [{ id: 'test.row', label: 'Test row', run: () => {} }] : []));
    const { ref, off } = await addShape('ext:test');
    try {
      m.search('test'); // no section lists its kind: found by a search
      const row = m.rows.value.find((r) => r.id === ref)!;
      expect(row.kind).toBe('ext:test');
      expect([m.hasMenu(row), m.menuShown(row)!.value, m.menu(row)]).toEqual([false, false, []]);
      added = true;
      expect([m.hasMenu(row), m.menuShown(row)!.value]).toEqual([true, true]);
      expect(m.menu(row).map((i) => i.id)).toEqual(['test.row']);
      // its inspector's header says no internal word for its kind
      expect(kindWord(plugin.models.scene.get(ref)!)).toBe('');
    } finally {
      off();
    }
  });

  it('Preset and Styles act on the picked structure, or all when none is picked', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    expect(m.familyTarget()).toBeUndefined();
    const repr = m.rows.value.find((r) => r.kind === 'representation')!;
    m.pick(repr);
    expect(m.familyTarget()).toBe(`@${m.rows.value[0].id}`);
  });

  it("L2: a representation's icon follows its type", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const repr = m.rows.value.find((r) => r.kind === 'representation' && m.icon(r).value === 'cartoon')!;
    const icon = m.icon(repr);
    await plugin.commands.run('representation.update', { ref: repr.id, path: 'type.name', value: 'ball-and-stick' });
    await tick();
    expect(icon.value).toBe('ball-and-stick');
  });

  it('EC-33: same labels, the menus act by ref', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comps = m.rows.value.filter((r) => r.kind === 'component');
    for (const c of comps) await plugin.commands.run('component.rename', { ref: c.id, label: 'Same' });
    await tick();
    const removes = comps.map((c) => {
      m.menu(c)
        .find((i) => i.id === 'remove')!
        .run();
      return ran.at(-1)!.args;
    });
    expect(removes).toEqual(comps.map((c) => ({ ref: c.id })));
  });

  it('EC-35: Show all stays open after a search', async () => {
    const m = make(2);
    await load1cbs(plugin);
    await tick();
    const more = m.rows.value.find((x) => x.type === 'show-all' && x.list !== 'section:focus');
    if (!more) return expect(m.rows.value.filter((r) => r.kind === 'component').length).toBeLessThanOrEqual(2);
    m.pick(more);
    const shown = m.rows.value.length;
    m.search('x');
    m.closeSearch();
    expect(m.rows.value.length).toBe(shown);
    // still in full: no Show all, its Show fewer
    expect(m.rows.value.some((x) => x.type === 'show-all' && !x.fewer && x.list !== 'section:focus')).toBe(false);
  });

  it('an entity row: its node and eye, read from its list (no scene model node)', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    m.setOpen(m.rows.value.find((r) => r.group === 'entities')!, true);
    await tick();
    const entity = m.rows.value.find((r) => r.kind === 'entity')!;
    expect(m.node(entity.id!).value?.kind).toBe('entity');
    expect(m.visible(entity)!.value).toBe(true);
    m.toggleVisible(entity);
    expect(ran.at(-1)).toMatchObject({
      id: 'contents.set-visibility',
      args: { target: `@${entity.id}`, visible: false },
    });
  });

  it("v5's component actions stay: Add representation, Set coloring, Modify by selection, Add a component", async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comp = m.rows.value.find((r) => r.kind === 'component')!;
    const item = (id: string) => m.menu(comp).find((i) => i.id === id)!;
    const add = item('add-representation').items!.find((i) => i.id === 'type:spacefill')!;
    add.run();
    expect(ran.at(-1)).toEqual({ id: 'representation.set', args: { target: `@${comp.id}`, type: 'spacefill' } });
    item('color')
      .items!.find((i) => i.id === 'color:uniform')!
      .run();
    expect(ran.at(-1)).toEqual({ id: 'representation.color-by', args: { target: `@${comp.id}`, theme: 'uniform' } });
    // greyed with why while nothing is selected
    expect(item('modify:subtract').reason).toBe('Nothing is selected');
    item('modify:subtract').run();
    expect(ran.at(-1)).toEqual({ id: 'component.modify', args: { ref: comp.id, by: 'subtract', target: 'selection' } });
    m.menu(m.rows.value[0])
      .find((i) => i.id === 'add-component')!
      .run();
    expect(ran.at(-1)).toEqual({
      id: 'component.add',
      args: { target: 'selection', structures: [m.rows.value[0].id] },
    });
  });
});

describe('a row says "loading" only past the wait (viewer › Scene › Tree; the status bridge’s busyAfterMs)', () => {
  it('pending shorter than the wait never says it (a hide, a quick update); pending past it does, until it ends', async () => {
    await load1cbs(plugin);
    await plugin.settle();
    const scene = plugin.models.scene;
    const repr = [...scene.roots.value]
      .flatMap((r) => scene.children(r.id, 'components').value)
      .flatMap((c) => scene.children(c.id).value)
      .find((n) => n.kind === 'representation')!;
    // the node's state as the scene would have it mid-update (pending), driven here
    const node = new State<SceneNode | undefined>(repr);
    const models = new Proxy(plugin.models, {
      get: (t, k) =>
        k === 'scene'
          ? new Proxy(scene, {
              get: (st, sk) =>
                sk === 'node'
                  ? (id: string) => (id === repr.id ? node : st.node(id))
                  : (st as unknown as Record<string | symbol, unknown>)[sk] instanceof Function
                    ? ((st as unknown as Record<string | symbol, (...a: unknown[]) => unknown>)[sk] as Function).bind(
                        st,
                      )
                    : (st as unknown as Record<string | symbol, unknown>)[sk],
            })
          : (t as unknown as Record<string | symbol, unknown>)[k],
    });
    const timers: (() => void)[] = [];
    model = new SceneTreeModel({
      plugin: new Proxy(plugin, { get: (t, k) => (k === 'models' ? models : (t as never)[k]) }) as StructPlugin,
      run: () => Promise.resolve({ ok: true } as never),
      pendingAfterMs: 1000,
      timers: {
        setTimeout: (fn) => timers.push(fn) - 1,
        clearTimeout: (id) => {
          timers[id as number] = () => {};
        },
      },
    });
    const facts = model.facts({ type: 'node', key: repr.id, id: repr.id, kind: repr.kind, level: 2 } as SceneRow);
    const said: string[] = [];
    const sub = facts.subscribe((f) => said.push(f));
    // pending, then done before the wait: nothing said
    node.set({ ...repr, state: 'pending' });
    node.set({ ...repr });
    for (const fire of timers.splice(0)) fire();
    expect(said).not.toContain('loading');
    // pending past the wait: said, until it ends
    node.set({ ...repr, state: 'pending' });
    expect(facts.value).toBe('');
    for (const fire of timers.splice(0)) fire();
    expect(facts.value).toBe('loading');
    node.set({ ...repr });
    expect(facts.value).toBe('');
    sub.unsubscribe();
    // the node goes: its wait goes with it at the next listing (no timer for a node that is no longer there)
    const waits = timers.length;
    node.set(undefined);
    model.search('x');
    model.search('');
    node.set({ ...repr, state: 'pending' });
    expect(timers.length).toBe(waits);
  });
});

// The authors' decision: a node's Focus focuses the selection where the node holds part of it (as the canvas's
// selection menu does), else the node, as before.
describe('a node’s Focus and the selection', () => {
  it('a node holding part of the selection focuses the selection; one holding none focuses itself', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const comps = m.rows.value.filter((r) => r.kind === 'component');
    const polymer = comps.find((r) => m.label(r).value === 'Polymer')!;
    const other = comps.find((r) => r !== polymer)!;
    expect(polymer).toBeDefined();
    expect(other).toBeDefined();
    await plugin.api.selection.set({ target: 'A:12' });
    await tick();
    const focusOf = (row: SceneRow) => {
      ran = [];
      m.menu(row)
        .find((i) => i.id === 'focus')!
        .run();
      return ran.find((r) => r.id === 'focus.set')?.args;
    };
    expect(focusOf(polymer)).toEqual({ target: 'selection' });
    expect(focusOf(m.rows.value[0])).toEqual({ target: 'selection' });
    expect(focusOf(other)).toEqual({ target: `@${other.id}` });
    await plugin.api.selection.clear();
    await tick();
    expect(focusOf(polymer)).toEqual({ target: `@${polymer.id}` });
  });
});
