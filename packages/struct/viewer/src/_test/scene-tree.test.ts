/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { type SceneRow, SceneTreeModel } from '../views/scene/scene-tree.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// Scene's tree model (viewer › Scene › Tree), headless: no DOM, a real plugin. F-SCENE-1 (the tree), F-SCENE-2 (eyes),
// F-SCENE-3 (lazy Entities, EC-36), F-SCENE-4 (search), F-SCENE-6 (the picked row: `scene.inspect`), F-COMP-* (rename,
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
  await plugin.commands.run('scene.inspect', { node: null });
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const tick = async () => {
  await plugin.settle();
  for (let i = 0; i < 4; i++) await Promise.resolve();
};

function make(showAllAfter?: number) {
  model = new SceneTreeModel({
    plugin,
    showAllAfter,
    run: (id, args = {}) => {
      ran.push({ id, args });
      return (plugin.commands as unknown as { run(id: string, args: object): Promise<never> }).run(id, args);
    },
  });
  return model;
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
    expect(l).toContain('  Sequence · 1 track');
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

  it('F-SCENE-6: a click inspects the node (`scene.inspect`); the picked row follows', async () => {
    const m = make();
    await load1cbs(plugin);
    await tick();
    const repr = m.rows.value.find((r) => r.kind === 'representation')!;
    const steps = plugin.models.history.steps.value.length;
    m.pick(repr);
    await tick();
    expect(ran.at(-1)).toEqual({ id: 'scene.inspect', args: { node: repr.id } });
    expect(m.picked.value).toBe(repr.id);
    expect(plugin.models.history.steps.value.length).toBe(steps);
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
    expect(ran.at(-1)).toEqual({ id: 'scene.set-visibility', args: { node: comp.id, visible: false } });
    expect(eye.value).toBe(false);
    const group = find(m, 'Components');
    m.toggleVisible(group);
    await tick();
    expect(ran.at(-1)?.args).toEqual({ node: `${group.structure}/components`, visible: false });
    expect(m.visible(group)!.value).toBe(false);
    m.toggleVisible(group);
    await tick();
    // the group's eye shows exactly what it hid: the component hidden by hand stays hidden
    expect(m.visible(comp)!.value).toBe(false);
    // a row with no eye
    expect(m.visible(find(m, 'Entities'))).toBeUndefined();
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
    expect(m.menu(comp).map((i) => i.id)).toEqual(['focus', 'rename', 'remove']);
    m.menu(comp)[1].run();
    expect(m.renaming.value).toBe(comp.id);
    await m.rename(comp.id!, 'Protein');
    await tick();
    expect(m.renaming.value).toBeUndefined();
    expect(m.label(comp).value).toBe('Protein');
    const structure = m.rows.value[0];
    const menu = m.menu(structure);
    expect(menu.map((i) => i.id)).toEqual(['preset', 'focus', 'reset-transform', 'remove']);
    expect(menu[0].items!.length).toBeGreaterThan(0);
    menu.at(-1)!.run();
    await tick();
    expect(m.rows.value).toEqual([]);
  });

  it('EC-32: same names are told apart ("1CBS", "1CBS (2)"), never stored', async () => {
    const m = make();
    await load1cbs(plugin);
    const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
    const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif', copy: true }, { origin: 'host' });
    expect(r.ok, r.message).toBe(true);
    await tick();
    const roots = m.rows.value.filter((r) => r.level === 0);
    expect(roots.map((r) => m.label(r).value)).toEqual(['1CBS', '1CBS (2)']);
    expect(plugin.models.scene.roots.value.map((n) => n.label)).toEqual(['1CBS', '1CBS']);
  });

  it('EC-35, the crowded case: 2,000 chains list their first 8 and "Show all (2,000)"; Show all lists them', async () => {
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
    const more = m.rows.value.find((x) => x.type === 'show-all')!;
    expect(m.label(more).value).toBe('Show all (2,000)');
    m.pick(more);
    expect(m.rows.value.filter((x) => x.kind === 'chain').length).toBe(2000);
    expect(m.rows.value.some((x) => x.type === 'show-all')).toBe(false);
  });
});

/** An mmCIF of one entity in `n` chains, an atom each (the crowded case's shape, small). */
function crowdedCif(n: number) {
  const lines = [
    'data_CROWD',
    '_entry.id CROWD',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    "1 polymer 'capsid protein'",
    'loop_',
    '_atom_site.group_PDB',
    '_atom_site.id',
    '_atom_site.type_symbol',
    '_atom_site.label_atom_id',
    '_atom_site.label_comp_id',
    '_atom_site.label_asym_id',
    '_atom_site.label_entity_id',
    '_atom_site.label_seq_id',
    '_atom_site.Cartn_x',
    '_atom_site.Cartn_y',
    '_atom_site.Cartn_z',
    '_atom_site.auth_asym_id',
    '_atom_site.auth_seq_id',
    '_atom_site.pdbx_PDB_model_num',
  ];
  for (let i = 0; i < n; i++) {
    const chain = `C${i}`;
    lines.push(`ATOM ${i + 1} C CA ALA ${chain} 1 1 ${i % 50}.0 ${Math.floor(i / 50)}.0 0.0 ${chain} 1 1`);
  }
  return `${lines.join('\n')}\n`;
}
