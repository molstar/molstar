/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { entitiesCif, framesSimularium, picksStar } from '@molstar/struct-plugin/testing';
import { type SceneRow, SceneTreeModel } from '../views/scene/scene-tree.js';
import { defaultPlugin, submenu } from './fixture.js';
import { listLabel } from '../views/particles/particle-rows.js';

// Scene's particle rows (viewer › Particles › Rows), headless over a real plugin: a list (200 picks or a 30-sphere
// trajectory, made in code) is a root under Particles with its facts, its frame row first, each representation by its
// type with its theme, the eye and "…"; a failed target marks the list (EC-373). Named apart from the particle suites
// (their memory rule): small lists, the quick lane.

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
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const tick = async () => {
  await plugin.settle();
  await model?.particles.loaded;
  await plugin.settle();
  await new Promise((r) => setTimeout(r, 0));
};

function make() {
  model = new SceneTreeModel({
    plugin,
    run: (id, args = {}) => {
      ran.push({ id, args: args as Record<string, unknown> });
      return (plugin.commands as unknown as { run(id: string, args: object, o: object): Promise<never> }).run(
        id,
        args,
        { origin: 'person' },
      );
    },
  });
  return model;
}

const lines = (m: SceneTreeModel) =>
  m.rows.value.map((r) => {
    const facts = m.facts(r).value;
    return `${'  '.repeat(r.level)}${m.label(r).value}${facts ? ` · ${facts}` : ''}`;
  });
const find = (m: SceneTreeModel, label: string) => m.rows.value.find((r) => m.label(r).value === label) as SceneRow;
const enc = new TextEncoder();

async function load(name: string, text: string) {
  const r = await plugin.api.data.loadFiles({ files: [{ name, bytes: enc.encode(text) }] }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  return r.value!.made.find((m) => m.kind === 'particles')!.ref;
}
const listRow = (m: SceneTreeModel, ref: string) => m.rows.value.find((r) => r.id === ref)!;

describe('particle rows', () => {
  it('a list is a root under Particles, open: its facts; each representation by its type and theme, its icon', async () => {
    const m = make();
    const ref = await load('picks.star', picksStar(200));
    await tick();
    const label = plugin.models.scene.get(ref)!.label;
    expect(lines(m)).toEqual([
      'Particles · 1',
      `  ${label} · 200 particles · 1 target`,
      '    Spacefill · Particle Index',
    ]);
    const list = listRow(m, ref);
    expect(m.icon(list).value).toBe('grip-vertical');
    expect(m.visible(list)!.value).toBe(true);
    const repr = find(m, 'Spacefill');
    expect(m.icon(repr).value).toBe('spacefill');
    expect(m.color(repr)?.value).toBeUndefined();
    // a list's row has a warning mark's state (the rows' chunk), empty without a failed target
    expect(m.warning(list)).toBeDefined();
    expect(m.warning(list)!.value).toBeUndefined();
  });

  it('a list\'s "…": Add representation › (Orientation with orientations, Fibers greyed with why), Focus, Remove', async () => {
    const m = make();
    const ref = await load('picks.star', picksStar(200));
    await tick();
    const list = listRow(m, ref);
    expect(m.hasMenu(list)).toBe(true);
    const items = m.menu(list);
    // no viewer here, so nothing that leads to its panel (Move…)
    expect(items.map((i) => i.id)).toEqual(['core.node.focus', 'core.node.add-representation', 'core.node.remove']);
    const adds = submenu(items[1]);
    expect(adds.map((i) => [i.label, i.reason])).toEqual([
      ['Spacefill', undefined],
      ['Orientation', undefined],
      ['Fibers', 'No fibers in this list'],
      ['Target', 'Set its target first'],
    ]);
    adds[1].run();
    await tick();
    expect(ran.at(-1)).toEqual({ id: 'particles.add-representation', args: { list: ref, type: 'orientation' } });
    const orientation = find(m, 'Orientation');
    expect(m.icon(orientation).value).toBe('axis-3d');
    // a representation's "…": Remove; uniform: its color as a mark
    await plugin.api.particles.setRepresentation({ ref: orientation.id!, path: 'colorTheme.name', value: 'uniform' });
    await tick();
    expect(m.color(find(m, 'Orientation'))?.value).toMatch(/^#[0-9a-f]{6}$/);
    m.menu(find(m, 'Orientation'))[0].run();
    await tick();
    expect(ran.at(-1)?.id).toBe('particles.remove');
    expect(find(m, 'Orientation')).toBeUndefined();
    // Enter on a list: the camera on it
    m.activate(listRow(m, ref));
    expect(ran.at(-1)).toEqual({ id: 'particles.focus', args: { ref } });
  });

  it('a list with frames: its frame row first, picking it picks the list; the eye hides the list', async () => {
    const m = make();
    const ref = await load('actin.simularium', framesSimularium(30, 4));
    await tick();
    const rows = m.rows.value;
    const at = rows.findIndex((r) => r.id === ref);
    const frame = rows[at + 1];
    expect(frame).toMatchObject({ type: 'group', group: 'frames', structure: ref, level: rows[at].level + 1 });
    // its box: the Unit cell row, its eye (a list without a cell, the picks, has none)
    const cell = find(m, 'Unit cell');
    expect(m.icon(cell).value).toBe('periodic-box');
    expect(m.visible(cell)!.value).toBe(true);
    expect(m.hasMenu(cell)).toBe(false);
    expect(m.label(frame).value).toBe('Frames');
    // the list's own row drops the format's "(frame 0)": its frame row says which frame shows
    expect(plugin.models.scene.get(ref)?.label).toMatch(/\(frame \d+\)$/);
    expect(m.label(listRow(m, ref)).value).not.toMatch(/frame/);
    expect(listLabel('Actin (frame 3)', undefined)).toBe('Actin (frame 3)');
    m.pick(frame);
    expect(m.picked.value).toBe(ref);
    m.toggleVisible(listRow(m, ref));
    await tick();
    expect(plugin.models.scene.get(ref)!.visible).toBe(false);
    expect(m.visible(listRow(m, ref))!.value).toBe(false);
  });

  it("a list's eye leaves its cell box as it is: the box is a helper, not content", async () => {
    const m = make();
    const ref = await load('actin.simularium', framesSimularium(30, 4));
    await tick();
    const scene = plugin.models.scene;
    const list = listRow(m, ref);
    const cell = find(m, 'Unit cell');
    expect(scene.get(cell.id!)!.kind).toBe('particles-cell');
    // the box hidden by hand: the list still reads shown
    await plugin.commands.run('scene.set-visibility', { node: cell.id, visible: false });
    await tick();
    expect(m.visible(list)!.value).toBe(true);
    await plugin.commands.run('scene.set-visibility', { node: cell.id, visible: true });
    await tick();
    // the list's press hides what the list draws, never the box
    await m.toggleVisible(list);
    await tick();
    expect(scene.get(ref)!.visible).toBe(false);
    expect(scene.get(cell.id!)!.visible).toBe(true);
    expect(m.visible(list)!.value).toBe(false);
    await m.toggleVisible(list);
    await tick();
    expect(m.visible(list)!.value).toBe(true);
  });

  it("a failed target marks the list's row with why (EC-373); a target read adds its Target row", async () => {
    const m = make();
    const ref = await load('picks.star', picksStar(200));
    await tick();
    await plugin.api.particles.setTargets({ ref, targets: [{ target: 0, source: { url: 'fixture:gone.cif' } }] });
    await tick();
    expect(m.warning(listRow(m, ref))?.value).toMatch(/not read from fixture:/);
    const bytes = enc.encode(entitiesCif());
    await plugin.api.particles.setTargets({
      ref,
      targets: [{ target: 0, source: { file: { name: 'p450.cif', bytes } } }],
    });
    await tick();
    expect(m.warning(listRow(m, ref))!.value).toBeUndefined();
    const target = find(m, 'Target');
    expect(m.icon(target).value).toBe('structure');
    expect(m.warning(target)).toBeDefined();
    expect(m.warning(target)!.value).toBeUndefined();
  });
});
