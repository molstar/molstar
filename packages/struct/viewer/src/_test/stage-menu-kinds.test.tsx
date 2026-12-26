// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's menus by what is there and then (viewer › Selection › Menus): a volume's and a shape's, the canvas's by
// focus, selection and mode, the focused thing's, the menu key; over a plugin alone, no viewer.

import type { ScenePick, StructPlugin, StructResult, Target } from '@molstar/struct-plugin';
import { ccp4Map, picksStar } from '@molstar/struct-plugin/testing';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { Pieces } from '../pieces.js';
import {
  canvasTargetAt,
  keyTarget,
  type StageMenuHost,
  type StageMenuTarget,
  stageMenus,
} from '../views/selection/stage-menus.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer, nowOf } from './fixture.js';

let plugin: StructPlugin;
let map: string;
let box: string;
let host: StageMenuHost;
let ran: { id: string; args?: object }[] = [];
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  map = r.value!.made.find((x) => x.kind === 'volume')!.ref;
  // a shape: the unit cell
  await plugin.commands.run('structure.show-unit-cell', {});
  await plugin.settle();
  box = plugin.models.scene.roots.value.find((n) => n.kind === 'shape')!.id;
  host = {
    plugin,
    run: (id, args) => {
      ran.push({ id, ...(args ? { args } : {}) });
      return (plugin.commands as unknown as { run(i: string, a?: object): Promise<StructResult> }).run(id, args);
    },
  };
});
afterAll(() => plugin.dispose());
afterEach(async () => {
  vi.restoreAllMocks();
  await plugin.commands.run('selection.clear');
  await plugin.commands.run('focus.clear');
  await plugin.commands.run('selection.set-mode', { mode: 'interact' });
  ran = [];
});

const labels = (rows: readonly MenuItem[]) => rows.map((r) => nowOf(plugin, r).label);
const menuOf = (t: StageMenuTarget, h = host) => stageMenus(h).resolve(t)!;
const all = (t: StageMenuTarget, h = host) =>
  labels(menuOf(t, h).rows.flatMap((r) => (r.id === 'msui-more' ? r.items! : [r])));
const press = async (t: StageMenuTarget, label: string, h = host) => {
  const rows = menuOf(t, h).rows.flatMap((r) => (r.id === 'msui-more' ? r.items! : [r]));
  nowOf(plugin, rows.find((r) => nowOf(plugin, r).label === label)!).run!();
  await plugin.settle();
};
const residue: StageMenuTarget = {
  kind: 'atom',
  target: { select: { address: 'A:12' } } as Target,
  label: 'SER 12 | A',
};
/** `scene.pick` answering `value`. */
const picking = (value: ScenePick | null) => {
  vi.spyOn(plugin.views, 'value', 'get').mockReturnValue([{}] as never);
  const run = plugin.commands.run.bind(plugin.commands) as (...a: unknown[]) => unknown;
  vi.spyOn(plugin.commands, 'run').mockImplementation(((id: string, ...rest: unknown[]) =>
    id === 'scene.pick' ? Promise.resolve({ ok: true, value }) : run(id, ...rest)) as never);
};
const part = (kind: 'volume' | 'shape', node: string): ScenePick => ({
  kind,
  part: kind === 'volume' ? { node, cells: [3] } : { node, groups: [0] },
  label: kind,
  position: [0, 0, 0],
});

describe('what is no atom', () => {
  it('a volume: its Scene row’s actions, those on the part pointed at first; Add representation with no Scene open', async () => {
    picking(part('volume', map));
    const t = await canvasTargetAt(host, [1, 2]);
    expect(t).toMatchObject({ kind: 'node', node: 'volume', part: { node: map, cells: [3] } });
    // no viewer here: nothing that leads to a view (Move, Clip)
    expect(all(t)).toEqual(['Hide', 'Select', 'Add representation', 'Remove']);
    const rows = menuOf(t).rows;
    const items = rows[2].items as unknown as () => MenuItem[];
    expect(labels(typeof items === 'function' ? items() : items).length).toBeGreaterThan(1);
    await press(t, 'Select');
    expect(plugin.models.selection.nodes.value.has(map)).toBe(true);
    // selected: it can be taken out, another cell added
    expect(all(t).slice(1, 3)).toEqual(['Select', 'Remove from selection']);
    const other = { ...t, part: { node: map, cells: [4] } } as StageMenuTarget;
    expect(all(other).slice(1, 3)).toEqual(['Select', 'Add to selection']);
    await press(t, 'Remove from selection');
    expect(plugin.models.selection.nodes.value.has(map)).toBe(false);
    await press(t, 'Hide');
    expect(plugin.models.scene.get(map)?.visible).toBe(false);
    await plugin.commands.run('scene.set-visibility', { node: map, visible: true });
  });

  it('a shape; a pick of nothing, the canvas’s', async () => {
    picking(part('shape', box));
    const t = await canvasTargetAt(host, [1, 2]);
    expect(all(t)).toEqual(['Hide', 'Select', 'Remove']);
    picking(null);
    expect(await canvasTargetAt(host, [1, 2])).toEqual({ kind: 'canvas' });
  });

  it('a particle list: its particle pointed at, selected and added as a part of the list', async () => {
    // (this realm's bytes: jsdom's encoder makes its own)
    const r = await plugin.api.data.loadFiles({
      files: [{ name: 'picks.star', bytes: Uint8Array.from(new TextEncoder().encode(picksStar(20))) }],
    });
    if (!r.ok) throw new Error(r.message);
    await plugin.settle();
    const list = r.value!.made.find((x) => x.kind === 'particles')!.ref;
    picking({
      kind: 'particles',
      part: { node: list, particles: [4] },
      label: 'Particle 5',
      position: [0, 0, 0],
    } as never);
    const t = await canvasTargetAt(host, [1, 2]);
    expect(t).toMatchObject({ kind: 'node', node: 'particles', part: { node: list, particles: [4] } });
    const rows = all(t);
    expect(rows.slice(0, 4)).toEqual(['Focus', 'Hide', 'Select', 'Add representation']);
    expect(rows.at(-1)).toBe('Remove');
    await press(t, 'Select');
    expect(plugin.models.selection.nodes.value.get(list)?.count).toBe(1);
    await press(t, 'Remove');
    expect(plugin.models.scene.get(list)).toBeUndefined();
  });

  it('with a viewer what leads to its panel too; a host’s row and its changes, as in Scene', async () => {
    const m = await mountViewer(plugin, {
      add: [{ place: 'node-menu', id: 'my.row', label: 'Mine', kinds: ['volume'], run() {} }],
      overrides: { 'core.node.hide': null, 'core.node.clip': { label: 'Cut' } },
    } as never);
    await microtasks();
    const { viewerMenuHost } = await import('../views/selection/viewer-menus.js');
    picking(part('volume', map));
    const h = viewerMenuHost(m.viewer);
    const rows = all(await canvasTargetAt(h, [1, 2]), h);
    expect(rows).toEqual(['Select', 'Add representation', 'Move…', 'Cut', 'Slab through this…', 'Remove', 'Mine']);
    await m.close();
  });
});

describe('by focus, selection and mode', () => {
  const canvas = { kind: 'canvas' } as const;
  const first = () => all(canvas).slice(0, all(canvas).indexOf('Reset camera'));

  it('the canvas: only what applies, each state its own rows', async () => {
    expect(first()).toEqual(['Select mode', 'Select all']);
    await plugin.commands.run('focus.set', { target: 'A:12' });
    expect(first()).toEqual(['Clear focus', 'Select mode', 'Select all']);
    await plugin.commands.run('selection.set', { target: 'A:20' });
    await plugin.commands.run('selection.set-mode', { mode: 'select' });
    expect(first()).toEqual(['Clear focus', 'Focus the selection', 'Clear selection', 'Interact mode', 'Select all']);
    await press(canvas, 'Interact mode');
    expect(plugin.models.selection.mode.value).toBe('interact');
    // it says its key
    const row = menuOf(canvas).rows.find((r) => r.id === 'mode')!;
    expect(nowOf(plugin, row).keys).toMatchObject({ key: 'v' });
  });

  it('a residue: Clear focus on what is focused; Select leaves the mode', async () => {
    await press(residue, 'Focus');
    expect(all(residue)[0]).toBe('Clear focus');
    expect(all({ ...residue, target: { select: { address: 'A:30' } } as Target })[0]).toBe('Focus');
    await press(residue, 'Clear focus');
    expect(plugin.models.focus.current.value).toBeUndefined();
    await press(residue, 'Select');
    expect(plugin.models.selection.mode.value).toBe('interact');
    // in the selection now: the selection's menu, what was pointed at taken out of it
    await press(residue, 'Remove this from the selection');
    expect(plugin.models.selection.summary.value.empty).toBe(true);
  });

  it('the same residue of another structure is not what is focused', async () => {
    const [one] = plugin.models.scene.roots.value.filter((n) => n.kind === 'structure');
    const made = await load1cbs(plugin);
    void made;
    const two = plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').find((n) => n.id !== one.id)!;
    const at = (id: string): StageMenuTarget => ({
      kind: 'atom',
      target: { ...plugin.targets.resolve({ structures: [id], select: { address: 'A:12' } }).target } as Target,
      label: '',
    });
    await plugin.commands.run('focus.set', { target: (at(one.id) as { target: Target }).target });
    expect(all(at(one.id))[0]).toBe('Clear focus');
    expect(all(at(two.id))[0]).toBe('Focus');
    await plugin.commands.run('structure.remove', { structure: two.id });
  });

  it('a page’s rows of the canvas’s menu are in it', () => {
    const rows = vi.fn((place: string) => (place === 'canvas-menu' ? [{ id: 'my.row', label: 'Mine', run() {} }] : []));
    expect(all(canvas, { ...host, rows }).at(-1)).toBe('Mine');
  });

  it('a selection of a volume’s cells: nothing that reads atoms', async () => {
    await plugin.commands.run('selection.set', { part: { node: map, cells: [3] } });
    expect(all({ kind: 'selection' })).toEqual(['Focus', 'Clear selection', 'Select mode']);
  });

  it('the menu key: the selection’s, the focused thing’s, else what it is on', async () => {
    expect(keyTarget(host, 'canvas')).toEqual({ kind: 'canvas' });
    await plugin.commands.run('focus.set', { target: 'A:12' });
    expect(keyTarget(host, 'canvas')).toMatchObject({ kind: 'atom', label: 'SER 12 · Chain A' });
    expect(keyTarget(host, 'sequence')).toEqual({ kind: 'sequence' });
    await plugin.commands.run('selection.set', { target: 'A:20' });
    expect(keyTarget(host, 'canvas')).toEqual({ kind: 'selection' });
    const m = await mountViewer(plugin);
    await microtasks();
    const canvasBox = m.el.querySelector<HTMLElement>('[data-struct-canvas]')!.closest<HTMLElement>('[tabindex="0"]')!;
    canvasBox.focus();
    const key = new KeyboardEvent('keydown', {
      key: 'F10',
      shiftKey: true,
      bubbles: true,
      cancelable: true,
      composed: true,
    });
    canvasBox.dispatchEvent(key);
    expect(key.defaultPrevented).toBe(true);
    const menu = document.querySelector('[role="menu"]');
    expect(menu?.getAttribute('aria-label')).toBe(plugin.models.selection.summary.value.label);
    menu!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    await m.close();
  });

  it('an override is asked in each', () => {
    const h = { ...host, pieces: new Pieces({ 'core.canvas.mode': null, 'core.atom.focus': { label: 'Go' } }) };
    expect(all(canvas, h)).not.toContain('Select mode');
    expect(all(residue, h)[0]).toBe('Go');
  });
});
