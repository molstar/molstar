// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { StructPlugin } from '@molstar/struct-plugin';
import { remapUpdate } from '@molstar/struct-plugin/features/keys/remap';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { DefaultStructViewerSpec, type StructViewer, type ToolbarPart } from '../index.js';
import { toolbarGroups } from '../testing.js';
import { actionKeys } from '@molstar/ui/components/action/action';
import { flush } from '@molstar/ui/dom';
import { collapsedRows } from '@molstar/ui/stage/toolbar';
import { defaultPlugin, key, load1cbs, manualTimers, mountViewer, nowOf } from './fixture.js';

// The canvas toolbar (viewer › Stage › The toolbar): minimal: Clear focus while something is focused, Interact | Select
// with the level beside it, Reset camera, Expand, then View options; the picking level's menu with its All instances
// group. Escape's order (viewer › Command menu, Escape's one order): a tool, an overlay, then the focus, then the selection.
let plugin: StructPlugin;
let viewer: StructViewer;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  // the status line's fade on timers the test steps (never run here): a message read twice is the same message, not
  // one that faded between the reads on a busy machine
  ({ viewer, close } = await mountViewer(plugin, undefined, { timers: manualTimers() }));
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

/** An action's key as a tip shows it now. */
const shown = (a: MenuItem) => actionKeys(nowOf(plugin, a))?.shown;
const part = (id: string) => viewer.spec.places.find((p) => p.id === id) as ToolbarPart;
const menuOf = (id: string) => {
  const m = part(id).menu!(viewer);
  return (Array.isArray(m) ? m : (m as ReadonlyState<readonly MenuItem[]>).value) as readonly MenuItem[];
};

describe('the picking level', () => {
  it('lists Atom to Structure, then All instances: Atom, Residue, Chain; a pick sets the level', async () => {
    const rows = menuOf('core.toolbar.mode');
    const instances = rows.filter((r) => r.group === 'instances');
    expect(instances.map((r) => r.label)).toEqual(['Atom', 'Residue', 'Chain']);
    expect(instances[0].heading).toBe('All instances');
    expect(rows.indexOf(instances[0])).toBe(rows.length - 3);
    nowOf(plugin, instances[2]).run!();
    await plugin.settle();
    expect(plugin.models.selection.granularity.value).toBe('chain-instances');
    expect(nowOf(plugin, instances[2]).on).toBe(true);
  });

  it('each instance level has its own icon, and the badge beside Select shows it', async () => {
    const rows = menuOf('core.toolbar.mode');
    const icons = rows.map((r) => r.icon);
    expect(new Set(icons).size).toBe(icons.length);
    const badge = (part('core.toolbar.mode') as { badge: (v: StructViewer) => ReadonlyState<unknown> }).badge(viewer);
    for (const level of ['chain', 'chain-instances'] as const) {
      nowOf(
        plugin,
        rows.find((r) => r.id === level),
      ).run!();
      await plugin.settle();
      expect(badge.value).toBe(rows.find((r) => r.id === level)!.icon);
    }
    expect(badge.value).toBe('pick-chain-instances');
  });
});

describe('Reset camera', () => {
  it("its menu: Reset, Orient, Reset axes (v5's viewport camera controls), each its command", async () => {
    const rows = menuOf('core.toolbar.camera');
    expect(rows.map((r) => r.id)).toEqual(['reset', 'orient', 'reset-axes']);
    const press = vi.spyOn(plugin.commands, 'press');
    nowOf(plugin, rows[2]).run!();
    await plugin.settle();
    expect(press).toHaveBeenCalledWith('camera.reset-axes', undefined);
    press.mockRestore();
  });
});

describe('a button pressed while something runs (ui: commands §7)', () => {
  it('waits its turn, runs in order, and pressed twice runs once', async () => {
    const id = 'structure.apply-style';
    const style = (label: string, values: object): ToolbarPart => ({
      place: 'canvas-toolbar',
      id: `test.${label}`,
      group: 'test',
      label,
      icon: 'eye',
      command: id,
      values: values as never,
    });
    const own = await defaultPlugin();
    const spec = DefaultStructViewerSpec();
    const places = [...spec.places, style('Stylized', { style: 'stylized' }), style('Default', { style: 'default' })];
    const m = await mountViewer(own, { ...spec, places }, { timers: manualTimers() });
    await load1cbs(own);
    let end!: () => void;
    own.commands.register([
      { id: 'test.slow', title: 'Slow', category: 'Test', run: () => new Promise<object>((r) => (end = () => r({}))) },
    ]);
    const said: unknown[] = [];
    own.commands.outcomes.subscribe((o) => said.push('message' in o ? o.message : o.kind));
    const press = (label: string) => m.el.querySelector<HTMLButtonElement>(`button[aria-label="${label}"]`)!.click();
    own.commands.press('test.slow');
    press('Stylized');
    press('Default');
    press('Stylized');
    expect(own.commands.runs.value.map((r) => r.command.id)).toEqual(['test.slow', id, id]);
    expect(said).toEqual([`${own.commands.get(id)!.title} is still running.`]);
    end();
    await own.settle();
    await vi.waitFor(() => expect(said.slice(1)).toEqual(['done', 'done', 'done']));
    expect(own.commands.recents.value[0]).toBe(id);
    await m.close();
    await own.dispose();
  });
});

describe('the pill, minimal', () => {
  const groups = () =>
    toolbarGroups(
      viewer,
      viewer.spec.places.filter((p): p is ToolbarPart => p.place === 'canvas-toolbar'),
    );

  it('is Clear focus, Interact | Select, Reset camera, Expand, then View options: the view, the panels, the layout', () => {
    const g = groups();
    expect(g.map((x) => [x.id, x.items.map((i) => i.id)])).toEqual([
      // first: as it comes the pill grows away from its corner
      ['playing', ['core.toolbar.stop']],
      ['focus', ['core.toolbar.clear-focus']],
      ['mode', ['core.toolbar.interact', 'core.toolbar.mode']],
      ['camera', ['core.toolbar.camera', 'core.toolbar.expand']],
      ['more', ['core.toolbar.more']],
    ]);
    // Expand on the pill: one click, no menu (Fullscreen and the modes are the view menu's Layout group)
    const expand = g[3].items[1];
    expect(expand.label).toBe('Expand the viewport');
    expect(expand.menu).toBeUndefined();
    // More says what it holds: the view's options, by its icon and its name (its menu has no heading: the button says it)
    const moreButton = g.at(-1)!.items[0];
    expect([moreButton.icon, moreButton.label, g.at(-1)!.label]).toEqual([
      'monitor-cog',
      'View options',
      'View options',
    ]);
    const more = (moreButton.menu as ReadonlyState<readonly MenuItem[]>).value;
    // XR is not offered here (no browser session): not shown
    expect(more.map((r) => nowOf(plugin, r).label)).toEqual([
      'Spin',
      'Measure',
      'Illumination',
      'Canvas settings',
      'Export image…',
      'Sequence',
      'Fullscreen',
      'Hide controls',
      'Controls',
    ]);
    expect(more.some((r) => r.heading)).toBe(false);
    // three groups (the view; the panels it opens; the layout): a divider between groups only; keys as hints
    expect(more.map((r) => r.group)).toEqual([
      'view',
      'view',
      'view',
      'look',
      'look',
      'look',
      'layout',
      'layout',
      'layout',
    ]);
    expect(more.map((r) => shown(r))).toEqual([
      undefined,
      'M',
      undefined,
      undefined,
      expect.stringMatching(/^(⌘E|Ctrl\+E)$/),
      ...Array(4).fill(undefined),
    ]);
    // toggles keep their check; a button with a menu is a submenu of its rows
    expect(nowOf(plugin, more[0]).on).toBe(false);
    // Measure holds its kinds (CLIPPING's menu), each the tool on in that kind
    expect(more[1].items?.map((r) => r.label)).toEqual(['Distance', 'Angle', 'Dihedral', 'Label']);
  });

  it('a row’s key is its command’s as the keymap has it: changed, it shows changed; taken away, none', async () => {
    const keys = (id: string) => {
      const more = toolbarGroups(
        viewer,
        viewer.spec.places.filter((p): p is ToolbarPart => p.place === 'canvas-toolbar'),
      ).find((g) => g.id === 'more')!.items[0].menu!;
      return (more as ReadonlyState<readonly MenuItem[]>).value.filter((r) => r.id === id).map(shown)[0];
    };
    const remap = (to: readonly string[] | null | undefined) =>
      plugin.commands.run('behavior.update', remapUpdate({ 'measurement.tool': to }));
    expect(keys('core.toolbar.measure')).toBe('M');
    await remap(['x']);
    expect(keys('core.toolbar.measure')).toBe('X');
    await remap(null);
    expect(keys('core.toolbar.measure')).toBeUndefined();
    await remap(undefined);
    expect(keys('core.toolbar.measure')).toBe('M');
  });

  it('Interact and Select are a switch: each sets its mode, one pressed at a time; the level badge beside Select', async () => {
    const [interact, select] = groups().find((g) => g.id === 'mode')!.items;
    nowOf(plugin, select).run!();
    await plugin.settle();
    expect(plugin.models.selection.mode.value).toBe('select');
    expect([nowOf(plugin, interact).on, nowOf(plugin, select).on]).toEqual([false, true]);
    // pressed again: stays (a switch, not a toggle)
    nowOf(plugin, select).run!();
    await plugin.settle();
    expect(plugin.models.selection.mode.value).toBe('select');
    nowOf(plugin, interact).run!();
    await plugin.settle();
    expect([nowOf(plugin, interact).on, nowOf(plugin, select).on]).toEqual([true, false]);
    expect(select.badge).toBeDefined();
  });
});

describe('a key edited in Help is right in every tip', () => {
  const remap = (to: Record<string, readonly string[] | null | undefined>) =>
    plugin.commands.run('behavior.update', remapUpdate(to));
  const settle = async () => {
    await plugin.settle();
    flush();
  };
  /** What says each key: the pill's buttons, the status line's Undo, the rail's command menu, the canvas menu. */
  const Keyed: Record<string, () => Element | null | undefined> = {
    'focus.escape': () => viewer.root.querySelector('button[aria-label="Clear focus"]'),
    'camera.reset': () => viewer.root.querySelector('[data-toolbar-button][aria-label="Reset camera"]'),
    'view.expand': () => viewer.root.querySelector('[data-toolbar-button][aria-label="Expand the viewport"]'),
    'history.undo': () => [...viewer.root.querySelectorAll('[role="status"] ~ * button, button')].find(isUndo),
    'view.open-commands': () => viewer.root.querySelector('nav button[aria-label="Search commands"]'),
  };
  const isUndo = (b: Element) => b.textContent === 'Undo' && b.hasAttribute('aria-keyshortcuts');

  it('and one taken away is gone from it', async () => {
    await load1cbs(plugin);
    await settle();
    const ids = Object.keys(Keyed);
    const keys = () => ids.map((id) => Keyed[id]()?.getAttribute('aria-keyshortcuts') ?? null);
    const before = keys();
    expect(before[0]).toBe('Escape');
    expect(before[3]).toMatch(/^(Meta|Control)\+Z$/);
    await remap(Object.fromEntries(ids.map((id, i) => [id, [`alt+${i + 1}`]])));
    await settle();
    expect(keys()).toEqual(ids.map((_, i) => `Alt+${i + 1}`));
    // the tip says it too, where one shows (a button with a menu shows its menu)
    expect(Keyed['focus.escape']()!.getAttribute('data-tip')).toMatch(/^Clear focus \((Alt\+|⌥)1\)$/);
    expect(Keyed['view.expand']()!.getAttribute('data-tip')).toMatch(/\((Alt\+|⌥)3\)$/);
    await remap(Object.fromEntries(ids.map((id) => [id, null])));
    await settle();
    expect(keys()).toEqual(ids.map(() => null));
    expect(Keyed['focus.escape']()!.getAttribute('data-tip')).toBe('Clear focus');
    await remap(Object.fromEntries(ids.map((id) => [id, undefined])));
    await settle();
    expect(keys()).toEqual(before);
    // greyed with why while no view draws (no engine here), asked again as views come and go
    expect(Keyed['camera.reset']()!.getAttribute('aria-description')).toBe('No view is attached');
    for (const id of ['camera.reset', 'camera.orient', 'camera.reset-axes'])
      expect(plugin.commands.get(id)!.whenChanged?.value, id).toEqual([]);
    await plugin.commands.run('history.undo');
    await settle();
  });
});

describe('Clear focus and Escape', () => {
  beforeAll(async () => {
    await load1cbs(plugin);
    flush();
  });

  const settle = async () => {
    await plugin.settle();
    flush();
  };
  const clearFocus = () => viewer.root.querySelector<HTMLButtonElement>('button[aria-label="Clear focus"]')!;
  const focused = () => plugin.models.focus.current.value !== undefined;
  const selected = () => plugin.models.selection.summary.value.count.atoms;
  const escape = async (target: EventTarget = viewer.root) => {
    const e = key(target, 'Escape');
    await settle();
    return e;
  };

  it('Clear focus shows only while something is focused, says its key, and clears it', async () => {
    expect(clearFocus()).not.toBeNull();
    expect(clearFocus().hidden).toBe(true);
    await viewer.run('focus.set', { target: 'ligand' });
    await settle();
    expect(clearFocus().hidden).toBe(false);
    expect(clearFocus().getAttribute('data-tip')).toBe('Clear focus (Esc)');
    clearFocus().click();
    await settle();
    expect(focused()).toBe(false);
    expect(clearFocus().hidden).toBe(true);
  });

  it('folded below 560 px (one button), Clear focus and Expand stay reachable: rows of its menu, View options a submenu', async () => {
    await viewer.run('focus.set', { target: 'ligand' });
    await settle();
    const groups = toolbarGroups(
      viewer,
      viewer.spec.places.filter((p): p is ToolbarPart => p.place === 'canvas-toolbar'),
    );
    const rows = collapsedRows(groups, [], () => viewer.root);
    expect(rows.map((r) => r.id)).toEqual([
      'core.toolbar.clear-focus',
      'core.toolbar.interact',
      'core.toolbar.mode',
      'core.toolbar.camera',
      'core.toolbar.expand',
      'core.toolbar.more',
    ]);
    expect(rows.find((r) => r.id === 'core.toolbar.more')?.label).toBe('View options');
    // Expand is one click there too
    expect(rows.find((r) => r.id === 'core.toolbar.expand')?.items).toBeUndefined();
    nowOf(plugin, rows[0]).run!();
    await settle();
    expect(focused()).toBe(false);
    // nothing focused: no Clear focus row
    expect(collapsedRows(groups, [], () => viewer.root).map((r) => r.id)).not.toContain('core.toolbar.clear-focus');
  });

  it('Escape: a tool first, then the command menu, then the focus, then the selection; then nothing', async () => {
    await viewer.run('selection.set', { target: 'ligand' });
    await viewer.run('focus.set', { target: 'ligand' });
    await viewer.run('tool.set', { tool: 'measure' });
    await settle();
    expect((await escape()).defaultPrevented).toBe(true);
    expect(plugin.models.tool.value).toBeUndefined();
    expect(focused()).toBe(true);
    await viewer.run('view.open-commands');
    await settle();
    expect(viewer.menu.opened.value).toBeTruthy();
    await escape();
    expect(viewer.menu.opened.value).toBeFalsy();
    expect(focused()).toBe(true);
    // the focus, the selection kept
    expect((await escape()).defaultPrevented).toBe(true);
    expect(focused()).toBe(false);
    expect(selected()).toBeGreaterThan(0);
    // then the selection (Restore in the bar's place)
    expect((await escape()).defaultPrevented).toBe(true);
    expect(selected()).toBe(0);
    // nothing left: nothing said
    const before = viewer.status.current.value;
    await escape();
    expect(viewer.status.current.value).toBe(before);
    expect(plugin.models.log.entries.value.at(-1)?.text ?? '').not.toMatch(/Nothing is focused/);
  });

  it('never while typing in a field: the field keeps Escape', async () => {
    await viewer.run('selection.set', { target: 'ligand' });
    await viewer.run('focus.set', { target: 'ligand' });
    await settle();
    const field = document.createElement('input');
    viewer.root.append(field);
    try {
      await escape(field);
      expect(focused()).toBe(true);
      expect(selected()).toBeGreaterThan(0);
    } finally {
      field.remove();
      await viewer.run('focus.clear');
      await viewer.run('selection.clear');
    }
  });
});
