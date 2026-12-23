// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ToolbarMenuRow } from '@molstar/ui/components/toolbar/toolbar';
import type { StructPlugin } from '@molstar/struct-plugin';
import { remapUpdate } from '@molstar/struct-plugin/features/keys/remap';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { type StructViewer, type ToolbarPart, toolbarGroups } from '../index.js';
import { flush } from '@molstar/ui/dom';
import { collapsedRows } from '@molstar/ui/stage/toolbar';
import { defaultPlugin, key, load1cbs, manualTimers, mountViewer } from './fixture.js';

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

const part = (id: string) => viewer.spec.places.find((p) => p.id === id) as ToolbarPart;
const menuOf = (id: string) => {
  const m = part(id).menu!(viewer);
  return (Array.isArray(m) ? m : (m as ReadonlyState<readonly ToolbarMenuRow[]>).value) as readonly ToolbarMenuRow[];
};

describe('the picking level', () => {
  it('lists Atom to Structure, then All instances: Atom, Residue, Chain; a pick sets the level', async () => {
    const rows = menuOf('core.toolbar.mode');
    const instances = rows.filter((r) => r.group === 'instances');
    expect(instances.map((r) => r.label)).toEqual(['Atom', 'Residue', 'Chain']);
    expect(instances[0].heading).toBe('All instances');
    expect(rows.indexOf(instances[0])).toBe(rows.length - 3);
    instances[2].run!();
    await plugin.settle();
    expect(plugin.models.selection.granularity.value).toBe('chain-instances');
    expect(instances[2].pressed!.value).toBe(true);
  });

  it('each instance level has its own icon, and the badge beside Select shows it', async () => {
    const rows = menuOf('core.toolbar.mode');
    const icons = rows.map((r) => r.icon);
    expect(new Set(icons).size).toBe(icons.length);
    const badge = (part('core.toolbar.mode') as { badge: (v: StructViewer) => ReadonlyState<unknown> }).badge(viewer);
    for (const level of ['chain', 'chain-instances'] as const) {
      rows.find((r) => r.id === level)!.run!();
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
    const run = vi.spyOn(viewer, 'run');
    rows[2].run!();
    await plugin.settle();
    expect(run).toHaveBeenCalledWith('camera.reset-axes');
    run.mockRestore();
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
      ['focus', ['core.toolbar.clear-focus']],
      ['mode', ['core.toolbar.interact', 'core.toolbar.mode']],
      ['camera', ['core.toolbar.camera', 'core.toolbar.expand']],
      ['more', ['core.toolbar.more']],
    ]);
    // Expand on the pill: one click, no menu (Fullscreen and the modes are the view menu's Layout group)
    const expand = g[2].items[1];
    expect(expand.title).toBe('Expand the viewport');
    expect(expand.menu).toBeUndefined();
    // More says what it holds: the view's options, by its icon and its name (its menu has no heading: the button says it)
    const moreButton = g.at(-1)!.items[0];
    expect([moreButton.icon, moreButton.title, g.at(-1)!.label]).toEqual([
      'monitor-cog',
      'View options',
      'View options',
    ]);
    const more = (moreButton.menu as ReadonlyState<readonly ToolbarMenuRow[]>).value;
    // XR is not offered here (no browser session): not shown
    expect(more.map((r) => r.label)).toEqual([
      'Spin',
      'Measure',
      'Illumination',
      'Canvas settings',
      'Export image',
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
    expect(more.map((r) => r.keys)).toEqual([
      undefined,
      'M',
      undefined,
      undefined,
      expect.stringMatching(/^(⌘E|Ctrl\+E)$/),
      ...Array(4).fill(undefined),
    ]);
    // toggles keep their check; a button with a menu is a submenu of its rows
    expect(more[0].pressed).toBeDefined();
    // Measure holds its kinds (CLIPPING's menu), each the tool on in that kind
    expect(more[1].items?.map((r) => r.label)).toEqual(['Distance', 'Angle', 'Dihedral', 'Label']);
  });

  it('a row’s key is its command’s as the keymap has it: changed, it shows changed; taken away, none', async () => {
    const keys = (id: string) => {
      const more = toolbarGroups(
        viewer,
        viewer.spec.places.filter((p): p is ToolbarPart => p.place === 'canvas-toolbar'),
      ).find((g) => g.id === 'more')!.items[0].menu!;
      return (more as ReadonlyState<readonly ToolbarMenuRow[]>).value.find((r) => r.id === id)?.keys;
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
    select.run!(document.body);
    await plugin.settle();
    expect(plugin.models.selection.mode.value).toBe('select');
    expect([interact.pressed!.value, select.pressed!.value]).toEqual([false, true]);
    // pressed again: stays (a switch, not a toggle)
    select.run!(document.body);
    await plugin.settle();
    expect(plugin.models.selection.mode.value).toBe('select');
    interact.run!(document.body);
    await plugin.settle();
    expect([interact.pressed!.value, select.pressed!.value]).toEqual([true, false]);
    expect(select.badge).toBeDefined();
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
  const clearFocus = () => viewer.root.querySelector<HTMLButtonElement>('button[aria-label="Clear focus (Esc)"]')!;
  const focused = () => plugin.models.focus.current.value !== undefined;
  const selected = () => plugin.models.selection.summary.value.count.atoms;
  const escape = async (target: EventTarget = viewer.root) => {
    const e = key(target, 'Escape');
    await settle();
    return e;
  };

  it('Clear focus shows only while something is focused, says its key, and runs focus.clear', async () => {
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
    rows[0].run!();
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
