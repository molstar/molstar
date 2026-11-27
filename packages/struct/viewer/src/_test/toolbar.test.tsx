// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ToolbarMenuRow } from '@molstar/ui/components/toolbar/toolbar';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type StructViewer, type ToolbarPart, toolbarGroups } from '../index.js';
import { defaultPlugin, mountViewer } from './fixture.js';

// The canvas toolbar (viewer › Stage › The toolbar): minimal (the author, 2026-11-26): Interact | Select with the
// level beside it, Reset camera, then More; the picking level's menu with its All instances group.
let plugin: StructPlugin;
let viewer: StructViewer;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ viewer, close } = await mountViewer(plugin));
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

describe('the pill, minimal', () => {
  const groups = () =>
    toolbarGroups(
      viewer,
      viewer.spec.places.filter((p): p is ToolbarPart => p.place === 'canvas-toolbar'),
    );

  it('is Interact | Select, Reset camera, then More: Spin, Measure, Expand, Canvas settings, Export, Sequence', () => {
    const g = groups();
    expect(g.map((x) => [x.id, x.items.map((i) => i.id)])).toEqual([
      ['mode', ['core.toolbar.interact', 'core.toolbar.mode']],
      ['camera', ['core.toolbar.camera']],
      ['more', ['core.toolbar.more']],
    ]);
    const more = g.at(-1)!.items[0].menu as readonly ToolbarMenuRow[];
    expect(more.map((r) => r.label)).toEqual([
      'Spin',
      'Measure (M)',
      'Expand the viewport',
      'Canvas settings',
      'Export image',
      'Sequence',
    ]);
    // toggles keep their check; a button with a menu is a submenu of its rows
    expect(more[0].pressed).toBeDefined();
    expect(more[2].items?.map((r) => r.label)).toEqual(['Expand viewport', 'Fullscreen']);
    // Measure holds its kinds (CLIPPING's menu), each the tool on in that kind
    expect(more[1].items?.map((r) => r.label)).toEqual(['Distance', 'Angle', 'Dihedral', 'Label']);
  });

  it('Interact and Select are a switch: each sets its mode, one pressed at a time; the level badge beside Select', async () => {
    const [interact, select] = groups()[0].items;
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
