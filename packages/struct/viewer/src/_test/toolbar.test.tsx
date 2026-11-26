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
import type { StructViewer, ToolbarPart } from '../index.js';
import { defaultPlugin, mountViewer } from './fixture.js';

// The canvas toolbar (viewer › Stage › The toolbar): the picking level's menu with its All instances group.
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
});
