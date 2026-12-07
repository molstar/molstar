/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { flush } from '@molstar/ui/dom';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { loadSnapshotsPanel } from '../views/snapshots/snapshots-tab.js';
import type { StructViewer } from '../viewer.js';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';

// The Snapshots list's Tab stop when the focus leaves it (viewer › Snapshots, ui's `rovingOptions`): Tab comes back to
// the row last focused, not to the picked one.

let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin));
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const panel = () => el.querySelector<HTMLElement>('[data-snapshots-panel]')!;
const rows = () => [...panel().querySelectorAll<HTMLElement>('[data-snapshots-list] [data-id]')];
const stops = () =>
  [...panel().querySelectorAll<HTMLElement>('[data-snapshots-list] [tabindex]')].filter((t) => t.tabIndex >= 0);

describe('the Snapshots list’s Tab stop (viewer › Snapshots)', () => {
  it('stays on the row last focused once the focus leaves the list, not the picked one', async () => {
    await loadSnapshotsPanel();
    expect((await viewer.run('view.open', { view: 'core.tab.snapshots' })).ok).toBe(true);
    await microtasks();
    await loadSnapshotsPanel();
    for (const title of ['One', 'Two', 'Three']) await plugin.commands.run('snapshot.add', { title });
    await plugin.settle();
    await microtasks();
    flush();
    // the first row applied (picked), then the focus on the last
    rows()[0].click();
    await plugin.settle();
    await microtasks();
    flush();
    expect(rows()[0].getAttribute('aria-selected')).toBe('true');
    const other = rows()[2];
    other.focus();
    const last = document.activeElement as HTMLElement;
    expect(last).toBe(other);
    const outside = document.createElement('button');
    document.body.append(outside);
    outside.focus();
    await microtasks();
    flush();
    expect(stops()).toEqual([last]);
    outside.remove();
  });
});
