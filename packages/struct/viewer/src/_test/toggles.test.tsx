// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isState } from '@molstar/core/reactive';
import { afterAll, beforeAll, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { defaultPlugin, load1cbs, mountViewer } from './fixture.js';

// Struct*'s toggles say whether they are on (plugin › Commands › Toggles): the menu checks their row by it.

let plugin: StructPlugin;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ close } = await mountViewer(plugin));
  await load1cbs(plugin);
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const on = (id: string) =>
  plugin.commands.query(plugin.commands.get(id)!.title).matches.find((m) => m.command.id === id)?.on;

it('each run turns what its row says', async () => {
  for (const id of ['view.expand', 'view.show-tabs', 'view.legends', 'camera.spin']) {
    const before = on(id);
    expect(typeof before, id).toBe('boolean');
    expect(await plugin.commands.run(id, {}), id).toMatchObject({ ok: true });
    expect(on(id), id).toBe(!before);
    await plugin.commands.run(id, {});
    expect(on(id), id).toBe(before);
  }
});

it('what plays or shows elsewhere is off until it does; a command that does something each time has no state', () => {
  for (const id of ['view.fullscreen', 'view.xr', 'snapshot.toggle-play', 'audio.toggle'])
    expect(on(id), id).toBe(false);
  expect(on('camera.reset')).toBeUndefined();
});

/** The commands whose state is of the values a button gives them (ui's commands §2.6). */
const Choices: Readonly<Record<string, object>> = {
  'selection.set-mode': { mode: 'select' },
  'selection.set-granularity': { level: 'chain' },
  'view.set-layout': { panel: 'full' },
};

it('each is a state an open menu follows, the same at each reading', () => {
  const ctx = {} as never;
  const toggles = plugin.commands.commands.value.filter((c) => c.on);
  expect(toggles.length).toBeGreaterThan(7);
  for (const c of toggles) {
    if (c.id === 'view.xr') continue; // none without an XR host: a plain `false`
    // a choice of values has a state per value, none without one
    const given = Choices[c.id];
    if (given) expect(c.on!(ctx), c.id).toBeUndefined();
    const state = c.on!(ctx, given);
    expect(isState(state), c.id).toBe(true);
    expect(c.on!(ctx, given), c.id).toBe(state);
  }
});
