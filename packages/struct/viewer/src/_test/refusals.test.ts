/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { statusBridge } from '../status.js';
import { defaultPlugin } from './fixture.js';

// The status line says a person's refused run once, whatever started it (ui's commands §4.10).

let plugin: StructPlugin;
let bridge: ReturnType<typeof statusBridge>;
beforeEach(async () => {
  plugin = await defaultPlugin();
  bridge = statusBridge(plugin);
});
afterEach(async () => {
  bridge.dispose();
  await plugin.dispose();
});

const run = (id: string, args: object, origin: string) =>
  (plugin.commands as unknown as { run(id: string, args: object, o: object): Promise<{ ok: boolean }> }).run(id, args, {
    origin,
  });

it('a person’s run that cannot run, or with values that do not fit, is said; a script’s is not', async () => {
  const line = () => bridge.status.current.value;
  const refused: [string, object, 'warning' | 'error'][] = [
    ['trajectory.play', {}, 'warning'],
    ['representation.show', { nope: 1 }, 'error'],
  ];
  for (const [id, args, kind] of refused) {
    expect((await run(id, args, 'script')).ok).toBe(false);
    expect(line(), id).toBeUndefined();
    const r = (await run(id, args, 'person')) as { ok: boolean; message?: string };
    expect(r.ok).toBe(false);
    expect(line(), id).toMatchObject({ kind, text: r.message });
    bridge.status.dismiss(line()!.id);
  }
});

it('a pick the menu refuses on its own row is not said twice; a key’s is said', () => {
  plugin.commands.open('trajectory.play', { shows: true });
  expect(bridge.status.current.value).toBeUndefined();
  plugin.commands.open('trajectory.play');
  expect(bridge.status.current.value).toMatchObject({ kind: 'warning' });
});
