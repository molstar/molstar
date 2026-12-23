/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { statusBridge } from '../status.js';
import { ExportFilesModel, ExportImageModel, saying } from '../views/export/export-model.js';
import { SettingsViewModel } from '../views/settings/settings-model.js';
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

it('each control whose run is refused says so once: the view leaves it to the status line (ui’s commands §4.10)', async () => {
  const posted: string[] = [];
  const say = (text: string) => {
    posted.push(text);
    bridge.status.post(text);
  };
  const post = bridge.status.post.bind(bridge.status);
  const lines: string[] = [];
  bridge.status.post = (...args: Parameters<typeof post>) => {
    lines.push(args[0]);
    return post(...args);
  };
  const ports = { save: () => {}, copyText: async () => {} };
  const image = new ExportImageModel(plugin, ports);
  const files = new ExportFilesModel(plugin, ports);
  const settings = new SettingsViewModel(plugin, {});
  // nothing is loaded and no view is attached: each is refused
  const controls: [string, () => Promise<string>][] = [
    ['Export › Download', () => image.download()],
    ['Export › Copy', () => image.copy()],
    ['Export › Models', () => files.exportModels()],
    ['Settings › Forget', () => settings.forget({ store: 'nope' } as never)],
  ];
  try {
    for (const [name, press] of controls) {
      lines.length = 0;
      await saying(say, press);
      expect(lines.length, `${name}: ${lines.join(' | ')}`).toBe(1);
      expect(posted, name).toEqual([]);
    }
  } finally {
    settings.dispose();
    image.dispose();
  }
});

it('a drag whose runs are refused or fail is said once, at once', async () => {
  const lines: string[] = [];
  const post = bridge.status.post.bind(bridge.status);
  bridge.status.post = (...args: Parameters<typeof post>) => {
    lines.push(args[0]);
    return post(...args);
  };
  const send = plugin.commands as unknown as { run(id: string, args: object, o: object): Promise<{ code?: string }> };
  const drags: [string, (frame: number) => object, string][] = [
    ['trajectory.play', () => ({}), 'blocked'],
    ['representation.show', (n) => ({ [`nope${n}`]: 1 }), 'invalid'],
    ['scene.set-visibility', () => ({ node: 'no-such-node', visible: false }), 'failed'],
  ];
  for (const [id, args, code] of drags) {
    lines.length = 0;
    for (let n = 0; n < 4; n++)
      expect((await send.run(id, args(n), { origin: 'person', gesture: `drag:${id}` })).code, id).toBe(code);
    expect(lines.length, `${id}: ${lines.join(' | ')}`).toBe(1);
  }
});

it('a person’s step of several runs, one refused, says why once (Selection’s Subtract)', async () => {
  const lines: string[] = [];
  const post = bridge.status.post.bind(bridge.status);
  bridge.status.post = (...args: Parameters<typeof post>) => {
    lines.push(args[0]);
    return post(...args);
  };
  type Grouped = {
    group(
      label: string,
      fn: (s: { run(id: string, a: object): Promise<unknown> }) => Promise<void>,
      h: undefined,
      o: object,
    ): Promise<{ ok: boolean }>;
  };
  const r = await (plugin.commands as unknown as Grouped).group(
    'Subtract',
    async (s) => void (await s.run('trajectory.play', {})),
    undefined,
    { origin: 'person' },
  );
  expect(r.ok).toBe(false);
  expect(lines).toHaveLength(1);
});
