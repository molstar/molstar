/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { codedError, type StructPlugin } from '@molstar/struct-plugin';
import { setPageReload } from '@molstar/ui/components/content/page-reload';
import { statusBridge } from '../status.js';
import { ExportFilesModel, ExportImageModel, saying } from '../views/export/export-model.js';
import { SettingsViewModel } from '../views/settings/settings-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';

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

it('a target whose part selects nothing makes the one line a warning, a view command’s too', async () => {
  await load1cbs(plugin);
  const posted = vi.spyOn(bridge.status, 'post');
  for (const [id, args, actions] of [
    ['representation.color', { target: 'A:5, 999', color: 'red' }, 1],
    ['focus.set', { target: 'A:5, 999' }, 0],
  ] as const) {
    posted.mockClear();
    await run(id, args, 'person');
    expect(posted, id).toHaveBeenCalledTimes(1);
    const line = bridge.status.current.value!;
    expect(line, id).toMatchObject({ kind: 'warning', text: expect.stringMatching(/; A:999 selects nothing$/) });
    expect(line.actions?.length ?? 0, id).toBe(actions);
  }
  posted.mockClear();
  await run('focus.set', { target: 'A:7' }, 'person');
  expect(posted).not.toHaveBeenCalled();
});

it('a pick the menu refuses on its own row is not said twice; a key’s is said', () => {
  plugin.commands.open('trajectory.play', { shows: true });
  expect(bridge.status.current.value).toBeUndefined();
  plugin.commands.open('trajectory.play');
  expect(bridge.status.current.value).toMatchObject({ kind: 'warning' });
});

it('a group a press made is said once, by its title with Undo, or as it failed; not each of its runs', async () => {
  await load1cbs(plugin);
  const lines: [string, string | undefined, number][] = [];
  const post = bridge.status.post.bind(bridge.status);
  bridge.status.post = (...[text, kind, o]: Parameters<typeof post>) => {
    lines.push([text, kind, o?.actions?.length ?? 0]);
    return post(text, kind, o);
  };
  const group = (runs: [string, object][]) =>
    plugin.commands.group(
      'Clear the view',
      async (g) => {
        for (const [id, args] of runs) await (g.run as (id: string, a: object) => Promise<unknown>)(id, args);
      },
      undefined,
      { origin: 'person' },
    );
  await group([
    ['representation.hide', { target: 'water' }],
    ['representation.hide', { target: 'ligand' }],
  ]);
  expect(lines.splice(0)).toEqual([['Clear the view', 'success', 1]]);
  const r = await group([['data.load-url', { url: 'ftp://a.example/x.cif' }]]);
  expect(lines).toEqual([[(r as { message: string }).message, 'error', 0]]);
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

it('a press that changed nothing says so, once and not in the Log; a mode says what a click does; the rest is seen', async () => {
  const line = () => bridge.status.current.value;
  const post = vi.spyOn(bridge.status, 'post');
  const logged = plugin.models.log.entries.value.length;
  for (const [args, text] of [
    [{ mode: 'interact' }, 'Already in interact mode'],
    [{ mode: 'select' }, 'Select mode: a click adds or removes'],
    [{}, 'Interact mode: a click focuses'],
  ] as const) {
    await run('selection.set-mode', args, 'person');
    expect(line()).toMatchObject({ kind: 'info', text });
  }
  expect(post).toHaveBeenCalledTimes(3);
  // the page's own code has the answer; nothing to clear by a click or Escape is nothing to say; a change is seen
  await run('selection.set-mode', { mode: 'interact' }, 'host');
  await run('focus.escape', {}, 'person');
  await (plugin.commands as any).run('selection.clear', {}, { origin: 'person', passing: true });
  expect(post).toHaveBeenCalledTimes(3);
  // the same command by a key or a button is answered
  await run('selection.clear', {}, 'person');
  expect(post).toHaveBeenCalledTimes(4);
  plugin.models.log.flush();
  expect(plugin.models.log.entries.value.length).toBe(logged);
});

it('a focus a person ended says so, with Restore, until something is focused; a script’s says nothing', async () => {
  await load1cbs(plugin);
  const line = () => bridge.status.current.value;
  for (const end of ['focus.clear', 'focus.escape', 'focus.leave']) {
    await run('focus.set', { target: 'ligand' }, 'person');
    await run(end, {}, 'person');
    expect(line(), end).toMatchObject({ text: 'Focus cleared', actions: [{ label: 'Restore' }] });
    line()!.actions![0].run!();
    await vi.waitFor(() => expect(plugin.models.focus.current.value).toBeDefined());
    expect(line(), end).toBeUndefined();
  }
  await run('focus.clear', {}, 'script');
  expect(line()).toBeUndefined();
});

it('code a deploy took away: the page’s Reload, no Retry there nor in the Log; perhaps: both; else Retry', async () => {
  // as a lazy chunk's failure is told (`lazyChunk`)
  let data: object | undefined;
  const lazy = () =>
    Promise.reject(codedError('struct.data.chunk-failed', 'It did not come', undefined, undefined, data));
  await plugin.extensions.mount({
    id: 'test',
    title: 'Test',
    commands: () => [{ id: 'test.lazy', title: 'Lazy', params: () => ({}), run: lazy }],
  } as never);
  const labels = () => bridge.status.current.value?.actions?.map((a) => (a as { label?: string }).label);
  const inLog = () => {
    plugin.models.log.flush();
    return plugin.models.log.entries.value.at(-1)!;
  };
  const release = setPageReload(() => {});
  for (const [isGone, offered, again] of [
    [true, ['Reload'], undefined],
    ['perhaps', ['Retry', 'Reload'], { label: 'Retry' }],
    [undefined, ['Retry'], { label: 'Retry' }],
  ] as const) {
    data = isGone && { isGone };
    await run('test.lazy', {}, 'person');
    expect(labels(), String(isGone)).toEqual(offered);
    expect(inLog()).toMatchObject({ code: 'struct.data.chunk-failed', ...(again ? { action: again } : {}) });
    if (!again) expect(inLog().action).toBeUndefined();
  }
  // a page that is another's to reload
  release();
  data = { isGone: true };
  await run('test.lazy', {}, 'person');
  expect(labels()).toBeUndefined();
});
