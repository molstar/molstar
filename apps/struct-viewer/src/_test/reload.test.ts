// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Blob as NodeBlob } from 'node:buffer';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { manualClock, recordingAssets } from '@molstar/struct-plugin/testing';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { pageReload } from '@molstar/ui/components/content/page-reload';
import { composeApp } from '../compose.js';
import { type ReloadPage, sessionCode, type TabStorage } from '../reload.js';

// Reload in the app (viewer › The app › Reload): the scene kept over it, or asked about first.

function tab(): TabStorage & { readonly kept: Map<string, string> } {
  const kept = new Map<string, string>();
  return {
    kept,
    getItem: (k) => kept.get(k) ?? null,
    setItem: (k, v) => void kept.set(k, v),
    removeItem: (k) => void kept.delete(k),
  };
}

const Examples = resolve(import.meta.dirname, '../../../../data/examples');
const Host = 'https://files.example.org';
const Entry = `?${new URLSearchParams({ 'structure-url': 'https://files.example.org/1cbs_full.bcif', 'structure-url-is-binary': '1' })}`;

type App = Awaited<ReturnType<typeof composeApp>>;
const open: App[] = [];
let isSlow = false;
let isDown = false;
/** The page's side: its storage, its address, its reload. */
const pageOf = (over: Partial<ReloadPage> = {}) => ({
  address: () => 'https://app.example/',
  reload: vi.fn(),
  ...over,
});
const app = async (page: ReloadPage, search = '') => {
  const el = document.createElement('div');
  document.body.append(el);
  const a = await composeApp(el, search, {
    ports: {
      assets: recordingAssets(
        () => {
          if (isDown) throw new Error('The host is down');
          return readFileSync(resolve(Examples, '1cbs_full.bcif'));
        },
        () => (isSlow ? new Promise(() => {}) : Promise.resolve()),
      ),
      clock: manualClock(),
    },
    canvasHost: () => standInCanvasHost().host,
    page,
  });
  open.push(a);
  await a.loaded;
  // (fetched once the page is idle)
  await vi.waitFor(() => expect(sessionCode.value).toBeDefined(), 5000);
  return a;
};
const close = async (a: App) => {
  open.splice(open.indexOf(a), 1);
  await a.viewer.dispose();
  await a.plugin.dispose();
};
const names = (a: App) => a.plugin.models.scene.roots.value.map((r) => r.label);
const line = (a: App) => a.viewer.status.current.value;
const press = (a: App, label: string) =>
  line(a)!.actions!.find((x) => (x as { label?: string }).label === label)!.run!();

afterEach(async () => {
  isSlow = false;
  isDown = false;
  for (const a of [...open]) await close(a);
  document.body.replaceChildren();
});

const loadUrl = (a: App, url: string) =>
  a.plugin.commands.run('data.load-url', { url, format: 'mmcif' }, { origin: 'person' });
const loadFile = (a: App) =>
  a.plugin.commands.run('data.load-files', {
    files: [{ name: 'mine.cif', bytes: new Uint8Array(readFileSync(resolve(Examples, '1cbs_updated.cif'))) }],
  } as never);

describe('Reload', () => {
  it('keeps the scene over the one reload, in place of what the address loads', async () => {
    const storage = tab();
    const page = pageOf({ storage });
    const a = await app(page, Entry);
    expect(names(a)).toHaveLength(1);
    await a.plugin.commands.run('representation.color', { target: 'ligand', color: 'red' }, { origin: 'person' });
    const before = names(a);
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(1));
    expect(storage.kept.size).toBe(1);
    await close(a);
    const b = await app(page, Entry);
    expect(names(b)).toEqual(before);
    // once: the next visit starts as its address says
    expect(storage.kept.size).toBe(0);
  });

  it('leaves the scene only as the page reloads: not while it asks, nor where the storage refuses it', async () => {
    const storage = tab();
    const page = pageOf({ storage });
    const a = await app(page, Entry);
    await loadFile(a);
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(line(a)?.detail).toBe('Does not come back: mine.cif'));
    expect(storage.kept.size).toBe(0);
    press(a, 'Reload');
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(1));
    expect(storage.kept.size).toBe(1);
    // too large for the tab: the one of an earlier reload goes too
    await a.plugin.commands.run('session.clear', { confirm: true });
    await loadUrl(a, `${Host}/1cbs_full.bcif`);
    storage.setItem = () => {
      throw new Error('QuotaExceededError');
    };
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(line(a)?.detail).toBe('The browser does not keep it'));
    expect(storage.kept.size).toBe(0);
    expect(page.reload).toHaveBeenCalledTimes(1);
  });

  it('opens it after a reload of the same address, whatever the clock says; one not used goes, and the line says so', async () => {
    const storage = tab();
    const page = pageOf({ storage, isReload: () => true });
    const a = await app(page, Entry);
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(1));
    await close(a);
    const [[key, text]] = [...storage.kept];
    const record = JSON.parse(text);
    const start = async (kept: string, over: Partial<ReloadPage> = {}, search = '') => {
      storage.kept.set(key, kept);
      const b = await app({ ...page, ...over }, search);
      const out = [names(b).length, storage.kept.size, line(b)?.text, line(b)?.detail];
      await close(b);
      return out;
    };
    const at = (ms: number) => JSON.stringify({ ...record, time: Date.now() + ms });
    // a slow start, a clock set back
    expect((await start(at(-90_000))).slice(0, 2)).toEqual([1, 0]);
    expect((await start(at(3_600_000))).slice(0, 2)).toEqual([1, 0]);
    const said = 'The scene before the reload did not open';
    expect(await start(at(-3_600_000))).toEqual([0, 0, said, 'It is too old']);
    expect(await start(at(0), { isReload: () => false })).toEqual([0, 0, said, 'The page was opened anew']);
    expect(await start('{"scene')).toEqual([0, 0, said, 'It cannot be read']);
    const newer = JSON.stringify({ kind: 'session', params: { version: '99.0.0' } });
    const other = await start(JSON.stringify({ ...record, scene: newer }), {}, Entry);
    // (the address's loads come, and do not take the word away)
    expect(other).toEqual([1, 0, said, expect.stringContaining('99.0.0')]);
    // another address asked for something else: no word
    expect((await start(at(0), { address: () => 'https://app.example/?x' })).slice(0, 3)).toEqual([0, 0, undefined]);
  });

  it('asks where a part was read from the private network, and never reads it from the record', async () => {
    const storage = tab();
    const page = pageOf({ storage });
    const a = await app(page, Entry);
    expect(await loadUrl(a, 'https://localhost:9443/own.bcif')).toMatchObject({ ok: true });
    expect(names(a)).toHaveLength(2);
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(line(a)?.detail).toBe('Does not come back: own.bcif'));
    expect(line(a)!.actions!.map((x) => (x as { label?: string }).label)).toEqual(['Save session', 'Reload']);
    expect(page.reload).not.toHaveBeenCalled();
    press(a, 'Reload');
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(1));
    await close(a);
    const b = await app(page, Entry);
    // the rest is there; what it asked about is no failure to try again
    expect(names(b)).toHaveLength(1);
    expect(line(b)?.text ?? '').not.toMatch(/did not come back/);
  });

  it('keeps it until it is open: a host that is down leaves a Retry, and the next reload has it', async () => {
    const storage = tab();
    const page = pageOf({ storage });
    const a = await app(page, Entry);
    const before = names(a);
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(1));
    await close(a);
    isDown = true;
    const b = await app(page, Entry);
    expect(names(b)).toHaveLength(0);
    expect(line(b)?.text).toBe('The scene did not come back');
    expect(storage.kept.size).toBe(1);
    storage.kept.clear();
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(2));
    expect(storage.kept.size).toBe(1);
    isDown = false;
    press(b, 'Retry');
    await vi.waitFor(() => expect(names(b)).toEqual(before));
    await vi.waitFor(() => expect(storage.kept.size).toBe(0));
  });

  it('a host that is down for good: another scene made drops it', async () => {
    const storage = tab();
    const page = pageOf({ storage });
    const a = await app(page, Entry);
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(1));
    await close(a);
    isDown = true;
    const b = await app(page, Entry);
    expect(storage.kept.size).toBe(1);
    await loadFile(b);
    await vi.waitFor(() => expect(storage.kept.size).toBe(0));
  });

  it('asks where a part of it cannot be kept, with Save session; nothing loaded: at once', async () => {
    const save = vi.fn();
    const page = pageOf({ storage: tab(), save });
    const a = await app(page);
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(1));
    expect(await loadFile(a)).toMatchObject({ ok: true });
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(line(a)?.text).toBe('A reload loses a part of it'));
    expect(page.reload).toHaveBeenCalledTimes(1);
    // (jsdom's has no stream, which the archive is written with)
    vi.stubGlobal('Blob', NodeBlob);
    press(a, 'Save session');
    await vi.waitFor(() => expect(save).toHaveBeenCalledTimes(1), 5000);
    await vi.waitFor(() => expect(line(a)?.text).toMatch(/Open it after the reload\.$/));
    press(a, 'Reload');
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(2));
  });

  it('asks at once where the code that saves the scene is not in yet', async () => {
    const page = pageOf({ storage: tab() });
    const a = await app(page, Entry);
    sessionCode.reset();
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(line(a)?.detail).toBe('What keeps it is not loaded'));
    expect(page.reload).not.toHaveBeenCalled();
  });

  it('asks where the tab keeps nothing; an embedded viewer offers none', async () => {
    const page = pageOf();
    const a = await app(page, Entry);
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(line(a)?.text).toMatch(/^A reload loses the scene/));
    expect(page.reload).not.toHaveBeenCalled();
    press(a, 'Reload');
    await vi.waitFor(() => expect(page.reload).toHaveBeenCalledTimes(1));
    await close(a);
    // a load at work is part of the scene, and may never end
    const slow = pageOf({ storage: tab(), waitMs: 50 });
    const b = await app(slow, Entry);
    isSlow = true;
    void b.plugin.commands.run('data.load-url', { url: `${Host}/slow.bcif`, format: 'mmcif' });
    await vi.waitFor(() => expect(b.plugin.models.loads.state.value).toHaveLength(1));
    pageReload('Reload')!.run!();
    await vi.waitFor(() => expect(line(b)?.detail).toBe('It is still at work'));
    expect(slow.reload).not.toHaveBeenCalled();
    await close(b);
    await app(page, '?embedded=1');
    expect(pageReload('Reload')).toBeUndefined();
  });
});
