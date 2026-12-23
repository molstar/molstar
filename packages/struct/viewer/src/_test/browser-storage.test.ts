// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createStructPlugin, MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { browserStorage, domPorts } from '../index.js';

// The browser's storage (viewer › Ports › Browser storage) over a stand-in database (jsdom has none): what the port
// asks of IndexedDB, its failures; the plugin's settings across two visits.

/** The part of IndexedDB the storage uses: one table a database, each request answered in a later task. */
function fakeIndexedDB(fail: { open?: 'error' | 'never'; write?: string } = {}) {
  const dbs = new Map<string, Map<string, unknown>>();
  const opened: { onversionchange?: () => void; closed: boolean }[] = [];
  const later = (f: () => void) => void setTimeout(f);
  const open = (name: string) => {
    const request: any = {};
    if (fail.open === 'never') return request;
    later(() => {
      if (fail.open) {
        request.error = new Error('blocked');
        return request.onerror();
      }
      const db: any = { closed: false, close: () => (db.closed = true) };
      db.createObjectStore = () => dbs.set(name, new Map());
      db.transaction = (_: string, mode: string) => {
        if (db.closed) throw new Error('closed');
        const t: any = {};
        const table = dbs.get(name)!;
        const answer = (f: () => unknown) => {
          const r: any = {};
          later(() => {
            if (mode === 'readwrite' && fail.write) {
              t.error = Object.assign(new Error('refused'), { name: fail.write });
              return t.onabort();
            }
            r.result = f();
            t.oncomplete();
          });
          return r;
        };
        t.objectStore = () => ({
          get: (k: string) => answer(() => table.get(k)),
          put: (v: unknown, k: string) => answer(() => table.set(k, v) && k),
          delete: (k: string) => answer(() => void table.delete(k)),
          getAllKeys: () => answer(() => [...table.keys()]),
        });
        return t;
      };
      opened.push(db);
      request.result = db;
      if (!dbs.has(name)) request.onupgradeneeded();
      request.onsuccess();
    });
    return request;
  };
  return { open, dbs, opened };
}

/** The tabs' channels: a message reaches every other channel of its name. */
class FakeChannel {
  static all = new Set<FakeChannel>();
  onmessage?: (e: { data: unknown }) => void;
  constructor(readonly name: string) {
    FakeChannel.all.add(this);
  }
  postMessage(data: unknown) {
    for (const c of FakeChannel.all) if (c !== this && c.name === this.name) c.onmessage?.({ data });
  }
  close() {
    FakeChannel.all.delete(this);
  }
}

describe('browserStorage', () => {
  let db: ReturnType<typeof fakeIndexedDB>;
  const use = (fail?: Parameters<typeof fakeIndexedDB>[0]) => {
    db = fakeIndexedDB(fail);
    vi.stubGlobal('indexedDB', db);
  };
  beforeEach(() => {
    vi.stubGlobal('BroadcastChannel', FakeChannel);
    use();
  });
  afterEach(() => FakeChannel.all.clear());

  it('keeps values as data, lists keys by prefix, removes; another storage of the browser reads them', async () => {
    const s = browserStorage();
    expect(await s.get('a/x')).toBeUndefined();
    await s.set('a/x', { n: [1, 2], none: undefined });
    await s.set('a/b', 1);
    await s.set('b/x', 2);
    expect(await s.keys('a/')).toEqual(['a/b', 'a/x']);
    expect(await browserStorage().get('a/x')).toEqual({ n: [1, 2] });
    await s.remove('a/b');
    await s.set('b/x', undefined);
    expect(await s.keys('')).toEqual(['a/x']);
    expect(await browserStorage({ name: 'other' }).keys('')).toEqual([]);
  });

  it('opens nothing before its first use, one connection for all, and again once another tab made it let go', async () => {
    const s = browserStorage();
    expect(db.opened).toHaveLength(0);
    await Promise.all([s.set('k', 1), s.keys('')]);
    expect(db.opened).toHaveLength(1);
    db.opened[0].onversionchange!();
    expect(await s.get('k')).toBe(1);
    expect(db.opened).toHaveLength(2);
  });

  it('tells the other tabs of a write under their prefix, never itself; no channel stays after the last watch', async () => {
    const [a, b] = [browserStorage(), browserStorage()];
    const [atA, atB] = [vi.fn(), vi.fn()];
    const stops = [a.watch!('app/', atA), b.watch!('app/', atB)];
    await a.set('app/settings', 1);
    await a.set('other/settings', 1);
    expect(atB.mock.calls).toEqual([['app/settings']]);
    expect(atA).not.toHaveBeenCalled();
    for (const stop of stops) stop();
    await a.remove('app/settings');
    expect(atB).toHaveBeenCalledTimes(1);
    expect(FakeChannel.all.size).toBe(0);
  });

  it('a full, a blocked and a hanging database reject with their codes', async () => {
    use({ write: 'QuotaExceededError' });
    await expect(browserStorage().set('k', 1)).rejects.toMatchObject({ code: 'struct.storage.full' });
    use({ open: 'error' });
    await expect(browserStorage().get('k')).rejects.toMatchObject({ code: 'struct.storage.unavailable' });
    use({ open: 'never' });
    await expect(browserStorage({ openTimeoutMs: 5 }).get('k')).rejects.toMatchObject({
      code: 'struct.storage.unavailable',
    });
    vi.stubGlobal('indexedDB', undefined);
    await expect(browserStorage().get('k')).rejects.toMatchObject({ code: 'struct.storage.unavailable' });
  });

  it('a setting is there at the next visit, the one changed just before the page went too', async () => {
    const visit = () =>
      createStructPlugin(MinimalStructPluginSpec(), {
        ...domPorts(),
        assets: fixtureAssets(),
        clock: manualClock(),
        storage: browserStorage(),
        persistKey: 'visits',
      });
    const a = await visit();
    expect(a.models.settings.keeps).toBe(true);
    await a.commands.run('settings.set', { area: 'device', values: { backend: 'webgl2' } });
    expect([...db.dbs.get('molstar-struct')!.keys()]).toEqual([]);
    dispatchEvent(new Event('pagehide'));
    await vi.waitFor(() => expect([...db.dbs.get('molstar-struct')!.keys()]).toEqual(['visits/settings/v1']));
    await a.dispose();
    const b = await visit();
    expect(b.models.settings.get('device')).toMatchObject({ backend: 'webgl2' });
    await b.dispose();
  });
});
