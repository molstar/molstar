/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin's storage port in a browser (viewer › Ports › Browser storage): one IndexedDB table of keys and JSON
// texts, a `BroadcastChannel` for the other tabs. The app's; a host opts in (`createStructPlugin`'s `storage`).

import type { StructStorage } from '@molstar/struct-plugin';
import { type StorageCode, StorageError } from '@molstar/struct-plugin/persistence/storage';

export interface BrowserStorageOptions {
  /** The database's name, and the channel's; `persistKey` tells apart what several apps of an origin keep in it. */
  readonly name?: string;
  /** How long the database may take to open before it counts as unavailable: the plugin's start waits for it. */
  readonly openTimeoutMs?: number;
}

const Table = 'values';

const failed = (code: StorageCode, message: string, e?: unknown) =>
  new StorageError(code, message, e === undefined ? undefined : String(e));

const failure = (e: unknown) =>
  (e as { name?: string } | null)?.name === 'QuotaExceededError'
    ? failed('struct.storage.full', 'The storage is full', e)
    : failed('struct.storage.unavailable', 'This browser does not keep data now', e);

/**
 * What a browser keeps between visits, for `createStructPlugin`'s `storage`. Opened at its first use; a browser that
 * keeps nothing (blocked, a private window of some) rejects, and the plugin's stores go on in memory.
 */
export function browserStorage(options: BrowserStorageOptions = {}): StructStorage {
  const name = options.name ?? 'molstar-struct';
  let opened: Promise<IDBDatabase> | undefined;
  let channel: BroadcastChannel | undefined;
  const watchers = new Set<{ prefix: string; fn: (key: string) => void }>();

  const open = () => {
    opened ??= new Promise<IDBDatabase>((resolve, reject) => {
      let late = false;
      const timer = setTimeout(() => {
        late = true;
        reject(new Error('The database did not open'));
      }, options.openTimeoutMs ?? 3000);
      const request = indexedDB.open(name, 1);
      request.onupgradeneeded = () => void request.result.createObjectStore(Table);
      request.onerror = () => {
        clearTimeout(timer);
        reject(request.error);
      };
      request.onsuccess = () => {
        clearTimeout(timer);
        const db = request.result;
        // another tab deletes or upgrades the database: this one lets go of it, and opens it again at its next use
        db.onversionchange = () => {
          db.close();
          opened = undefined;
        };
        db.onclose = () => (opened = undefined);
        if (late) db.close();
        else resolve(db);
      };
    });
    return opened;
  };

  /** `f`'s request in a transaction: its result once the transaction is written. */
  const run = async <T>(mode: IDBTransactionMode, f: (table: IDBObjectStore) => IDBRequest<T>): Promise<T> => {
    try {
      const db = await open();
      return await new Promise<T>((resolve, reject) => {
        const t = db.transaction(Table, mode);
        const request = f(t.objectStore(Table));
        t.oncomplete = () => resolve(request.result);
        t.onabort = t.onerror = () => reject(t.error ?? request.error);
        // asked for now: a page that goes away finishes a transaction told to commit
        if (mode === 'readwrite') t.commit?.();
      });
    } catch (e) {
      throw failure(e);
    }
  };

  const tell = (key: string) => {
    if (typeof BroadcastChannel === 'undefined') return;
    if (channel) return channel.postMessage(key);
    const once = new BroadcastChannel(name);
    once.postMessage(key);
    once.close();
  };

  return {
    async get<T>(key: string) {
      const text = await run<string | undefined>('readonly', (t) => t.get(key));
      return text === undefined ? undefined : (JSON.parse(text) as T);
    },
    async set(key, value) {
      const text = JSON.stringify(value) as string | undefined;
      // `undefined` has no JSON: keeping it is keeping nothing
      await run('readwrite', (t): IDBRequest => (text === undefined ? t.delete(key) : t.put(text, key)));
      tell(key);
    },
    async remove(key) {
      await run('readwrite', (t) => t.delete(key));
      tell(key);
    },
    async keys(prefix) {
      const keys = await run('readonly', (t) => t.getAllKeys());
      return (keys as string[]).filter((k) => k.startsWith(prefix)).sort();
    },
    watch(prefix, fn) {
      if (typeof BroadcastChannel === 'undefined') return () => {};
      const w = { prefix, fn };
      watchers.add(w);
      if (!channel) {
        channel = new BroadcastChannel(name);
        channel.onmessage = ({ data }) => {
          for (const { prefix, fn } of [...watchers]) if (String(data).startsWith(prefix)) fn(String(data));
        };
      }
      return () => {
        if (!watchers.delete(w) || watchers.size) return;
        channel?.close();
        channel = undefined;
      };
    },
    onLeave(fn) {
      // a page hidden on a phone may never be told that it goes
      const hidden = () => document.visibilityState === 'hidden' && fn();
      addEventListener('pagehide', fn);
      document.addEventListener('visibilitychange', hidden);
      return () => {
        removeEventListener('pagehide', fn);
        document.removeEventListener('visibilitychange', hidden);
      };
    },
  };
}
