/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The storage port (`_spec/commands.md`, Ports › Storage) and its in-memory implementation: the plugin's default (it
// keeps nothing between visits), Node's, and the tests' fake with injectable failures and a shared area that stands
// for two tabs of one browser. The browser's implementation is the viewer's (`browserStorage()`).

import { utf8ByteCount } from '@molstar/core/util/utf8';

export type StorageCode = 'struct.storage.unavailable' | 'struct.storage.full';

/** `options.storage`. */
export interface StructStorage {
  get<T>(key: string): Promise<T | undefined>;
  /** Rejects with a `StorageError` (`struct.storage.full`, `struct.storage.unavailable`). */
  set<T>(key: string, value: T): Promise<void>;
  remove(key: string): Promise<void>;
  keys(prefix: string): Promise<string[]>;
  estimate?(prefix: string): Promise<{ bytes: number }>;
  /** Small values needed before the first paint (the theme). */
  readSync?<T>(key: string): T | undefined;
  /**
   * Another tab (or another writer) changed a key under `prefix`: the stores re-read it (`config.persist.crossTab`).
   * Optional: a storage without it is one tab's.
   */
  watch?(prefix: string, onChange: (key: string) => void): () => void;
  /** The page may be about to go (hidden, closed, reloaded): the stores write at once what waits for its debounce. */
  onLeave?(fn: () => void): () => void;
  /** False: nothing outlives the visit (memory). A browser's or a host's store keeps (absent: true). */
  readonly keepsBetweenVisits?: boolean;
}

/** A coded storage failure: what a command whose purpose is to store fails with. */
export class StorageError extends Error {
  readonly name = 'StorageError';
  constructor(
    readonly code: StorageCode,
    message: string,
    /** What is taken and the budget, for the host. */
    readonly detail?: string,
  ) {
    super(message);
  }
}

export function isStorageError(e: unknown): e is StorageError {
  return e instanceof StorageError || (e as { name?: string } | undefined)?.name === 'StorageError';
}

/** The values of one browser, shared by the storages of its tabs: each value kept as its JSON text. */
export class MemoryStorageArea {
  readonly values = new Map<string, string>();
  private readonly watchers = new Set<{ prefix: string; owner: object; fn: (key: string) => void }>();

  /** Tells every other storage of the area that `key` changed. */
  changed(key: string, by: object) {
    for (const w of [...this.watchers]) if (w.owner !== by && key.startsWith(w.prefix)) w.fn(key);
  }

  watch(prefix: string, owner: object, fn: (key: string) => void): () => void {
    const w = { prefix, owner, fn };
    this.watchers.add(w);
    return () => this.watchers.delete(w);
  }

  bytes(prefix: string): number {
    let n = 0;
    for (const [k, v] of this.values) if (k.startsWith(prefix)) n += utf8ByteCount(v);
    return n;
  }
}

type Op = 'get' | 'set' | 'remove' | 'keys';

export interface MemoryStorageOptions {
  /** The area it shares with other tabs; a new one by default. */
  area?: MemoryStorageArea;
  /** All the area may hold, in bytes of JSON: a `set` past it rejects `struct.storage.full`. */
  quotaBytes?: number;
}

/** The in-memory storage; `fail` makes an operation reject (a blocked, throwing or full browser store). */
export interface MemoryStorage extends StructStorage {
  readonly area: MemoryStorageArea;
  /** Operations that reject, with the code or error each rejects with. */
  readonly fail: Partial<Record<Op, StorageCode | Error>>;
}

/** Storage in memory: the plugin's default, Node's, and the tests' fake store. Values are copied in and out. */
export function memoryStorage(options: MemoryStorageOptions = {}): MemoryStorage {
  const area = options.area ?? new MemoryStorageArea();
  const fail: MemoryStorage['fail'] = {};
  const self = {} as MemoryStorage;
  const check = (op: Op) => {
    const f = fail[op];
    if (f === undefined) return;
    throw typeof f === 'string' ? new StorageError(f, `The storage refused to ${op}`) : f;
  };
  return Object.assign(self, {
    area,
    fail,
    keepsBetweenVisits: false,
    async get<T>(key: string) {
      check('get');
      const v = area.values.get(key);
      return v === undefined ? undefined : (JSON.parse(v) as T);
    },
    async set<T>(key: string, value: T) {
      check('set');
      // `undefined` has no JSON: keeping it is keeping nothing
      if (value === undefined) {
        if (area.values.delete(key)) area.changed(key, self);
        return;
      }
      const text = JSON.stringify(value);
      if (options.quotaBytes !== undefined) {
        const old = area.values.get(key);
        const total = area.bytes('') - (old ? utf8ByteCount(old) : 0) + utf8ByteCount(text);
        if (total > options.quotaBytes)
          throw new StorageError(
            'struct.storage.full',
            'The storage is full',
            `${total} of ${options.quotaBytes} bytes`,
          );
      }
      area.values.set(key, text);
      area.changed(key, self);
    },
    async remove(key: string) {
      check('remove');
      if (area.values.delete(key)) area.changed(key, self);
    },
    async keys(prefix: string) {
      check('keys');
      return [...area.values.keys()].filter((k) => k.startsWith(prefix)).sort();
    },
    async estimate(prefix: string) {
      check('keys');
      return { bytes: area.bytes(prefix) };
    },
    readSync<T>(key: string) {
      const v = area.values.get(key);
      return v === undefined ? undefined : (JSON.parse(v) as T);
    },
    watch(prefix: string, onChange: (key: string) => void) {
      return area.watch(prefix, self, onChange);
    },
  });
}
