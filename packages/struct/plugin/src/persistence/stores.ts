/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stores (`_spec/security.md`, Persistence › Stores, Failures, Privacy): what the plugin keeps through the storage
// port, under `<persistKey>/<store>/v<version>[/<id>]`, each value with its version and time, each store within its
// budget. Preferences (settings, keymap, layout) never fail a command: a storage that throws turns the stores to
// memory for the rest of the visit, said once. Only a write whose purpose is to store (a session, a preset) fails,
// with `struct.storage.unavailable` or `struct.storage.full`. Every write and `clear` go through one queue, so a
// clear never leaves a save half-written (EC-293).

import { utf8ByteCount } from '@molstar/core/util/utf8';
import { redactText } from '../security/text.js';
import { isStorageError, memoryStorage, StorageError, type StructStorage } from './storage.js';

export type StoreName = 'settings' | 'keymap' | 'layout' | 'presets' | 'sessions' | 'restore';

/** The stores of preferences: one value each, debounced, never failing a command. */
export const PreferenceStores = ['settings', 'keymap', 'layout'] as const;
export type PreferenceStore = (typeof PreferenceStores)[number];

/** The stores of things the person keeps: items by id under an index. */
export const ItemStores = ['presets', 'sessions'] as const;
export type ItemStore = (typeof ItemStores)[number];

export const StoreNames: readonly StoreName[] = [...PreferenceStores, ...ItemStores, 'restore'];

/**
 * `config.persist.keep`: what is kept between visits, a switch a kind; only what is the same for any structure by
 * default. What is not kept works for the visit. The keys are `settings`' (the behaviors' area).
 */
export interface PersistKeep {
  /** The settings areas' changes: every area's, none, or these areas' (`['device']`; `plugin.models.settings.ids`). */
  readonly settings: boolean | readonly string[];
  /** The `layout` area: docks, sizes, the theme, what a panel shows. */
  readonly layout: boolean;
  /** Looks saved by `preset.save-current`. */
  readonly presets: boolean;
  /** Sessions saved to the browser. */
  readonly sessions: boolean;
  /** The scene after each step (`core.behavior.keep-light`, there only with it). */
  readonly restore: boolean;
}

/** `config.persist`. */
export interface PersistConfig {
  readonly keep: PersistKeep;
  readonly sessions: { readonly max: number; readonly maxBytes: number };
  /** `reread`: last write wins per key, the other tab re-reads; `off`: each tab keeps its own until reload. */
  readonly crossTab: 'reread' | 'off';
  /** The light restore (`keep.restore`), at most `maxBytes`. */
  readonly restore: { readonly maxBytes: number };
  readonly settings: { readonly maxBytes: number };
  readonly keymap: { readonly maxBytes: number };
  readonly layout: { readonly maxBytes: number };
  readonly presets: { readonly max: number; readonly maxBytes: number };
  readonly debounceMs: number;
}

const KB = 1024;
const MB = 1024 * KB;

export const DefaultPersistConfig: PersistConfig = {
  keep: { settings: true, layout: true, presets: false, sessions: false, restore: false },
  sessions: { max: 20, maxBytes: 500 * MB },
  crossTab: 'reread',
  restore: { maxBytes: 10 * MB },
  settings: { maxBytes: 64 * KB },
  keymap: { maxBytes: 16 * KB },
  layout: { maxBytes: 16 * KB },
  presets: { max: 100, maxBytes: 2 * MB },
  debounceMs: 500,
};

/** `config.persist` as the plugin configuration's area (plugin › Configuration). */
export interface PersistenceConfig {
  persist: PersistConfig;
}

export function PersistenceConfigDefaults(): PersistenceConfig {
  return { persist: structuredClone(DefaultPersistConfig) };
}

/** Each store's current version: a reader migrates a known older one and drops a newer or unknown one. */
export const StoreVersions: Readonly<Record<StoreName, number>> = {
  settings: 1,
  keymap: 1,
  layout: 1,
  presets: 1,
  sessions: 1,
  restore: 1,
};

/** A stored value: its version and when it was written. */
interface Envelope<T = unknown> {
  readonly version: number;
  readonly time: number;
  readonly value: T;
}

/** An item store's index: each item's size and time, so listing never reads the items. */
type ItemIndex = Record<string, { bytes: number; time: number }>;

/** A row of `storage.list`. */
export interface StoredRow {
  readonly store: StoreName;
  readonly id?: string;
  readonly bytes: number;
  readonly time: number;
}

/** What the stores report to the log (`struct.storage.*`). */
export interface StorageIssue {
  readonly code: `struct.storage.${string}`;
  readonly severity: 'info' | 'warning' | 'error';
  readonly message: string;
  readonly hint?: string;
}

/** `migrations[store][from]`: a value of version `from` as version `from + 1`. */
export type StoreMigrations = Partial<Record<StoreName, Readonly<Record<number, (value: unknown) => unknown>>>>;

export interface StructStoresOptions {
  /** `options.storage`; none: memory for the run (the plugin keeps nothing between visits). */
  storage?: StructStorage;
  /** `options.persistKey`: namespaces every key; one plugin per key on a page. */
  persistKey?: string;
  config?: PersistConfig;
  report?: (issue: StorageIssue) => void;
  now?: () => number;
  /** A timer for the debounce; the host's `setTimeout` by default. */
  schedule?: (fn: () => void, ms: number) => () => void;
  versions?: Readonly<Record<StoreName, number>>;
  migrations?: StoreMigrations;
}

/** The persist keys of the plugins alive on this page: two plugins with one key would overwrite each other. */
const Claimed = new Set<string>();

const sizeOf = (v: unknown) => utf8ByteCount(JSON.stringify(v) ?? '');

const defaultSchedule = (fn: () => void, ms: number) => {
  const t = setTimeout(fn, ms);
  return () => clearTimeout(t);
};

const preferenceBudget = (c: PersistConfig, s: PreferenceStore) => c[s].maxBytes;

/** The stores over the storage port. */
export class StructStores {
  readonly config: PersistConfig;
  /** A storage that keeps was passed: what is written outlives the visit (memory storage keeps nothing). */
  readonly keeps: boolean;
  private storage: StructStorage;
  /** What `config.persist.keep` leaves out, for the visit. */
  private readonly visit = memoryStorage();
  private readonly prefix: string;
  private readonly versions: Readonly<Record<StoreName, number>>;
  private readonly report: (issue: StorageIssue) => void;
  private readonly now: () => number;
  private readonly schedule: (fn: () => void, ms: number) => () => void;
  private readonly migrations: StoreMigrations;
  private queue: Promise<unknown> = Promise.resolve();
  private readonly pending = new Map<PreferenceStore, { value: unknown; cancel: () => void }>();
  /** Preferences past their debounce, their turn in the queue not come: the last value of each. */
  private readonly unwritten = new Map<PreferenceStore, unknown>();
  private readonly listeners = new Set<(store: StoreName, id?: string) => void>();
  private unwatch: (() => void) | undefined;
  private stopLeave: (() => void) | undefined;
  private inMemory = false;
  private disposed = false;
  private readonly persistKey: string | undefined;
  private readonly said = new Set<string>();

  constructor(options: StructStoresOptions = {}) {
    this.config = options.config ?? DefaultPersistConfig;
    this.keeps = options.storage !== undefined && options.storage.keepsBetweenVisits !== false;
    this.storage = options.storage ?? memoryStorage();
    this.versions = options.versions ?? StoreVersions;
    this.report = options.report ?? (() => {});
    this.now = options.now ?? Date.now;
    this.schedule = options.schedule ?? defaultSchedule;
    this.migrations = options.migrations ?? {};
    this.persistKey = options.persistKey;
    this.prefix = this.persistKey === undefined ? '' : `${this.persistKey}/`;
  }

  /**
   * Takes the persist key (one plugin per key on a page) and watches another tab's writes: at creation's wiring
   * (`init`), so a creation that fails before it holds nothing, and one that fails after it releases it on disposal.
   */
  claim(): void {
    if (this.claimed || this.disposed) return;
    const key = this.persistKey;
    if (key !== undefined) {
      if (Claimed.has(key))
        throw new StorageError(
          'struct.storage.unavailable',
          `Another plugin on this page keeps its data under "${key}"`,
          'one plugin per persistKey',
        );
      Claimed.add(key);
    }
    this.claimed = true;
    if (this.config.crossTab === 'reread' && this.storage.watch && !this.inMemory)
      this.unwatch = this.storage.watch(this.prefix, (k) => this.external(k));
    this.stopLeave = this.storage.onLeave?.(() => this.leave());
  }

  private claimed = false;

  /** Whether the stores fell back to memory for the rest of the visit (the storage threw). */
  get memoryOnly(): boolean {
    return this.inMemory;
  }

  /** `<persistKey>/<store>/v<version>[/<id>]`. */
  key(store: StoreName, id?: string, version = this.versions[store]): string {
    return `${this.prefix}${store}/v${version}${id === undefined ? '' : `/${id}`}`;
  }

  /** Another tab changed a store: `fn` re-reads it (`config.persist.crossTab`). */
  onExternalChange(fn: (store: StoreName, id?: string) => void): () => void {
    this.listeners.add(fn);
    return () => this.listeners.delete(fn);
  }

  /** Whether what is written to the store outlives the visit: a storage that keeps, and `config.persist.keep`. */
  keepsStore(store: StoreName): boolean {
    return this.keeps && this.isOn(store);
  }

  /** Whether anything written outlives the visit. */
  get keepsAny(): boolean {
    return StoreNames.some((s) => this.keepsStore(s));
  }

  /** Whether an area of a preference store is kept (`keep.settings` may name areas). */
  isAreaKept(store: PreferenceStore, area: string): boolean {
    const { settings } = this.config.keep;
    return this.isOn(store) && (store === 'layout' || typeof settings === 'boolean' || settings.includes(area));
  }

  /** `config.persist.keep` for a store (`keymap` is the settings'). */
  private isOn(store: StoreName): boolean {
    const { keep } = this.config;
    if (store !== 'settings' && store !== 'keymap') return keep[store];
    return typeof keep.settings === 'boolean' ? keep.settings : keep.settings.length > 0;
  }

  /** Where a store's values are: the storage, or the visit's memory. */
  private at(store: StoreName): StructStorage {
    return this.isOn(store) ? this.storage : this.visit;
  }

  // ---- reading ----

  /** A preference store's value, or the restore; undefined when none is kept (or it was dropped). */
  async read<T>(store: PreferenceStore | 'restore'): Promise<T | undefined> {
    const pending = store !== 'restore' ? this.pending.get(store) : undefined;
    if (pending) return pending.value as T;
    if (store !== 'restore' && this.unwritten.has(store)) return this.unwritten.get(store) as T;
    return this.readKey<T>(store);
  }

  /** One kept item (a saved session, a preset): an older version's migrates, a newer one's is dropped. */
  async readItem<T>(store: ItemStore, id: string): Promise<T | undefined> {
    const current = this.versions[store];
    const from = this.at(store);
    const e = await this.envelope(this.key(store, id), from);
    if (e) return e.version === current ? (e.value as T) : (this.migrate(store, e.version, e.value) as T | undefined);
    for (const v of (await this.itemVersions(store, id, from)).sort((a, b) => b - a)) {
      if (v > current) continue;
      const old = await this.envelope(this.key(store, id, v), from);
      if (old) return this.migrate(store, v, old.value) as T | undefined;
    }
    return undefined;
  }

  /**
   * The items kept in a store, by id, found by their keys (another tab's items included, never orphaned by an index
   * one tab wrote last); sizes and times from the index, else from the item. An older version's item is listed when
   * it migrates; a newer one's is not this viewer's.
   */
  items(store: ItemStore): Promise<ItemIndex> {
    return this.itemsIn(store, this.at(store));
  }

  private async itemsIn(store: ItemStore, from: StructStorage): Promise<ItemIndex> {
    const current = this.versions[store];
    const index = ((await this.envelope(this.key(store), from))?.value ?? {}) as ItemIndex;
    const found = new Map<string, number>();
    for (const k of await this.safely(() => from.keys(`${this.prefix}${store}/v`), [] as string[])) {
      const m = /^v(\d+)\/(.+)$/s.exec(k.slice(this.prefix.length + store.length + 1));
      if (!m) continue;
      const v = Number(m[1]);
      if (v > current || (v < current && !this.migrates(store, v))) continue;
      const seen = found.get(m[2]);
      if (seen === undefined || v > seen) found.set(m[2], v);
    }
    const out: ItemIndex = {};
    for (const [id, v] of found) {
      const meta = v === current ? index[id] : undefined;
      if (meta) out[id] = meta;
      else {
        const e = await this.envelope(this.key(store, id, v), from);
        if (e) out[id] = { bytes: sizeOf(e.value), time: e.time };
      }
    }
    return out;
  }

  /**
   * What is kept: every store and item with its size and time (`storage.list`); what an earlier composition kept is
   * listed though this one does not keep it (it can be forgotten), what is the visit's only is not.
   */
  async list(): Promise<StoredRow[]> {
    await this.flush();
    const rows: StoredRow[] = [];
    for (const store of [...PreferenceStores, 'restore'] as const) {
      const e = await this.envelope(this.key(store), this.storage);
      if (e) rows.push({ store, bytes: sizeOf(e), time: e.time });
    }
    for (const store of ItemStores)
      for (const [id, { bytes, time }] of Object.entries(await this.itemsIn(store, this.storage)))
        rows.push({ store, id, bytes, time });
    return rows;
  }

  // ---- writing ----

  /**
   * A preference, debounced (`config.persist.debounceMs`): never fails the command that changed it. Past its budget it
   * is not kept, with one warning (a preference that large is a bug). After `dispose`, nothing: what was pending is
   * written by it, and a write later would land after the key is free (another plugin's, made again under it).
   */
  writePreference(store: PreferenceStore, value: unknown): void {
    if (this.disposed || !this.isOn(store)) return;
    this.pending.get(store)?.cancel();
    const cancel = this.schedule(() => {
      this.pending.delete(store);
      void this.putPreference(store, value);
    }, this.config.debounceMs);
    this.pending.set(store, { value, cancel });
  }

  /** The debounced writes now; resolves when every queued write is done. */
  async flush(): Promise<void> {
    for (const [store, p] of [...this.pending]) {
      p.cancel();
      this.pending.delete(store);
      void this.putPreference(store, p.value);
    }
    await this.queue;
  }

  /**
   * The page may go: every preference not yet written is, all at once. Not by the queue: it starts a write once the one
   * before is done, and by then the page is gone.
   */
  private leave() {
    for (const [store, p] of this.pending) {
      p.cancel();
      this.unwritten.set(store, p.value);
    }
    this.pending.clear();
    const writes = Promise.all([...this.unwritten.keys()].map((store) => this.writeNow(store)));
    void this.enqueue(() => writes);
  }

  /**
   * Keeps an item (a session saved to this browser, a preset): fails `struct.storage.full` past the store's count or
   * bytes (EC-291), naming what is taken and the budget, with the hint; `struct.storage.unavailable` when nothing can
   * be kept.
   */
  writeItem(store: ItemStore, id: string, value: unknown): Promise<void> {
    return this.enqueue(async () => {
      if (store === 'sessions' && !this.config.keep.sessions)
        throw new StorageError('struct.storage.unavailable', 'Keeping sessions in this browser is off');
      const to = this.at(store);
      if (this.inMemory && to === this.storage)
        throw new StorageError('struct.storage.unavailable', 'This browser does not keep data now', undefined);
      const budget = this.config[store];
      const index = await this.items(store);
      const bytes = sizeOf(value);
      const others = Object.entries(index).filter(([k]) => k !== id);
      const taken = others.reduce((n, [, e]) => n + e.bytes, 0);
      if (others.length + 1 > budget.max || taken + bytes > budget.maxBytes)
        throw new StorageError(
          'struct.storage.full',
          `Not kept: ${store} holds ${others.length} of ${budget.max} items, ${taken + bytes} of ${budget.maxBytes} bytes with this one`,
          'Download it instead, or forget something in Storage',
        );
      const time = this.now();
      try {
        await to.set(this.key(store, id), { version: this.versions[store], time, value } satisfies Envelope);
        await this.updateIndex(store, to, (ix) => ({ ...ix, [id]: { bytes, time } }));
      } catch (e) {
        // a half-written item is removed: nothing half-written remains
        await to.remove(this.key(store, id)).catch(() => {});
        const err = this.failure(e);
        if (err.code === 'struct.storage.unavailable') this.toMemory();
        throw err;
      }
    });
  }

  /**
   * The light restore, after each step when on: replaced; past its budget not kept, said once, and the previous one
   * removed so a stale scene never comes back (EC-295).
   */
  writeRestore(value: unknown): Promise<boolean> {
    return this.enqueue(async () => {
      if (this.inMemory || !this.isOn('restore')) return false;
      const bytes = sizeOf(value);
      if (bytes > this.config.restore.maxBytes) {
        await this.safely(() => this.storage.remove(this.key('restore')));
        this.reportOnce('restore-too-large', {
          code: 'struct.storage.full',
          severity: 'info',
          message: `The scene is not kept for the next visit: ${bytes} bytes, more than ${this.config.restore.maxBytes}`,
        });
        return false;
      }
      return this.safely(async () => {
        await this.storage.set(this.key('restore'), { version: this.versions.restore, time: this.now(), value });
        return true;
      }, false);
    });
  }

  /** Forgets one kept item, or a whole store, in the storage. */
  forget(store: StoreName, id?: string): Promise<void> {
    if (id === undefined && store !== 'restore' && (PreferenceStores as readonly string[]).includes(store)) {
      this.pending.get(store as PreferenceStore)?.cancel();
      this.pending.delete(store as PreferenceStore);
    }
    return this.enqueue(() =>
      this.safely(async () => {
        if ((ItemStores as readonly string[]).includes(store)) {
          const s = store as ItemStore;
          if (id === undefined) {
            for (const k of await this.storage.keys(`${this.prefix}${s}/`)) await this.storage.remove(k);
          } else await this.removeFrom(s, id, this.storage);
        } else await this.storage.remove(this.key(store));
      }),
    );
  }

  /**
   * Removes an item from where the store's items are (`items`): one of the visit's leaves a kept one of its id, which
   * `forget` takes.
   */
  removeItem(store: ItemStore, id: string): Promise<void> {
    return this.enqueue(() => this.safely(() => this.removeFrom(store, id, this.at(store))));
  }

  private async removeFrom(store: ItemStore, id: string, at: StructStorage) {
    for (const v of [this.versions[store], ...(await this.itemVersions(store, id, at))])
      await at.remove(this.key(store, id, v));
    await this.updateIndex(store, at, ({ [id]: _, ...rest }) => rest);
  }

  /** Forgets everything under this `persistKey`, after the writes already queued (EC-293). */
  clear(): Promise<void> {
    for (const p of this.pending.values()) p.cancel();
    this.pending.clear();
    return this.enqueue(() =>
      this.safely(async () => {
        for (const store of StoreNames)
          for (const k of await this.storage.keys(`${this.prefix}${store}/`)) await this.storage.remove(k);
      }),
    );
  }

  /** Writes what is pending, then lets go of the key: resolves when the key is free. */
  dispose(): Promise<void> {
    if (this.disposed) return this.released;
    this.disposed = true;
    this.unwatch?.();
    this.stopLeave?.();
    this.listeners.clear();
    // the key is free once what is pending is written: a plugin made again at once does not race the last writes
    const key = this.claimed ? this.persistKey : undefined;
    this.released = this.flush().finally(() => {
      if (key !== undefined) Claimed.delete(key);
    });
    return this.released;
  }

  private released: Promise<void> = Promise.resolve();

  // ---- internals ----

  private enqueue<T>(f: () => Promise<T>): Promise<T> {
    const run = this.queue.then(f, f);
    this.queue = run.catch(() => {});
    return run;
  }

  private putPreference(store: PreferenceStore, value: unknown): Promise<void> {
    this.unwritten.set(store, value);
    return this.enqueue(() => this.writeNow(store));
  }

  /** Writes the store's last value, unless one before it did. */
  private async writeNow(store: PreferenceStore) {
    if (!this.unwritten.has(store)) return;
    const value = this.unwritten.get(store);
    this.unwritten.delete(store);
    const bytes = sizeOf(value);
    const budget = preferenceBudget(this.config, store);
    if (bytes > budget) {
      this.report({
        code: 'struct.storage.full',
        severity: 'warning',
        message: `The ${store} are not kept: ${bytes} bytes, more than ${budget}`,
      });
      return;
    }
    await this.safely(() =>
      this.storage.set(this.key(store), {
        version: this.versions[store],
        time: this.now(),
        value,
      } satisfies Envelope),
    );
  }

  private async readKey<T>(store: StoreName, id?: string): Promise<T | undefined> {
    if (!this.isOn(store)) return undefined;
    const current = this.versions[store];
    const e = await this.envelope(this.key(store, id), this.storage);
    if (e) return e.version === current ? (e.value as T) : (this.migrate(store, e.version, e.value) as T | undefined);
    if (id !== undefined) return undefined;
    // nothing at the current version: an older one migrates, a newer one is dropped with one line
    const older = await this.versionsKept(store, this.storage);
    for (const v of older.sort((a, b) => b - a)) {
      if (v > current) {
        this.dropped(store, v);
        return undefined;
      }
      const old = await this.envelope(this.key(store, undefined, v), this.storage);
      if (!old) continue;
      return this.migrate(store, v, old.value) as T | undefined;
    }
    return undefined;
  }

  /** Whether every step from `from` to the current version is known. */
  private migrates(store: StoreName, from: number): boolean {
    for (let v = from; v < this.versions[store]; v++) if (!this.migrations[store]?.[v]) return false;
    return true;
  }

  /**
   * A value of version `from` as the current version; a newer or unknown version, or a step that throws, drops it
   * with one line (never a rejected read).
   */
  private migrate(store: StoreName, from: number, value: unknown): unknown {
    if (from > this.versions[store] || !this.migrates(store, from)) {
      this.dropped(store, from);
      return undefined;
    }
    try {
      for (let v = from; v < this.versions[store]; v++) value = this.migrations[store]![v](value);
      return value;
    } catch (e) {
      this.report({
        code: 'struct.storage.dropped',
        severity: 'info',
        message: `The kept ${store} of version ${from} could not be read (${redactText(String((e as Error)?.message ?? e))}); the defaults are used`,
      });
      return undefined;
    }
  }

  /** The versions an item is kept under besides the current one. */
  private async itemVersions(store: ItemStore, id: string, from: StructStorage): Promise<number[]> {
    const out: number[] = [];
    for (const v of await this.versionsKept(store, from))
      if ((await this.safely(() => from.get(this.key(store, id, v)), undefined)) !== undefined) out.push(v);
    return out;
  }

  /** The index re-read and changed at once: another tab's entries are kept. */
  private async updateIndex(store: ItemStore, at: StructStorage, f: (index: ItemIndex) => ItemIndex) {
    const fresh = ((await at.get<Envelope<ItemIndex>>(this.key(store)))?.value ?? {}) as ItemIndex;
    await at.set(this.key(store), {
      version: this.versions[store],
      time: this.now(),
      value: f(fresh),
    } satisfies Envelope<ItemIndex>);
  }

  /** The versions a store has under its prefix (`v<n>`, its index or value key). */
  private async versionsKept(store: StoreName, from: StructStorage): Promise<number[]> {
    const keys = await this.safely(() => from.keys(`${this.prefix}${store}/v`), []);
    const out = new Set<number>();
    for (const k of keys) {
      const m = /^v(\d+)$/.exec(k.slice(this.prefix.length + store.length + 1));
      if (m) out.add(Number(m[1]));
    }
    out.delete(this.versions[store]);
    return [...out];
  }

  private async envelope(key: string, from: StructStorage): Promise<Envelope | undefined> {
    const e = await this.safely(() => from.get<Envelope>(key), undefined);
    if (e === undefined) return undefined;
    if (!e || typeof e !== 'object' || typeof e.version !== 'number' || !('value' in e)) {
      this.report({
        code: 'struct.storage.dropped',
        severity: 'info',
        message: `A kept value is not one this viewer reads (${key.slice(this.prefix.length)}); the defaults are used`,
      });
      return undefined;
    }
    return e;
  }

  private dropped(store: StoreName, version: number) {
    this.report({
      code: 'struct.storage.dropped',
      severity: 'info',
      message: `The kept ${store} are of version ${version}, not ${this.versions[store]}; the defaults are used`,
    });
  }

  private reportOnce(key: string, issue: StorageIssue) {
    if (this.said.has(key)) return;
    this.said.add(key);
    this.report(issue);
  }

  /** `f` on the storage; a storage that throws turns the stores to memory, said once (EC-243). */
  private async safely<T>(f: () => Promise<T>, fallback?: T): Promise<T> {
    try {
      return await f();
    } catch (e) {
      const err = this.failure(e);
      if (err.code === 'struct.storage.unavailable') this.toMemory();
      else this.reportOnce('struct.storage.full', { code: err.code, severity: 'warning', message: err.message });
      return fallback as T;
    }
  }

  private failure(e: unknown): StorageError {
    if (isStorageError(e)) return e;
    return new StorageError('struct.storage.unavailable', 'This browser does not keep data now', String(e));
  }

  private toMemory() {
    if (this.inMemory) return;
    this.inMemory = true;
    this.unwatch?.();
    this.unwatch = undefined;
    this.storage = memoryStorage();
    this.reportOnce('struct.storage.unavailable', {
      code: 'struct.storage.unavailable',
      severity: 'warning',
      message: 'This browser does not keep data now: settings hold for this visit only',
    });
  }

  private external(key: string) {
    const rest = key.slice(this.prefix.length);
    const m = /^([a-z]+)\/v\d+(?:\/(.+))?$/.exec(rest);
    if (!m || !(StoreNames as readonly string[]).includes(m[1])) return;
    for (const fn of [...this.listeners]) fn(m[1] as StoreName, m[2]);
  }
}
