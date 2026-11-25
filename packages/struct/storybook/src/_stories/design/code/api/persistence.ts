/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What is kept between visits, through the storage port: stores, keys, versions, budgets, failures. Follows the draft
// the persistence design.

/** `options.storage`: the plugin keeps nothing by default (in memory for the run). */
export interface StructStorage {
  get<T>(key: string): Promise<T | undefined>;
  /** Rejects with `struct.storage.full` or `struct.storage.unavailable`. */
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
  /** False: nothing outlives the visit (memory). A browser's or a host's store keeps (absent: true). */
  readonly keepsBetweenVisits?: boolean;
}

/** The stores, under `<persistKey>/<store>/v<version>[/<id>]`. */
export type StoreName = 'settings' | 'keymap' | 'layout' | 'presets' | 'sessions' | 'restore';

export type StorageCode = 'struct.storage.unavailable' | 'struct.storage.full';
