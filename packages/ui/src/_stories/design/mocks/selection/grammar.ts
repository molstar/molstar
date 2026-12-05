/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The grammar (draft menus-and-selection M2): one selection the app owns, a `ListSelection` per list saying what the
// person did. The mock's own model; the built one is DOM-free in `selection/list-selection.ts`.

import { KeyPlatform } from '../../../../commands/keys.js';

/** The app's selection, as the lists see it: a port. */
export interface SelectionPort<K> {
  value(): ReadonlySet<K>;
  set(keys: readonly K[]): void;
  clear(): void;
}

export class ListSelection<K> {
  /** The only state of its own. */
  anchor: K | undefined;
  constructor(
    private readonly port: SelectionPort<K>,
    /** The rows as shown (the filter's hits). */
    private readonly rows: () => readonly K[],
  ) {}

  click(key: K) {
    this.anchor = key;
    this.port.set([key]);
  }
  toggle(key: K) {
    this.anchor = key;
    const now = new Set(this.port.value());
    if (!now.delete(key)) now.add(key);
    this.port.set([...now]);
  }
  /** The shown rows from the anchor to `key`, the anchor kept; an anchor not shown makes it a click. */
  extend(key: K) {
    const rows = this.rows();
    const a = this.anchor === undefined ? -1 : rows.indexOf(this.anchor);
    const b = rows.indexOf(key);
    if (a < 0 || b < 0) return this.click(key);
    this.port.set(rows.slice(Math.min(a, b), Math.max(a, b) + 1));
  }
  all() {
    this.port.set(this.rows());
  }
  /** Clears; false when already empty, so Escape goes on to the next rung. */
  escape(): boolean {
    if (!this.port.value().size) return false;
    this.port.clear();
    return true;
  }

  /** A pointer event by the platform's Mod. */
  fromPointer(e: { shiftKey: boolean; metaKey: boolean; ctrlKey: boolean }, key: K) {
    if (e.shiftKey) this.extend(key);
    else if (KeyPlatform.mac ? e.metaKey : e.ctrlKey) this.toggle(key);
    else this.click(key);
  }
  /** Mod+A and Escape; true when taken. A text field's keys are never taken. */
  fromKey(e: KeyboardEvent): boolean {
    const t = e.target as HTMLElement | null;
    if (t && (t.tagName === 'INPUT' || t.tagName === 'TEXTAREA' || t.isContentEditable)) return false;
    const mod = KeyPlatform.mac ? e.metaKey : e.ctrlKey;
    if (mod && e.key.toLowerCase() === 'a') {
      this.all();
      return true;
    }
    if (e.key === 'Escape') return this.escape();
    return false;
  }
}

/** A pick along a path (M5): the steps from the root and the one it lands on; no second click to widen or narrow. */
export class PickPath<T> {
  constructor(
    readonly steps: readonly T[],
    public at: number,
  ) {}
  get current(): T {
    return this.steps[this.at];
  }
  canWiden() {
    return this.at > 0;
  }
  canNarrow() {
    return this.at < this.steps.length - 1;
  }
  widen() {
    if (this.canWiden()) this.at--;
  }
  narrow() {
    if (this.canNarrow()) this.at++;
  }
}
