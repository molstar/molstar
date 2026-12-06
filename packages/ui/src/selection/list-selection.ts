/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The grammar (selection §1): one selection the app owns, reached through a port; a `ListSelection` per list says what
// the person did to it. DOM-free: an event is anything with the fields read.

import type { ReadonlyState } from '@molstar/core/reactive';
import { chordMatches, isMac, type KeyEventLike } from '../commands/keys.js';
import type { KeyChord } from '../commands/types.js';

/** The app's selection, as a list sees it (selection §1): read, replaced whole, cleared. */
export interface SelectionPort<K> {
  readonly value: ReadonlyState<ReadonlySet<K>>;
  set(keys: readonly K[]): void;
  clear(): void;
}

/** The fields of a press `fromPointer` reads (a `click`'s, a `pointerdown`'s). */
export interface PointerLike {
  button?: number;
  shiftKey?: boolean;
  metaKey?: boolean;
  ctrlKey?: boolean;
}

export interface ListSelectionOptions<K> {
  port: SelectionPort<K>;
  /** The rows as shown, in order (a filter's hits): what Shift ranges over and Mod+A takes. */
  rows: () => readonly K[];
  /** A click's selection of one, when the app's differs (it picks a parent, it flies to it); else `set([key])`. */
  selectOne?: (key: K) => void;
}

/**
 * One list's gestures on the app's selection (selection §1): click, toggle (Mod), extend (Shift), all (Mod+A),
 * escape. Its only state is the anchor.
 */
export class ListSelection<K> {
  readonly #port: SelectionPort<K>;
  readonly #rows: () => readonly K[];
  readonly #selectOne: ((key: K) => void) | undefined;
  #anchor: K | undefined = undefined;

  constructor(options: ListSelectionOptions<K>) {
    this.#port = options.port;
    this.#rows = options.rows;
    this.#selectOne = options.selectOne;
  }

  /** Where the next Shift ranges from: the last row clicked or toggled; none at first and after `escape`. */
  get anchor(): K | undefined {
    return this.#anchor;
  }

  /** Selects `key` alone (or the app's `selectOne`); the anchor. */
  click(key: K): void {
    this.#anchor = key;
    if (this.#selectOne) this.#selectOne(key);
    else this.#port.set([key]);
  }

  /** Adds `key`, or removes it when a member; the anchor. */
  toggle(key: K): void {
    this.#anchor = key;
    const now = this.#port.value.value;
    const keys: K[] = [];
    for (const k of now) if (k !== key) keys.push(k);
    if (!now.has(key)) keys.push(key);
    this.#port.set(keys);
  }

  /**
   * The shown rows from the anchor to `key`, in the rows' order, the anchor kept: one `set`. No anchor, or one the
   * filter hides, makes it a click; a `key` not shown changes nothing (selection §1).
   */
  extend(key: K): void {
    const rows = this.#rows();
    const b = rows.indexOf(key);
    if (b < 0) return;
    const a = this.#anchor === undefined ? -1 : rows.indexOf(this.#anchor);
    if (a < 0) {
      this.click(key);
      return;
    }
    this.#port.set(a <= b ? rows.slice(a, b + 1) : rows.slice(b, a + 1));
  }

  /** The shown rows, in their order: a copy (the app may keep what it is given; the rows are the list's). */
  all(): void {
    this.#port.set(this.#rows().slice());
  }

  /** Clears the selection and the anchor; false when already empty, so Escape goes on to the next rung (keys K2). */
  escape(): boolean {
    this.#anchor = undefined;
    if (this.#port.value.value.size === 0) return false;
    this.#port.clear();
    return true;
  }

  /**
   * A press on the row of `key` to its call (selection §1): Shift extends, the platform's Mod toggles, else a click.
   * Not taken (false): a button other than the primary, and any press with ⌃ on a Mac, whatever else is held (macOS
   * opens the context menu on it).
   */
  fromPointer(e: PointerLike, key: K, mac = isMac()): boolean {
    if ((e.button ?? 0) !== 0 || (mac && e.ctrlKey)) return false;
    if (e.shiftKey) this.extend(key);
    else if (mac ? e.metaKey : e.ctrlKey) this.toggle(key);
    else this.click(key);
    return true;
  }

  /**
   * A keydown to its call (selection §1): Mod+A all, Escape `escape`; true when taken. Never taken, as the command
   * manager's keys (commands §6.1): a text field's keys, an IME's (composing, `Process`), a repeat, a key another
   * handler took (`defaultPrevented`).
   */
  fromKey(e: KeyEventLike, mac = isMac()): boolean {
    if (e.defaultPrevented || e.repeat || e.isComposing || e.key === 'Process') return false;
    const path = e.composedPath?.();
    if (typesText(path?.length ? path[0] : e.target)) return false;
    if (chordMatches(SelectAll, e, mac)) {
      this.all();
      return true;
    }
    if (chordMatches(Escape, e, mac)) return this.escape();
    return false;
  }
}

const SelectAll: KeyChord = { key: 'a', mod: true };
const Escape: KeyChord = { key: 'Escape' };

const NotText = new Set(['button', 'checkbox', 'radio', 'range', 'color', 'file', 'image', 'reset', 'submit']);

/**
 * Does the target type text (a text input, a textarea, a select, contenteditable)? The keymap's rule (commands §6.1),
 * repeated here until `commands/keys` exports it (`fieldKeepsChord`, keys K3): the keymap's copy is private.
 */
function typesText(target: unknown): boolean {
  if (!target || typeof target !== 'object') return false;
  const t = target as {
    tagName?: string;
    type?: string;
    isContentEditable?: boolean;
    getAttribute?(n: string): string | null;
  };
  if (t.isContentEditable) return true;
  const editable = typeof t.getAttribute === 'function' ? t.getAttribute('contenteditable') : null;
  if (editable !== null && editable !== 'false') return true;
  const tag = t.tagName?.toUpperCase();
  if (tag === 'TEXTAREA' || tag === 'SELECT') return true;
  return tag === 'INPUT' && !NotText.has((t.type ?? 'text').toLowerCase());
}
