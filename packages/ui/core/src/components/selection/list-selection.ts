/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The grammar (selection §1): one selection the app owns, reached through a port; a `ListSelection` per list says what
// the person did to it. DOM-free: an event is anything with the fields read; a range's count goes to the announcer
// from the focused element (a key's gesture: the list has the focus), which says nothing without a document.

import type { ReadonlyState } from '@molstar/core/reactive';
import { chordMatches, isMac, type KeyChord, type KeyEventLike, typesText } from '../../keys/keys.js';
import { announce } from '../../dom/announce.js';
import { deepActiveElement } from '../../dom/focus.js';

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
  /**
   * A row that cannot be selected now (a list's `aria-disabled` row, a heading among the rows): a press on it does
   * nothing, a range and Mod+A pass over it (selection §1). None by default.
   */
  disabled?: (key: K) => boolean;
  /**
   * The words a range to an end or Mod+A says: how many rows are selected (selection §1, the announcer). Default
   * `DefaultRangeSaid` ("998 selected"); the app's words where it has them ("998 residues selected").
   */
  said?: (count: number) => string;
}

/** A range's words in generic English (selection §1): "998 selected". */
export const DefaultRangeSaid = (count: number): string => `${count} selected`;

/**
 * One list's gestures on the app's selection (selection §1): click, toggle (Mod), extend (Shift, Shift+↑↓), all
 * (Mod+A), escape. Its only state is the anchor.
 */
export class ListSelection<K> {
  readonly #port: SelectionPort<K>;
  readonly #rows: () => readonly K[];
  readonly #selectOne: ((key: K) => void) | undefined;
  readonly #disabled: ((key: K) => boolean) | undefined;
  readonly #said: (count: number) => string;
  #anchor: K | undefined = undefined;
  /**
   * The list's own last call (selection §1): the port's value when it was made (`#before`: its set may land later) and
   * the keys it asked for (`#asked`). A value that is neither, nor the same keys as asked, was set from outside (a
   * canvas, another list), which forgets the anchor. Read when the anchor is, nothing kept on a change.
   */
  #before: ReadonlySet<K> | undefined = undefined;
  #asked: readonly K[] | undefined = undefined;

  constructor(options: ListSelectionOptions<K>) {
    this.#port = options.port;
    this.#rows = options.rows;
    this.#selectOne = options.selectOne;
    this.#disabled = options.disabled;
    this.#said = options.said ?? DefaultRangeSaid;
  }

  /**
   * A range made by a gesture says how many rows it asked for, once (selection §1: the port may land another); nothing
   * for a click (-1) or none taken (an empty or all-disabled list). From the focus: a list in a modal is heard in it.
   */
  #say(count: number): void {
    if (count > 0)
      announce(this.#said(count), { from: typeof document === 'undefined' ? undefined : deepActiveElement() });
  }

  /** The rows from `lo` to `hi` a range or Mod+A takes: every one but the disabled, one array (selection §1). */
  #take(rows: readonly K[], lo: number, hi: number): K[] {
    const disabled = this.#disabled;
    if (!disabled) return rows.slice(lo, hi + 1);
    const out: K[] = [];
    for (let i = lo; i <= hi; i++) if (!disabled(rows[i])) out.push(rows[i]);
    return out;
  }

  /** The app's selection, as the port reads it: what a list draws its members from (selection §1). */
  get value(): ReadonlyState<ReadonlySet<K>> {
    return this.#port.value;
  }

  /**
   * Where the next Shift ranges from: the last row clicked or toggled; none at first, after `escape` and once the
   * selection changed from outside the list.
   */
  get anchor(): K | undefined {
    if (this.#anchor === undefined) return undefined;
    const now = this.#port.value.value;
    if (now === this.#before) return this.#anchor;
    if (this.#asked && sameKeys(now, this.#asked)) {
      // landed (now, or echoed as a new set): the next read is by identity
      this.#before = now;
      return this.#anchor;
    }
    this.#anchor = undefined;
    return undefined;
  }

  /** The list's own call: what the port holds now (until its set lands) and the keys asked for are the list's. */
  #own(keys: readonly K[] | undefined): void {
    this.#before = this.#port.value.value;
    this.#asked = keys;
  }

  #set(keys: readonly K[]): void {
    this.#own(keys);
    this.#port.set(keys);
  }

  /** Selects `key` alone (or the app's `selectOne`); the anchor. Nothing on a disabled row. */
  click(key: K): void {
    if (this.#disabled?.(key)) return;
    this.#anchor = key;
    if (this.#selectOne) {
      this.#own([key]);
      this.#selectOne(key);
    } else this.#set([key]);
  }

  /** Adds `key`, or removes it when a member; the anchor. Nothing on a disabled row. */
  toggle(key: K): void {
    if (this.#disabled?.(key)) return;
    this.#anchor = key;
    const now = this.#port.value.value;
    const keys: K[] = [];
    for (const k of now) if (k !== key) keys.push(k);
    if (!now.has(key)) keys.push(key);
    this.#set(keys);
  }

  /**
   * The shown rows from the anchor to `key`, in the rows' order, the anchor kept: one `set`. No anchor, or one the
   * filter hides or a change from outside forgot, makes it a click; a `key` not shown changes nothing, nor does a range
   * of disabled rows alone (selection §1).
   */
  extend(key: K): void {
    this.#extend(key);
  }

  /**
   * `extend`, returning how many rows the range asked the port for (its `set`; the app's port may land another); -1
   * when it was a click or the key is not shown (nothing set).
   */
  #extend(key: K): number {
    const rows = this.#rows();
    const b = rows.indexOf(key);
    if (b < 0) return -1;
    const anchor = this.anchor;
    const a = anchor === undefined ? -1 : rows.indexOf(anchor);
    if (a < 0) {
      this.click(key);
      return -1;
    }
    const keys = a <= b ? this.#take(rows, a, b) : this.#take(rows, b, a);
    if (keys.length) this.#set(keys);
    return keys.length;
  }

  /**
   * A Shift+↑↓ (Shift+Home, Shift+End) move from the row `from` to the row `to` (selection §1): `extend(to)`, the
   * anchor first set to `from` when there is none shown (the range starts where the focus was). `from` undefined or not
   * shown: `extend(to)` alone. `end`: a Shift+Home or Shift+End, whose range says how many rows it selected (`said`);
   * a Shift+↑↓ (a row a step) says nothing.
   */
  extendFrom(from: K | undefined, to: K, end = false): void {
    const rows = this.#rows();
    const anchor = this.anchor;
    const anchored = anchor !== undefined && rows.indexOf(anchor) >= 0;
    if (!anchored && from !== undefined && rows.indexOf(from) >= 0) {
      this.#anchor = from;
      this.#own(undefined);
    }
    const count = this.#extend(to);
    if (end) this.#say(count);
  }

  /**
   * The shown rows, in their order: a copy (the app may keep what it is given; the rows are the list's). None but
   * disabled rows: nothing changes.
   */
  all(): void {
    this.#all();
  }

  #all(): number {
    const rows = this.#rows();
    const keys = this.#take(rows, 0, rows.length - 1);
    if (keys.length || !rows.length) this.#set(keys);
    return keys.length;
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
   * Not taken (false): a button other than the primary, any press with ⌃ on a Mac, whatever else is held (macOS opens
   * the context menu on it), and any press on a disabled row.
   */
  fromPointer(e: PointerLike, key: K, mac = isMac()): boolean {
    if ((e.button ?? 0) !== 0 || (mac && e.ctrlKey) || this.#disabled?.(key)) return false;
    if (e.shiftKey) this.extend(key);
    else if (mac ? e.metaKey : e.ctrlKey) this.toggle(key);
    else this.click(key);
    return true;
  }

  /**
   * A keydown to its call (selection §1): Mod+A all (how many it selected said, `said`), Escape `escape`; true when
   * taken. Never taken, as the command
   * manager's keys (commands §6.1): a text field's keys, an IME's (composing, `Process`), a repeat, a key another
   * handler took (`defaultPrevented`).
   */
  fromKey(e: KeyEventLike, mac = isMac()): boolean {
    if (e.defaultPrevented || e.repeat || e.isComposing || e.key === 'Process') return false;
    const path = e.composedPath?.();
    if (typesText(path?.length ? path[0] : e.target)) return false;
    if (chordMatches(SelectAll, e, mac)) {
      this.#say(this.#all());
      return true;
    }
    if (chordMatches(Escape, e, mac)) return this.escape();
    return false;
  }
}

/** Whether `set` holds exactly `keys` (distinct keys: a list's rows). */
function sameKeys<K>(set: ReadonlySet<K>, keys: readonly K[]): boolean {
  if (set.size !== keys.length) return false;
  for (let i = 0; i < keys.length; i++) if (!set.has(keys[i])) return false;
  return true;
}

const SelectAll: KeyChord = { key: 'a', mod: true };
const Escape: KeyChord = { key: 'Escape' };
