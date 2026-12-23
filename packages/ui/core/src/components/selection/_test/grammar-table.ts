/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The grammar's test (selection §1, its table): every key and pointer rule of the grammar as one row, run against every
// list that takes it by real events on its DOM (`grammar.test.tsx`). A list that opts out of a row names it and why
// (`GrammarList.optOut`); nothing else skips a row.

import { expect } from 'vitest';
import { KeyPlatform } from '../../../keys/keys.js';
import { flushAnnouncements } from '../../../dom/announce.js';
import { announcerRegion } from '../../../testing/announcer.js';

/** A list mounted for the table: its rows (`keys`, in order, all shown), what it draws and where its focus is. */
export interface MountedList {
  /** The rows' keys, in the order shown. */
  readonly keys: readonly string[];
  /** The focusable element of the row `key` (what a press lands on, what a key is sent from). */
  row(key: string): HTMLElement;
  /** A text field inside the list (a row's control, a search). */
  readonly field: HTMLElement;
  /** The app's selection, in the rows' order. */
  members(): string[];
  /** Replaces the app's selection from outside the list (a canvas, another list), through its own state. */
  replace(keys: readonly string[]): Promise<void>;
  /** The rows drawn as members (`aria-selected="true"`), in the rows' order. */
  drawn(): string[];
  /** The key of the row the focus is on, if any. */
  focused(): string | undefined;
  /** What Home lands on (a list with a head before its first row lands there): the first row by default. */
  readonly first?: (el: Element | null) => boolean;
  /** The keys that went past the list (a listener on its parent). */
  readonly outside: string[];
  /** The list's frame work and microtasks run (a key's move that lands in the frame). */
  settle(): Promise<void>;
  dispose(): void;
}

/**
 * How a row asks the list mounted: `disabledAt`, the index of a row drawn `aria-disabled` (it cannot be selected);
 * `said`, the list's words for a range's count (its option, `ListSelectionOptions.said` or the list's prop).
 */
export interface MountOptions {
  readonly disabledAt?: number;
  readonly said?: (count: number) => string;
}

/** A list the table runs against: how to mount it, and the rows it opts out of, each with why. */
export interface GrammarList {
  readonly name: string;
  mount(members?: readonly string[], options?: MountOptions): MountedList;
  readonly optOut?: Partial<Record<GrammarRowName, string>>;
  /** Rows that fail on what stands, marked as expected failures until fixed (none once the lists take the grammar). */
  readonly fails?: readonly GrammarRowName[];
}

type Actions = ReturnType<typeof actions>;

/** The events a person makes, sent as the browser sends them. */
function actions(t: MountedList) {
  const click = async (key: string, init: MouseEventInit = {}) => {
    t.row(key).dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true, button: 0, ...init }));
    await t.settle();
  };
  /** A keydown on the focused element (a key goes where the focus is). */
  const key = async (init: KeyboardEventInit, on?: Element) => {
    const at = on ?? document.activeElement ?? document.body;
    const e = new KeyboardEvent('keydown', { bubbles: true, cancelable: true, ...init });
    at.dispatchEvent(e);
    await t.settle();
    return e;
  };
  const focus = async (key: string) => {
    t.row(key).focus();
    await t.settle();
  };
  /** The platform's Mod for a press or a key. */
  const mod = (): MouseEventInit & KeyboardEventInit => (KeyPlatform.mac ? { metaKey: true } : { ctrlKey: true });
  return { click, key, focus, mod };
}

/** One rule of the grammar, as the person does it and what follows. */
interface GrammarRow {
  readonly name: string;
  /** Runs on each platform (Mod is ⌘ on a Mac, Ctrl elsewhere); else off a Mac only, or on one only. */
  readonly mac?: boolean | 'both';
  /** The list mounted with these options (a disabled row). */
  readonly mount?: MountOptions;
  run(t: MountedList, a: Actions): Promise<void>;
}

const k = (t: MountedList, ...at: number[]) => at.map((i) => t.keys[i]);
const range = (t: MountedList, from: number, to: number) => t.keys.slice(from, to + 1);

/** What the announcer said since the last read (dom §7), a message each; read, the region is emptied. */
export function heard(): string[] {
  flushAnnouncements();
  const region = announcerRegion();
  const out = [...(region?.children ?? [])].map((c) => c.textContent ?? '');
  region?.replaceChildren();
  return out;
}

/** The members, and what is drawn: the same rows. */
function expectMembers(t: MountedList, keys: readonly string[]) {
  expect(t.members()).toEqual(keys);
  expect(t.drawn()).toEqual(keys);
}

const Rows = [
  {
    name: 'click selects the row alone',
    async run(t, a) {
      await a.click(t.keys[1]);
      expectMembers(t, k(t, 1));
      await a.click(t.keys[3]);
      expectMembers(t, k(t, 3));
    },
  },
  {
    name: 'Mod+click toggles, keeping the other members',
    mac: 'both',
    async run(t, a) {
      await a.click(t.keys[1]);
      await a.click(t.keys[3], a.mod());
      expectMembers(t, k(t, 1, 3));
      await a.click(t.keys[1], a.mod());
      expectMembers(t, k(t, 3));
    },
  },
  {
    name: 'Shift+click ranges from the anchor, the anchor kept; with no anchor, a click',
    async run(t, a) {
      await a.click(t.keys[2], { shiftKey: true });
      expectMembers(t, k(t, 2));
      await a.click(t.keys[1]);
      await a.click(t.keys[3], { shiftKey: true });
      expectMembers(t, range(t, 1, 3));
      await a.click(t.keys[0], { shiftKey: true });
      expectMembers(t, range(t, 0, 1));
    },
  },
  {
    name: 'Shift with Mod replaces the selection with the range',
    mac: 'both',
    async run(t, a) {
      await a.click(t.keys[1]);
      await a.click(t.keys[5], a.mod());
      expectMembers(t, k(t, 1, 5));
      await a.click(t.keys[3], { shiftKey: true, ...a.mod() });
      expectMembers(t, range(t, 3, 5));
    },
  },
  {
    name: 'a press moves the focus to the row pressed, with Mod or Shift too; Shift+↓ then grows the range',
    mac: 'both',
    async run(t, a) {
      await a.click(t.keys[2]);
      expect(t.focused()).toBe(t.keys[2]);
      await a.click(t.keys[5], a.mod());
      expect(t.focused()).toBe(t.keys[5]);
      expectMembers(t, k(t, 2, 5));
      await a.click(t.keys[7], { shiftKey: true });
      expect(t.focused()).toBe(t.keys[7]);
      expectMembers(t, range(t, 5, 7));
      // the cursor is on the row pressed, not on the anchor: Shift+↓ moves from it and the range grows
      await a.key({ key: 'ArrowDown', shiftKey: true });
      expect(t.focused()).toBe(t.keys[8]);
      expectMembers(t, range(t, 5, 8));
    },
  },
  {
    name: '↑↓ move the focus, the selection unchanged',
    async run(t, a) {
      await a.click(t.keys[2]);
      await a.focus(t.keys[2]);
      expect((await a.key({ key: 'ArrowDown' })).defaultPrevented).toBe(true);
      expect(t.focused()).toBe(t.keys[3]);
      await a.key({ key: 'ArrowDown' });
      await a.key({ key: 'ArrowUp' });
      expect(t.focused()).toBe(t.keys[3]);
      expectMembers(t, k(t, 2));
    },
  },
  {
    name: 'Shift+↑↓ move the focus and range from the anchor to the row moved to',
    async run(t, a) {
      await a.click(t.keys[2]);
      await a.focus(t.keys[2]);
      // the focus moved on by plain arrows: the range starts at the anchor, not where the focus is
      await a.key({ key: 'ArrowDown' });
      await a.key({ key: 'ArrowDown' });
      expect((await a.key({ key: 'ArrowDown', shiftKey: true })).defaultPrevented).toBe(true);
      expect(t.focused()).toBe(t.keys[5]);
      expectMembers(t, range(t, 2, 5));
      await a.key({ key: 'ArrowUp', shiftKey: true });
      await a.key({ key: 'ArrowUp', shiftKey: true });
      expect(t.focused()).toBe(t.keys[3]);
      expectMembers(t, range(t, 2, 3));
      // past the anchor, the other way
      await a.key({ key: 'ArrowUp', shiftKey: true });
      await a.key({ key: 'ArrowUp', shiftKey: true });
      expect(t.focused()).toBe(t.keys[1]);
      expectMembers(t, range(t, 1, 2));
    },
  },
  {
    name: 'Shift+↑↓ with no anchor range from the row the focus was on; a held key goes on',
    async run(t, a) {
      await a.focus(t.keys[1]);
      await a.key({ key: 'ArrowDown', shiftKey: true });
      expect(t.focused()).toBe(t.keys[2]);
      expectMembers(t, range(t, 1, 2));
      // a held Shift+↓ repeats: each repeat a step
      await a.key({ key: 'ArrowDown', shiftKey: true, repeat: true });
      await a.key({ key: 'ArrowDown', shiftKey: true, repeat: true });
      expect(t.focused()).toBe(t.keys[4]);
      expectMembers(t, range(t, 1, 4));
    },
  },
  {
    name: 'a change of the selection from outside forgets the anchor',
    async run(t, a) {
      await a.click(t.keys[2]);
      await t.replace(k(t, 6));
      // Shift+↓ ranges from the row the focus was on, not from the old anchor
      await a.focus(t.keys[6]);
      await a.key({ key: 'ArrowDown', shiftKey: true });
      expectMembers(t, range(t, 6, 7));
      // and a Shift press after another outside change is a click
      await t.replace(k(t, 9));
      await a.click(t.keys[4], { shiftKey: true });
      expectMembers(t, k(t, 4));
      // the list's own Mod+A and a Mod press that drops the anchor keep it
      await a.click(t.keys[3]);
      await a.focus(t.keys[3]);
      await a.key({ key: 'a', ...a.mod() });
      await a.click(t.keys[3], a.mod());
      await a.click(t.keys[5], { shiftKey: true });
      expectMembers(t, range(t, 3, 5));
    },
  },
  {
    name: 'Home and End move the focus to the ends, the selection unchanged',
    async run(t, a) {
      const last = t.keys[t.keys.length - 1];
      const first = t.first ?? ((el: Element | null) => !!el && t.row(t.keys[0]).contains(el));
      await a.click(t.keys[2]);
      await a.focus(t.keys[2]);
      expect((await a.key({ key: 'End' })).defaultPrevented).toBe(true);
      expect(t.focused()).toBe(last);
      await a.key({ key: 'Home' });
      expect(first(document.activeElement)).toBe(true);
      expectMembers(t, k(t, 2));
    },
  },
  {
    name: 'Shift+Home and Shift+End range from the anchor to the first and last row; with no anchor, from the focus',
    async run(t, a) {
      const n = t.keys.length;
      await a.click(t.keys[3]);
      await a.focus(t.keys[3]);
      expect((await a.key({ key: 'End', shiftKey: true })).defaultPrevented).toBe(true);
      expect(t.focused()).toBe(t.keys[n - 1]);
      expectMembers(t, range(t, 3, n - 1));
      // the anchor kept: the other end ranges from the same row, to the first row (never a head before it)
      expect((await a.key({ key: 'Home', shiftKey: true })).defaultPrevented).toBe(true);
      expect(t.focused()).toBe(t.keys[0]);
      expectMembers(t, range(t, 0, 3));
      // the selection changed from outside: the range starts at the row the focus was on
      await t.replace(k(t, 9));
      await a.focus(t.keys[5]);
      await a.key({ key: 'End', shiftKey: true });
      expectMembers(t, range(t, 5, n - 1));
    },
  },
  {
    name: 'Shift+Home and Shift+End with the focus already at that end range from the anchor, the focus kept',
    async run(t, a) {
      const n = t.keys.length;
      await a.click(t.keys[n - 1]);
      await a.click(t.keys[4], a.mod());
      // the anchor on row 4, the focus on the last row: Shift+End ranges from the anchor and stays
      await a.focus(t.keys[n - 1]);
      await a.key({ key: 'End', shiftKey: true });
      expect(t.focused()).toBe(t.keys[n - 1]);
      expectMembers(t, range(t, 4, n - 1));
      // and at the first row, Shift+Home the same
      await a.click(t.keys[0]);
      await a.click(t.keys[4], a.mod());
      await a.click(t.keys[4], a.mod());
      await a.focus(t.keys[0]);
      await a.key({ key: 'Home', shiftKey: true });
      expect(t.focused()).toBe(t.keys[0]);
      expectMembers(t, range(t, 0, 4));
    },
  },
  {
    name: 'a disabled row is never taken: Shift+End, Shift+↓, Shift+click over it, Mod+A, a Shift press with no anchor',
    mount: { disabledAt: 6 },
    async run(t, a) {
      const n = t.keys.length;
      const without = (keys: readonly string[]) => keys.filter((key) => key !== t.keys[6]);
      await a.click(t.keys[3]);
      await a.focus(t.keys[3]);
      await a.key({ key: 'End', shiftKey: true });
      expectMembers(t, without(range(t, 3, n - 1)));
      // Shift+↓ from row 5 across the disabled row (a list that focuses it, and one that skips it): it is never taken
      await a.click(t.keys[5]);
      await a.focus(t.keys[5]);
      for (let i = 0; i < 2 && t.focused() !== t.keys[7]; i++) await a.key({ key: 'ArrowDown', shiftKey: true });
      expect(t.focused()).toBe(t.keys[7]);
      expectMembers(t, k(t, 5, 7));
      // a Shift press over it
      await a.click(t.keys[4]);
      await a.click(t.keys[8], { shiftKey: true });
      expectMembers(t, k(t, 4, 5, 7, 8));
      // Mod+A: every shown row but it
      await a.focus(t.keys[3]);
      await a.key({ key: 'a', ...a.mod() });
      expectMembers(t, without(t.keys));
      // no anchor (the selection changed from outside): a Shift press on it selects nothing
      await t.replace(k(t, 9));
      await a.click(t.keys[6], { shiftKey: true });
      expectMembers(t, k(t, 9));
    },
  },
  {
    name: 'a range to an end and Mod+A say how many rows are selected, once; Shift+↑↓ and a press say nothing',
    mac: 'both',
    async run(t, a) {
      const n = t.keys.length;
      heard();
      await a.click(t.keys[3]);
      await a.focus(t.keys[3]);
      // a row a step, a Shift press: the rows drawn say it, the announcer nothing
      await a.key({ key: 'ArrowDown', shiftKey: true });
      await a.click(t.keys[6], { shiftKey: true });
      expectMembers(t, range(t, 3, 6));
      expect(heard()).toEqual([]);
      // to an end: thousands of rows in a long list, one message for the gesture
      await a.key({ key: 'End', shiftKey: true });
      expectMembers(t, range(t, 3, n - 1));
      expect(heard()).toEqual([`${n - 3} selected`]);
      await a.key({ key: 'Home', shiftKey: true });
      expectMembers(t, range(t, 0, 3));
      expect(heard()).toEqual(['4 selected']);
      await a.key({ key: 'a', ...a.mod() });
      expectMembers(t, t.keys);
      expect(heard()).toEqual([`${n} selected`]);
    },
  },
  {
    name: 'Mod+A selects every shown row',
    mac: 'both',
    async run(t, a) {
      await a.focus(t.keys[1]);
      expect((await a.key({ key: 'a', ...a.mod() })).defaultPrevented).toBe(true);
      expectMembers(t, t.keys);
    },
  },
  {
    name: 'Escape clears and forgets the anchor; with nothing selected it goes on',
    async run(t, a) {
      await a.click(t.keys[1]);
      await a.focus(t.keys[1]);
      expect((await a.key({ key: 'Escape' })).defaultPrevented).toBe(true);
      expectMembers(t, []);
      expect(t.outside).toEqual([]);
      expect((await a.key({ key: 'Escape' })).defaultPrevented).toBe(false);
      expect(t.outside).toEqual(['Escape']);
      // no anchor: a Shift press is a click
      await a.click(t.keys[3], { shiftKey: true });
      expectMembers(t, k(t, 3));
    },
  },
  {
    name: "a Mac's ⌃-press is the context menu's, whatever else is held",
    mac: true,
    async run(t, a) {
      await a.click(t.keys[1]);
      for (const init of [{ ctrlKey: true }, { ctrlKey: true, shiftKey: true }, { ctrlKey: true, metaKey: true }]) {
        await a.click(t.keys[3], init);
        expectMembers(t, k(t, 1));
      }
    },
  },
  {
    name: 'a button other than the primary is not taken',
    async run(t, a) {
      await a.click(t.keys[1]);
      await a.click(t.keys[3], { button: 1 });
      await a.click(t.keys[4], { button: 2 });
      expectMembers(t, k(t, 1));
    },
  },
  {
    name: "a key repeat and an IME's key are not taken",
    mac: 'both',
    async run(t, a) {
      await a.click(t.keys[1]);
      await a.focus(t.keys[1]);
      expect((await a.key({ key: 'a', ...a.mod(), repeat: true })).defaultPrevented).toBe(false);
      expect((await a.key({ key: 'a', ...a.mod(), isComposing: true })).defaultPrevented).toBe(false);
      expectMembers(t, k(t, 1));
      // a held Escape clears nothing (a list in a layer may still close on it: its dismissal)
      await a.key({ key: 'Escape', repeat: true });
      expectMembers(t, k(t, 1));
    },
  },
  {
    name: 'a key another handler took is not taken',
    async run(t, a) {
      await a.click(t.keys[2]);
      await a.focus(t.keys[2]);
      // the row's own handler takes its keys first (a control of the host's on the row)
      t.row(t.keys[2]).addEventListener('keydown', (e) => e.preventDefault());
      for (const init of [
        { key: 'ArrowDown' },
        { key: 'ArrowDown', shiftKey: true },
        { key: 'ArrowUp', shiftKey: true },
      ]) {
        await a.key(init);
        expect(t.focused()).toBe(t.keys[2]);
        expectMembers(t, k(t, 2));
      }
    },
  },
  {
    name: "a text field's keys are the field's",
    mac: 'both',
    async run(t, a) {
      await a.click(t.keys[1]);
      t.field.focus();
      for (const init of [
        { key: 'a', ...a.mod() },
        { key: 'ArrowDown', shiftKey: true },
        { key: 'ArrowUp', shiftKey: true },
      ]) {
        expect((await a.key(init, t.field)).defaultPrevented).toBe(false);
        expect(document.activeElement).toBe(t.field);
        expectMembers(t, k(t, 1));
      }
      // its Escape never clears the selection
      await a.key({ key: 'Escape' }, t.field);
      expectMembers(t, k(t, 1));
    },
  },
] as const satisfies readonly GrammarRow[];

export type GrammarRowName = (typeof Rows)[number]['name'];

/** The table: each row, on the platforms it runs on. */
export const GrammarRows: readonly GrammarRow[] = Rows;

/** The cases of one list: a row on each platform it runs on, and what the list does with it. */
export function grammarCases(list: GrammarList): {
  name: string;
  mac: boolean;
  optOut: string | undefined;
  fails: boolean;
  run(): Promise<void>;
}[] {
  const out = [];
  for (const row of GrammarRows) {
    const platforms = row.mac === 'both' ? [false, true] : [row.mac ?? false];
    for (const mac of platforms) {
      out.push({
        name: row.mac === 'both' ? `${row.name} (${mac ? 'Mac' : 'not a Mac'})` : row.name,
        mac,
        optOut: list.optOut?.[row.name as GrammarRowName],
        fails: !!list.fails?.includes(row.name as GrammarRowName),
        run: async () => {
          const was = KeyPlatform.mac;
          KeyPlatform.mac = mac;
          const t = list.mount(undefined, row.mount);
          try {
            await t.settle();
            await row.run(t, actions(t));
          } finally {
            t.dispose();
            KeyPlatform.mac = was;
          }
        },
      });
    }
  }
  return out;
}
