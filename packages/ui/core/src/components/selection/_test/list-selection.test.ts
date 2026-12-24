/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The grammar (selection §1): one selection the app owns behind a port, a `ListSelection` per list saying what the
// person did. Node, no DOM: the calls themselves.

import { State } from '@molstar/core/reactive';
import { describe, expect, it, vi } from 'vitest';
import { ListSelection, type SelectionPort } from '../list-selection.js';

const Files = [
  'docs/notes.txt',
  'docs/plan.txt',
  'docs/todo.txt',
  'pictures/cover.png',
  'pictures/map.png',
  'source/main.ts',
  'source/util.ts',
  'archive/draft.txt',
];

/** The app's selection: one set, its port, and the rows a list shows (a filter over them). */
function app(rows: readonly string[] = Files) {
  const value = new State<ReadonlySet<string>>(new Set());
  const port: SelectionPort<string> = {
    value,
    set: vi.fn((keys: readonly string[]) => {
      value.set(new Set(keys));
    }),
    clear: vi.fn(() => {
      value.set(new Set());
    }),
  };
  const shown = { filter: '' };
  const list = new ListSelection({ port, rows: () => rows.filter((k) => k.includes(shown.filter)) });
  const sel = () => [...value.value].sort();
  return { value, port, shown, list, sel };
}

describe('ListSelection', () => {
  it('a port whose set lands later, or echoes an equal new set, keeps the anchor; an outside change forgets it', () => {
    const value = new State<ReadonlySet<string>>(new Set());
    const pending: (() => void)[] = [];
    // the app's commands run later (an async port), and its state echoes a set equal to what was asked
    const port: SelectionPort<string> = {
      value,
      set: (keys) => void pending.push(() => value.set(new Set(keys))),
      clear: () => void pending.push(() => value.set(new Set())),
    };
    const land = () => {
      for (const f of pending.splice(0)) f();
    };
    const list = new ListSelection({ port, rows: () => Files });
    list.click('docs/plan.txt');
    // before it lands, a Shift press ranges from the anchor
    list.extend('pictures/cover.png');
    expect(list.anchor).toBe('docs/plan.txt');
    land();
    expect([...value.value]).toEqual(['docs/plan.txt', 'docs/todo.txt', 'pictures/cover.png']);
    expect(list.anchor).toBe('docs/plan.txt');
    value.set(new Set(value.value));
    expect(list.anchor).toBe('docs/plan.txt');
    // an async selectOne the same
    const one = new ListSelection({ port, rows: () => Files, selectOne: (k) => port.set([k]) });
    one.click('source/main.ts');
    expect(one.anchor).toBe('source/main.ts');
    land();
    expect(one.anchor).toBe('source/main.ts');
    // another writer's set: forgotten
    value.set(new Set(['archive/draft.txt']));
    expect(one.anchor).toBeUndefined();
    expect(list.anchor).toBeUndefined();
  });

  it('click selects one, Mod toggles', () => {
    const { list, sel } = app();
    list.click('docs/notes.txt');
    expect(sel()).toEqual(['docs/notes.txt']);
    list.toggle('docs/plan.txt');
    expect(sel()).toEqual(['docs/notes.txt', 'docs/plan.txt']);
    list.toggle('docs/notes.txt');
    expect(sel()).toEqual(['docs/plan.txt']);
    list.click('source/main.ts');
    expect(sel()).toEqual(['source/main.ts']);
  });

  it('click and toggle set the anchor', () => {
    const { list } = app();
    list.click('docs/notes.txt');
    expect(list.anchor).toBe('docs/notes.txt');
    list.toggle('pictures/map.png');
    expect(list.anchor).toBe('pictures/map.png');
  });

  it('Shift selects the shown rows from the anchor, over the filter; no anchor acts as a click', () => {
    const { list, shown, sel, port } = app();
    list.extend('docs/todo.txt');
    expect(sel()).toEqual(['docs/todo.txt']);
    expect(list.anchor).toBe('docs/todo.txt');
    shown.filter = 'txt';
    list.click('docs/notes.txt');
    list.extend('archive/draft.txt');
    // in the shown rows' order
    expect(vi.mocked(port.set).mock.lastCall?.[0]).toEqual([
      'docs/notes.txt',
      'docs/plan.txt',
      'docs/todo.txt',
      'archive/draft.txt',
    ]);
    expect(sel()).not.toContain('pictures/cover.png');
  });

  it('extend keeps the anchor: a second Shift ranges from the same row, either way', () => {
    const { list, sel } = app();
    list.click('pictures/cover.png');
    list.extend('source/util.ts');
    expect(sel()).toEqual(['pictures/cover.png', 'pictures/map.png', 'source/main.ts', 'source/util.ts']);
    expect(list.anchor).toBe('pictures/cover.png');
    list.extend('docs/plan.txt');
    expect(sel()).toEqual(['docs/plan.txt', 'docs/todo.txt', 'pictures/cover.png']);
  });

  it('extend is one set call, in the rows’ order', () => {
    const { list, port } = app();
    list.click('source/util.ts');
    vi.mocked(port.set).mockClear();
    list.extend('pictures/cover.png');
    expect(port.set).toHaveBeenCalledTimes(1);
    expect(vi.mocked(port.set).mock.calls[0][0]).toEqual([
      'pictures/cover.png',
      'pictures/map.png',
      'source/main.ts',
      'source/util.ts',
    ]);
  });

  it('an anchor filtered out makes the next Shift a click', () => {
    const { list, shown, sel } = app();
    list.click('pictures/map.png');
    shown.filter = 'txt';
    list.extend('docs/todo.txt');
    expect(sel()).toEqual(['docs/todo.txt']);
    expect(list.anchor).toBe('docs/todo.txt');
  });

  it('a Shift on a hidden row changes nothing: no selection, no anchor on it', () => {
    const { list, shown, sel, port } = app();
    list.click('docs/notes.txt');
    shown.filter = 'txt';
    vi.mocked(port.set).mockClear();
    list.extend('source/main.ts');
    expect(port.set).not.toHaveBeenCalled();
    expect(sel()).toEqual(['docs/notes.txt']);
    expect(list.anchor).toBe('docs/notes.txt');
    // with no anchor too
    list.escape();
    list.extend('source/main.ts');
    expect(port.set).not.toHaveBeenCalled();
    expect(list.anchor).toBeUndefined();
  });

  it('a Shift move (extendFrom) ranges from the anchor; with none shown, from the row moved from', () => {
    const { list, shown, sel } = app();
    list.extendFrom('docs/plan.txt', 'docs/todo.txt');
    expect(sel()).toEqual(['docs/plan.txt', 'docs/todo.txt']);
    expect(list.anchor).toBe('docs/plan.txt');
    // the anchor kept: the next move ranges from it, not from the row moved from
    list.extendFrom('docs/todo.txt', 'pictures/cover.png');
    expect(sel()).toEqual(['docs/plan.txt', 'docs/todo.txt', 'pictures/cover.png']);
    // the anchor filtered out: from the row moved from
    shown.filter = 'pictures';
    list.extendFrom('pictures/cover.png', 'pictures/map.png');
    expect(sel()).toEqual(['pictures/cover.png', 'pictures/map.png']);
    // no row moved from (a head): a click
    list.escape();
    list.extendFrom(undefined, 'pictures/map.png');
    expect(sel()).toEqual(['pictures/map.png']);
  });

  it('Mod+A selects the shown rows; Escape clears and then goes on', () => {
    const { list, shown, sel, port } = app();
    shown.filter = 'source';
    list.all();
    expect(sel()).toEqual(['source/main.ts', 'source/util.ts']);
    expect(list.escape()).toBe(true);
    expect(sel()).toEqual([]);
    expect(port.clear).toHaveBeenCalledTimes(1);
    // already empty: not taken, so the next rung gets it (keys K2)
    expect(list.escape()).toBe(false);
    expect(port.clear).toHaveBeenCalledTimes(1);
  });

  it('all passes the shown rows in their order, a copy of the app’s array', () => {
    const rows = ['b', 'a', 'c'];
    const { port } = app();
    const list = new ListSelection({ port, rows: () => rows });
    list.all();
    const passed = vi.mocked(port.set).mock.calls[0][0];
    expect(passed).toEqual(['b', 'a', 'c']);
    expect(passed).not.toBe(rows);
  });

  it('Escape forgets the anchor: the next Shift acts as a click', () => {
    const { list, sel } = app();
    list.click('docs/notes.txt');
    list.escape();
    expect(list.anchor).toBeUndefined();
    list.extend('docs/todo.txt');
    expect(sel()).toEqual(['docs/todo.txt']);
  });

  it('the app’s selectOne replaces a click’s set', () => {
    const { port, value } = app();
    const selectOne = vi.fn();
    const list = new ListSelection({ port, rows: () => Files, selectOne });
    list.click('docs/plan.txt');
    expect(selectOne).toHaveBeenCalledWith('docs/plan.txt');
    expect(port.set).not.toHaveBeenCalled();
    expect(list.anchor).toBe('docs/plan.txt');
    // a Shift with no anchor is a click too
    list.escape();
    list.extend('docs/todo.txt');
    expect(selectOne).toHaveBeenLastCalledWith('docs/todo.txt');
    expect(value.value.size).toBe(0);
  });

  it('reads the selection the app holds: a toggle after another writer keeps that writer’s members', () => {
    const { list, value, sel } = app();
    value.set(new Set(['source/main.ts'])); // the canvas picked it
    list.toggle('docs/plan.txt');
    expect(sel()).toEqual(['docs/plan.txt', 'source/main.ts']);
  });
});

describe('fromPointer and fromKey', () => {
  /** A text field as the keymap sees one: a tag and a type, or contenteditable. */
  const field = (tagName: string, extra: Record<string, unknown> = {}) => ({
    tagName,
    getAttribute: () => null,
    ...extra,
  });
  const row = { tagName: 'DIV', getAttribute: () => null };

  for (const mac of [true, false]) {
    const mod = mac ? { metaKey: true } : { ctrlKey: true };
    const other = mac ? { ctrlKey: true } : { metaKey: true };
    describe(mac ? 'on a Mac (Mod is ⌘)' : 'elsewhere (Mod is Ctrl)', () => {
      it('a press: plain clicks, Mod toggles, Shift extends', () => {
        const { list, sel, value } = app();
        expect(list.fromPointer({ button: 0 }, 'docs/notes.txt', mac)).toBe(true);
        expect(sel()).toEqual(['docs/notes.txt']);
        expect(list.fromPointer({ button: 0, ...mod }, 'docs/todo.txt', mac)).toBe(true);
        expect(sel()).toEqual(['docs/notes.txt', 'docs/todo.txt']);
        expect(list.fromPointer({ button: 0, shiftKey: true }, 'pictures/cover.png', mac)).toBe(true);
        expect(sel()).toEqual(['docs/todo.txt', 'pictures/cover.png']);
        // Shift wins over Mod: the range from the anchor replaces the selection (selection §1)
        // (Finder's adding of the range is not taken: a member outside it is dropped)
        list.click('docs/todo.txt');
        list.fromPointer({ button: 0, shiftKey: true, ...mod }, 'docs/plan.txt', mac);
        expect(sel()).toEqual(['docs/plan.txt', 'docs/todo.txt']);
        // another writer's change forgets the anchor: Shift is then a click
        value.set(new Set(['docs/todo.txt', 'archive/draft.txt']));
        expect(list.anchor).toBeUndefined();
        list.fromPointer({ button: 0, shiftKey: true, ...mod }, 'docs/notes.txt', mac);
        expect(sel()).toEqual(['docs/notes.txt']);
      });

      it('the other modifier is no Mod; a press of another button is not taken', () => {
        const { list, sel } = app();
        list.click('docs/notes.txt');
        const taken = list.fromPointer({ button: 0, ...other }, 'docs/plan.txt', mac);
        // ⌃-click on a Mac is the context menu's; ⊞-click elsewhere a plain click
        expect(taken).toBe(!mac);
        expect(sel()).toEqual([mac ? 'docs/notes.txt' : 'docs/plan.txt']);
        expect(list.fromPointer({ button: 2 }, 'source/main.ts', mac)).toBe(false);
        expect(list.fromPointer({ button: 1 }, 'source/main.ts', mac)).toBe(false);
        expect(sel()).not.toContain('source/main.ts');
      });

      it('any ⌃-press on a Mac is the context menu’s, with Shift or ⌘ too; elsewhere Ctrl is Mod', () => {
        const { list, sel } = app();
        list.click('docs/notes.txt');
        const ctrlShift = list.fromPointer({ button: 0, ctrlKey: true, shiftKey: true }, 'docs/todo.txt', mac);
        expect(ctrlShift).toBe(!mac);
        expect(sel()).toEqual(mac ? ['docs/notes.txt'] : ['docs/notes.txt', 'docs/plan.txt', 'docs/todo.txt']);
        list.click('docs/notes.txt');
        const ctrlMeta = list.fromPointer({ button: 0, ctrlKey: true, metaKey: true }, 'docs/plan.txt', mac);
        expect(ctrlMeta).toBe(!mac);
        // elsewhere Ctrl is Mod (⊞ is no modifier): a toggle
        expect(sel()).toEqual(mac ? ['docs/notes.txt'] : ['docs/notes.txt', 'docs/plan.txt']);
      });

      it('Mod+A selects the shown rows, Escape clears and then goes on', () => {
        const { list, sel } = app();
        expect(list.fromKey({ key: 'a', ...mod, target: row }, mac)).toBe(true);
        expect(sel().length).toBe(Files.length);
        expect(list.fromKey({ key: 'A', ...mod, shiftKey: true, target: row }, mac)).toBe(false);
        expect(list.fromKey({ key: 'a', ...other, target: row }, mac)).toBe(false);
        expect(list.fromKey({ key: 'a', target: row }, mac)).toBe(false);
        expect(list.fromKey({ key: 'Escape', target: row }, mac)).toBe(true);
        expect(sel()).toEqual([]);
        // already empty: not taken, so the next rung gets it
        expect(list.fromKey({ key: 'Escape', target: row }, mac)).toBe(false);
        expect(list.fromKey({ key: 'x', ...mod, target: row }, mac)).toBe(false);
      });

      it('Mod+A by its code on another layout', () => {
        const { list, sel } = app();
        expect(list.fromKey({ key: 'ф', code: 'KeyA', ...mod, target: row }, mac)).toBe(true);
        expect(sel().length).toBe(Files.length);
      });

      it('a text field keeps its own keys', () => {
        const { list, sel } = app();
        list.click('docs/notes.txt');
        for (const target of [
          field('INPUT', { type: 'text' }),
          field('INPUT'),
          field('TEXTAREA'),
          field('DIV', { isContentEditable: true }),
        ]) {
          expect(list.fromKey({ key: 'a', ...mod, target }, mac)).toBe(false);
          expect(list.fromKey({ key: 'Escape', target }, mac)).toBe(false);
        }
        // across a shadow root, the path's first item is the field
        expect(
          list.fromKey({ key: 'a', ...mod, target: row, composedPath: () => [field('INPUT') as never] }, mac),
        ).toBe(false);
        expect(sel()).toEqual(['docs/notes.txt']);
        // a checkbox types nothing: the list's keys
        expect(list.fromKey({ key: 'a', ...mod, target: field('INPUT', { type: 'checkbox' }) }, mac)).toBe(true);
      });

      it('a repeat, a key another handler took and an IME’s Process are not taken (the command manager’s rules)', () => {
        const { list, sel, port } = app();
        list.click('docs/notes.txt');
        vi.mocked(port.set).mockClear();
        expect(list.fromKey({ key: 'a', ...mod, repeat: true, target: row }, mac)).toBe(false);
        expect(list.fromKey({ key: 'a', ...mod, defaultPrevented: true, target: row }, mac)).toBe(false);
        expect(port.set).not.toHaveBeenCalled();
        expect(list.fromKey({ key: 'Escape', defaultPrevented: true, target: row }, mac)).toBe(false);
        expect(list.fromKey({ key: 'Escape', repeat: true, target: row }, mac)).toBe(false);
        expect(list.fromKey({ key: 'Process', target: row }, mac)).toBe(false);
        expect(sel()).toEqual(['docs/notes.txt']);
      });

      it('an IME composing keeps its keys', () => {
        const { list } = app();
        list.click('docs/notes.txt');
        expect(list.fromKey({ key: 'Escape', isComposing: true, target: row }, mac)).toBe(false);
      });
    });
  }

  it('reads the platform from KeyPlatform when not given', async () => {
    const { KeyPlatform } = await import('../../../keys/keys.js');
    const was = KeyPlatform.mac;
    try {
      const { list, sel } = app();
      list.click('docs/notes.txt');
      KeyPlatform.mac = true;
      list.fromPointer({ button: 0, metaKey: true }, 'docs/plan.txt');
      expect(sel()).toEqual(['docs/notes.txt', 'docs/plan.txt']);
      KeyPlatform.mac = false;
      list.fromPointer({ button: 0, metaKey: true }, 'docs/todo.txt');
      expect(sel()).toEqual(['docs/todo.txt']);
    } finally {
      KeyPlatform.mac = was;
    }
  });

  it('a disabled row is taken by no way in: a press, a toggle, a range from it, over it and onto it', () => {
    const value = new State<ReadonlySet<string>>(new Set(['docs/notes.txt']));
    const set = vi.fn((keys: readonly string[]) => value.set(new Set(keys)));
    const selectOne = vi.fn();
    const port: SelectionPort<string> = { value, set, clear: () => value.set(new Set()) };
    const off = new Set(['docs/plan.txt', 'docs/todo.txt']);
    const disabled = (k: string) => off.has(k);
    const list = new ListSelection({ port, rows: () => Files, disabled });
    for (const e of [{}, { shiftKey: true }, { ctrlKey: true }]) {
      expect(list.fromPointer(e, 'docs/plan.txt', false)).toBe(false);
    }
    list.click('docs/plan.txt');
    list.toggle('docs/plan.txt');
    list.extend('docs/plan.txt');
    new ListSelection({ port, rows: () => Files, disabled, selectOne }).click('docs/plan.txt');
    // keys from one disabled row to the next: a range that takes none
    list.extendFrom('docs/plan.txt', 'docs/todo.txt');
    new ListSelection({ port, rows: () => ['docs/plan.txt'], disabled }).all();
    expect(set).not.toHaveBeenCalled();
    expect(selectOne).not.toHaveBeenCalled();
    // the anchor stays where it was pressed
    list.click('docs/notes.txt');
    list.fromPointer({}, 'docs/todo.txt', false);
    expect(list.anchor).toBe('docs/notes.txt');
    list.extendFrom('docs/notes.txt', 'docs/todo.txt');
    expect([...value.value]).toEqual(['docs/notes.txt']);
    list.fromPointer({ shiftKey: true }, 'pictures/cover.png', false);
    expect([...value.value]).toEqual(['docs/notes.txt', 'pictures/cover.png']);
  });
});
