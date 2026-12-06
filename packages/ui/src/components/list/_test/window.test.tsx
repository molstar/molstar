/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../../dom/index.js';
import { state } from '../../../state.js';
import type { GroupedListHandle } from '../grouped-list.js';
import { mountList } from './mount.js';

// The grouped list virtualized (list §2): only the window's entries in the DOM, a head with its group while any of
// its rows shows (it sticks); a tree's keys (list §3); filtered to nothing, one empty line; a focused row folded
// away or a focused body closed gives the focus to its head (dom §7).

afterEach(() => {
  document.body.innerHTML = '';
});

const press = (on: Element | null, key: string) => {
  const e = new KeyboardEvent('keydown', { key, bubbles: true, cancelable: true });
  on!.dispatchEvent(e);
  flush();
  return e;
};

describe('GroupedList window', () => {
  it('has only the window’s rows in the DOM; a head stays with its group while its rows show', () => {
    let handle!: GroupedListHandle;
    const t = mountList({ a: 1000, b: 5 }, { ref: (h) => (handle = h) });
    const rows = () => t.list.querySelectorAll('[data-row-key]').length;
    expect(rows()).toBeGreaterThan(20);
    expect(rows()).toBeLessThan(200);
    // the column is as tall as every head and row
    expect(t.list.style.height).toBe(`${2 * 24 + 1005 * 24}px`);
    handle.scrollToRow('a900');
    expect(t.item('a900')).not.toBeNull();
    expect(t.item('a0')).toBeNull();
    expect(rows()).toBeLessThan(200);
    // its head is in the DOM, first in its group's box, which is as tall as the group: it sticks while the group scrolls
    const head = t.head('a')!;
    expect(head.parentElement!.firstElementChild).toBe(head);
    expect(head.parentElement!.style.height).toBe(`${1001 * 24}px`);
    // placed by its top, never a transform: a sticky head reads its box's place in the layout, which a transform leaves
    expect(head.parentElement!.style.top).toBe('0px');
    expect(head.parentElement!.style.transform).toBe('');
    handle.scrollToRow('b4');
    expect(t.item('b4')).not.toBeNull();
    t.dispose();
  });

  it('scrollToRow opens the row’s folded group', () => {
    let handle!: GroupedListHandle;
    const folded = state<ReadonlySet<string>>(new Set(['b']));
    const t = mountList({ a: 3, b: 3 }, { folded, ref: (h) => (handle = h) });
    handle.scrollToRow('b2');
    expect(folded.value.has('b')).toBe(false);
    expect(t.item('b2')).not.toBeNull();
    t.dispose();
  });

  it('a tree’s keys: ↑ ↓ Home End move over heads and rows; → opens, ← closes or goes to the head', () => {
    const t = mountList({ a: 2, b: 2 }, { detail: (r) => r.value.id });
    t.head('a')!.focus();
    press(document.activeElement, 'ArrowDown');
    expect(document.activeElement).toBe(t.item('a0'));
    press(document.activeElement, 'End');
    expect(document.activeElement).toBe(t.item('b1'));
    press(document.activeElement, 'Home');
    expect(document.activeElement).toBe(t.head('a'));
    // ← on an open head closes it; → opens it again
    press(document.activeElement, 'ArrowLeft');
    expect(t.head('a')!.getAttribute('aria-expanded')).toBe('false');
    press(document.activeElement, 'ArrowDown');
    expect(document.activeElement).toBe(t.head('b'));
    press(t.head('a'), 'ArrowRight');
    expect(t.head('a')!.getAttribute('aria-expanded')).toBe('true');
    // → on a row opens its body, ← closes it, ← again goes to its head
    t.item('a1')!.focus();
    press(document.activeElement, 'ArrowRight');
    expect(t.detail('a1')).not.toBeNull();
    press(document.activeElement, 'ArrowLeft');
    expect(t.detail('a1')).toBeNull();
    press(document.activeElement, 'ArrowLeft');
    expect(document.activeElement).toBe(t.head('a'));
    t.dispose();
  });

  it('Enter and Space on a head fold it', () => {
    const t = mountList({ a: 2 });
    t.head('a')!.focus();
    expect(press(t.head('a'), 'Enter').defaultPrevented).toBe(true);
    expect(t.head('a')!.getAttribute('aria-expanded')).toBe('false');
    press(t.head('a'), ' ');
    expect(t.head('a')!.getAttribute('aria-expanded')).toBe('true');
    t.dispose();
  });

  it('filtered to nothing: no heads, its empty line once', () => {
    const t = mountList({ a: 2, b: 1 }, { empty: 'No matches' });
    const line = () =>
      [...t.list.children].filter((el) => !el.hasAttribute('hidden') && el.textContent === 'No matches');
    expect(line()).toHaveLength(0);
    t.groups.set([
      { key: 'a', label: 'A', rows: [] },
      { key: 'b', label: 'B', rows: [] },
    ]);
    flush();
    expect(t.shown()).toEqual([]);
    expect(line()).toHaveLength(1);
    t.groups.set([]);
    flush();
    expect(line()).toHaveLength(1);
    t.groups.set([{ key: 'a', label: 'A', rows: [{ id: 'a0' }] }]);
    flush();
    expect(line()).toHaveLength(0);
    expect(t.shown()).toEqual(['g:a', 'r:a0']);
    t.dispose();
  });

  it('a focused row folded away gives the focus to its head (a key on its own control folds the group)', () => {
    const folded = state<ReadonlySet<string>>(new Set());
    const fold = (e: KeyboardEvent) => {
      if (e.key === 'Enter') folded.set(new Set(['a']));
    };
    const t = mountList(
      { a: 2, b: 1 },
      {
        folded,
        render: (r) => ({
          label: r.id,
          trailing: <button type="button" aria-label={`Fold ${r.id}`} onKeyDown={fold} />,
        }),
      },
    );
    const button = t.item('a1')!.querySelector('button')!;
    button.focus();
    expect(document.activeElement).toBe(button);
    press(button, 'Enter');
    expect(t.item('a1')).toBeNull();
    expect(document.activeElement).toBe(t.head('a'));
    t.dispose();
  });

  it('a focused body closed gives the focus to its row', () => {
    const opened = state<ReadonlySet<string>>(new Set(['a0']));
    const t = mountList(
      { a: 2 },
      {
        opened,
        detail: (r) => (
          <button
            type="button"
            onKeyDown={(e: KeyboardEvent) => {
              if (e.key === 'Enter') opened.set(new Set());
            }}
          >
            Done with {r.value.id}
          </button>
        ),
      },
    );
    const done = t.detail('a0')!.querySelector('button')!;
    done.focus();
    press(done, 'Enter');
    expect(t.detail('a0')).toBeNull();
    expect(document.activeElement).toBe(t.item('a0'));
    t.dispose();
  });

  it('a press on a row focuses it, its ring hidden until a key; Tab into the list rings the last member', () => {
    const selected = state<ReadonlySet<string>>(new Set(['a0', 'b1']));
    const port = {
      value: selected,
      set: (k: readonly string[]) => selected.set(new Set(k)),
      clear: () => selected.set(new Set()),
    };
    const t = mountList({ a: 2, b: 2 }, { selection: port });
    // Tab in from outside: the last member (the last added), not the first row
    const before = document.createElement('button');
    document.body.prepend(before);
    before.focus();
    t.list.focus();
    flush();
    expect(document.activeElement).toBe(t.item('b1'));
    t.list.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    t.item('a1')!.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    document.dispatchEvent(new PointerEvent('pointerup'));
    expect(document.activeElement).toBe(t.item('a1'));
    expect(t.list.hasAttribute('data-pressed')).toBe(true);
    press(t.item('a1'), 'ArrowUp');
    expect(t.list.hasAttribute('data-pressed')).toBe(false);
    expect(document.activeElement).toBe(t.item('a0'));
    t.dispose();
  });

  describe('a focused body whose row leaves gives the focus to a named place (dom §7)', () => {
    const setup = (spec: Record<string, number>) => {
      const t = mountList(spec, {
        opened: state<ReadonlySet<string>>(new Set(['a1'])),
        detail: () => (
          <button type="button" aria-label="Edit">
            Edit
          </button>
        ),
      });
      const button = t.detail('a1')!.querySelector('button')!;
      button.focus();
      expect(document.activeElement).toBe(button);
      return t;
    };
    const rows = (key: string, ids: string[]) => ({ key, label: key, rows: ids.map((id) => ({ id })) });

    it('its row filtered out: the row now in its place', () => {
      const t = setup({ a: 3, b: 1 });
      t.groups.set([rows('a', ['a0', 'a2']), rows('b', ['b0'])]);
      flush();
      expect(document.activeElement).toBe(t.item('a2'));
      t.dispose();
    });

    it('its row removed last in its group: the row before it', () => {
      const t = setup({ a: 2, b: 1 });
      t.groups.set([rows('a', ['a0']), rows('b', ['b0'])]);
      flush();
      expect(document.activeElement).toBe(t.item('a0'));
      t.dispose();
    });

    it('its group folded: the head', () => {
      const t = setup({ a: 2 });
      t.head('a')!.click();
      flush();
      expect(document.activeElement).toBe(t.head('a'));
      t.dispose();
    });

    it('its group removed: the list (its first row)', () => {
      const t = setup({ a: 2, b: 1 });
      t.groups.set([rows('b', ['b0'])]);
      flush();
      expect(document.activeElement).toBe(t.head('b'));
      t.dispose();
    });

    it('scrolled out of the window: kept made, its focus kept', () => {
      let handle!: GroupedListHandle;
      const t = mountList(
        { a: 1000 },
        {
          ref: (h) => (handle = h),
          opened: state<ReadonlySet<string>>(new Set(['a1'])),
          detail: () => <button type="button">Edit</button>,
        },
      );
      const button = t.detail('a1')!.querySelector('button')!;
      button.focus();
      handle.scrollToRow('a900');
      expect(t.item('a900')).not.toBeNull();
      expect(document.activeElement).toBe(button);
      t.dispose();
    });
  });
});
