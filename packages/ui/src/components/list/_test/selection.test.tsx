/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { KeyPlatform } from '../../../commands/keys.js';
import { flush } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { mountList } from './mount.js';

// The grouped list's selection (list §3, selection §1): the grammar over the rows as shown (open groups, in order),
// through the app's port; members drawn as one block, a lit row the lit step, the hovered row written and read back.

let mac: boolean;
beforeEach(() => {
  mac = KeyPlatform.mac;
  KeyPlatform.mac = false;
});
afterEach(() => {
  KeyPlatform.mac = mac;
  document.body.innerHTML = '';
});

function mountSelecting(spec: Record<string, number>, members: string[] = []) {
  const selected = state<ReadonlySet<string>>(new Set(members));
  const port = {
    value: selected,
    set: (k: readonly string[]) => selected.set(new Set(k)),
    clear: () => selected.set(new Set()),
  };
  const t = mountList(spec, { selection: port });
  const press = (id: string, init: MouseEventInit = {}) => {
    t.item(id)!.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true, ...init }));
    flush();
  };
  const key = (on: HTMLElement, init: KeyboardEventInit) => {
    const e = new KeyboardEvent('keydown', { bubbles: true, cancelable: true, ...init });
    on.dispatchEvent(e);
    flush();
    return e;
  };
  const members_ = () => [...selected.value].sort();
  const drawn = () =>
    [...t.list.querySelectorAll<HTMLElement>('[role="treeitem"][aria-selected="true"]')].map(
      (el) => el.closest<HTMLElement>('[data-entry]')!.dataset.entry,
    );
  return { ...t, selected, press, key, members: members_, drawn };
}

describe('GroupedList selection', () => {
  it('Shift+Home and Shift+End from the list itself (its focused row gone) range from the anchor', () => {
    const t = mountSelecting({ a: 2, b: 2 });
    t.press('a1');
    const content = t.list.closest('[role="tree"]') ?? t.list;
    const e = t.key(content as HTMLElement, { key: 'End', shiftKey: true });
    expect(e.defaultPrevented).toBe(true);
    expect(t.members()).toEqual(['a1', 'b0', 'b1']);
    t.key(content as HTMLElement, { key: 'Home', shiftKey: true });
    expect(t.members()).toEqual(['a0', 'a1']);
    t.dispose();
  });

  it('is multiselectable; each row says whether it is a member; heads are not selectable', () => {
    const t = mountSelecting({ a: 2, b: 2 }, ['a1', 'b0']);
    expect(t.list.getAttribute('aria-multiselectable')).toBe('true');
    expect(t.drawn()).toEqual(['r:a1', 'r:b0']);
    expect(t.head('a')!.hasAttribute('aria-selected')).toBe(false);
    t.dispose();
  });

  it('a click selects alone, Shift ranges over the rows shown (across groups, not folded ones), Mod toggles', () => {
    const t = mountSelecting({ a: 2, b: 2, c: 2 });
    t.press('a1');
    expect(t.members()).toEqual(['a1']);
    t.press('c0', { shiftKey: true });
    expect(t.members()).toEqual(['a1', 'b0', 'b1', 'c0']);
    t.press('b1', { ctrlKey: true });
    expect(t.members()).toEqual(['a1', 'b0', 'c0']);
    // a folded group's rows are not shown: a range passes over them
    t.head('b')!.click();
    flush();
    t.press('a0');
    t.press('c1', { shiftKey: true });
    expect(t.members()).toEqual(['a0', 'a1', 'c0', 'c1']);
    t.dispose();
  });

  it('Shift+↑↓ moves the focus row by row, over heads, extending the selection from the anchor', () => {
    const t = mountSelecting({ a: 3, b: 2, c: 1 });
    const key = (k: string, init: KeyboardEventInit = {}) =>
      t.key(document.activeElement as HTMLElement, { key: k, ...init });
    t.press('a0');
    // the focus moved on by plain arrows: the range starts at the anchor, not where the focus is
    key('ArrowDown');
    key('ArrowDown');
    expect(document.activeElement).toBe(t.item('a2'));
    expect(key('ArrowDown', { shiftKey: true }).defaultPrevented).toBe(true);
    expect(document.activeElement).toBe(t.item('b0'));
    expect(t.members()).toEqual(['a0', 'a1', 'a2', 'b0']);
    key('ArrowUp', { shiftKey: true });
    key('ArrowUp', { shiftKey: true });
    expect(document.activeElement).toBe(t.item('a1'));
    expect(t.members()).toEqual(['a0', 'a1']);
    // a folded group's rows are not shown: a Shift move passes over them and its head
    t.head('b')!.click();
    flush();
    t.press('a2');
    key('ArrowDown', { shiftKey: true });
    expect(document.activeElement).toBe(t.item('c0'));
    expect(t.members()).toEqual(['a2', 'c0']);
    // past the last row it stays
    key('ArrowDown', { shiftKey: true });
    expect(document.activeElement).toBe(t.item('c0'));
    t.dispose();
  });

  it('Shift+↑↓ with no anchor ranges from the row the focus was on; from a head, it selects the row moved to', () => {
    const t = mountSelecting({ a: 3, b: 1 });
    const key = (k: string, init: KeyboardEventInit = {}) =>
      t.key(document.activeElement as HTMLElement, { key: k, ...init });
    t.item('a1')!.focus();
    key('ArrowDown', { shiftKey: true });
    expect(t.members()).toEqual(['a1', 'a2']);
    key('Escape');
    t.head('b')!.focus();
    key('ArrowDown', { shiftKey: true });
    expect(document.activeElement).toBe(t.item('b0'));
    expect(t.members()).toEqual(['b0']);
    t.dispose();
  });

  it('a tap focuses the row tapped: the focus a touch sends after its pointerup is not sent on to the last member', () => {
    const t = mountSelecting({ a: 3 }, ['a2']);
    const a0 = t.item('a0')!;
    // a touch: pointerdown, pointerup, then the compatibility mousedown's focus, then the click
    a0.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    document.dispatchEvent(new PointerEvent('pointerup', { bubbles: true }));
    a0.focus();
    flush();
    expect(document.activeElement).toBe(a0);
    t.press('a0');
    expect(document.activeElement).toBe(a0);
    expect(t.members()).toEqual(['a0']);
    // the press over: a later focus coming in rings the last member again
    a0.blur();
    t.selected.set(new Set(['a1']));
    flush();
    a0.focus();
    flush();
    expect(document.activeElement).toBe(t.item('a1'));
    t.dispose();
  });

  it('Mod+A takes every shown row; Escape clears, then goes on', () => {
    const t = mountSelecting({ a: 2, b: 1 });
    t.press('a0');
    const all = t.key(t.item('a0')!, { key: 'a', ctrlKey: true });
    expect(all.defaultPrevented).toBe(true);
    expect(t.members()).toEqual(['a0', 'a1', 'b0']);
    expect(t.key(t.item('a0')!, { key: 'Escape' }).defaultPrevented).toBe(true);
    expect(t.members()).toEqual([]);
    expect(t.key(t.item('a0')!, { key: 'Escape' }).defaultPrevented).toBe(false);
    t.dispose();
  });

  it('members next to each other are one block (`data-block`); a head or an open body breaks the run', () => {
    const t = mountSelecting({ a: 3, b: 1 }, ['a0', 'a1', 'a2', 'b0']);
    const block = (id: string) => t.item(id)!.getAttribute('data-block');
    expect([block('a0'), block('a1'), block('a2'), block('b0')]).toEqual(['first', 'middle', 'last', null]);
    t.selected.set(new Set(['a0', 'a2']));
    flush();
    expect([block('a0'), block('a1'), block('a2')]).toEqual([null, null, null]);
    t.dispose();
  });

  it('writes the hovered row on a pointer over it, and lights the row a hover elsewhere names', () => {
    const hovered = state<string | undefined>(undefined);
    const t = mountList({ a: 2 }, { hovered });
    t.item('a1')!.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
    expect(hovered.value).toBe('a1');
    t.list.dispatchEvent(new PointerEvent('pointerleave'));
    expect(hovered.value).toBeUndefined();
    hovered.set('a0');
    flush();
    expect(t.item('a0')!.hasAttribute('data-hover')).toBe(true);
    expect(t.item('a1')!.hasAttribute('data-hover')).toBe(false);
    t.dispose();
  });
});

describe('GroupedList selection keys from inside', () => {
  it('Escape and Mod+A on a body, a control in it, or a row’s trailing button are theirs: the selection stays', () => {
    KeyPlatform.mac = false;
    const selected = state<ReadonlySet<string>>(new Set(['a1']));
    const t = mountList(
      { a: 2 },
      {
        selection: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
        opened: state<ReadonlySet<string>>(new Set(['a0'])),
        detail: () => <button type="button">Edit</button>,
        render: (r) => ({ label: r.id, trailing: <button type="button" aria-label={`More ${r.id}`} /> }),
      },
    );
    const keys = (on: Element) => {
      for (const init of [{ key: 'Escape' }, { key: 'a', ctrlKey: true }]) {
        const e = new KeyboardEvent('keydown', { bubbles: true, cancelable: true, ...init });
        on.dispatchEvent(e);
        flush();
        expect(e.defaultPrevented).toBe(false);
      }
    };
    keys(t.detail('a0')!.querySelector('button')!);
    keys(t.detail('a0')!);
    keys(t.item('a0')!.querySelector('button')!);
    expect([...selected.value]).toEqual(['a1']);
    // from the row itself, the list's
    t.item('a0')!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    flush();
    expect(selected.value.size).toBe(0);
    t.dispose();
  });
});
