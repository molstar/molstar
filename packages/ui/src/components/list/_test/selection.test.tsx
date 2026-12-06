/** @vitest-environment jsdom */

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
