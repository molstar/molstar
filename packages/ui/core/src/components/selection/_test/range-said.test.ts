/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A range's count (selection §1): the rows the range asked the port for, said by the announcer from the focus; nothing
// when none were taken (an empty list, every row disabled).

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flushAnnouncements } from '../../../dom/announce.js';
import { announcerRegion } from '../../../testing/announcer.js';
import { ListSelection, type SelectionPort } from '../list-selection.js';

afterEach(() => {
  flushAnnouncements();
  document.body.innerHTML = '';
});

function port(): SelectionPort<string> {
  const value = new State<ReadonlySet<string>>(new Set());
  return { value, set: (keys) => value.set(new Set(keys)), clear: () => value.set(new Set()) };
}

/** Mod+A on the platform: ⌘ on a Mac, Ctrl elsewhere. */
const modA = (mac: boolean) => new KeyboardEvent('keydown', { key: 'a', code: 'KeyA', ctrlKey: !mac, metaKey: mac });

/** What was said, read and emptied. */
function heard(): string[] {
  flushAnnouncements();
  const region = announcerRegion();
  const out = [...(region?.children ?? [])].map((c) => c.textContent ?? '');
  region?.replaceChildren();
  return out;
}

describe('a range’s count said', () => {
  it('Mod+A on an empty or all-disabled list says nothing; on rows, their count', () => {
    for (const mac of [false, true]) {
      expect(new ListSelection({ port: port(), rows: () => [] }).fromKey(modA(mac), mac)).toBe(true);
      expect(heard()).toEqual([]);
      const off = new ListSelection({ port: port(), rows: () => ['a', 'b'], disabled: () => true });
      expect(off.fromKey(modA(mac), mac)).toBe(true);
      expect(heard()).toEqual([]);
      new ListSelection({ port: port(), rows: () => ['a', 'b'] }).fromKey(modA(mac), mac);
      expect(heard()).toEqual(['2 selected']);
    }
  });

  it('the count is the rows the range asked for, though the app’s port lands another', () => {
    // a port that keeps a member of its own: the range said is the one asked
    const value = new State<ReadonlySet<string>>(new Set(['pinned']));
    const odd: SelectionPort<string> = {
      value,
      set: (keys) => value.set(new Set(['pinned', ...keys])),
      clear: () => value.set(new Set(['pinned'])),
    };
    const list = new ListSelection({ port: odd, rows: () => ['a', 'b', 'c'], said: (n) => `${n} rows` });
    list.click('a');
    list.extendFrom('a', 'c', true);
    expect(value.value.size).toBe(4);
    expect(heard()).toEqual(['3 rows']);
  });
});
