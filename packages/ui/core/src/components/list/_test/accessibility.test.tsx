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
import { axeViolations } from '../../../testing/axe.js';
import { mountList } from './mount.js';

// A grouped list in a tree's roles (list §3): a row's level and place in its group, a body a treeitem a level under
// its row (reached by the keys as any item); axe over it.

afterEach(() => {
  document.body.innerHTML = '';
});

describe('GroupedList accessibility', () => {
  it('a row says its level and its place in its group, whatever the window holds', () => {
    const t = mountList({ a: 3, b: 2 });
    const r = t.item('a1')!;
    expect([r.getAttribute('aria-level'), r.getAttribute('aria-posinset'), r.getAttribute('aria-setsize')]).toEqual([
      '2',
      '2',
      '3',
    ]);
    // a row filtered out: the places of the rows after it follow
    t.groups.set([{ key: 'a', label: 'A', rows: [{ id: 'a0' }, { id: 'a2' }] }]);
    flush();
    expect([t.item('a2')!.getAttribute('aria-posinset'), t.item('a2')!.getAttribute('aria-setsize')]).toEqual([
      '2',
      '2',
    ]);
    t.dispose();
  });

  it('a body is a treeitem a level under its row, reached by the keys: → from its row, ← back', () => {
    const t = mountList(
      { a: 2 },
      { opened: state<ReadonlySet<string>>(new Set(['a0'])), detail: () => <p>About it</p> },
    );
    const body = t.detail('a0')!;
    expect(body.getAttribute('role')).toBe('treeitem');
    expect(body.getAttribute('aria-level')).toBe('3');
    t.item('a0')!.focus();
    const key = (k: string) => {
      document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));
      flush();
    };
    key('ArrowRight');
    expect(document.activeElement).toBe(body);
    key('ArrowDown');
    expect(document.activeElement).toBe(t.item('a1'));
    key('ArrowUp');
    expect(document.activeElement).toBe(body);
    key('ArrowLeft');
    expect(document.activeElement).toBe(t.item('a0'));
    t.dispose();
  });

  it('passes axe with groups, an open body and a selection', async () => {
    const selected = state<ReadonlySet<string>>(new Set(['a1']));
    const t = mountList(
      { a: 3, b: 2 },
      {
        opened: state<ReadonlySet<string>>(new Set(['a0'])),
        detail: () => (
          <p>
            A body <button type="button">Edit</button>
          </p>
        ),
        selection: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
      },
    );
    expect(await axeViolations(t.list.closest('div')!.parentElement!)).toBe('');
    t.dispose();
  });
});
