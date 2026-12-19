/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { KeyPlatform } from '../../../commands/keys.js';
import { flush, render } from '../../../dom/index.js';
import { ListSelection } from '../../../selection/list-selection.js';
import { RowMore } from '../../../shell/view-frame.js';
import { state } from '../../../state.js';
import { Button } from '../../button/button.js';
import { flattenTree } from '../../virtual-list/virtual-list.js';
import { Tree } from '../tree.js';

// A tree's rows as the grammar sees them (tree §1, selection §1): a range and Mod+A over the rows shown (a folded
// node's children and a filter's misses are not); a press on a row's own control (the eye, ⋯) keeps its focus.

interface N {
  readonly id: string;
  readonly kids?: readonly N[];
}

const nodes: readonly N[] = [{ id: 'a', kids: [{ id: 'a1' }, { id: 'a2' }] }, { id: 'b' }, { id: 'c' }, { id: 'd' }];
let mac: boolean;

beforeEach(() => {
  mac = KeyPlatform.mac;
  KeyPlatform.mac = false;
});

afterEach(() => {
  KeyPlatform.mac = mac;
  document.body.innerHTML = '';
});

function mount() {
  const expanded = state<ReadonlySet<string>>(new Set());
  const query = state('');
  const rows = derive([expanded, query], (open, q) =>
    flattenTree(
      nodes,
      (n) => n.kids,
      (n) => open.has(n.id),
    )
      .map((f) => ({ id: f.node.id, depth: f.depth, kids: !!f.node.kids }))
      .filter((r) => !q || r.id !== q),
  );
  const selected = state<ReadonlySet<string>>(new Set());
  const selection = new ListSelection<string>({
    port: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
    rows: () => rows.value.map((r) => r.id),
  });
  const eyes: string[] = [];
  const before = document.createElement('button');
  const container = document.createElement('div');
  document.body.append(before, container);
  const dispose = render(
    () => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={(r) => r.depth}
        expandable={(r) => r.kids}
        expanded={expanded}
        selection={selection}
        render={(r) => ({
          label: r.id,
          trailing: (
            <>
              {/* an eye that lets its click through (the row is picked too) */}
              <Button variant="ghost" size="xs" title={`Eye ${r.id}`} onClick={() => eyes.push(r.id)} />
              <RowMore label={`More ${r.id}`} open={() => {}} />
            </>
          ),
        })}
      />
    ),
    container,
  );
  flush();
  const item = (id: string) => container.querySelector<HTMLElement>(`[data-tree-key="${id}"] [role="treeitem"]`)!;
  const button = (name: string) =>
    [...container.querySelectorAll<HTMLButtonElement>('button')].find((b) =>
      [b.getAttribute('aria-label'), b.getAttribute('data-tip'), b.title].includes(name),
    )!;
  const click = (el: HTMLElement, init: MouseEventInit = {}) => {
    el.dispatchEvent(new MouseEvent('click', { bubbles: true, ...init }));
    flush();
  };
  return { expanded, query, selected, eyes, before, item, button, click, dispose };
}

describe('Tree rows as the grammar sees them', () => {
  it('a range and Mod+A skip a folded node’s children', () => {
    const t = mount();
    t.click(t.item('a'));
    t.click(t.item('c'), { shiftKey: true });
    expect([...t.selected.value]).toEqual(['a', 'b', 'c']);
    t.item('c').dispatchEvent(new KeyboardEvent('keydown', { key: 'a', ctrlKey: true, bubbles: true }));
    flush();
    expect([...t.selected.value]).toEqual(['a', 'b', 'c', 'd']);
    t.expanded.set(new Set(['a']));
    flush();
    t.click(t.item('a'));
    t.click(t.item('b'), { shiftKey: true });
    expect([...t.selected.value]).toEqual(['a', 'a1', 'a2', 'b']);
    t.dispose();
  });

  it('a range skips a filter’s misses', () => {
    const t = mount();
    t.query.set('c');
    flush();
    t.click(t.item('b'));
    t.click(t.item('d'), { shiftKey: true });
    expect([...t.selected.value]).toEqual(['b', 'd']);
    t.dispose();
  });

  it('a press on a row’s own control keeps its focus: the eye (its click let through) and ⋯', () => {
    const t = mount();
    const eye = t.button('Eye b');
    eye.focus();
    t.click(eye);
    expect(t.eyes).toEqual(['b']);
    expect(document.activeElement).toBe(eye);
    const more = t.button('More c');
    more.focus();
    t.click(more);
    expect(document.activeElement).toBe(more);
    // focus elsewhere: a press on the eye does not pull it to the row
    t.before.focus();
    t.click(t.button('Eye d'));
    expect(document.activeElement).toBe(t.before);
    t.dispose();
  });
});
