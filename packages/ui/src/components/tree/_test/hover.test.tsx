/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { Tree } from '../tree.js';

// A hovered row the app sets (tree §1): written on a pointer over a row (delegated), only when it changes; read back to
// light the row a hover elsewhere names.

interface Row {
  readonly id: string;
}

afterEach(() => {
  document.body.innerHTML = '';
});

function mount() {
  const rows = state<readonly Row[]>(['a', 'b', 'c', 'd'].map((id) => ({ id })));
  const hovered = state<string | undefined>(undefined);
  const writes: (string | undefined)[] = [];
  hovered.listen((k) => writes.push(k));
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(
    () => <Tree rows={rows} rowKey={(r) => r.id} level={() => 0} hovered={hovered} render={(r) => ({ label: r.id })} />,
    container,
  );
  flush();
  const tree = container.querySelector<HTMLElement>('[role="tree"]')!;
  const item = (id: string) => container.querySelector<HTMLElement>(`[data-tree-key="${id}"] [role="treeitem"]`)!;
  const over = (el: Element) => el.dispatchEvent(new Event('pointerover', { bubbles: true }));
  const lit = () => [...container.querySelectorAll<HTMLElement>('[data-hover]')].map((el) => el.textContent);
  return { rows, hovered, writes, tree, item, over, lit, dispose };
}

describe('Tree hovered', () => {
  it('a pointer over a row writes its key, once while it stays on the row; leaving clears it', () => {
    const t = mount();
    t.over(t.item('b'));
    // over the row's parts (its label): the same row, nothing written
    t.over(t.item('b').querySelector('[data-tip-part]') ?? t.item('b').firstElementChild!);
    t.over(t.item('b'));
    expect(t.writes).toEqual(['b']);
    t.over(t.item('c'));
    t.tree.dispatchEvent(new Event('pointerleave'));
    t.tree.dispatchEvent(new Event('pointerleave'));
    expect(t.writes).toEqual(['b', 'c', undefined]);
    t.dispose();
  });

  it('lights the row a hover elsewhere names, in place; follows it to the next, and to none', () => {
    const t = mount();
    const c = t.item('c');
    t.hovered.set('c');
    flush();
    expect(c.hasAttribute('data-hover')).toBe(true);
    expect(t.lit()).toHaveLength(1);
    t.hovered.set('a');
    flush();
    expect(c.hasAttribute('data-hover')).toBe(false);
    expect(t.item('a').hasAttribute('data-hover')).toBe(true);
    // the same element: no row made again
    expect(t.item('c')).toBe(c);
    t.hovered.set(undefined);
    flush();
    expect(t.lit()).toHaveLength(0);
    t.dispose();
  });

  it('a row made again while named is lit too', () => {
    const t = mount();
    t.hovered.set('d');
    flush();
    t.rows.set(['a', 'b', 'c', 'd'].map((id) => ({ id })));
    flush();
    expect(t.item('d').hasAttribute('data-hover')).toBe(true);
    expect(t.lit()).toHaveLength(1);
    t.dispose();
  });
  it('what it wrote is cleared when its row leaves the rows, and when the tree goes; another writer’s is kept', () => {
    const t = mount();
    t.over(t.item('b'));
    expect(t.hovered.value).toBe('b');
    t.rows.set(['a', 'c', 'd'].map((id) => ({ id })));
    flush();
    expect(t.hovered.value).toBeUndefined();
    // a hover elsewhere (the canvas) naming a row that goes: not this list's to clear
    t.hovered.set('c');
    t.rows.set(['a', 'd'].map((id) => ({ id })));
    flush();
    expect(t.hovered.value).toBe('c');
    t.over(t.item('d'));
    expect(t.hovered.value).toBe('d');
    t.dispose();
    expect(t.hovered.value).toBeUndefined();
  });

  it('disposed while another writer’s hover is current: kept', () => {
    const t = mount();
    t.over(t.item('a'));
    t.hovered.set('z');
    t.dispose();
    expect(t.hovered.value).toBe('z');
  });
});
