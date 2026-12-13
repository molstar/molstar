/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { ListSelection } from '../../../selection/list-selection.js';
import { state } from '../../../state.js';
import { flattenTree, keepRows } from '../../virtual-list/virtual-list.js';
import { Tree } from '../tree.js';

// Members as one block (tree §1): each member's place in its run among the rows as shown (`data-block`), whatever
// splits or joins the runs: a node opened between them, a fold playing (its rows in a clip), a filter.

interface N {
  readonly id: string;
  readonly kids?: readonly N[];
}

const nodes: readonly N[] = [
  { id: 'a', kids: [{ id: 'a1' }, { id: 'a2' }, { id: 'a3' }] },
  { id: 'b' },
  { id: 'c' },
  { id: 'd' },
];

afterEach(() => {
  document.body.innerHTML = '';
  delete (Element.prototype as Partial<Element>).animate;
});

/** A Web Animation that plays until the test ends. */
function playForever(this: Element) {
  return { finished: new Promise(() => {}), cancel() {}, reverse() {} } as unknown as Animation;
}

function mount(members: string[], options: { motion?: boolean } = {}) {
  if (options.motion) Element.prototype.animate = playForever as unknown as Element['animate'];
  const expanded = state<ReadonlySet<string>>(new Set());
  const hide = state<ReadonlySet<string>>(new Set());
  // kept by key, as a host keeps them: a fold is the same rows with a block shown or hidden
  const keep = keepRows<{ id: string; depth: number; kids: boolean }>(
    (r) => r.id,
    (a, b) => a.depth === b.depth,
  );
  const rows = derive([expanded, hide], (open, hidden) =>
    keep(
      flattenTree(
        nodes,
        (n) => n.kids,
        (n) => open.has(n.id),
      )
        .map((f) => ({ id: f.node.id, depth: f.depth, kids: !!f.node.kids }))
        .filter((r) => !hidden.has(r.id)),
    ),
  );
  const selected = state<ReadonlySet<string>>(new Set(members));
  const selection = new ListSelection<string>({
    port: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
    rows: () => rows.value.map((r) => r.id),
  });
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(
    () => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={(r) => r.depth}
        expandable={(r) => r.kids}
        expanded={expanded}
        onToggle={(r, open) => {
          const next = new Set(expanded.value);
          if (open) next.add(r.id);
          else next.delete(r.id);
          expanded.set(next);
        }}
        selection={selection}
        render={(r) => ({ label: r.id })}
      />
    ),
    container,
  );
  flush();
  const blocks = () => {
    const out: Record<string, string> = {};
    for (const el of container.querySelectorAll<HTMLElement>('[data-tree-key]')) {
      const at = el.querySelector('[role="treeitem"]')!.getAttribute('data-block');
      if (at) out[el.dataset.treeKey!] = at;
    }
    return out;
  };
  const toggle = (id: string) => {
    container
      .querySelector<HTMLElement>(`[data-tree-key="${id}"] [data-tree-toggle]`)!
      .dispatchEvent(new MouseEvent('click', { bubbles: true }));
    flush();
  };
  return { container, expanded, hide, selected, blocks, toggle, dispose };
}

describe('Tree members as one block', () => {
  it('a run of members as shown: first, middle, last; a member alone none', () => {
    const t = mount(['b', 'c', 'd']);
    expect(t.blocks()).toEqual({ b: 'first', c: 'middle', d: 'last' });
    t.selected.set(new Set(['a', 'c']));
    flush();
    expect(t.blocks()).toEqual({});
    t.dispose();
  });

  it('a node opened between two members splits their run; closed, it joins them again', () => {
    const t = mount(['a', 'b']);
    expect(t.blocks()).toEqual({ a: 'first', b: 'last' });
    t.expanded.set(new Set(['a']));
    flush();
    expect(t.blocks()).toEqual({});
    t.expanded.set(new Set());
    flush();
    expect(t.blocks()).toEqual({ a: 'first', b: 'last' });
    t.dispose();
  });

  it('while a fold plays, its rows in the clip keep their places in the run', () => {
    const t = mount(['a', 'a1', 'a2'], { motion: true });
    t.toggle('a');
    // the fold playing: its rows in its clip, not siblings of the node’s row
    const clipped = t.container.querySelector('[data-tree-key="a1"]')!.parentElement!;
    expect(clipped).not.toBe(t.container.querySelector('[data-tree-key="a"]')!.parentElement);
    expect(t.blocks()).toEqual({ a: 'first', a1: 'middle', a2: 'last' });
    t.dispose();
  });

  it('a row filtered out between two members joins their run', () => {
    const t = mount(['b', 'd']);
    expect(t.blocks()).toEqual({});
    t.hide.set(new Set(['c']));
    flush();
    expect(t.blocks()).toEqual({ b: 'first', d: 'last' });
    t.dispose();
  });
});
