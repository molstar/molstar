/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { ListSelection } from '../../../selection/list-selection.js';
import { state } from '../../../state.js';
import { pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { flattenTree } from '../../virtual-list/virtual-list.js';
import { classes } from '../_generated/tree.module.css.js';
import { Tree, type TreeProps } from '../tree.js';

// Rows moved between rows of a tree (tree §5): a drag's marks, a refusal, one call to `move`, Escape.

beforeAll(stubPointerCapture);
afterEach(() => {
  document.body.innerHTML = '';
});

interface N {
  readonly id: string;
  readonly kids?: readonly N[];
}

interface Row {
  readonly id: string;
  readonly depth: number;
  readonly kids: boolean;
}

const nodes: readonly N[] = [
  { id: 'a', kids: [{ id: 'a1' }, { id: 'a2' }] },
  { id: 'b' },
  { id: 'c', kids: [{ id: 'c1' }] },
  { id: 'd' },
];

/** Rows 24 px tall from y = 0 (jsdom lays nothing out: the content's box is stubbed). */
function mount(extra: Partial<TreeProps<Row>> = {}, open: readonly string[] = ['a']) {
  const expanded = state<ReadonlySet<string>>(new Set(open));
  const rows = derive(expanded, (o) =>
    flattenTree(
      nodes,
      (n) => n.kids,
      (n) => o.has(n.id),
    ).map((f) => ({ id: f.node.id, depth: f.depth, kids: !!f.node.kids })),
  );
  const selected = state<ReadonlySet<string>>(new Set());
  const selection = new ListSelection<string>({
    port: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
    rows: () => rows.value.map((r) => r.id),
  });
  const container = document.createElement('div');
  document.body.append(container);
  const onToggle = vi.fn((r: Row, o: boolean) => {
    const next = new Set(expanded.value);
    if (o) next.add(r.id);
    else next.delete(r.id);
    expanded.set(next);
  });
  const dispose = render(
    () => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={(r) => r.depth}
        expandable={(r) => r.kids}
        expanded={expanded}
        onToggle={onToggle}
        selection={selection}
        aria-label="Things"
        render={(r) => ({ label: `Row ${r.id}` })}
        {...extra}
      />
    ),
    container,
  );
  flush();
  const content = container.querySelector<HTMLElement>(`.${classes.content}`)!;
  content.getBoundingClientRect = () =>
    ({ top: 0, left: 0, right: 200, bottom: 24 * 10, width: 200, height: 240 }) as DOMRect;
  const wrapper = (id: string) => container.querySelector<HTMLElement>(`[data-tree-key="${id}"]`)!;
  const item = (id: string) => wrapper(id).querySelector<HTMLElement>('[role="treeitem"]')!;
  return { container, content, expanded, selected, rows, onToggle, wrapper, item, dispose };
}

describe('a tree without `move` (what stands)', () => {
  it('a press dragged across rows moves nothing and marks nothing; its click picks the row', () => {
    const t = mount();
    const a = t.item('a');
    a.dispatchEvent(pointer('pointerdown', { x: 10, y: 12 }));
    document.dispatchEvent(pointer('pointermove', { x: 10, y: 60 }));
    flush();
    expect(t.container.querySelector('[data-drop]')).toBeNull();
    document.dispatchEvent(pointer('pointerup', { x: 10, y: 60 }));
    a.dispatchEvent(new MouseEvent('click', { bubbles: true }));
    flush();
    expect([...t.selected.value]).toEqual(['a']);
    t.dispose();
  });
});
