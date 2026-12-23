/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A grid over the free rectangle (shell §2.1): under `over` the cells are even over the free rectangle (the docked
// parts' share left out); `grid(refs, shape)` places the views as its cells in one call and one undo step.

import { describe, expect, it } from 'vitest';
import { findView, type LayoutNode, mainNode } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

/** Files at the left (200 px) over a 1000 × 600 main area: the free rectangle 800 wide. */
function shell() {
  const s = new ShellModel({ parts: standardParts(), docking: 'over', moves: 'all', sizes: { left: 200 } });
  s.setArea(1000, 600);
  s.registerViews([
    view('files', { home: 'left' }),
    view('a', { home: 'stage' }),
    view('b', { home: 'stage' }),
    view('c', { home: 'stage' }),
    view('d', { home: 'stage' }),
    view('wide', { home: 'stage', placements: { refuse: { beside: 'Too wide' } } }),
    view('e', { home: 'stage' }),
    view('fixed', { home: 'stage', removable: false }),
  ]);
  return s;
}

type Split = LayoutNode & { kind: 'split'; size?: number; children: (LayoutNode & { size?: number })[] };
const root = (s: ShellModel) => mainNode(s.layout.value).root as Split;
/** Each column's cells as the views (or the content) they hold. */
const cells = (s: ShellModel) =>
  root(s).children.map((c) =>
    ((c as Split).children ?? [c]).map((n) => (n.kind === 'content' ? 'content' : (n as { active?: string }).active)),
  );

describe('a grid over the free rectangle', () => {
  it('under over, a 2 × 2’s cells are even over the free rectangle, not the main area', () => {
    const s = shell();
    expect(s.free.value.width).toBe(800);
    for (const v of ['a', 'b', 'c']) s.place(v, 'beside', 'right');
    s.arrangeGrid();
    const g = root(s);
    expect(g.grid).toBe(true);
    // the second column (the first takes the rest) is half the free rectangle's width; the second cells half its height
    expect(g.children[1].size).toBe(400);
    expect((g.children as Split[]).map((c) => c.children[1].size)).toEqual([300, 300]);
  });

  it('grid(refs, shape): the content first, the views in their order, in one call and one undo step', () => {
    const s = shell();
    s.place('d', 'beside', 'bottom');
    const r = s.grid(['c', 'a', 'b'], '2x2', { by: 'person' });
    expect(r).toEqual({ ok: true, changed: true });
    expect(cells(s)).toEqual([
      ['content', 'c'],
      ['a', 'b'],
    ]);
    // the pane beside the content not among the cells is closed
    expect(s.placements.placementOf('d')).toBe('off');
    expect(root(s).children[1].size).toBe(400);
    expect(s.undoLayout()).toBe(true);
    expect(s.placements.placementOf('c')).toBe('off');
    expect(s.placements.placementOf('d')).toBe('beside');
  });

  it('2x1 side by side, 1x2 one over the other', () => {
    const s = shell();
    s.grid(['a'], '2x1');
    expect(cells(s)).toEqual([['content'], ['a']]);
    expect(root(s).children[1].size).toBe(400);
    s.grid(['b'], '1x2');
    // one column: the root is the column itself, the content over the view
    expect(root(s).dir).toBe('column');
    expect(cells(s)).toEqual([['content'], ['b']]);
    expect(root(s).children[1].size).toBe(300);
    expect(s.placements.placementOf('a')).toBe('off');
  });

  it('a view that may not lie beside the content refuses it; nothing changes', () => {
    const s = shell();
    const before = s.layout.value;
    expect(s.grid(['a', 'wide', 'b'], '2x2')).toEqual({ ok: false, reason: 'Too wide' });
    expect(s.layout.value).toBe(before);
  });

  it('every view of a pane beside the content is closed, its background tabs too', () => {
    const s = shell();
    s.place('d', 'beside', 'bottom');
    s.move('e', { kind: 'tab', group: s.paneNode('d')! });
    expect(s.placements.placementOf('e')).toBe('beside');
    s.grid(['a'], '2x1');
    // both off (a stage view closed leaves the layout): no pane of theirs takes a place beside the grid
    expect([s.placements.placementOf('d'), s.placements.placementOf('e')]).toEqual(['off', 'off']);
    expect(findView(s.layout.value, 'd')).toBeUndefined();
    expect(findView(s.layout.value, 'e')).toBeUndefined();
    expect(cells(s)).toEqual([['content'], ['a']]);
  });

  it('a close the person may not make refuses the whole grid; nothing changes', () => {
    const s = shell();
    s.place('fixed', 'beside', 'right');
    const before = s.layout.value;
    expect(s.grid(['a'], '2x1', { by: 'person' })).toEqual({ ok: false, reason: s.labels.cannotRemove('fixed') });
    expect(s.layout.value).toBe(before);
  });

  it('a count of views that does not fit the shape is refused with its reason', () => {
    const s = shell();
    const before = s.layout.value;
    expect(s.grid(['a', 'b'], '2x2')).toEqual({ ok: false, reason: s.labels.gridViews('2x2', 3) });
    expect(s.grid(['a', 'b'], '2x1')).toEqual({ ok: false, reason: s.labels.gridViews('2x1', 1) });
    expect(s.grid([], '1x2').ok).toBe(false);
    expect(s.layout.value).toBe(before);
  });
});
