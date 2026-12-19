/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import {
  allGroups,
  bottomGroup,
  clampRect,
  columnOf,
  DefaultBottomSize,
  DefaultColumnSize,
  defaultLayout,
  dockedGroups,
  edgeNodes,
  edgeOf,
  homeOf,
  findView,
  type LayoutNode,
  LayoutVersion,
  type DockTarget,
  isRefusal,
  MinGroupSize,
  MinWindow,
  moveGroup,
  moveTarget,
  type Refusal,
  moveInColumn,
  moveToEdge,
  moveView,
  normalize,
  placedViews,
  placeWindow,
  RightGroup,
  railGroup,
  raiseWindow,
  removeView,
  resizeNode,
  rightColumn,
  selectView,
  setFold,
  setHidden,
  type ShellLayout,
  stacked,
  validateLayout,
} from '../layout.js';
import { rightLayout } from './layouts.js';

/** Every invariant `normalize` promises (layout.ts). */
function checkInvariants(l: ShellLayout) {
  let mains = 0;
  const ids = new Set<string>();
  const views = new Set<string>();
  const walk = (n: LayoutNode, parentDir?: 'row' | 'column') => {
    expect(ids.has(n.id), `duplicate id ${n.id}`).toBe(false);
    ids.add(n.id);
    if (n.kind === 'main') mains++;
    else if (n.kind === 'group') {
      expect(n.views.length).toBeGreaterThan(0);
      for (const v of n.views) {
        expect(views.has(v), `view ${v} twice`).toBe(false);
        views.add(v);
      }
      const shown = n.views.filter((v) => !l.hidden.includes(v));
      if (shown.length) expect(shown).toContain(n.active);
    } else if (n.kind === 'split') {
      expect(n.children.length).toBeGreaterThanOrEqual(2);
      expect(n.dir).not.toBe(parentDir);
      // One child takes the rest: the one holding the main area, else the first.
      const unsized = n.children.filter((c) => c.kind === 'main' || c.kind === 'content' || c.size === undefined);
      expect(unsized.length).toBeGreaterThanOrEqual(1);
      for (const c of n.children) walk(c, n.dir);
    }
  };
  walk(l.root);
  expect(mains).toBe(1);
  for (const w of l.windows) {
    expect(ids.has(w.group.id)).toBe(false);
    ids.add(w.group.id);
    expect(w.group.views.length).toBeGreaterThan(0);
    for (const v of w.group.views) {
      expect(views.has(v)).toBe(false);
      views.add(v);
    }
    expect(w.rect.width).toBeGreaterThanOrEqual(MinWindow.width);
    expect(w.rect.height).toBeGreaterThanOrEqual(MinWindow.height);
  }
  expect(stacked(l).map((w) => w.z)).toEqual(l.windows.map((_, i) => i + 1));
  for (const h of l.hidden) expect(views.has(h)).toBe(true);
}

const base = () => rightLayout(['home', 'layers', 'settings'], 'home');

/** A move's layout; a refusal fails the test. */
function ok(r: ShellLayout | Refusal): ShellLayout {
  if (isRefusal(r)) throw new Error(`refused: ${r.refused} ${r.ref ?? ''}`);
  return r;
}

describe('the shell layout', () => {
  it('starts as the main area alone; the right group beside it, 340 wide, its first view active', () => {
    expect(defaultLayout().root).toEqual({ kind: 'main', id: 'main' });
    checkInvariants(defaultLayout());
    const l = rightLayout(['home', 'layers']);
    checkInvariants(l);
    expect(l.root).toEqual({
      kind: 'split',
      id: 'root',
      dir: 'row',
      children: [
        { kind: 'main', id: 'main' },
        { kind: 'group', id: RightGroup, views: ['home', 'layers'], active: 'home', size: 340 },
      ],
    });
    expect(railGroup(l)?.id).toBe(RightGroup);
  });

  it('floats a view out and docks it back; a group left empty goes', () => {
    let l = moveView(base(), 'layers', { kind: 'float', rect: { x: 10, y: 10, width: 300, height: 200 } });
    checkInvariants(l);
    expect(findView(l, 'layers')?.window).toBeDefined();
    expect(dockedGroups(l)[0].views).toEqual(['home', 'settings']);
    l = moveView(l, 'layers', { kind: 'tab', group: RightGroup, index: 1 });
    checkInvariants(l);
    expect(l.windows).toEqual([]);
    expect(dockedGroups(l)[0]).toMatchObject({ views: ['home', 'layers', 'settings'], active: 'layers' });
  });

  it('splits the right column below a group: the upper one keeps the rail and the rest, the lower one a size', () => {
    let l = moveView(base(), 'settings', { kind: 'split', node: RightGroup, side: 'bottom', size: 200 });
    checkInvariants(l);
    const column = rightColumn(l)!;
    expect(column).toMatchObject({ kind: 'split', dir: 'column', size: 340 });
    const [upper, lower] = (column as any).children;
    expect(upper).toMatchObject({ id: RightGroup, views: ['home', 'layers'] });
    expect(upper.size).toBeUndefined();
    expect(lower).toMatchObject({ views: ['settings'], size: 200 });
    expect(railGroup(l)?.id).toBe(RightGroup);
    expect(columnOf(l, lower.id)).toBe(column);
    // Move up: back into the upper group; the split collapses and the right group gets its width back.
    l = moveInColumn(l, 'settings', -1);
    checkInvariants(l);
    expect(rightColumn(l)).toMatchObject({ kind: 'group', id: RightGroup, size: 340 });
  });

  it('a window holds several views as tabs, and merges into another group', () => {
    let l = moveView(base(), 'layers', { kind: 'float', rect: { x: 0, y: 0, width: 300, height: 200 } }, 'w');
    l = moveView(l, 'settings', { kind: 'tab', group: 'w' });
    checkInvariants(l);
    expect(l.windows[0].group).toMatchObject({ views: ['layers', 'settings'], active: 'settings' });
    l = ok(moveGroup(l, 'w', { kind: 'tab', group: RightGroup }));
    checkInvariants(l);
    expect(l.windows).toEqual([]);
    expect(dockedGroups(l)[0]).toMatchObject({ views: ['home', 'layers', 'settings'], active: 'settings' });
  });

  it('raises a window to the top of the stack', () => {
    let l = moveView(base(), 'layers', { kind: 'float', rect: { x: 0, y: 0, width: 300, height: 200 } }, 'a');
    l = moveView(l, 'settings', { kind: 'float', rect: { x: 30, y: 30, width: 300, height: 200 } }, 'b');
    expect(stacked(l).map((w) => w.group.id)).toEqual(['a', 'b']);
    l = raiseWindow(l, 'a');
    checkInvariants(l);
    expect(stacked(l).map((w) => w.group.id)).toEqual(['b', 'a']);
  });

  it('a hidden view keeps its place, another becomes active; selecting it shows it again', () => {
    let l = setHidden(base(), 'home', true);
    checkInvariants(l);
    expect(dockedGroups(l)[0]).toMatchObject({ views: ['home', 'layers', 'settings'], active: 'layers' });
    l = selectView(l, 'home');
    expect(l.hidden).toEqual([]);
    expect(dockedGroups(l)[0].active).toBe('home');
  });

  it('removes a view; the last one out takes its group, and the main area stays', () => {
    let l = removeView(base(), 'home');
    l = removeView(l, 'layers');
    l = removeView(l, 'settings');
    checkInvariants(l);
    expect(l.root).toEqual({ kind: 'main', id: 'main' });
    expect(railGroup(l)).toBeUndefined();
  });

  it('resizes a sized node (at least the minimum); collapses a group', () => {
    let l = resizeNode(base(), RightGroup, 20);
    expect((rightColumn(l) as any).size).toBe(MinGroupSize);
    l = resizeNode(l, RightGroup, 412.6);
    expect((rightColumn(l) as any).size).toBe(413);
    l = setFold(l, RightGroup, { by: 'person' });
    expect(dockedGroups(l)[0].fold).toEqual({ by: 'person' });
    l = selectView(l, 'layers');
    expect(dockedGroups(l)[0].fold).toBeUndefined();
  });

  it('keeps its invariants over random sequences of operations', () => {
    let seed = 7;
    const rand = (n: number) => {
      seed = (seed * 1103515245 + 12345) & 0x7fffffff;
      return seed % n;
    };
    const refs = ['a', 'b', 'c', 'd', 'e', 'f#1', 'f#2'];
    for (let run = 0; run < 40; run++) {
      let l = rightLayout(refs.slice(0, 3));
      for (let step = 0; step < 60; step++) {
        const ref = refs[rand(refs.length)];
        const groups = allGroups(l);
        const g = groups[rand(Math.max(1, groups.length))];
        const op = rand(9);
        const targets: DockTarget[] = [
          { kind: 'tab', group: g?.id ?? RightGroup, index: rand(4) },
          {
            kind: 'split',
            node: rand(2) ? 'main' : (g?.id ?? 'main'),
            side: (['left', 'right', 'top', 'bottom'] as const)[rand(4)],
            size: 150 + rand(300),
          },
          { kind: 'float', rect: { x: rand(500), y: rand(400), width: rand(600), height: rand(500) } },
          { kind: 'edge', home: (['left', 'right', 'bottom'] as const)[rand(3)], index: rand(3) },
          { kind: 'region', side: (['left', 'right', 'top', 'bottom'] as const)[rand(4)] },
        ];
        if (op < 4) l = moveView(l, ref, targets[rand(targets.length)]);
        else if (op === 4) l = removeView(l, ref);
        else if (op === 5) l = setHidden(l, ref, !!rand(2));
        else if (op === 6) l = selectView(l, ref);
        else if (op === 7 && g) {
          const r = moveGroup(l, g.id, { kind: 'tab', group: groups[rand(groups.length)].id });
          if (!isRefusal(r)) l = r;
        } else if (g) l = raiseWindow(l, g.id);
        checkInvariants(l);
        // A stored layout comes back as itself.
        expect(validateLayout(JSON.parse(JSON.stringify(l)))).toEqual(l);
      }
      expect(placedViews(l).length).toBeLessThanOrEqual(refs.length);
    }
  });
});

describe('edge containers (shell §2: row(left?, column(row(…main…), bottom?), right?))', () => {
  /** The tree's shape by ids: a group its id, a split its children. */
  const shape = (n: LayoutNode): unknown =>
    n.kind === 'split' ? { [n.dir]: n.children.map(shape) } : n.kind === 'group' ? n.id : n.kind;

  it('makes each at its side, its size given or the default, a further group into a column', () => {
    let l = moveToEdge(base(), 'settings', 'left', { id: 'left' });
    checkInvariants(l);
    expect(shape(l.root)).toEqual({ row: ['left', 'main', RightGroup] });
    expect(edgeOf(l, 'left')).toMatchObject({ id: 'left', size: DefaultColumnSize });
    l = moveToEdge(l, 'layers', 'bottom', { size: 200 });
    checkInvariants(l);
    const bottom = edgeOf(l, 'bottom')!;
    // between the columns, not under them
    expect(shape(l.root)).toEqual({ row: ['left', { column: ['main', bottom.id] }, RightGroup] });
    expect(bottom).toMatchObject({ kind: 'group', views: ['layers'], size: 200 });
    expect(homeOf(l, bottom.id)).toBe('bottom');
    // a further group at the left goes into its column, at its index
    l = moveToEdge(l, 'x', 'left', { index: 0 });
    checkInvariants(l);
    const left = edgeOf(l, 'left') as any;
    expect(left).toMatchObject({ kind: 'split', dir: 'column', size: DefaultColumnSize });
    expect(left.children.map((c: LayoutNode) => c.id)).toEqual([findView(l, 'x')!.group.id, 'left']);
    // the bottom edge joins the bottom group
    expect(bottomGroup(l)?.id).toBe(bottom.id);
    l = moveToEdge(l, 'y', 'bottom');
    expect(findView(l, 'y')!.group.id).toBe(bottom.id);
    // a right column made where there is none
    const r = moveToEdge(rightLayout([]), 'z', 'right');
    expect(shape(r.root)).toEqual({ row: ['main', findView(r, 'z')!.group.id] });
    expect(edgeOf(r, 'right')).toMatchObject({ size: DefaultColumnSize });
    expect(edgeOf(moveToEdge(defaultLayout(), 'b', 'bottom'), 'bottom')).toMatchObject({ size: DefaultBottomSize });
  });

  it('normalize keeps them outermost: a group split off under the whole row goes between the columns', () => {
    let l = moveToEdge(base(), 'settings', 'left', { id: 'left' });
    // below the root row itself: the columns would end above it
    l = moveView(l, 'layers', { kind: 'split', node: l.root.id, side: 'bottom' });
    checkInvariants(l);
    const e = edgeNodes(l.root);
    expect(e.left?.id).toBe('left');
    expect(e.right?.id).toBe(RightGroup);
    expect(e.bottom).toMatchObject({ kind: 'group', views: ['layers'] });
    expect(shape(l.root)).toEqual({ row: ['left', { column: ['main', e.bottom!.id] }, RightGroup] });
    // a column root handed to normalize comes back as a row around it
    const hand = normalize({
      ...defaultLayout(),
      root: {
        kind: 'split',
        id: 'c',
        dir: 'column',
        children: [
          {
            kind: 'split',
            id: 'r',
            dir: 'row',
            children: [
              { kind: 'group', id: 'L', views: ['a'], size: 300 },
              { kind: 'main', id: 'main' },
              { kind: 'group', id: 'R', views: ['b'], size: 300 },
            ],
          },
          { kind: 'group', id: 'B', views: ['c'], size: 200 },
        ],
      },
    });
    checkInvariants(hand);
    expect(shape(hand.root)).toEqual({ row: ['L', { column: ['main', 'B'] }, 'R'] });
    expect(edgeOf(hand, 'bottom')).toMatchObject({ id: 'B', size: 200 });
    expect(edgeOf(hand, 'left')).toMatchObject({ id: 'L', size: 300 });
  });

  it('drops an empty one', () => {
    let l = moveToEdge(base(), 'settings', 'left');
    l = moveToEdge(l, 'layers', 'bottom');
    expect(edgeOf(l, 'left')).toBeDefined();
    l = removeView(l, 'settings');
    l = moveView(l, 'layers', { kind: 'tab', group: RightGroup });
    checkInvariants(l);
    expect(edgeOf(l, 'left')).toBeUndefined();
    expect(edgeOf(l, 'bottom')).toBeUndefined();
    expect(shape(l.root)).toEqual({ row: ['main', RightGroup] });
  });
});

describe('one operation for every move (docking L2: moveTarget, moveGroup)', () => {
  const rect = { x: 10, y: 10, width: 300, height: 200 };
  const region = () => ok(moveTarget(base(), 'settings', { kind: 'region', side: 'right' }));

  it('moves a view by each kind of target, normalized, the moved view active', () => {
    const tab = ok(moveTarget(base(), 'settings', { kind: 'tab', group: RightGroup, index: 0 }));
    expect(dockedGroups(tab)[0]).toMatchObject({ views: ['settings', 'home', 'layers'], active: 'settings' });
    const split = ok(moveTarget(base(), 'settings', { kind: 'split', node: RightGroup, side: 'bottom', size: 200 }));
    expect((rightColumn(split) as any).children.map((c: any) => c.views)).toEqual([['home', 'layers'], ['settings']]);
    const edge = ok(moveTarget(base(), 'settings', { kind: 'edge', home: 'left' }));
    expect(edgeOf(edge, 'left')).toMatchObject({ views: ['settings'], active: 'settings' });
    const r = region();
    expect(findView(r, 'settings')!.group.active).toBe('settings');
    expect(homeOf(r, findView(r, 'settings')!.group.id)).toBeUndefined();
    const float = ok(moveTarget(base(), 'settings', { kind: 'float', rect }));
    expect(findView(float, 'settings')!.window?.rect).toEqual(rect);
    for (const l of [tab, split, edge, r, float]) checkInvariants(l);
  });

  it('refuses a move that changes nothing, and a target that is not there', () => {
    expect(moveTarget(base(), 'layers', { kind: 'tab', group: RightGroup, index: 1 })).toEqual({
      refused: 'unchanged',
    });
    expect(moveTarget(base(), 'layers', { kind: 'tab', group: 'nope' })).toEqual({ refused: 'nowhere' });
    expect(moveTarget(base(), 'layers', { kind: 'split', node: 'nope', side: 'left' })).toEqual({ refused: 'nowhere' });
    // nor does one onto its own place that was not the open one, or was hidden (showing it is `show`'s)
    const hidden = setHidden(base(), 'layers', true);
    expect(moveTarget(hidden, 'layers', { kind: 'tab', group: RightGroup, index: 1 })).toEqual({
      refused: 'unchanged',
    });
  });

  it('never places a group outside an edge container: a split along the root row or an edge container is nowhere', () => {
    // the rail's column beside the main area, 340 wide, a bottom group under it, a left column
    let l = moveToEdge(base(), 'settings', 'left', { id: 'left' });
    l = moveToEdge(l, 'x', 'bottom', { size: 200 });
    const bottom = edgeOf(l, 'bottom')!.id;
    for (const target of [
      { kind: 'split', node: RightGroup, side: 'right' },
      { kind: 'split', node: RightGroup, side: 'left' },
      { kind: 'split', node: l.root.id, side: 'right' },
      { kind: 'split', node: l.root.id, side: 'left' },
      { kind: 'split', node: 'left', side: 'left' },
      { kind: 'split', node: bottom, side: 'bottom' },
      { kind: 'split', node: bottom, side: 'top' },
    ] as DockTarget[]) {
      expect(moveTarget(l, 'layers', target), JSON.stringify(target)).toEqual({ refused: 'nowhere' });
      // the unchecked operation leaves the layout as it is
      expect(moveView(l, 'layers', target)).toBe(l);
    }
    // across an edge container: a split inside it, its size kept
    const below = ok(moveTarget(l, 'layers', { kind: 'split', node: RightGroup, side: 'bottom' }));
    checkInvariants(below);
    expect(edgeOf(below, 'right')).toMatchObject({ kind: 'split', dir: 'column', size: DefaultColumnSize });
    expect(railGroup(below)?.id).toBe(RightGroup);
    expect(homeOf(below, findView(below, 'layers')!.group.id)).toBe('right');
  });

  it('a view alone in an edge container moved onto that edge is unchanged; the edges keep their ids across moves', () => {
    const alone = rightLayout(['home'], 'home');
    expect(moveTarget(alone, 'home', { kind: 'edge', home: 'right' })).toEqual({ refused: 'unchanged' });
    expect(moveTarget(alone, 'home', { kind: 'split', node: RightGroup, side: 'bottom' })).toEqual({
      refused: 'unchanged',
    });
    // the left column's one view moved below it in the same column: still `left`
    let l = moveToEdge(base(), 'settings', 'left', { id: 'left' });
    l = moveToEdge(l, 'x', 'left');
    const moved = ok(moveTarget(l, 'settings', { kind: 'edge', home: 'left' }));
    expect(findView(moved, 'settings')!.group.id).toBe('left');
    // a group in the right column whose one view moves to the column's end keeps its id
    let r = ok(moveTarget(base(), 'layers', { kind: 'edge', home: 'right' }));
    const id = findView(r, 'layers')!.group.id;
    r = ok(moveTarget(r, 'settings', { kind: 'edge', home: 'right' }));
    r = ok(moveTarget(r, 'layers', { kind: 'edge', home: 'right' }));
    expect(findView(r, 'layers')!.group.id).toBe(id);
    expect(findView(r, 'home')!.group.id).toBe(RightGroup);
  });

  it('refuses by the rules: the lock, a view not chosen, the places its moves forbid', () => {
    const l = base();
    const to: DockTarget = { kind: 'float', rect };
    expect(moveTarget(l, 'layers', to, { locked: true })).toEqual({ refused: 'layoutLocked' });
    expect(moveTarget(l, 'layers', to, { chosen: (r) => r !== 'layers' })).toEqual({
      refused: 'cannotMove',
      ref: 'layers',
    });
    expect(isRefusal(moveTarget(l, 'layers', to, { chosen: () => true }))).toBe(false);
    const moves = (m: object) => ({ moves: (r: string) => (r === 'layers' ? m : undefined) }) as never;
    expect(moveTarget(l, 'layers', to, moves({ float: false }))).toEqual({ refused: 'cannotMove', ref: 'layers' });
    expect(moveTarget(l, 'layers', { kind: 'region', side: 'left' }, moves({ region: false }))).toMatchObject({
      refused: 'cannotMove',
    });
    // a split beside the content or a pane is the region too
    const r = region();
    const pane = findView(r, 'settings')!.group.id;
    expect(moveTarget(r, 'layers', { kind: 'split', node: pane, side: 'top' }, moves({ region: false }))).toMatchObject(
      {
        refused: 'cannotMove',
      },
    );
    expect(moveTarget(r, 'layers', { kind: 'edge', home: 'left' }, moves({ docked: false }))).toMatchObject({
      refused: 'cannotMove',
    });
    expect(
      isRefusal(moveTarget(r, 'layers', { kind: 'split', node: pane, side: 'top' }, moves({ docked: false }))),
    ).toBe(false);
    // homes: the edge containers it may be docked in
    expect(moveTarget(l, 'layers', { kind: 'edge', home: 'left' }, moves({ homes: ['right'] }))).toMatchObject({
      refused: 'cannotMove',
    });
    expect(isRefusal(moveTarget(l, 'layers', { kind: 'edge', home: 'right' }, moves({ homes: ['right'] })))).toBe(
      false,
    );
    // `true`: anywhere
    expect(isRefusal(moveTarget(l, 'layers', to, moves(true as never)))).toBe(false);
  });

  it('a view that stands alone refuses every join, both ways; splits, edges and windows stay', () => {
    const alone = { moves: (r: string) => (r === 'plot' ? { join: false as const } : undefined) };
    const l = ok(moveTarget(base(), 'plot', { kind: 'edge', home: 'bottom' }));
    const plotGroup = findView(l, 'plot')!.group.id;
    // the view moved joins none
    expect(moveTarget(l, 'plot', { kind: 'tab', group: RightGroup }, alone)).toEqual({
      refused: 'standsAlone',
      ref: 'plot',
    });
    // none joins it: a tab, the bottom edge onto its group
    expect(moveTarget(l, 'layers', { kind: 'tab', group: plotGroup }, alone)).toEqual({
      refused: 'standsAlone',
      ref: 'plot',
    });
    expect(moveTarget(l, 'layers', { kind: 'edge', home: 'bottom' }, alone)).toEqual({
      refused: 'standsAlone',
      ref: 'plot',
    });
    expect(isRefusal(moveTarget(l, 'plot', { kind: 'edge', home: 'left' }, alone))).toBe(false);
    expect(isRefusal(moveTarget(l, 'plot', { kind: 'split', node: RightGroup, side: 'bottom' }, alone))).toBe(false);
    expect(isRefusal(moveTarget(l, 'layers', { kind: 'split', node: plotGroup, side: 'right' }, alone))).toBe(false);
    expect(isRefusal(moveTarget(l, 'plot', { kind: 'float', rect }, alone))).toBe(false);
  });

  it('moves a group as one: its views in order, its active view kept, its hidden ones hidden', () => {
    let l = moveView(base(), 'layers', { kind: 'float', rect }, 'w');
    l = moveView(l, 'settings', { kind: 'tab', group: 'w' });
    l = selectView(l, 'layers');
    const docked = ok(moveGroup(l, 'w', { kind: 'tab', group: RightGroup, index: 0 }));
    checkInvariants(docked);
    expect(docked.windows).toEqual([]);
    expect(dockedGroups(docked)[0]).toMatchObject({ views: ['layers', 'settings', 'home'], active: 'layers' });
    // to an edge, a hidden view staying hidden
    const hidden = setHidden(l, 'settings', true);
    const left = ok(moveGroup(hidden, 'w', { kind: 'edge', home: 'left' }));
    checkInvariants(left);
    expect(edgeOf(left, 'left')).toMatchObject({ views: ['layers', 'settings'], active: 'layers' });
    expect(left.hidden).toEqual(['settings']);
    // onto itself: nothing; every view of it checked by the rules
    expect(moveGroup(l, 'w', { kind: 'tab', group: 'w' })).toEqual({ refused: 'unchanged' });
    expect(moveGroup(l, 'w', { kind: 'edge', home: 'left' }, { chosen: (r) => r !== 'settings' })).toEqual({
      refused: 'cannotMove',
      ref: 'settings',
    });
  });
});

describe('stored layouts', () => {
  it('drops another version, and any field of a wrong shape or missing (nothing is filled in)', () => {
    const stored = JSON.parse(JSON.stringify(base()));
    expect(validateLayout(stored)).toEqual(base());
    expect(validateLayout(undefined)).toBeUndefined();
    expect(validateLayout({ ...stored, version: LayoutVersion + 1 })).toBeUndefined();
    expect(validateLayout({ ...stored, root: { kind: 'nope' } })).toBeUndefined();
    for (const field of ['windows', 'hidden', 'rail', 'seq']) {
      const { [field]: _, ...missing } = stored;
      expect(validateLayout(missing), field).toBeUndefined();
    }
    expect(validateLayout({ ...stored, hidden: [3] })).toBeUndefined();
    const group = (extra: object) => ({ ...stored, root: { kind: 'group', id: 'right', views: ['a'], ...extra } });
    expect(validateLayout(group({}))).toBeDefined();
    expect(validateLayout(group({ views: ['a', 3] }))).toBeUndefined();
    expect(validateLayout(group({ size: 'wide' }))).toBeUndefined();
    expect(validateLayout(group({ fold: true }))).toBeUndefined();
    expect(validateLayout(group({ fold: { by: 'nobody' } }))).toBeUndefined();
    // who folded it comes back as it was kept
    expect(findView(validateLayout(group({ fold: { by: 'part' } }))!, 'a')!.group.fold).toEqual({ by: 'part' });
    const win = {
      group: { kind: 'group', id: 'w', views: ['x'] },
      rect: { x: 0, y: 0, width: 300, height: 200 },
      z: 1,
    };
    expect(validateLayout({ ...stored, windows: [win] })).toBeDefined();
    expect(validateLayout({ ...stored, windows: [{ ...win, z: Number.NaN }] })).toBeUndefined();
    expect(validateLayout({ ...stored, windows: [{ ...win, rect: { ...win.rect, width: 'wide' } }] })).toBeUndefined();
  });

  it('refuses a version-1 layout (its `collapsed` folds): version 2 holds who folded a group', () => {
    const v2 = JSON.parse(JSON.stringify(setFold(base(), RightGroup, { by: 'person' })));
    expect(LayoutVersion).toBe(2);
    expect(validateLayout(v2)).toEqual(setFold(base(), RightGroup, { by: 'person' }));
    const v1 = { ...v2, version: 1, root: { ...v2.root } };
    v1.root.children = [v2.root.children[0], { ...v2.root.children[1], fold: undefined, collapsed: true }];
    expect(validateLayout(v1)).toBeUndefined();
  });

  it('keeps unknown view ids, puts the main area back, clamps sizes', () => {
    const stored = {
      version: LayoutVersion,
      root: { kind: 'group', id: 'right', views: ['later'], size: 5 },
      windows: [{ group: { kind: 'group', id: 'w', views: ['x'] }, rect: { x: 0, y: 0, width: 10, height: 1 }, z: 1 }],
      hidden: ['later', 'gone'],
      rail: false,
      seq: 4,
    };
    const l = validateLayout(stored)!;
    checkInvariants(l);
    expect(l.root).toMatchObject({ kind: 'split', dir: 'row' });
    expect(dockedGroups(l)[0]).toMatchObject({ id: 'right', views: ['later'], size: MinGroupSize });
    expect(l.windows[0].rect).toEqual({ x: 0, y: 0, ...MinWindow });
    expect(l.hidden).toEqual(['later']);
    expect(l.rail).toBe(false);
  });
});

describe('window placement', () => {
  const area = { width: 800, height: 600 };
  it('clamps a window into the area, no larger than it', () => {
    expect(clampRect({ x: 700, y: -20, width: 300, height: 200 }, area)).toEqual({
      x: 500,
      y: 0,
      width: 300,
      height: 200,
    });
    expect(clampRect({ x: 10, y: 10, width: 2000, height: 50 }, area)).toEqual({
      x: 0,
      y: 10,
      width: 800,
      height: MinWindow.height,
    });
  });

  it('opens beside its anchor, else cascades past the windows already there', () => {
    const size = { width: 300, height: 200 };
    expect(placeWindow(size, area, [], { x: 700, y: 100, width: 32, height: 32 })).toEqual({
      x: 392,
      y: 100,
      width: 300,
      height: 200,
    });
    const first = placeWindow(size, area, []);
    const second = placeWindow(size, area, [first]);
    expect(second.x - first.x).toBe(24);
    expect(second.y - first.y).toBe(24);
  });
});
