/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The invariants of a layout (shell §2): `normalize`, which every operation ends with. Split from `layout.ts`, which re-exports it all.

import {
  type BandNode,
  type ContentNode,
  DefaultGroupSize,
  type GroupNode,
  type LayoutNode,
  LayoutVersion,
  type MainNode,
  MinBandSize,
  MinGroupSize,
  MinPaneSize,
  MinWindow,
  type Rect,
  type ShellLayout,
  type SplitNode,
  type ViewRef,
  type WindowNode,
} from './layout-types.js';
import { containsLeaf, isGridShape, stacked0 } from './layout-tree.js';
import { hoistEdges } from './layout-edges.js';
import { withoutStrayFolds } from './fold-place.js';

// ---------------------------------------------------------------------------------------------------------------------
// Invariants

/**
 * The layout as it must be (every operation ends here): exactly one main area, in the tree; no empty group (a group
 * whose views are all gone leaves; one holding only hidden views stays, to come back to); no split with fewer than two
 * children (one child takes its place, with the split's size); no split directly in a split of its direction (its
 * children join the parent); the edge containers outermost (`hoistEdges`); a group's active view one of its views
 * (else its first that is not hidden); each view in one place; windows' rectangles at least the minimum size; ids unique. A node that needs no change is kept as it is (the
 * same object), and so is every node above it whose children are all kept: a write that moves one node (a window's
 * move, a drag's size) rebuilds only the path to it, and readers compare nodes by identity.
 */
export function normalize(layout: ShellLayout): ShellLayout {
  const seen = new Set<ViewRef>();
  const ids = new Set<string>();
  const hidden = layout.hidden.length ? new Set(layout.hidden) : undefined;
  const isHidden = (v: ViewRef) => !!hidden?.has(v);
  let seq = layout.seq;
  const freshId = (prefix: string) => {
    let id: string;
    do id = `${prefix}${seq++}`;
    while (ids.has(id));
    return id;
  };
  const group = (g: GroupNode): GroupNode | undefined => {
    // A copy of the views only when one is dropped (another place has it, or it is no ref).
    let copy: ViewRef[] | undefined;
    for (let i = 0; i < g.views.length; i++) {
      const v = g.views[i];
      if (typeof v === 'string' && !seen.has(v)) {
        seen.add(v);
        copy?.push(v);
      } else if (!copy) copy = g.views.slice(0, i);
    }
    const views = copy ?? g.views;
    if (views.length === 0) return undefined;
    let active = g.active;
    if (active === undefined || isHidden(active) || !views.includes(active)) active = views.find((v) => !isHidden(v));
    const id = ids.has(g.id) ? freshId('g') : g.id;
    ids.add(id);
    if (views === g.views && active === g.active && id === g.id && !hasUndefined(g)) return g;
    return clean({ ...g, id, views, active });
  };
  // The tree's one leaf that takes the rest: the main area at the top, the app's content in the main area's region
  // (shell §2.1). Each level keeps exactly one of its leaf and none of the other's.
  const counts = { main: 0, content: 0 };
  const node = (n: LayoutNode, leaf: 'main' | 'content'): LayoutNode | undefined => {
    if (n.kind === 'main' || n.kind === 'content') {
      if (n.kind !== leaf || counts[leaf]++ > 0) return undefined;
      ids.add(n.id);
      if (n.kind === 'main') return mainArea(n);
      return hasOnly(n, 2) ? n : { kind: 'content', id: 'content' };
    }
    if (n.kind === 'group') return group(n);
    let children: LayoutNode[] | undefined;
    for (let i = 0; i < n.children.length; i++) {
      const c = n.children[i];
      const k = node(c, leaf);
      // A split of the same direction joins this one.
      const joins = k?.kind === 'split' && k.dir === n.dir;
      if ((k !== c || joins) && !children) children = n.children.slice(0, i) as LayoutNode[];
      if (!children || !k) continue;
      if (joins) children.push(...(k as SplitNode).children);
      else children.push(k);
    }
    const list = children ?? n.children;
    if (list.length === 0) return undefined;
    if (list.length === 1) {
      const only = list[0];
      if (only.kind === 'main' || only.kind === 'content') return only;
      const size = n.size ?? only.size;
      return size === only.size ? only : clean({ ...only, size });
    }
    const id = ids.has(n.id) ? freshId('s') : n.id;
    ids.add(id);
    // The child holding the level's leaf (or, without one, the first) takes the rest: it has no size. Every other
    // child has a size, at least the level's least (a group made without one gets the default).
    const flex = list.findIndex((c) => containsLeaf(c, leaf));
    const at = flex >= 0 ? flex : 0;
    // A height's least is a pane's (a column's children, the bottom group); a docked width's a group's.
    const min = leaf === 'content' || n.dir === 'column' ? MinPaneSize : MinGroupSize;
    let sized: LayoutNode[] | undefined;
    for (let i = 0; i < list.length; i++) {
      const c = list[i];
      let k: LayoutNode = c;
      if (i === at || c.kind === 'main' || c.kind === 'content') k = withoutSize(c);
      else {
        const size = Math.max(min, Math.round(c.size ?? DefaultGroupSize));
        if (size !== c.size) k = { ...c, size };
      }
      if (k !== c && !sized) sized = list.slice(0, i);
      sized?.push(k);
    }
    const out = sized ?? list;
    // A grid stays one while its children line up: splits of the other direction, as many children each.
    const grid = n.grid && isGridShape(n.dir, out) ? (true as const) : undefined;
    if (out === n.children && id === n.id && grid === n.grid && !hasUndefined(n)) return n;
    return clean({ ...n, id, children: out, grid });
  };
  /** The main area with its region normalized: the content kept in it (at the left when it was lost), or no tree. */
  const mainArea = (m: MainNode): MainNode => {
    const outer = counts.content;
    counts.content = 0;
    let root = m.root ? node(m.root, 'content') : undefined;
    if (root && counts.content === 0) root = withLeaf(root, { kind: 'content', id: 'content' }, ids, freshId);
    counts.content = outer;
    // The content alone is no tree.
    if (root?.kind === 'content') root = undefined;
    const bands = m.bands && bandList(m.bands);
    if (root === m.root && bands === m.bands && !hasUndefined(m)) return m;
    return clean({ kind: 'main' as const, id: 'main' as const, root, bands });
  };
  /**
   * The bands (shell §2.1, Bands), each a group of one view (its first that no other place has) at an edge, no fold of
   * a group's (`folded` is the band's own); none: no list. The same array when every band is kept.
   */
  const bandList = (list: readonly BandNode[]): readonly BandNode[] | undefined => {
    let out: BandNode[] | undefined;
    for (let i = 0; i < list.length; i++) {
      const b = list[i];
      // one view, no group fold, a kept size of one line at least (a stored one may be anything)
      const small = b.size !== undefined && !(b.size >= MinBandSize);
      const one =
        b.views.length > 1 || b.fold || small
          ? { ...b, views: b.views.slice(0, 1), fold: undefined, size: small ? MinBandSize : b.size }
          : b;
      const k = group(one) as BandNode | undefined;
      if (k !== b && !out) out = list.slice(0, i);
      if (out && k) out.push(k);
    }
    const kept = out ?? list;
    return kept.length ? kept : undefined;
  };
  let root = node(layout.root, 'main');
  if (counts.main === 0) root = withLeaf(root, mainArea({ kind: 'main', id: 'main' }), ids, freshId);
  let windows: WindowNode[] | undefined;
  const order = stackOrder(layout.windows);
  for (let i = 0; i < order.length; i++) {
    const w = order[i];
    let g = group(w.group);
    if (g && (g.size !== undefined || g.fold !== undefined)) g = clean({ ...g, size: undefined, fold: undefined });
    const rect = g && minRect(w.rect);
    const z = (windows?.length ?? i) + 1;
    const same = g === w.group && rect === w.rect && z === w.z && order === layout.windows;
    if (!same && !windows) windows = order.slice(0, i) as WindowNode[];
    if (windows && g && rect) windows.push(same ? w : { group: g, rect, z });
  }
  let hiddenList: readonly ViewRef[] = layout.hidden;
  for (let i = 0; i < layout.hidden.length; i++) {
    const v = layout.hidden[i];
    if (!seen.has(v) || layout.hidden.indexOf(v) !== i) {
      hiddenList = layout.hidden.filter((x, j, a) => seen.has(x) && a.indexOf(x) === j);
      break;
    }
  }
  const out: ShellLayout =
    root === layout.root &&
    !windows &&
    hiddenList === layout.hidden &&
    seq === layout.seq &&
    layout.version === LayoutVersion &&
    hasOnly(layout, layout.places ? 7 : 6)
      ? layout
      : {
          version: LayoutVersion,
          root: root!,
          windows: windows ?? layout.windows,
          hidden: hiddenList,
          rail: layout.rail,
          seq,
          ...(layout.places && { places: layout.places }),
        };
  // The edge containers outermost (shell §2): a tree that moves is normalized again (once: its root is then a row).
  const hoisted = hoistEdges(out);
  // A fold only where the group has somewhere to fold to (shell §2, Folds): a stored or moved group keeps none else.
  return hoisted === out ? withoutStrayFolds(out) : normalize(hoisted);
}

/** The windows bottom to top: the same array when it is in order already. */
function stackOrder(windows: readonly WindowNode[]): readonly WindowNode[] {
  for (let i = 1; i < windows.length; i++) if (windows[i - 1].z > windows[i].z) return stacked0(windows);
  return windows;
}

/** Whether an object has a field set to undefined (a layout is compared and serialized as plain data: none). */
function hasUndefined(o: object): boolean {
  for (const k in o) if ((o as Record<string, unknown>)[k] === undefined) return true;
  return false;
}

/** Whether an object has at most `n` fields. */
function hasOnly(o: object, n: number): boolean {
  let i = 0;
  for (const _ in o) if (++i > n) return false;
  return true;
}

/** A level's leaf put back at the left of what is left of its tree (the leaf alone when nothing is). */
function withLeaf(
  root: LayoutNode | undefined,
  leaf: MainNode | ContentNode,
  ids: Set<string>,
  freshId: (prefix: string) => string,
): LayoutNode {
  if (!root) return leaf;
  const id = leaf.kind === 'main' && !ids.has('root') ? 'root' : freshId('s');
  ids.add(id);
  return normalizeShallow({ kind: 'split', id, dir: 'row', children: [leaf, root] }, leaf.kind);
}

function normalizeShallow(split: SplitNode, leaf: 'main' | 'content'): SplitNode {
  const flex = split.children.findIndex((c) => containsLeaf(c, leaf));
  const min = leaf === 'content' ? MinPaneSize : MinGroupSize;
  return {
    ...split,
    children: split.children.map((c, i) => (i === flex ? withoutSize(c) : withLeastSize(c, min))),
  };
}

/** A sized node at least `min` (the level's least size; a stored size is clamped here, not when read). */
function withLeastSize(n: LayoutNode, min: number): LayoutNode {
  return (n.kind === 'group' || n.kind === 'split') && n.size !== undefined && n.size < min ? { ...n, size: min } : n;
}

export function withoutSize<N extends LayoutNode>(n: N): N {
  if (n.kind === 'main' || n.kind === 'content' || (n as GroupNode | SplitNode).size === undefined) return n;
  const { size: _, ...rest } = n as GroupNode | SplitNode;
  return rest as N;
}

/** Drops undefined fields (a layout is compared and serialized as plain data). */
export function clean<T extends object>(o: T): T {
  const out: any = {};
  for (const [k, v] of Object.entries(o)) if (v !== undefined) out[k] = v;
  return out;
}

/** A window's rectangle in whole px, at least `MinWindow` (the same object when it is already). */
function minRect(r: Rect): Rect {
  const x = Math.round(r.x);
  const y = Math.round(r.y);
  const width = Math.max(MinWindow.width, Math.round(r.width));
  const height = Math.max(MinWindow.height, Math.round(r.height));
  return x === r.x && y === r.y && width === r.width && height === r.height ? r : { x, y, width, height };
}
