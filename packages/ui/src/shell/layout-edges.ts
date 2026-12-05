/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The edge containers of the docked tree (shell §2, docking L1 One tree): `row(left?, column(row(…main…), bottom?),
// right?)`. Found by place, kept outermost by `normalize` (`hoistEdges`), made at their side (`withEdge`). Below the
// index and the invariants: nodes and the tree's helpers only.

import type { GroupNode, Home, LayoutNode, ShellLayout, Side, SplitNode } from './layout-types.js';
import { containsLeaf } from './layout-tree.js';

/** The edge containers of a tree and the node between them that holds the main area (shell §2). */
export interface EdgeNodes {
  /** The column at the shell's left edge: the root row's first child, when it does not hold the main area. */
  readonly left?: LayoutNode;
  /** The column at the right edge (the rail's): the root row's last child, when it does not hold the main area. */
  readonly right?: LayoutNode;
  /** The group under the main area between the columns: the last child of the column holding the main area. */
  readonly bottom?: LayoutNode;
  /** The node between the left and the right containers that holds the main area (the root when there is no row). */
  readonly middle: LayoutNode;
}

const holdsMain = (n: LayoutNode) => containsLeaf(n, 'main');

/** The edge containers of a tree (shell §2): found by their place, never by an id. */
export function edgeNodes(root: LayoutNode): EdgeNodes {
  let middle = root;
  let left: LayoutNode | undefined;
  let right: LayoutNode | undefined;
  if (root.kind === 'split' && root.dir === 'row') {
    const i = root.children.findIndex(holdsMain);
    if (i >= 0) {
      middle = root.children[i];
      if (i > 0) left = root.children[0];
      if (i < root.children.length - 1) right = root.children[root.children.length - 1];
    }
  }
  let bottom: LayoutNode | undefined;
  if (middle.kind === 'split' && middle.dir === 'column') {
    const i = middle.children.findIndex(holdsMain);
    if (i >= 0 && i < middle.children.length - 1) bottom = middle.children[middle.children.length - 1];
  }
  return { left, right, bottom, middle };
}

/** The edge container at `home`, if the layout has one. */
export function edgeOf(layout: ShellLayout, home: Home): LayoutNode | undefined {
  return edgeNodes(layout.root)[home];
}

/** The edge container a node (a group, a split) is in, if any. */
export function homeOf(layout: ShellLayout, id: string): Home | undefined {
  const e = edgeNodes(layout.root);
  for (const home of ['left', 'right', 'bottom'] as const) {
    const n = e[home];
    if (n && holds(n, id)) return home;
  }
  return undefined;
}

function holds(n: LayoutNode, id: string): boolean {
  return n.id === id || (n.kind === 'split' && n.children.some((c) => holds(c, id)));
}

/**
 * Whether a split at `node` on `side` would put a group outside the edge containers (shell §2, docking L1 One tree): the
 * root row split at its left or right, or an edge container itself split along the line it lies in (a side column at
 * its left or right, the bottom group above or below it). Its split would join the line it lies in and take the edge's
 * place, the edge container dropping inward with its size lost; a split across an edge container stays inside it.
 */
export function splitsOutside(root: LayoutNode, node: string, side: Side): boolean {
  const along = side === 'left' || side === 'right';
  if (node === root.id) return along && root.kind === 'split' && root.dir === 'row';
  const e = edgeNodes(root);
  if (node === e.left?.id || node === e.right?.id) return along;
  return node === e.bottom?.id && !along;
}

/** The group a drop on the bottom edge joins (docking L3): the bottom container when it is one group. */
export function bottomGroup(layout: ShellLayout): GroupNode | undefined {
  const b = edgeNodes(layout.root).bottom;
  return b?.kind === 'group' ? b : undefined;
}

/**
 * The edge containers kept outermost (shell §2: never inside another split): a root column whose row around the main
 * area has outer parts (a group split off below the whole row, say) becomes a root row of those parts around the
 * column, so the columns run the shell's height and the bottom group spans between them. The layout as it is when
 * nothing moves; new ids from `seq`. `normalize` runs this and normalizes again what it changes.
 */
export function hoistEdges(layout: ShellLayout): ShellLayout {
  const root = layout.root;
  if (root.kind !== 'split' || root.dir !== 'column') return layout;
  const i = root.children.findIndex(holdsMain);
  const m = root.children[i];
  if (!m || m.kind !== 'split' || m.dir !== 'row') return layout;
  const j = m.children.findIndex(holdsMain);
  const last = m.children.length - 1;
  const left = j > 0 ? m.children[0] : undefined;
  const right = j < last ? m.children[last] : undefined;
  if (!left && !right) return layout;
  let seq = layout.seq;
  const inner = m.children.slice(left ? 1 : 0, right ? last : last + 1);
  const mid: LayoutNode =
    inner.length === 1 ? sizeless(inner[0]) : { kind: 'split', id: `s${seq++}`, dir: 'row', children: inner };
  const children = [...root.children];
  children[i] = mid;
  const column: SplitNode = { ...sizeless(root), children };
  const outer: LayoutNode[] = [];
  if (left) outer.push(left);
  outer.push(column);
  if (right) outer.push(right);
  return { ...layout, seq, root: { kind: 'split', id: m.id, dir: 'row', children: outer } };
}

/**
 * `g` as a new group in the edge container at `home` (at `index` among its groups, default the end; shell §2), or as
 * that container made at its side, `size` px: a left column first in the root row, a right one last, a bottom group
 * under the node holding the main area. The tree not normalized (the caller's operation ends in `normalize`).
 */
export function withEdge(
  root: LayoutNode,
  home: Home,
  g: GroupNode,
  index: number | undefined,
  size: number,
  splitId: () => string,
): LayoutNode {
  const e = edgeNodes(root);
  const c = e[home];
  // Groups stack in a column at the sides, side by side at the bottom.
  const dir = home === 'bottom' ? 'row' : 'column';
  if (c) {
    if (c.kind === 'split' && c.dir === dir) {
      const children = [...c.children];
      children.splice(at(index, children.length), 0, g);
      return replace(root, c.id, { ...c, children });
    }
    const first = index === 0;
    const children = first ? [g, sizeless(c)] : [sizeless(c), g];
    const size = c.kind === 'group' || c.kind === 'split' ? c.size : undefined;
    return replace(root, c.id, { kind: 'split', id: splitId(), dir, children, size } as SplitNode);
  }
  const made: GroupNode = { ...g, size };
  if (home === 'bottom') {
    const m = e.middle;
    if (m.kind === 'split' && m.dir === 'column') return replace(root, m.id, { ...m, children: [...m.children, made] });
    return replace(root, m.id, { kind: 'split', id: splitId(), dir: 'column', children: [sizeless(m), made] });
  }
  const children =
    root.kind === 'split' && root.dir === 'row' ? [...root.children] : [root.kind === 'split' ? sizeless(root) : root];
  if (home === 'left') children.unshift(made);
  else children.push(made);
  const id = root.kind === 'split' && root.dir === 'row' ? root.id : splitId();
  return { kind: 'split', id, dir: 'row', children };
}

function at(index: number | undefined, length: number): number {
  return index === undefined ? length : Math.max(0, Math.min(length, Math.round(index)));
}

/** The tree with the node of `id` replaced (the first found; the path to it rebuilt). */
function replace(n: LayoutNode, id: string, by: LayoutNode): LayoutNode {
  if (n.id === id) return by;
  if (n.kind !== 'split') return n;
  let changed = false;
  const children = n.children.map((c) => {
    const k = replace(c, id, by);
    if (k !== c) changed = true;
    return k;
  });
  return changed ? { ...n, children } : n;
}

function sizeless<N extends LayoutNode>(n: N): N {
  if ((n.kind !== 'group' && n.kind !== 'split') || n.size === undefined) return n;
  const { size: _, ...rest } = n as GroupNode | SplitNode;
  return rest as unknown as N;
}
