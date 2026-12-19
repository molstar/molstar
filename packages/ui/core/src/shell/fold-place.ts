/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a group folds to (shell §2, Folds), read from its place: below the operations, so `normalize` can keep a fold
// only on a group that has somewhere to fold to.

import { edgeNodes } from './layout-edges.js';
import { layoutIndex } from './layout-index.js';
import type { GroupNode, Home, LayoutNode, ShellLayout } from './layout-types.js';

/**
 * Whether an edge container's head folds the container whole (shell §2, Folds): the person's fold and the shell's do;
 * a side column's head its part rested folds alone (a rest is its group's own), the bottom's head with any fold (it is
 * its container's one foldable group).
 */
export function foldsContainer(head: GroupNode | undefined, home: Home): boolean {
  const f = head?.fold;
  return !!f && (home === 'bottom' || f.by !== 'part');
}

/**
 * How a folded group draws (shell §3.3): `edge`, the column at a side folded whole (the left one to its strip, the right
 * one into the rail); `button`, the bottom group folded to one button; `header`, a lower group in a side column to its
 * 32 px header.
 */
export type FoldKind = 'edge' | 'button' | 'header';

/** Where a group folds to: its kind, its edge container (`home`) and the container's head (whose fold folds it whole). */
export interface FoldPlace {
  readonly kind: FoldKind;
  readonly home: Home;
  readonly head: GroupNode;
}

/**
 * The head of an edge container (shell §2): its first group toward the shell's edge, the one whose fold folds the
 * container whole. The right one is the rail's group.
 */
export function edgeHead(layout: ShellLayout, home: Home): GroupNode | undefined {
  if (home === 'right') return layoutIndex(layout).rail;
  let n: LayoutNode | undefined = edgeNodes(layout.root)[home];
  while (n?.kind === 'split') n = n.children[0];
  return n?.kind === 'group' ? n : undefined;
}

/**
 * Where a group folds to (`FoldPlace`): an edge container's head (the side columns', the bottom's), or a lower group in a
 * side column. Undefined for every other group (the region's, a window's, one outside the edge containers, a bottom
 * group beside the bottom's head): it does not fold, a fold would leave it a sliver nothing names.
 */
export function foldPlace(layout: ShellLayout, groupId: string): FoldPlace | undefined {
  const ix = layoutIndex(layout);
  const place = ix.groups.get(groupId);
  if (!place || place.window || ix.regionGroups.has(groupId)) return undefined;
  const e = edgeNodes(layout.root);
  for (const home of ['left', 'right', 'bottom'] as const) {
    const c = e[home];
    if (!c || !holds(c, groupId)) continue;
    const head = edgeHead(layout, home);
    if (!head) return undefined;
    if (head.id === groupId) return { kind: home === 'bottom' ? 'button' : 'edge', home, head };
    return home !== 'bottom' && ix.columns.has(groupId) ? { kind: 'header', home, head } : undefined;
  }
  return undefined;
}

function holds(n: LayoutNode, id: string): boolean {
  return n.id === id || (n.kind === 'split' && n.children.some((c) => holds(c, id)));
}

/** The layout with the fold taken off every group that has no fold place (`normalize`'s last step; the same value when none). */
export function withoutStrayFolds(layout: ShellLayout): ShellLayout {
  const ix = layoutIndex(layout);
  let stray: Set<string> | undefined;
  for (const g of ix.docked) {
    if (g.fold && !foldPlace(layout, g.id)) (stray ??= new Set()).add(g.id);
  }
  if (!stray) return layout;
  const s = stray;
  const map = (n: LayoutNode): LayoutNode => {
    if (n.kind === 'group') {
      if (!s.has(n.id)) return n;
      const { fold: _, ...rest } = n;
      return rest;
    }
    if (n.kind === 'split') return { ...n, children: n.children.map(map) };
    if (n.kind === 'main' && n.root) return { ...n, root: map(n.root) };
    return n;
  };
  return { ...layout, root: map(layout.root) };
}
