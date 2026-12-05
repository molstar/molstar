/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Folding in place (shell §2, Folds): what a fold folds, read from where the group is, and the operations on the layout
// value. Pure: each takes a layout and returns one (the same value when nothing changes); the model writes it.

import { edgeNodes } from './layout-edges.js';
import { findGroup, layoutIndex } from './layout-index.js';
import { selectView, setFold } from './layout-ops.js';
import type { IconName } from '../components/icon/icon.js';
import type { GroupNode, Home, LayoutNode, ShellLayout, ViewRef } from './layout-types.js';

/**
 * How a folded group draws (shell §3.3): `edge`, the column at a side folded whole (the left one to its strip, the right
 * one into the rail); `button`, the bottom group folded to one button; `header`, any other docked group (a lower group in
 * a column) to its 32 px header. Undefined: a group that does not fold (in the main area's region, a window).
 */
export type FoldKind = 'edge' | 'button' | 'header';

/** Where a group folds to: its kind, its edge container (`home`) and the container's head (whose fold folds it whole). */
export interface FoldPlace {
  readonly kind: FoldKind;
  readonly home?: Home;
  readonly head?: GroupNode;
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

/** Where a group folds to (`FoldPlace`); undefined for a group that does not fold (the region's, a window's). */
export function foldPlace(layout: ShellLayout, groupId: string): FoldPlace | undefined {
  const ix = layoutIndex(layout);
  const place = ix.groups.get(groupId);
  if (!place || place.window || ix.regionGroups.has(groupId)) return undefined;
  const e = edgeNodes(layout.root);
  for (const home of ['left', 'right', 'bottom'] as const) {
    const c = e[home];
    if (!c || !holds(c, groupId)) continue;
    const head = edgeHead(layout, home);
    if (head?.id !== groupId) return { kind: 'header', home, head };
    return { kind: home === 'bottom' ? 'button' : 'edge', home, head };
  }
  return { kind: 'header' };
}

/** The fold button's icon (shell §3.1): toward the edge a column folds to, down for a header or the bottom's button. */
export function foldIcon(place: FoldPlace | undefined): IconName | undefined {
  if (!place) return undefined;
  if (place.kind !== 'edge') return 'chevron-down';
  return place.home === 'left' ? 'chevrons-left' : 'chevrons-right';
}

function holds(n: LayoutNode, id: string): boolean {
  return n.id === id || (n.kind === 'split' && n.children.some((c) => holds(c, id)));
}

/** Folded: by its own fold, or with its edge container (its head folded: shell §3.3, a lower group under a folded column). */
export function isFolded(layout: ShellLayout, groupId: string): boolean {
  const g = findGroup(layout, groupId)?.group;
  if (!g) return false;
  if (g.fold) return true;
  return !!foldPlace(layout, groupId)?.head?.fold;
}

/** The person's fold (shell §2, Folds), from open only: a group already folded, or one that does not fold, stays. */
export function foldGroup(layout: ShellLayout, groupId: string): ShellLayout {
  if (!foldPlace(layout, groupId) || isFolded(layout, groupId)) return layout;
  return setFold(layout, groupId, { by: 'person' });
}

/**
 * Unfolds a group whoever folded it, and its edge container when it is under a folded head; `ref` (a view of it) then
 * shows in it (its active one, back if it was hidden).
 */
export function unfoldGroup(layout: ShellLayout, groupId: string, ref?: ViewRef): ShellLayout {
  const g = findGroup(layout, groupId)?.group;
  if (!g) return layout;
  let l = unfoldColumn(layout, groupId);
  if (g.fold) l = setFold(l, groupId, undefined);
  return ref && g.views.includes(ref) ? selectView(l, ref) : l;
}

/** The head of a group's edge container unfolded (a view shown in a lower group of a folded column shows: shell §2). */
export function unfoldColumn(layout: ShellLayout, groupId: string): ShellLayout {
  const head = foldPlace(layout, groupId)?.head;
  return head?.fold && head.id !== groupId ? setFold(layout, head.id, undefined) : layout;
}

/** The part's own fold (shell §2, Folds: it had nothing to show): an open group rests; a folded one stays as it is. */
export function restGroup(layout: ShellLayout, groupId: string): ShellLayout {
  const g = findGroup(layout, groupId)?.group;
  if (!g || g.fold || !foldPlace(layout, groupId)) return layout;
  return setFold(layout, groupId, { by: 'part' });
}

/** Its content came back: what the part folded unfolds; the person's fold stays (shell §2, Folds). */
export function wakeGroup(layout: ShellLayout, groupId: string): ShellLayout {
  const g = findGroup(layout, groupId)?.group;
  return g?.fold?.by === 'part' ? setFold(layout, groupId, undefined) : layout;
}

/** Folded, it unfolds (`unfoldGroup`); open, the person folds it (`foldGroup`). */
export function toggleFold(layout: ShellLayout, groupId: string): ShellLayout {
  return isFolded(layout, groupId) ? unfoldGroup(layout, groupId) : foldGroup(layout, groupId);
}
