/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Folding in place (shell §2, Folds): what a fold folds, read from where the group is, and the operations on the layout
// value. Pure: each takes a layout and returns one (the same value when nothing changes); the model writes it.

import type { IconName } from '../components/icon/icon.js';
import { type FoldPlace, foldPlace, foldsContainer } from './fold-place.js';
import { edgeNodes } from './layout-edges.js';
import { findGroup } from './layout-index.js';
import { selectView, setFold } from './layout-ops.js';
import type { GroupNode, LayoutNode, ShellLayout, ViewRef } from './layout-types.js';

export { edgeHead, type FoldKind, type FoldPlace, foldPlace, foldsContainer } from './fold-place.js';

/** The fold button's icon (shell §3.1): toward the edge a column folds to, down for a header or the bottom's button. */
export function foldIcon(place: FoldPlace | undefined): IconName | undefined {
  if (!place) return undefined;
  if (place.kind !== 'edge') return 'chevron-down';
  return place.home === 'left' ? 'chevrons-left' : 'chevrons-right';
}

/**
 * Folded: by its own fold, or with its edge container (its head folded by the person or the shell: shell §3.3, a lower
 * group under a folded column; a head its part rested folds alone).
 */
export function isFolded(layout: ShellLayout, groupId: string): boolean {
  const g = findGroup(layout, groupId)?.group;
  if (!g) return false;
  if (g.fold) return true;
  const place = foldPlace(layout, groupId);
  return !!place && foldsContainer(place.head, place.home);
}

/**
 * Folded to its 32 px header in its column (shell §3.3): a lower group folded on its own, or the left column's head its
 * part rested (alone: the column open under it). The right column's head rested alone draws nothing (the rail is its
 * strip).
 */
export function foldedToHeader(layout: ShellLayout, groupId: string): boolean {
  const g = findGroup(layout, groupId)?.group;
  const place = g?.fold && foldPlace(layout, groupId);
  if (!place) return false;
  return place.kind === 'header' || (place.kind === 'edge' && place.home === 'left' && !foldsContainer(g, 'left'));
}

/**
 * The person's fold (shell §2, Folds), from open only: a group already folded, or one that does not fold, stays. A side
 * column's head its part rested alone, over an open group of its column, is the one exception: the person's fold makes
 * it theirs, and the column folds.
 */
export function foldGroup(layout: ShellLayout, groupId: string): ShellLayout {
  const place = foldPlace(layout, groupId);
  if (!place) return layout;
  const g = findGroup(layout, groupId)?.group;
  // a rested head over an open group of its column (folded whole already, it stays)
  const restedHead =
    place.head.id === groupId &&
    place.home !== 'bottom' &&
    g?.fold?.by === 'part' &&
    !columnFolded(layout, place.home, (x) => !x.fold);
  if (!restedHead && isFolded(layout, groupId)) return layout;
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
  const place = foldPlace(layout, groupId);
  const head = place?.head;
  return head && head.id !== groupId && foldsContainer(head, place.home) ? setFold(layout, head.id, undefined) : layout;
}

/** The part's own fold (shell §2, Folds: it had nothing to show): an open group rests; a folded one stays as it is. */
export function restGroup(layout: ShellLayout, groupId: string): ShellLayout {
  const g = findGroup(layout, groupId)?.group;
  if (!g || g.fold || !foldPlace(layout, groupId)) return layout;
  return setFold(layout, groupId, { by: 'part' });
}

/**
 * The shell's own fold of a side column's head (shell §3.3, the crowded rule): the column folds whole for the main
 * area's room; an open group only.
 */
export function squeezeGroup(layout: ShellLayout, groupId: string): ShellLayout {
  const g = findGroup(layout, groupId)?.group;
  if (!g || g.fold || !foldPlace(layout, groupId)) return layout;
  return setFold(layout, groupId, { by: 'shell' });
}

/** The room came back: what the shell folded unfolds (`squeezeGroup`); any other fold stays. */
export function unsqueezeGroup(layout: ShellLayout, groupId: string): ShellLayout {
  const g = findGroup(layout, groupId)?.group;
  return g?.fold?.by === 'shell' ? setFold(layout, groupId, undefined) : layout;
}

/** Its content came back: what the part folded unfolds; the person's fold and the shell's stay (shell §2, Folds). */
export function wakeGroup(layout: ShellLayout, groupId: string): ShellLayout {
  const g = findGroup(layout, groupId)?.group;
  return g?.fold?.by === 'part' ? setFold(layout, groupId, undefined) : layout;
}

/** Folded, it unfolds (`unfoldGroup`); open, the person folds it (`foldGroup`). */
export function toggleFold(layout: ShellLayout, groupId: string): ShellLayout {
  return isFolded(layout, groupId) ? unfoldGroup(layout, groupId) : foldGroup(layout, groupId);
}

/**
 * Whether a side column is folded whole (shell §3.3): its head folded by the person or the shell, or nothing of it open
 * (`open`: a group not folded with a view to show; a head of only hidden views, or rested, over a folded lower group).
 * Folded, it draws its edge (the left strip, the rail), its views' buttons there, never a header alone in a column's
 * width.
 */
export function columnFolded(layout: ShellLayout, home: 'left' | 'right', open: (g: GroupNode) => boolean): boolean {
  return containerFolded(edgeNodes(layout.root)[home], home, open);
}

/** `columnFolded` read from the edge container's node (a reader that keeps the node: a window's move changes none). */
export function containerFolded(
  c: LayoutNode | undefined,
  home: 'left' | 'right',
  open: (g: GroupNode) => boolean,
): boolean {
  let head = c;
  while (head?.kind === 'split')
    head = home === 'right' && head.dir === 'row' ? head.children.at(-1) : head.children[0];
  if (head?.kind !== 'group') return false;
  if (foldsContainer(head, home)) return true;
  const any = (n: LayoutNode): boolean => (n.kind === 'group' ? open(n) : n.kind === 'split' && n.children.some(any));
  return !any(c!);
}
