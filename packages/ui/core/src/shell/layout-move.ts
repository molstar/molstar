/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One operation for every move (shell §2, docking L2): `moveTarget` a view, `moveGroup` a group's views, each checked
// against the rules (`move-rules.ts`) and refused when it changes nothing; pure, ending in `normalize`.

import type { DockTarget, ShellLayout, ViewRef } from './layout-types.js';
import { findGroup, findView, nodeOf } from './layout-index.js';
import { keepHidden, moveView, selectView } from './layout-ops.js';
import { splitsOutside } from './layout-edges.js';
import { type MoveRules, moveRefusal, NoRules, type Refusal } from './move-rules.js';

/**
 * Whether a target's group or node is in the layout (the content, the edges and a band's edge always are: they are made), and a split
 * there stays inside the edge containers (`splitsOutside`).
 */
function targetThere(layout: ShellLayout, target: DockTarget): boolean {
  if (target.kind === 'tab') return !!findGroup(layout, target.group);
  if (target.kind === 'split') {
    if (splitsOutside(layout.root, target.node, target.side)) return false;
    return target.node === 'content' || !!nodeOf(layout, target.node);
  }
  return true;
}

/** A layout's shape: its trees, windows and hidden views, the nodes' ids and `seq` aside. */
function shape(l: ShellLayout): string {
  return JSON.stringify([l.root, l.windows, l.hidden, l.rail], (k, v) => (k === 'id' ? undefined : v));
}

/** Two layouts that read the same (`shape`: a move that only renames a group changes nothing). */
function same(a: ShellLayout, b: ShellLayout): boolean {
  return a === b || shape(a) === shape(b);
}

/**
 * `ref` moved to `target` (docking L2): the layout it makes (normalized), or why not: the rules refuse it (the lock, a
 * view not chosen, its `moves`, a join refused), the target is not there, or it changes nothing (a view onto its own
 * place, whether or not it was its group's active one). A view not placed yet is placed there; a hidden one shows.
 */
export function moveTarget(
  layout: ShellLayout,
  ref: ViewRef,
  target: DockTarget,
  rules: MoveRules = NoRules,
): ShellLayout | Refusal {
  const refused = moveRefusal(layout, [ref], target, rules, findView(layout, ref)?.group.id);
  if (refused) return refused;
  if (!targetThere(layout, target)) return { refused: 'nowhere' };
  const next = moveView(layout, ref, target);
  // onto its own place: the same layout but for the view made active, its group open; a hidden one shows again, a change
  const placed = findView(layout, ref) && !layout.hidden.includes(ref) ? selectView(layout, ref) : layout;
  return same(next, placed) ? { refused: 'unchanged' } : next;
}

/**
 * A group's views moved to `target` as one (docking L2, a group header's drag), in their order, its active view kept
 * active and its hidden views hidden; refused as `moveTarget` is (every view of it checked), and onto itself.
 */
export function moveGroup(
  layout: ShellLayout,
  group: string,
  target: DockTarget,
  rules: MoveRules = NoRules,
): ShellLayout | Refusal {
  const place = findGroup(layout, group);
  if (!place) return { refused: 'nowhere' };
  const { views, active } = place.group;
  const refused = moveRefusal(layout, views, target, rules, group);
  if (refused) return refused;
  if (!targetThere(layout, target)) return { refused: 'nowhere' };
  if ((target.kind === 'tab' && target.group === group) || (target.kind === 'split' && target.node === group)) {
    return { refused: 'unchanged' };
  }
  let next: ShellLayout;
  if (target.kind === 'tab') {
    next = layout;
    const at = target.index ?? Number.POSITIVE_INFINITY;
    views.forEach((v, i) => {
      next = moveView(next, v, { kind: 'tab', group: target.group, index: at + i });
    });
  } else {
    // the first view makes the group the target asks for, the rest join it
    const id = `g${layout.seq}`;
    next = moveView({ ...layout, seq: layout.seq + 1 }, views[0], target, id);
    const made = findView(next, views[0])?.group.id ?? id;
    for (const v of views.slice(1)) next = moveView(next, v, { kind: 'tab', group: made });
  }
  next = keepHidden(next, layout.hidden);
  if (active && !layout.hidden.includes(active)) next = selectView(next, active);
  return same(next, layout) ? { refused: 'unchanged' } : next;
}
