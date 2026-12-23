/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a move may do (shell §2, docking L1 Chosen views move, Locks, Whose moves the locks govern): the rules a move is
// checked against and its refusals, pure over a layout. The model says which rules a move is under: the person's ways
// (chosen views, the lock) and every move's (a view's `moves`).

import type { DockTarget, Home, ShellLayout, ViewRef } from './layout-types.js';
import { findGroup, regionHas } from './layout-index.js';
import { bottomGroup, homeOf } from './layout-edges.js';

/**
 * Where a view may go (`ShellViewDef.moves`; docking L1): `true`, anywhere; an object opts in too, with the places it
 * may not take: `float`, a window; `region`, the main area's region; `docked`, a docked group; `join: false`, a view
 * that stands alone (it never shares a group, neither joining one nor taken in); `homes`, the edge containers it may
 * be docked in.
 */
export type ViewMoves =
  | true
  | {
      readonly float?: false;
      readonly region?: false;
      readonly docked?: false;
      readonly join?: false;
      readonly homes?: readonly Home[];
    };

/**
 * The rules a move is checked against: `locked` and `chosen`, the person's ways only (docking L1: an app's own call
 * puts any view where it says); `moves`, every move's, the app's too.
 */
export interface MoveRules {
  /** The layout is fixed (`ShellOptions.locked`). */
  readonly locked?: boolean;
  /** Whether a view may move at all (`ShellOptions.moves: 'chosen'`: it opted in); none, every view. */
  readonly chosen?: (ref: ViewRef) => boolean;
  /** A view's `moves`, if any. */
  readonly moves?: (ref: ViewRef) => ViewMoves | undefined;
  /** Whether the shell has a part (shell §2.2): a window or a band without its own is refused (`noPart`). */
  readonly hasPart?: (id: string) => boolean;
  /** The person moves (an explicit act: a move into a folded column unfolds it, shell §2 Folds). */
  readonly person?: boolean;
}

/**
 * Why a move is refused: the key of its reason in `ShellLabels` (`layoutLocked`, `cannotMove(title)`,
 * `standsAlone(title)`, `cannotRemove(title)`, with `ref` the view titled), or `unchanged` (a view onto its own place) and `nowhere` (no
 * such group or node), which have no words: a target that changes nothing is not offered. `noPart`: the shell is without
 * what it takes (`part`, shell §2.2); a menu leaves it out, its words (`noPart(part)`) are for who asked by a command.
 */
export interface Refusal {
  readonly refused: 'layoutLocked' | 'cannotMove' | 'standsAlone' | 'cannotRemove' | 'unchanged' | 'nowhere' | 'noPart';
  readonly ref?: ViewRef;
  readonly part?: string;
}

export const NoRules: MoveRules = {};

/** The refusal of what a missing part would do (shell §2.2). */
export const noPart = (part: string): Refusal => ({ refused: 'noPart', part });

/** Whether a value is a refusal (`moveTarget`, `moveGroup`). */
export function isRefusal(v: ShellLayout | Refusal): v is Refusal {
  return 'refused' in v;
}

/** What kind of place a target is: a window, the main area's region, or docked (with its edge container, if any). */
function placeOf(layout: ShellLayout, target: DockTarget): { kind: 'float' | 'region' | 'docked'; home?: Home } {
  switch (target.kind) {
    case 'float':
      return { kind: 'float' };
    case 'region':
    case 'band':
      return { kind: 'region' };
    case 'edge':
      return { kind: 'docked', home: target.home };
    default: {
      const id = target.kind === 'tab' ? target.group : target.node;
      if (id === 'content' || regionHas(layout, id)) return { kind: 'region' };
      if (findGroup(layout, id)?.window) return { kind: 'float' };
      return { kind: 'docked', home: homeOf(layout, id) };
    }
  }
}

/**
 * Why moving `refs` (one view, or a group's views) to `target` is refused under `rules`, or undefined: the lock, a view
 * not chosen, a place a view's `moves` forbids, a join a view that stands alone refuses (either way: the view moved or
 * one in the group it would join). `from`: the group the views move from (a reorder in it is no join).
 */
export function moveRefusal(
  layout: ShellLayout,
  refs: readonly ViewRef[],
  target: DockTarget,
  rules: MoveRules,
  from?: string,
): Refusal | undefined {
  const part = target.kind === 'float' ? 'windows' : target.kind === 'band' ? 'bands' : undefined;
  if (part && rules.hasPart?.(part) === false) return noPart(part);
  if (rules.locked) return { refused: 'layoutLocked' };
  if (rules.chosen) for (const ref of refs) if (!rules.chosen(ref)) return { refused: 'cannotMove', ref };
  const place = placeOf(layout, target);
  const moves = (r: ViewRef) => {
    const m = rules.moves?.(r);
    return m === true ? undefined : m;
  };
  for (const ref of refs) {
    const m = moves(ref);
    if (!m) continue;
    if (m[place.kind] === false) return { refused: 'cannotMove', ref };
    if (place.kind === 'docked' && m.homes && !(place.home && m.homes.includes(place.home))) {
      return { refused: 'cannotMove', ref };
    }
  }
  // A join: into a group's tabs, or the bottom edge onto its group (docking L1, `join: false` both ways).
  const into =
    target.kind === 'tab'
      ? target.group
      : target.kind === 'edge' && target.home === 'bottom'
        ? bottomGroup(layout)?.id
        : undefined;
  const group = into === undefined ? undefined : findGroup(layout, into)?.group;
  if (!group) return undefined;
  const moving = new Set(refs);
  const others = group.views.filter((v) => !moving.has(v));
  if (!others.length) return undefined;
  for (const ref of refs) {
    // already in that group: a reorder, no join
    if (group.id === from || group.views.includes(ref)) continue;
    if (moves(ref)?.join === false) return { refused: 'standsAlone', ref };
  }
  if (group.id === from || refs.every((r) => group.views.includes(r))) return undefined;
  for (const v of others) if (moves(v)?.join === false) return { refused: 'standsAlone', ref: v };
  return undefined;
}
