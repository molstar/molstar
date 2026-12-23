/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The placements as rows (shell §2.1, Placements): a row a placement and side, read when a menu opens (a reason that
// came or went since is current), a refused row greyed with its reason; for Move to, a handle's menu,
// `view.place` and an app's own items alike.

import type { MenuItem } from '../components/context-menu/context-menu.js';
import type { IconName } from '../components/icon/icon.js';
import type { Side, ViewRef } from './layout.js';
import type { StagePlacement } from './placements.js';
import type { ShellModel } from './shell-model.js';

/** A row's placement and side, by id (`replace`, `beside-right` …, `over`, `off`). */
export interface PlacementRow {
  readonly id: string;
  readonly placement: StagePlacement;
  readonly side?: Side;
  readonly icon: IconName;
}

/** Every placement, `beside` once a side, in the order the rows show. */
export const PlacementRows: readonly PlacementRow[] = [
  { id: 'replace', placement: 'replace', icon: 'maximize-2' },
  { id: 'beside-right', placement: 'beside', side: 'right', icon: 'panel-right' },
  { id: 'beside-left', placement: 'beside', side: 'left', icon: 'panel-left' },
  { id: 'beside-bottom', placement: 'beside', side: 'bottom', icon: 'panel-bottom' },
  { id: 'beside-top', placement: 'beside', side: 'top', icon: 'panel-top' },
  { id: 'over', placement: 'over', icon: 'app-window' },
  { id: 'off', placement: 'off', icon: 'eye-off' },
];

/** A row's words (`ShellLabels`). */
export function placementLabel(shell: ShellModel, row: PlacementRow): string {
  const t = shell.labels;
  return row.placement === 'replace'
    ? t.placeReplace
    : row.placement === 'beside'
      ? t.placeBeside(row.side!)
      : row.placement === 'over'
        ? t.placeOver
        : t.placeOff;
}

/**
 * The placements of `ref` as menu rows (the person's): the one it has checked, a refused one greyed with its reason
 * (`StagePlacements.refusal`), none in a shell without placements; Off after a separator; each a `place` of the person's (one undo step).
 */
export function placementRows(shell: ShellModel, ref: ViewRef, rows = PlacementRows): MenuItem[] {
  if (!shell.hasPart('placements')) return [];
  const now = shell.placements.placed(ref);
  return rows.map((r) => ({
    id: `place:${r.id}`,
    label: placementLabel(shell, r),
    icon: r.icon,
    choice: true,
    on: now.placement === r.placement && (r.placement !== 'beside' || now.side === r.side),
    reason: shell.placements.refusal(ref, r.placement, r.side),
    separated: r.placement === 'off',
    run: () => shell.place(ref, r.placement, r.side, { by: 'person' }),
  }));
}
