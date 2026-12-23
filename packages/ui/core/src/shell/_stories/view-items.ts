/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { ToolbarItem } from '../../components/toolbar/toolbar.js';
import type { ViewRef } from '../layout.js';
import { PlacementRows, placementRows } from '../placement-items.js';
import type { ShellModel } from '../shell-model.js';
import type { MenuItem } from '../../components/context-menu/context-menu.js';
import { viewHandle } from '../view-handle.js';

// An app's own toolbar items for the stage's views, as the stories' app makes them from the shell's parts: where a press
// puts a view (`placements.pressTarget`), its places as rows (`placementRows`), its handle (`viewHandle`).

/** What may move a view: a new value at each change. */
const sources = (shell: ShellModel): ReadonlyState<unknown>[] => [
  shell.layout,
  shell.maximized,
  shell.placements.over,
  shell.placements.inPlace,
];

/** The places of `ref` as a menu's rows, the one it has checked, a refused one greyed with its reason. */
function places(shell: ShellModel, ref: ViewRef): ReadonlyState<MenuItem[]> {
  return derive(sources(shell), () =>
    placementRows(shell, ref).map((row, i): MenuItem => {
      const { icon, placement } = PlacementRows[i];
      return { ...row, icon, group: placement === 'off' ? 'off' : 'on' };
    }),
  );
}

/** A view's item: a press places it, or takes it off; pressed while it is placed; its menu its places. */
export function viewItem(shell: ShellModel, ref: ViewRef): ToolbarItem {
  const def = shell.view(ref)!;
  const placed = () => shell.placements.placementOf(ref) !== 'off';
  return {
    id: `place:${ref}`,
    icon: def.icon,
    label: `Place ${def.title}`,
    on: derive(sources(shell), placed),
    menu: places(shell, ref),
    run: () => {
      const to = placed() ? ({ placement: 'off' } as const) : shell.placements.pressTarget(ref);
      if ('placement' in to) shell.place(ref, to.placement, 'side' in to ? to.side : undefined, { by: 'person' });
    },
  };
}

/** The items of the view over the content (none without one): its name, a handle whose menu is its places, and its ✕. */
export function overItems(shell: ShellModel): ReadonlyState<readonly ToolbarItem[]> {
  return derive(shell.placements.over, (ref): readonly ToolbarItem[] => {
    if (!ref) return [];
    const { icon, title } = shell.view(ref)!;
    return [
      { id: `over:${ref}`, icon, label: title, menu: places(shell, ref), attach: (button) => viewHandle(button, ref) },
      {
        id: `over-close:${ref}`,
        icon: 'x',
        label: `Close ${title}`,
        run: () => void shell.place(ref, 'off', undefined, { by: 'person' }),
      },
    ];
  });
}
