/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The placements as rows (shell §2.1, Placements): a row a placement and side, read when a menu opens (a reason that
// came or went since is current), a refused row greyed with its reason; for Move to, a view's toolbar item and
// `view.place` alike. The toolbar's items for the stage's views (`placementItem`, `paneToggle`): items only, drawn by
// whichever toolbar an app gives them to.

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ContextMenuItem } from '../components/context-menu/context-menu.js';
import type { IconName } from '../components/icon/icon.js';
import type { ToolbarItem, ToolbarMenuRow } from '../components/toolbar/toolbar.js';
import { type Side, type ViewRef, viewOpen } from './layout.js';
import type { StagePlacement } from './placements.js';
import type { ShellLabels } from './shell-labels.js';
import type { ShellModel } from './shell-model.js';
import { viewHandle } from './view-handle.js';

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
 * (`StagePlacements.refusal`), Off after a separator; each a `place` of the person's (one undo step).
 */
export function placementRows(shell: ShellModel, ref: ViewRef, rows = PlacementRows): ContextMenuItem[] {
  const now = shell.placements.placed(ref);
  return rows.map((r) => ({
    id: `place:${r.id}`,
    label: placementLabel(shell, r),
    icon: r.icon,
    checked: now.placement === r.placement && (r.placement !== 'beside' || now.side === r.side),
    disabled: shell.placements.refusal(ref, r.placement, r.side),
    separated: r.placement === 'off',
    run: () => shell.place(ref, r.placement, r.side, { by: 'person' }),
  }));
}

/** What the stage's placements depend on: a new value at each change that may move one (and the view's own reasons). */
function placementSources(shell: ShellModel, ref: ViewRef): ReadonlyState<unknown>[] {
  const refuse = shell.view(ref)?.placements?.refuse ?? {};
  const reasons = Object.values(refuse).filter((r): r is ReadonlyState<string | undefined> => isState(r));
  return [
    shell.layout,
    shell.views,
    shell.absent,
    shell.maximized,
    shell.placements.over,
    shell.placements.inPlace,
    shell.locked,
    ...reasons,
  ];
}

/** The placements of `ref` as a toolbar menu's rows (a choice; Off its own group; a refused row greyed with its reason). */
function placementMenu(shell: ShellModel, ref: ViewRef): ToolbarMenuRow[] {
  return PlacementRows.map((r): ToolbarMenuRow => {
    const row = placementRows(shell, ref, [r])[0];
    return {
      id: row.id,
      label: row.label,
      icon: r.icon,
      group: r.placement === 'off' ? 'off' : 'on',
      choice: true,
      pressed: new State(!!row.checked).asReadonly,
      ...(row.disabled ? { disabled: row.disabled } : {}),
      run: row.run,
    };
  });
}

/** The changes that may change `ref`'s placement rows, as one text (the rows made again only when it changes). */
function shownOf(shell: ShellModel, ref: ViewRef, sources: ReadonlyState<unknown>[]): ReadonlyState<string> {
  return derive(sources, () =>
    JSON.stringify([
      shell.placements.placed(ref),
      PlacementRows.map((r) => shell.placements.refusal(ref, r.placement, r.side)),
    ]),
  );
}

/**
 * A view's item for a toolbar's view segment (shell §2.1, Placements): a press toggles it (off to its last placement
 * when allowed now, else to the first it allows: `StagePlacements.pressTarget`; placed, off), pressed while it is placed,
 * greyed with the reason while off with every placement refused; its menu offers the placements as a choice, a refused one greyed with its
 * reason. Every act the person's. `labels`: the words of its menu button (`placeView`), the shell's by default.
 */
export function placementItem(
  shell: ShellModel,
  ref: ViewRef,
  labels: Pick<ShellLabels, 'placeView'> = shell.labels,
): ToolbarItem {
  const def = shell.view(ref);
  const sources = placementSources(shell, ref);
  const placed = derive(sources, () => shell.placements.placementOf(ref) !== 'off');
  // the rows made again only when what they show changes (a placement, a reason), not at every layout write
  const shown = shownOf(shell, ref, sources);
  const menu = derive(shown, () => placementMenu(shell, ref));
  // off with every placement refused: greyed with the reason, as `view.place` greys a row
  const disabled = derive(sources, () => {
    if (shell.placements.placementOf(ref) !== 'off') return false;
    const to = shell.placements.pressTarget(ref);
    return 'reason' in to ? to.reason : false;
  });
  // a press refused on the way (a move the rows could not foresee, a view the person may not remove): its reason in the
  // item's tip until the layout changes, the menu still open (a greyed item would close it)
  const title = def ? labels.placeView(def.title) : ref;
  const icon = def?.icon ?? 'panel-right';
  const said = new State<{ readonly reason: string; readonly at: unknown } | undefined>(undefined);
  // its words a text first, so the face is made again only when they change (not at every layout write)
  const tip = derive([said, ...sources], () => {
    const s = said.value;
    const now = s && s.at === shell.layout.value && s.reason;
    return now ? `${title}: ${now}` : title;
  });
  const face = derive(tip, (t) => ({ icon, title: t }));
  const say = (reason: string) => said.set({ reason, at: shell.layout.value });
  return {
    id: `place:${ref}`,
    icon,
    title,
    face,
    pressed: placed,
    disabled,
    menu,
    run: () => {
      if (shell.placements.placementOf(ref) !== 'off') {
        const r = shell.place(ref, 'off', undefined, { by: 'person' });
        if (!r.ok) say(r.reason);
        return;
      }
      let reason: string | undefined;
      for (const to of shell.placements.pressTargets(ref)) {
        const r = shell.place(ref, to.placement, to.side, { by: 'person' });
        if (r.ok) return;
        reason ??= r.reason;
      }
      if (reason) say(reason);
    },
  };
}

/**
 * A toolbar item bound to a pane (shell §2.1): pressed while the view shows (on screen where it is, or placed on the
 * stage); a press hides it where it is, or shows it (back in its place, or at its home). The person's.
 */
export function paneToggle(shell: ShellModel, ref: ViewRef): ToolbarItem {
  const def = shell.view(ref);
  const shows = () => shell.placements.holds(ref) || (shell.shows(ref) && viewOpen(shell.layout.value, ref));
  const pressed = derive(
    [shell.layout, shell.views, shell.absent, shell.placements.over, shell.placements.inPlace],
    shows,
  );
  return {
    id: `pane:${ref}`,
    icon: def?.icon ?? 'panel-right',
    title: def?.title ?? ref,
    pressed,
    run: () => {
      if (!shows()) shell.reveal(ref, { by: 'person' });
      else if (shell.placements.holds(ref)) shell.place(ref, 'off', undefined, { by: 'person' });
      else shell.close(ref, { by: 'person' });
    },
  };
}

/**
 * The over view's items (shell §2.1, An over view as a card), for a toolbar line's view segment: none while no view is
 * over the content; else its face (its icon and title, a press opening its menu: its placements, `placementRows`'
 * order; a drag from it moves the view: its handle) and a trailing ✕ placing it off ("Close <title>",
 * `ShellLabels.closeOver`; pressed with the focus on it, the focus goes to the content's group). For a framed view and a card
 * alike: a card has no header, so its name, menu and close are here. Every act the person's.
 */
export function overItem(
  shell: ShellModel,
  labels: Pick<ShellLabels, 'closeOver'> = shell.labels,
): ReadonlyState<readonly ToolbarItem[]> {
  return derive(shell.placements.over, (ref): readonly ToolbarItem[] => {
    if (!ref) return [];
    const def = shell.view(ref);
    const icon = def?.icon ?? 'app-window';
    const title = shell.paneTitle(ref);
    const face = derive(title, (t) => ({ icon, title: t }));
    const close = derive(title, (t) => ({ icon: 'x' as const, title: labels.closeOver(t) }));
    const menu = derive(shownOf(shell, ref, placementSources(shell, ref)), () => placementMenu(shell, ref));
    return [
      // its face is the view's handle (shell §2.1, A view's handle): a drag from it moves the view; its press is its own
      // (`data-own-press`: its menu, the places)
      { id: `over:${ref}`, icon, title: title.value, face, menu, attach: (button) => viewHandle(button, ref) },
      {
        id: `over-close:${ref}`,
        icon: 'x',
        title: labels.closeOver(title.value),
        face: close,
        run: (anchor) => {
          // read before the place: the button leaves the page with it
          const had = anchor.contains(anchor.ownerDocument.activeElement);
          const main = anchor.closest('[data-msui-shell]')?.querySelector<HTMLElement>('[data-msui-shell-main]');
          shell.place(ref, 'off', undefined, { by: 'person' });
          if (had && main) focusContent(main);
        },
      },
    ];
  });
}

/**
 * The focus after the ✕ took its button away (shell §2.1): the content's group in the shell's main area (its first
 * focusable group that shows), else the main area.
 */
function focusContent(main: HTMLElement): void {
  const groups = main.querySelectorAll<HTMLElement>('[role="group"][tabindex]:not([tabindex="-1"])');
  const group = [...groups].find((g) => !g.closest('[hidden], [data-shown="false"], [data-over-view]'));
  (group ?? main).focus({ preventScroll: true });
}
