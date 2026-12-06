/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ContextMenuItem } from '../components/context-menu/context-menu.js';
import {
  allGroups,
  columnOf,
  type DockTarget,
  findGroup,
  findView,
  layoutIndex,
  inRegion,
  mainNode,
  moveInColumnTarget,
  isRefusal,
  moveTarget,
  type Rect,
  RightGroup,
  type ViewRef,
} from './layout.js';
import { keyOf, type ShellModel, viewIdOf } from './shell-model.js';
import { dockTarget } from './shell-moves.js';
import { foldIcon, foldPlace, isFolded } from './folds.js';
import { moveToMenu } from './move-to.js';
import { linksOf } from './pane-map.js';

/** Any rectangle: a window target's place does not change whether a view may float. */
const SomeRect = { x: 0, y: 0, width: 0, height: 0 };

/**
 * Whether a layout row moving `ref` to `target` is offered (docking L1: a target a view may not take is never offered):
 * the person may move it (`mayMove`: chosen, not locked) and its `moves` and the joins allow it.
 */
function offers(shell: ShellModel, ref: ViewRef): (target: DockTarget | undefined) => boolean {
  const may = shell.mayMove(ref);
  const layout = shell.layout.value;
  const rules = { moves: (r: ViewRef) => shell.view(r)?.moves };
  // the whole check a move makes: its rules, a target there (inside the edge containers), a change
  return (target) => may && !!target && !isRefusal(moveTarget(layout, ref, target, rules));
}

/** A menu's rows are the person's acts (docking L1): each operation says so. */
const P = { by: 'person' } as const;

/** What a window's keyboard adjusting does (its menu's Move, Resize). */
export type WindowAdjust = 'move' | 'resize';

/**
 * A view's layout menu (shell §2, §3.3: pop out and dock back are moves; D2's order): Fold (its docked group open, shell
 * §3.1); Move to › (every place a drag offers, docking L5); a docked view's Float, Split below, Move up, Move down (in a
 * column), Dock right (away from the right group); a window's Dock (to its home), Move and Resize (from the keyboard),
 * Reset position; then into the main area's region (§2.1), Move to each other window (the short ways); Remove from
 * layout (a single view docked: `close`); the layout rows (`layoutRows`: Reset location, Layouts ›, Reset layout);
 * Put back › (§3.1). The layout rows only where the person may move the view there (docking L1), the reset ones only
 * while the layout is not locked; every row is the person's act.
 */
export function viewMenu(
  shell: ShellModel,
  ref: ViewRef,
  options: { anchorRect?: () => Rect | undefined; adjust?(how: WindowAdjust): void; resetPosition?(): void } = {},
): ContextMenuItem[] {
  const layout = shell.layout.value;
  const place = findView(layout, ref);
  const def = shell.view(ref);
  if (!place || !def) return [];
  const t = shell.labels;
  const items: ContextMenuItem[] = [];
  const offered = offers(shell, ref);
  // Fold first (shell §3.1, the header's order): a docked group that folds and is open
  const fold = foldPlace(layout, place.group.id);
  if (fold && !isFolded(layout, place.group.id)) {
    const run = () => shell.fold(place.group.id, P);
    items.push({ id: 'fold', label: t.fold, icon: foldIcon(fold) ?? 'chevron-down', run });
  }
  const moveTo = moveToMenu(shell, ref);
  if (moveTo) items.push(moveTo);
  if (place.window) {
    if (offered(dockTarget(layout, ref, def, (id) => shell.view(id)))) {
      items.push({ id: 'dock', label: t.dock, icon: 'panel-right', run: () => shell.dock(ref, undefined, P) });
    }
    if (options.adjust) {
      items.push({ id: 'move', label: t.moveWithKeyboard, icon: 'move-3d', run: () => options.adjust?.('move') });
      items.push({
        id: 'resize',
        label: t.resizeWithKeyboard,
        icon: 'maximize-2',
        run: () => options.adjust?.('resize'),
      });
    }
    if (options.resetPosition) {
      items.push({ id: 'reset-position', label: t.resetPosition, icon: 'rotate-ccw', run: options.resetPosition });
    }
  } else {
    if (offered({ kind: 'float', rect: SomeRect })) {
      items.push({
        id: 'float',
        label: t.float,
        icon: 'app-window',
        run: () => shell.float(ref, options.anchorRect?.(), P),
      });
    }
    if (place.group.views.length > 1 && offered({ kind: 'split', node: place.group.id, side: 'bottom' })) {
      items.push({ id: 'split', label: t.splitBelow, icon: 'panel-bottom', run: () => shell.splitBelow(ref, P) });
    }
    if (columnOf(layout, place.group.id)) {
      if (offered(moveInColumnTarget(layout, ref, -1))) {
        items.push({ id: 'up', label: t.moveUp, icon: 'arrow-up', run: () => shell.moveInColumn(ref, -1, P) });
      }
      if (offered(moveInColumnTarget(layout, ref, 1))) {
        items.push({ id: 'down', label: t.moveDown, icon: 'arrow-down', run: () => shell.moveInColumn(ref, 1, P) });
      }
    }
    if (place.group.id !== RightGroup && offered(dockTarget(layout, ref, def, (id) => shell.view(id), RightGroup))) {
      items.push({ id: 'dock', label: t.dockRight, icon: 'panel-right', run: () => shell.dock(ref, RightGroup, P) });
    }
  }
  items.push(...stageItems(shell, ref));
  // Into a window that is open (a window holds several views as tabs).
  for (const g of allGroups(layout)) {
    if (g.id === place.group.id || !layout.windows.some((w) => w.group.id === g.id)) continue;
    if (!offered({ kind: 'tab', group: g.id })) continue;
    const first = shell.view(g.active ?? g.views[0]);
    if (!first) continue;
    items.push({
      id: `into:${g.id}`,
      label: t.moveToWindow(first.title),
      icon: 'app-window',
      run: () => shell.move(ref, { kind: 'tab', group: g.id }, P),
    });
  }
  if (!place.window && (def.instances ?? 'single') === 'single' && def.removable !== false) {
    items.push({ id: 'hide', label: t.removeFromLayout, icon: 'eye-off', run: () => shell.close(ref, P) });
  }
  items.push(...layoutRows(shell, ref));
  // Put back (shell §3.1): every hidden view, under one row, from every frame (reachable in every layout)
  const back = putBackMenu(shell);
  if (back) items.push(back);
  return items;
}

/**
 * Into the main area's region (shell §2.1): beside the app's content, above it, on its top (as the shell's `top`
 * option allows). Not for a view already there (its pane menu moves it).
 */
function stageItems(shell: ShellModel, ref: ViewRef): ContextMenuItem[] {
  const l = shell.layout.value;
  const place = findView(l, ref);
  if (place && !place.window && inRegion(l, place.group.id)) return [];
  const t = shell.labels;
  if (!offers(shell, ref)({ kind: 'region', side: 'right' })) return [];
  const items: ContextMenuItem[] = [
    {
      id: 'stage-right',
      label: t.besideMain,
      icon: 'panel-right',
      run: () => shell.split(ref, 'right', undefined, undefined, P),
    },
    {
      id: 'stage-below',
      label: t.belowMain,
      icon: 'panel-bottom',
      run: () => shell.split(ref, 'bottom', undefined, undefined, P),
    },
  ];
  if (shell.top !== 'overlay') {
    items.push({
      id: 'stage-above',
      label: t.aboveMain,
      icon: 'panel-top',
      run: () => shell.split(ref, 'top', undefined, undefined, P),
    });
  }
  if (shell.top !== 'split') {
    items.push({ id: 'stage-top', label: t.overMainTop, icon: 'panel-top', run: () => shell.toTop(ref, P) });
  }
  return items;
}

/**
 * The layout rows every menu of a view ends with (shell D2, D11): Reset location (the view back at its place in the
 * default layout; greyed with its reason when it is there), Layouts › (the app's named layouts: with two or more), Reset
 * layout. Where the person may arrange: not for a fixed view's location, none while locked. Each runs the person's
 * operation (one undo step).
 */
export function layoutRows(shell: ShellModel, ref: ViewRef | undefined): ContextMenuItem[] {
  const t = shell.labels;
  const items: ContextMenuItem[] = [];
  // Locked: a chosen view says why it has no layout rows (a fixed view is the app's frame: silent)
  if (ref && shell.locked.value && shell.mayMove(ref, true)) {
    return [{ id: 'locked', label: t.layoutLocked, disabled: t.layoutLocked, run: () => {} }];
  }
  if (ref && shell.mayMove(ref)) {
    const title = shell.view(ref)?.title ?? ref;
    items.push({
      id: 'reset-location',
      label: t.resetLocation,
      icon: 'rotate-ccw',
      disabled: shell.atHome(ref) ? t.atHome(title) : undefined,
      run: () => shell.resetLocation(ref, P),
    });
  }
  if (shell.locked.value) return items;
  if (shell.layouts.length > 1) {
    const named = shell.layouts.map(
      (l): ContextMenuItem => ({ id: `layout:${l.id}`, label: l.label, run: () => shell.applyLayout(l.id, P) }),
    );
    items.push({ id: 'layouts', label: t.layoutsMenu, icon: 'layout-grid', items: named, run: () => {} });
  }
  items.push({ id: 'reset', label: t.resetLayout, icon: 'list-restart', run: () => shell.resetLayout(P) });
  return items;
}

/**
 * A pane's menu (shell §2.1: a view in the main area's region, or on its top): Maximize or Show every pane, Split right
 * and below (a group of several), onto the top, Arrange as a grid (or, on the top, Above the main view); Float; Dock
 * right; Close.
 */
export function paneMenu(
  shell: ShellModel,
  ref: ViewRef,
  options: { anchorRect?: () => Rect | undefined } = {},
): ContextMenuItem[] {
  const l = shell.layout.value;
  const place = findView(l, ref);
  const def = shell.view(ref);
  if (!place || !def) return [];
  const t = shell.labels;
  const items: ContextMenuItem[] = [];
  const onTop = mainNode(l).top?.id === place.group.id;
  const offered = offers(shell, ref);
  // in the region: its layout rows are moves within it (docking L1: offered where the view may move)
  const region = offered({ kind: 'region', side: 'top' });
  if (!onTop) {
    items.push(
      shell.maximized.value === ref
        ? { id: 'restore', label: t.showEveryPane, icon: 'minimize-2', run: () => shell.maximize(undefined) }
        : { id: 'maximize', label: t.maximize, icon: 'maximize-2', run: () => shell.maximize(ref) },
    );
    if (place.group.views.length > 1 && region) {
      items.push(
        {
          id: 'split-right',
          label: t.splitRight,
          icon: 'panel-right',
          run: () => shell.split(ref, 'right', ref, undefined, P),
        },
        {
          id: 'split-below',
          label: t.splitBelow,
          icon: 'panel-bottom',
          run: () => shell.split(ref, 'bottom', ref, undefined, P),
        },
      );
    }
    if (shell.top !== 'split' && region) {
      items.push({
        id: 'stage-top',
        label: t.overMainTop,
        icon: 'panel-top',
        run: () => shell.toTop(ref, P),
      });
    }
    if (!shell.locked.value) {
      items.push({ id: 'grid', label: t.arrangeGrid, icon: 'layout-grid', run: () => shell.arrangeGrid(undefined, P) });
    }
  } else if (shell.top !== 'overlay' && region) {
    items.push({
      id: 'stage-above',
      label: t.aboveMain,
      icon: 'panel-top',
      run: () => shell.split(ref, 'top', undefined, undefined, P),
    });
  }
  const moveTo = moveToMenu(shell, ref);
  if (moveTo) items.push(moveTo);
  if (offered({ kind: 'float', rect: SomeRect })) {
    items.push({
      id: 'float',
      label: t.float,
      icon: 'app-window',
      run: () => shell.float(ref, options.anchorRect?.(), P),
    });
  }
  if (offered(dockTarget(l, ref, def, (id) => shell.view(id), RightGroup))) {
    items.push({ id: 'dock', label: t.dockRight, icon: 'panel-right', run: () => shell.dock(ref, RightGroup, P) });
  }
  items.push(...linkRows(shell, ref));
  if (def.removable !== false)
    items.push({ id: 'close', label: t.closePane, icon: 'x', run: () => shell.close(ref, P) });
  items.push(...layoutRows(shell, ref));
  const back = putBackMenu(shell);
  if (back) items.push(back);
  return items;
}

/**
 * Link and Unlink (shell §2.1, `PaneLinks`): with the app's links made for this shell, Link › a row each other pane that
 * shows (the content, the region's panes) not linked with this one yet, and Unlink while it is linked.
 */
export function linkRows(shell: ShellModel, pane: string): ContextMenuItem[] {
  const links = linksOf(shell);
  if (!links) return [];
  const t = shell.labels;
  const l = shell.layout.value;
  const linked = links.linked(pane);
  const panes = ['content'];
  for (const g of layoutIndex(l).regionGroups) {
    const a = findGroup(l, g)?.group.active;
    if (a && shell.shows(a) && mainNode(l).top?.id !== g) panes.push(a);
  }
  const others = panes.filter((p) => p !== pane && !linked.includes(p));
  const items: ContextMenuItem[] = [];
  if (others.length) {
    const rows = others.map(
      (p): ContextMenuItem => ({
        id: `link:${p}`,
        label: t.linkWith(shell.paneTitle(p).value),
        run: () => links.link(pane, p),
      }),
    );
    items.push({ id: 'link', label: t.linkMenu, icon: 'link', items: rows, run: () => {} });
  }
  if (linked.length) items.push({ id: 'unlink', label: t.unlink, icon: 'x', run: () => links.unlink(pane) });
  return items;
}

/**
 * Put back (shell §3.1, docking L2): a row a hidden view, "Put back <title>", showing it where it was hidden (`show`, an
 * instance as itself, its key kept). Not an on-demand view: it is hidden until asked for, not by the person.
 */
export function putBackRows(shell: ShellModel, hidden: readonly ViewRef[]): ContextMenuItem[] {
  const items: ContextMenuItem[] = [];
  for (const h of hidden) {
    const def = shell.view(h);
    if (!def || def.onDemand || def.removable === false) continue;
    const run = () => shell.show(viewIdOf(h), { key: keyOf(h), ...P });
    items.push({ id: `show:${h}`, label: shell.labels.putBack(def.title), icon: def.icon, run });
  }
  return items;
}

/**
 * Put back › (shell §3.1): one row, its submenu every hidden view's Put back row; none when nothing is to put back. In
 * every frame's ⋯ and pane menu, so a hidden view is never out of the pointer's reach while a frame shows.
 */
export function putBackMenu(shell: ShellModel): ContextMenuItem | undefined {
  const items = putBackRows(shell, shell.layout.value.hidden);
  // a submenu's row: its `run` is never called
  return items.length
    ? { id: 'put-back', label: shell.labels.putBackMenu, icon: 'eye', items, run: () => {} }
    : undefined;
}

/**
 * A rail button's menu (a context menu, Shift+F10): Move to ›, Hide (`close`), Put back each hidden view, Hide the rail
 * (the rail toggle in the main area's corner brings it back), then the layout rows (`layoutRows`).
 */
export function railMenu(shell: ShellModel, ref: ViewRef | undefined): ContextMenuItem[] {
  const t = shell.labels;
  const items: ContextMenuItem[] = [];
  const moveTo = ref ? moveToMenu(shell, ref) : undefined;
  if (moveTo) items.push(moveTo);
  if (ref && shell.view(ref)?.removable !== false)
    items.push({ id: 'hide', label: t.hide, icon: 'eye-off', run: () => shell.close(ref, P) });
  // the rail is where every folded thing lives: every hidden view's Put back (a group of only hidden ones draws nothing)
  items.push(...putBackRows(shell, shell.layout.value.hidden));
  items.push({ id: 'hide-rail', label: t.hideRail, icon: 'eye-off', run: () => shell.toggleRail(false, P) });
  items.push(...layoutRows(shell, ref));
  return items;
}
