/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Move to (docking L5, shell §4): the places a drag offers a view, in words. The rows come from `dockTargets` only (the
// frame's `MoveToHost` reads the boxes when a menu opens); the row the pointer or the keys rest on shows the drag's own
// preview and label; a choice is one `move` of the person's, as a drop is.

import type { ContextMenuItem } from '../components/context-menu/context-menu.js';
import type { DockZone } from './dock-targets.js';
import { findGroup, findView, type ViewRef } from './layout.js';
import type { ShellModel } from './shell-model.js';

/** The places read for one view, when a menu opened. */
export interface MoveToRead {
  /** Every zone a drag of the view offers (`dockTargets`). */
  readonly zones: readonly DockZone[];
  /** Shows a zone's preview and label; the returned function ends it (the menu's row stops being active). */
  preview(zone: DockZone): () => void;
}

/** What the frame gives Move to (`DockDrag` registers it with the shell it draws). */
export interface MoveToHost {
  /** The places of a view now, or none (no frame, a drag on). */
  read(ref: ViewRef): MoveToRead | undefined;
  /** A move was made: the polite status, and the focus to the moved view. */
  moved(ref: ViewRef, text: string): void;
}

const hosts = new WeakMap<ShellModel, MoveToHost>();

/** The frame's host for a shell; the returned function removes it. */
export function registerMoveTo(shell: ShellModel, host: MoveToHost): () => void {
  hosts.set(shell, host);
  return () => {
    if (hosts.get(shell) === host) hosts.delete(shell);
  };
}

/** A place Move to lists: a zone that moves, or is refused with words (a lock, a join, a group too small). */
const listed = (z: DockZone) => !!z.guide && (!z.refused || !!z.reason);

/** The places a view may be moved to now, in the drag's words (`view.move`'s), or none without a frame. */
export function movePlaces(shell: ShellModel, ref: ViewRef): { label: string; zone: DockZone }[] {
  if (!shell.mayMove(ref)) return [];
  const read = hosts.get(shell)?.read(ref);
  return read ? read.zones.filter((z) => listed(z) && !z.refused).map((zone) => ({ label: zone.label, zone })) : [];
}

/**
 * Moves a view to a zone (the person's by default: one undo step), and says where; returns the refusal's words when it
 * did not move (`view.move`'s message), else undefined.
 */
export function moveToZone(
  shell: ShellModel,
  ref: ViewRef,
  zone: DockZone,
  by: 'person' | 'app' = 'person',
): string | undefined {
  const t = shell.labels;
  const title = shell.paneTitle(ref).value;
  const refused = shell.move(ref, zone.target, { by });
  if (refused) {
    const who = refused.ref ? shell.paneTitle(refused.ref).value : title;
    return refused.refused === 'standsAlone'
      ? t.standsAlone(who)
      : refused.refused === 'cannotMove'
        ? t.cannotMove(who)
        : refused.refused === 'layoutLocked'
          ? t.layoutLocked
          : refused.refused === 'unchanged'
            ? t.layoutUnchanged
            : t.dockNowhere;
  }
  hosts.get(shell)?.moved(ref, t.moved(title, zone.label));
  return undefined;
}

/**
 * Move to › (docking L5): the shell's edges, the rail, each group (Join Notes; Beside Notes › its four splits; Out of its
 * group › for the view's own), Beside the content › its four sides, Window. Every row a drag's zone, its words the drag's;
 * one a lock forbids greyed with its reason, one that changes nothing not listed. None for a view the person may not move
 * (a fixed one, a locked layout), and none where no frame shows. Read when the menu is built (when it opens).
 */
export function moveToMenu(shell: ShellModel, ref: ViewRef): ContextMenuItem | undefined {
  if (!shell.mayMove(ref)) return undefined;
  const read = hosts.get(shell)?.read(ref);
  if (!read) return undefined;
  const t = shell.labels;
  const layout = shell.layout.value;
  const offered = read.zones.filter(listed);
  const row = (z: DockZone, index: number): ContextMenuItem => ({
    id: `move:${index}`,
    label: z.label,
    disabled: z.refused ? z.reason : undefined,
    // the drag's preview while the row is active; the menu ends it with the next row, or its close
    onActive: z.refused ? undefined : () => read.preview(z),
    run: () => {
      const said = moveToZone(shell, ref, z);
      if (said) hosts.get(shell)?.moved(ref, said);
    },
  });
  let n = 0;
  const rows = (zs: readonly DockZone[]) => zs.map((z) => row(z, n++));
  const rail = offered.find((z) => z.pictogram === 'rail');
  const railId = rail?.target.kind === 'tab' ? rail.target.group : undefined;
  const items: ContextMenuItem[] = [
    ...rows(offered.filter((z) => z.target.kind === 'edge')),
    ...(rail ? rows([rail]) : []),
  ];
  const joins = offered.filter(
    (z) => z.pictogram === 'join' && !(z.target.kind === 'tab' && z.target.group === railId),
  );
  rows(joins).forEach((r, k) => items.push({ ...r, separated: k === 0 }));
  const inGroup = findView(layout, ref)?.group.id;
  const groups = [
    ...new Set(offered.filter((z) => z.target.kind === 'split' && z.owner !== 'content').map((z) => z.owner!)),
  ];
  groups.forEach((g, k) => {
    const splits = offered.filter((z) => z.target.kind === 'split' && z.owner === g);
    const lead = findGroup(layout, g)?.group.active;
    items.push({
      id: `move:beside:${g}`,
      label: g === inGroup ? t.moveOutOfGroup : t.moveBeside(lead ? shell.paneTitle(lead).value : ''),
      separated: k === 0 && !joins.length,
      items: rows(splits),
      run: () => {},
    });
  });
  const content = offered.filter((z) => z.target.kind === 'region');
  if (content.length) {
    items.push({
      id: 'move:content',
      label: t.moveBesideContent,
      separated: true,
      items: rows(content),
      run: () => {},
    });
  }
  const window = offered.find((z) => z.target.kind === 'float');
  if (window) items.push({ ...row(window, n++), separated: !content.length });
  return items.length ? { id: 'move-to', label: t.moveTo, icon: 'move-3d', items, run: () => {} } : undefined;
}
