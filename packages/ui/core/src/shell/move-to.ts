/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Move to (docking L5, shell §4): the places a drag offers a view, in words. The rows come from `dockTargets` only (the
// frame's `MoveToHost` reads the boxes when a menu opens); the row the pointer or the keys rest on shows the drag's own
// preview and label; a choice is one `move` of the person's, as a drop is.

import { State, type ReadonlyState } from '@molstar/core/reactive';
import type { OwnAction } from '../components/action/action.js';
import type { MenuItem, MenuPlace } from '../components/context-menu/menu-level.js';
import type { DockZone } from './dock-targets.js';
import { findGroup, findView, type ViewRef } from './layout.js';
import type { ShellModel } from './shell-model.js';
import type { ShellPart } from './shell-part.js';
import { refusalWords } from './shell-labels.js';
import { PlacementRows, placementRows } from './placement-items.js';

/** The places read for one view, when a menu opened. */
export interface MoveToRead {
  /** Every zone a drag of the view offers (`dockTargets`). */
  readonly zones: readonly DockZone[];
  /** Shows a zone's preview and label; the returned function ends it (the menu's row stops being active). */
  preview(zone: DockZone): () => void;
}

/** What the frame gives Move to (`DockDrag` registers it with the shell it draws; the places are read by the drag's chunk). */
export interface MoveToHost {
  /** The places of a view now, under whose rules (the person's by default), or none (no frame, a drag on). */
  read(ref: ViewRef, by?: 'person' | 'app'): MoveToRead | undefined;
  /**
   * Where the places are not readable yet (the drag's chunk is still loading): a promise of when they will be, and the
   * load started; none once they are. A command waits for it, a menu built before it lists no Move to.
   */
  pending?(): Promise<void> | undefined;
  /** A move was made: the polite status (none when the caller reports it), and the focus to the moved view. */
  moved(ref: ViewRef, text: string | undefined): void;
}

const hosts = new WeakMap<ShellModel, MoveToHost>();
const ready = new WeakMap<ShellModel, State<number>>();
const readyOf = (shell: ShellModel) => {
  let r = ready.get(shell);
  if (!r) ready.set(shell, (r = new State(0)));
  return r;
};

/**
 * Changes when Move to's places become readable (the drag's chunk arrived): what lists them (the palette's presets of
 * `view.move`) is made again.
 */
export function moveToReady(shell: ShellModel): ReadonlyState<number> {
  return readyOf(shell);
}

/** The frame says the places are readable now (its session was made). */
export function moveToArrived(shell: ShellModel): void {
  const r = readyOf(shell);
  r.set(r.value + 1);
}

/** The frame's host for a shell; the returned function removes it. */
export function registerMoveTo(shell: ShellModel, host: MoveToHost): () => void {
  hosts.set(shell, host);
  return () => {
    if (hosts.get(shell) === host) hosts.delete(shell);
  };
}

/**
 * Where Move to's places are not readable yet (the drag's chunk loads on first use): a promise of when they will be, the
 * load started; none when they are (or no frame shows).
 */
export function moveToPending(shell: ShellModel): Promise<void> | undefined {
  return hosts.get(shell)?.pending?.();
}

/** A place Move to lists: a zone that moves, or is refused with words (a lock, a join, a group too small). */
const listed = (z: DockZone) =>
  z.target.kind !== 'place' &&
  (!!z.guide || !!z.unboxed || !!z.listed) &&
  (!z.refused || (z.refused !== 'unchanged' && z.refused !== 'nowhere' && z.refused !== 'noPart'));

/** The rail's group joins by its slot (the rail's own row), never by a second Join of the same place. */
const railJoin = (zones: readonly DockZone[]) => {
  const rail = zones.find((z) => z.pictogram === 'rail');
  const id = rail?.target.kind === 'tab' ? rail.target.group : undefined;
  return (z: DockZone) => z.pictogram === 'join' && z.target.kind === 'tab' && z.target.group === id;
};

/** A zone's identity: its target (a group and a side), never its words (two groups may share a title). */
const idOf = (z: DockZone): string => {
  const t = z.target;
  return t.kind === 'tab'
    ? `tab:${t.group}`
    : t.kind === 'split'
      ? `split:${t.node}:${t.side}`
      : t.kind === 'edge'
        ? `edge:${t.home}`
        : t.kind === 'region'
          ? `region:${t.side}`
          : t.kind === 'band'
            ? `band:${t.edge}`
            : t.kind;
};

/** A place `view.move` offers: by its target's id, its words made unique ("Join Notes", "Join Notes (2)"). */
export interface MovePlace {
  readonly id: string;
  readonly label: string;
  readonly zone: DockZone;
}

/**
 * The places a view may be moved to now, in the drag's words (`view.move`'s), under the caller's rules (the person's: a
 * chosen view, the layout not locked; the app's: only the view's `moves`), or none without a frame.
 */
export function movePlaces(shell: ShellModel, ref: ViewRef, by: 'person' | 'app' = 'person'): MovePlace[] {
  if (by === 'person' && !shell.mayMove(ref)) return [];
  const read = hosts.get(shell)?.read(ref, by);
  if (!read) return [];
  const seen = new Map<string, number>();
  const out: MovePlace[] = [];
  const isRailJoin = railJoin(read.zones);
  for (const zone of read.zones) {
    if (!listed(zone) || zone.refused || isRailJoin(zone)) continue;
    const n = (seen.get(zone.label) ?? 0) + 1;
    seen.set(zone.label, n);
    out.push({ id: idOf(zone), label: n > 1 ? `${zone.label} (${n})` : zone.label, zone });
  }
  return out;
}

/**
 * Moves a view to a zone (the person's by default: one undo step), and says where; returns the refusal's words when it
 * did not move (`view.move`'s message), else undefined. `say` false: the caller reports it (a command's message).
 */
export function moveToZone(
  shell: ShellModel,
  ref: ViewRef,
  zone: DockZone,
  by: 'person' | 'app' = 'person',
  say = true,
): string | undefined {
  const t = shell.labels;
  const title = shell.paneTitle(ref).value;
  // over the content or in its place (shell §3.10): a placement, its refusal in the view's words
  if (zone.target.kind === 'place') {
    const r = shell.place(ref, zone.target.placement, undefined, { by });
    if (!r.ok) return r.reason;
    hosts.get(shell)?.moved(ref, say ? t.moved(title, zone.label) : undefined);
    return undefined;
  }
  const refused = shell.move(ref, zone.target, { by });
  if (refused) {
    const who = refused.ref ? shell.paneTitle(refused.ref).value : title;
    return refusalWords(t, refused, who) ?? (refused.refused === 'unchanged' ? t.layoutUnchanged : t.dockNowhere);
  }
  hosts.get(shell)?.moved(ref, say ? t.moved(title, zone.label) : undefined);
  return undefined;
}

/** A row of the submenu: an action of the shell's own. */
type MoveRow = OwnAction & MenuPlace;

/** A Beside the content row: the person's `place` at its side, greyed with the view's reason when it refuses it. */
function besideRow(shell: ShellModel, ref: ViewRef, z: DockZone, r: MoveRow): MoveRow {
  // without placements a move as any
  if (z.target.kind !== 'region' || r.reason || !shell.hasPart('placements')) return r;
  const side = z.target.side;
  const refused = shell.placements.refusal(ref, 'beside', side);
  if (refused) return { ...r, reason: refused, onActive: undefined };
  return {
    ...r,
    run: () => {
      const done = shell.place(ref, 'beside', side, { by: 'person' });
      hosts.get(shell)?.moved(ref, done.ok ? shell.labels.moved(shell.paneTitle(ref).value, z.label) : done.reason);
    },
  };
}

/**
 * Move to › (docking L5): the shell's edges, the rail, each group (Join Notes; Beside Notes › its four splits; Out of its
 * group › for the view's own), Beside the content › its four sides, a band at each edge, Replace the content, Over the
 * content (shell §2.1, Placements), Window. Every row a drag's zone, its words the drag's (the placements' their own);
 * one a lock forbids greyed with its reason, one that changes nothing not listed. None for a view the person may not move
 * (a fixed one, a locked layout), and none where no frame shows. Read when the menu is built (when it opens).
 */
export function moveToMenu(shell: ShellModel, ref: ViewRef): MenuItem | undefined {
  if (!shell.mayMove(ref)) return undefined;
  const host = hosts.get(shell);
  const read = host?.read(ref);
  if (!read) {
    // The places are being loaded (the drag's chunk): the row is there, its submenu filled when they are (a menu never
    // lacks Move to for the load).
    const pending = host?.pending?.();
    if (!pending) return undefined;
    let filled: readonly MenuItem[] | undefined;
    void pending.then(() => {
      const items = moveToMenu(shell, ref)?.items;
      filled = typeof items === 'function' ? items() : (items ?? []);
    });
    return {
      id: 'move-to',
      label: shell.labels.moveTo,
      icon: 'move-3d',
      get items() {
        return filled ?? [{ id: 'move:loading', label: '…', reason: shell.labels.moveTo }];
      },
    };
  }
  const t = shell.labels;
  const layout = shell.layout.value;
  const offered = read.zones.filter(listed);
  const row = (z: DockZone, index: number): MoveRow => ({
    id: `move:${index}`,
    label: z.label,
    reason: z.refused ? z.reason : undefined,
    // the drag's preview while the row is active; the menu ends it with the next row, or its close
    onActive: z.refused || z.unboxed ? undefined : () => read.preview(z),
    run: () => {
      const said = moveToZone(shell, ref, z);
      if (said) hosts.get(shell)?.moved(ref, said);
    },
  });
  let n = 0;
  const rows = (zs: readonly DockZone[]) => zs.map((z) => row(z, n++));
  const rail = offered.find((z) => z.pictogram === 'rail');
  const isRailJoin = railJoin(read.zones);
  const items: MenuItem[] = [...rows(offered.filter((z) => z.target.kind === 'edge')), ...(rail ? rows([rail]) : [])];
  const joins = offered.filter((z) => z.pictogram === 'join' && !isRailJoin(z));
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
    });
  });
  // The placements on the stage (shell §2.1, Placements): Beside the content › its sides, each a `place` (its share of
  // the free rectangle; a side the view refuses greyed with its reason), then Replace and Over the content.
  const content = offered.filter((z) => z.target.kind === 'region');
  if (content.length) {
    items.push({
      id: 'move:content',
      label: t.moveBesideContent,
      separated: true,
      items: content.map((z) => besideRow(shell, ref, z, row(z, n++))),
    });
  }
  // A band at each edge (shell §2.1, Bands): the compass's outer guides, a refused edge greyed with its reason.
  const bands = offered.filter((z) => z.target.kind === 'band');
  rows(bands).forEach((r, k) => items.push({ ...r, separated: k === 0 && !content.length }));
  const now = shell.hasPart('placements') ? shell.placements.placementOf(ref) : undefined;
  const stage = placementRows(
    shell,
    ref,
    PlacementRows.filter((r) => (r.placement === 'replace' || r.placement === 'over') && r.placement !== now),
  ).map(
    (r, k): MoveRow => ({
      ...(r as MoveRow),
      choice: undefined,
      on: undefined,
      separated: k === 0 && !content.length && !bands.length,
    }),
  );
  items.push(...stage);
  const window = offered.find((z) => z.target.kind === 'float');
  if (window) items.push({ ...row(window, n++), separated: !content.length && !stage.length });
  return items.length ? { id: 'move-to', label: t.moveTo, icon: 'move-3d', items } : undefined;
}

/**
 * Dragging a view to another place, and its menu form Move to (shell §3.10) as a part (shell §2.2). Without it a view moves
 * by its menu's own rows and the app's calls.
 */
export function dragging(): ShellPart {
  return { id: 'dragging' };
}
