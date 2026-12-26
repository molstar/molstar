/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A row's actions (viewer › Scene › Tree › Actions): one table of parts, each an action with the kinds of row it is
// for, read by every place that offers a row's actions: its "…" and its right-click (`menu`), its inspector's bar
// (`bar`), whether there is a "…" at all (`has`). The table knows no view: what only an open Scene can do is
// the parts' that ask for its `tree`.

import { derive, isState, type ReadonlyState } from '@molstar/core/reactive';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { NodePart, Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { SceneRow } from './scene-row.js';
import type { EditRunOptions } from '../run-options.js';
import type { SceneTreeModel } from './scene-tree.js';
import { asked } from '../../guards.js';
import { type ActionContext, type ActionPart, changedAction, type Pieces, type StructPieceId } from '../../pieces.js';

/**
 * What kind of row a part is for: a node's kind, `group:<group>`, `section:<section>`, `density` (a structure's), `place`
 * (an extension's row of the Extras), `focus`, `focus:recent`.
 */
export type RowKind = string;

/** A row an action is on. */
export interface RowRef {
  readonly kind: RowKind;
  readonly key: string;
  /** Its node, for a row of one. */
  readonly id?: Ref;
  /** The structure it is in, or is. */
  readonly structure?: Ref;
}

/** What an action is asked about; one row today. */
export interface RowsOn {
  readonly plugin: StructPlugin;
  readonly rows: readonly RowRef[];
  /** Runs a command as the person's. */
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
  /** The Scene the row is in, while one is open. */
  readonly tree?: SceneTreeModel;
  /** On the canvas: the part of the node that was pointed at (viewer › Selection › Menus). */
  readonly part?: NodePart;
  /** With no Scene open: what Add representation offers. */
  readonly adds?: readonly MenuItem[];
  /** An extension's actions on the row, after the table's (viewer › Places, Menu rows). */
  extra?(): readonly RowItem[];
  /** What `extra` reads: told, it may answer otherwise (an extension loaded, the row's node). */
  readonly extraStates?: readonly ReadonlyState<unknown>[];
}

/** An action as a menu's row takes it, less its id (the part's). */
export type RowAction = LessId<MenuItem>;
type LessId<M> = M extends unknown ? Omit<M, 'id'> : never;

/** A row's action with its place in the bar, if it has one. */
export type RowItem = MenuItem & { readonly common?: number };

/** One action, and the rows it is for. */
export interface RowActionPart {
  /** `core.node.focus`: what an app names to change it in every place. */
  readonly id: string;
  readonly kinds: readonly RowKind[];
  /** Its order among the row's common actions (the inspector's bar), one for every kind or by kind; none: menus only. */
  readonly common?: number | Readonly<Record<RowKind, number>>;
  /**
   * Whether what its press runs, or leads to, is there: not asked where a host gives the action a press of its own
   * (viewer › Composition, Pieces).
   */
  able?(on: RowsOn): boolean;
  /**
   * Whether the row has it now; cheap: it also says whether a row of a long list has a "…". A state is followed. None:
   * always.
   */
  applies?(on: RowsOn): boolean | ReadonlyState<boolean>;
  /** The action; its fields live, as a bar stands. */
  action(on: RowsOn): RowAction;
}

const now = (x: boolean | ReadonlyState<boolean>): boolean => (isState(x) ? (x as ReadonlyState<boolean>).value : x);
/** Whether a part is on a row now, a state followed: what its press needs is there, and the row has it. */
const there = (part: RowActionPart, on: RowsOn): boolean | ReadonlyState<boolean> =>
  (part.able?.(on) ?? true) && (part.applies?.(on) ?? true);

/** The most actions a bar shows as buttons. */
export const RowBarMax = 4;

/** The kind of a Scene row, as the parts name it; none for a row that is no thing (Loading, Show all, the Recent fold). */
export function rowKind(row: SceneRow): RowKind | undefined {
  switch (row.type) {
    case 'node':
      return row.kind;
    case 'group':
      return `group:${row.group}`;
    case 'section':
      return `section:${row.section}`;
    case 'density':
    case 'place':
      return row.type;
    case 'focus':
      return row.focus === 'current' ? 'focus' : row.focus === 'recent' ? 'focus:recent' : undefined;
    default:
      return undefined;
  }
}

const Atoms: ReadonlySet<RowKind> = new Set(['structure', 'component', 'representation', 'entity', 'chain', 'residue']);

/** What a host's override of an action is asked about: the row, its node, the atoms it stands for. */
function contextOf(on: RowsOn): ActionContext {
  const { kind, key, id, structure } = on.rows[0];
  const node = id === undefined ? undefined : (on.tree?.node(id).value ?? on.plugin.models.scene.get(id));
  return {
    plugin: on.plugin,
    run: (command, args) => on.run(command, args),
    row: { kind, key, ...(structure ? { structure } : {}) },
    ...(node ? { node } : {}),
    ...(id !== undefined && Atoms.has(kind) ? { target: `@${id}` } : {}),
  };
}

/** The table as a host's overrides leave it (viewer › Composition, Pieces). */
export function changedParts(parts: readonly RowActionPart[], pieces: Pieces): readonly RowActionPart[] {
  return parts.flatMap((part): RowActionPart[] => {
    const id = part.id as StructPieceId;
    if (pieces.out(id)) return [];
    const o = pieces.of(id) as ActionPart | undefined;
    if (!o) return [part];
    const { common = part.common, when, run } = o;
    return [
      {
        ...part,
        common: common === false ? undefined : common,
        // the host's own press needs nothing of the built-in's
        able: run ? undefined : part.able,
        applies(on) {
          const own = part.applies?.(on) ?? true;
          if (!when || own === false) return own;
          const also = asked(on.plugin, id, 'when', () => when.call(o, contextOf(on)), false);
          if (!isState(own)) return own && also;
          return derive(
            [own as ReadonlyState<boolean>, ...(isState(also) ? [also as ReadonlyState<boolean>] : [])],
            () => now(own) && now(also),
          );
        },
        action: (on) => changedAction(id, o, part.action(on), () => contextOf(on)),
      },
    ];
  });
}

/** What reads a table of parts, found by kind. */
export class RowActions {
  readonly #byKind = new Map<RowKind, readonly RowActionPart[]>();

  constructor(private readonly parts: readonly RowActionPart[]) {}

  #of(on: RowsOn): readonly RowActionPart[] {
    const { kind } = on.rows[0];
    let parts = this.#byKind.get(kind);
    if (!parts) this.#byKind.set(kind, (parts = this.parts.filter((p) => p.kinds.includes(kind))));
    return parts;
  }

  /** Every action on the row, in the table's order, an extension's after them. */
  menu(on: RowsOn): MenuItem[] {
    const own = this.#of(on)
      .filter((p) => now(there(p, on)))
      .map((p) => this.#item(p, on));
    return [...own, ...(on.extra?.() ?? [])];
  }

  /** One action on the row by its part's id, where it is there now. */
  item(on: RowsOn, id: string): MenuItem | undefined {
    const part = this.#of(on).find((p) => p.id === id);
    return part && now(there(part, on)) ? this.#item(part, on) : undefined;
  }

  /** Whether the row has an action now, none made (a long list asks for each of its rows). */
  has(on: RowsOn): boolean {
    return this.#of(on).some((p) => now(there(p, on))) || !!on.extra?.().length;
  }

  /** `has`, followed; undefined for a row that always has one. */
  shown(on: RowsOn): ReadonlyState<boolean> | undefined {
    const follow: ReadonlyState<unknown>[] = [];
    for (const p of this.#of(on)) {
      const a = there(p, on);
      if (isState(a)) follow.push(a as ReadonlyState<boolean>);
      else if (a) return undefined;
    }
    follow.push(...(on.extraStates ?? []));
    return derive(follow, () => this.has(on));
  }

  /**
   * The row's common actions, the most wanted first, the table's before an extension's: the same list while the same
   * actions are there (their fields are live), so a bar over it keeps its buttons.
   */
  bar(on: RowsOn): ReadonlyState<readonly MenuItem[]> {
    const { kind } = on.rows[0];
    const orderOf = (p: RowActionPart) => (typeof p.common === 'object' ? p.common[kind] : p.common);
    const parts = this.#of(on)
      .filter((p) => orderOf(p) !== undefined)
      .sort((a, b) => orderOf(a)! - orderOf(b)!)
      .map((part) => ({ part, applies: there(part, on), item: undefined as MenuItem | undefined }));
    const follow = parts.flatMap((p) => (isState(p.applies) ? [p.applies as ReadonlyState<unknown>] : []));
    follow.push(...(on.extraStates ?? []));
    let last: readonly MenuItem[] = [];
    return derive(follow, () => {
      const own = parts.filter((p) => now(p.applies)).map((p) => (p.item ??= this.#item(p.part, on)));
      const extra = (on.extra?.() ?? []).filter((r) => r.common !== undefined).sort((a, b) => a.common! - b.common!);
      const list = [...own, ...extra.map((x) => last.find((l) => l.id === x.id) ?? x)];
      if (list.length !== last.length || list.some((x, i) => x !== last[i])) last = list;
      return last;
    });
  }

  #item(part: RowActionPart, on: RowsOn): MenuItem {
    return { ...part.action(on), id: part.id } as MenuItem;
  }
}
