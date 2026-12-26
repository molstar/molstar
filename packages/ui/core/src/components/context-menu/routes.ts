/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One context menu by the kind of the thing (context-menu §3): the app says a target's kind and gives a route per kind;
// contributors add rows to a kind by name. DOM-free: what a menu holds is a pure function of the target and the
// registrations; `menu-routes.ts` opens it.

import type { ActionSource } from '../action/action.js';
import type { PickStep } from '../selection/pick-path.js';
import type { MenuItem } from './context-menu.js';

/** At most this many rows show; the rest go under More… (context-menu §3: a menu is read at a glance). */
export const MenuMostRows = 9;

/** The id of the More… row. */
export const MoreRowId = 'msui-more';

/**
 * Where the target sits on a path from the root (selection §2's steps and `at`), and the
 * thing at another step: the menu widened or narrowed is that thing's.
 */
export interface MenuPath<T, L = unknown> {
  readonly steps: readonly PickStep<L>[];
  readonly at: number;
  /** The thing at a step (its menu opens one step up or down); none: that way is closed. */
  target(step: PickStep<L>, index: number): T | undefined;
  /** A level's words, in the widen and narrow buttons' names; default `String(level)`. */
  levelLabel?(level: L): string;
}

/** A kind's menu. */
export interface MenuRoute<T> {
  /** Its rows, in order: past `MenuMostRows` (contributors' rows counted) the rest go under More…. */
  rows(target: T): readonly MenuItem[];
  /** Rows that always go under More…, after any cut there. */
  more?(target: T): readonly MenuItem[];
  /** The title row: the app's words for the thing. */
  title?(target: T): string | undefined;
  /** Where the thing sits on a path: the title row then widens and narrows (Alt+↑ ↓). */
  steps?(target: T): MenuPath<T> | undefined;
}

/** Rows another part adds to a kind: after the row `after` (the rows' end when absent or not found). */
export interface MenuContributor<T> {
  rows(target: T): readonly MenuItem[];
  readonly after?: string;
}

/** The menus' own words (English by default); the app's words for a thing are its routes'. */
export interface ContextMenuLabels {
  /** The row whose submenu holds the rows past the cut. */
  more: string;
  /** The title row's widen button: the level it goes to and its key ("Widen to group (Alt+↑)"). */
  widen: (level: string, key: string) => string;
  /** The title row's narrow button. */
  narrow: (level: string, key: string) => string;
}

export const DefaultContextMenuLabels: ContextMenuLabels = {
  more: 'More…',
  widen: (level, key) => `Widen to ${level} (${key})`,
  narrow: (level, key) => `Narrow to ${level} (${key})`,
};

export interface ContextMenusOptions<T> {
  /** Reads the rows that name a command (action §2): the app's command manager. */
  source?: ActionSource;
  /** A target's kind; none: no menu. */
  kindOf(target: T): string | undefined;
  /** Whether the target is in the selection the app reports: its menu is then the selection's (`selectionKind`). */
  inSelection?(target: T): boolean;
  /** The kind of the selection's menu; none: a selected thing's menu is its own. */
  selectionKind?: string;
  /** The cut; default `MenuMostRows`. */
  mostRows?: number;
  labels?: Partial<ContextMenuLabels>;
}

/** A menu as it opens: its kind, the target its rows act on, its rows (cut), its title and path. */
export interface ResolvedMenu<T> {
  readonly kind: string;
  readonly target: T;
  /** It is the selection's menu (the target is in the selection). */
  readonly selection: boolean;
  readonly rows: readonly MenuItem[];
  readonly title?: string;
  readonly path?: MenuPath<T>;
}

/** The context menus of an app (context-menu §3): routes by kind, contributors, the cut and the selection's menu. */
export class ContextMenus<T> {
  readonly labels: ContextMenuLabels;
  readonly source: ActionSource | undefined;
  readonly selectionKind: string | undefined;
  readonly #options: ContextMenusOptions<T>;
  readonly #routes = new Map<string, MenuRoute<T>>();
  readonly #contributors = new Map<string, MenuContributor<T>[]>();

  constructor(options: ContextMenusOptions<T>) {
    this.#options = options;
    this.source = options.source;
    this.selectionKind = options.selectionKind;
    this.labels = { ...DefaultContextMenuLabels, ...options.labels };
  }

  /** A kind's route; one a kind (rows from other parts are contributors). Returns its removal. */
  route(kind: string, route: MenuRoute<T>): () => void {
    if (this.#routes.has(kind)) throw new Error(`ContextMenus: the kind '${kind}' has a route`);
    this.#routes.set(kind, route);
    return () => {
      if (this.#routes.get(kind) === route) this.#routes.delete(kind);
    };
  }

  /** Rows into a kind, merged in registration order. Returns their removal. */
  contribute(kind: string, contributor: MenuContributor<T>): () => void {
    const all = this.#contributors;
    all.set(kind, [...(all.get(kind) ?? []), contributor]);
    return () => {
      const left = all.get(kind)?.filter((c) => c !== contributor);
      if (left) all.set(kind, left);
    };
  }

  kindOf(target: T): string | undefined {
    return this.#options.kindOf(target);
  }

  /** Whether the target's menu is the selection's: it is in the selection and the selection's kind has a route. */
  inSelection(target: T): boolean {
    const kind = this.selectionKind;
    return kind !== undefined && this.#routes.has(kind) && !!this.#options.inSelection?.(target);
  }

  /**
   * The menu a target opens: the selection's when it is in the selection (unless `own`: a widen or narrow names a thing
   * of its own), else its kind's; none with no route or no rows.
   */
  resolve(target: T, own = false): ResolvedMenu<T> | undefined {
    const selection = !own && this.inSelection(target);
    const kind = selection ? this.selectionKind : this.kindOf(target);
    const route = kind === undefined ? undefined : this.#routes.get(kind);
    if (kind === undefined || !route) return undefined;
    const rows = this.rows(kind, target);
    if (!rows.length) return undefined;
    const title = route.title?.(target);
    const path = route.steps?.(target);
    return {
      kind,
      target,
      selection,
      rows,
      ...(title ? { title } : {}),
      ...(path && path.steps.length > 1 && path.at >= 0 && path.at < path.steps.length ? { path } : {}),
    };
  }

  /** A kind's rows for a target: its route's, the contributors' merged in, cut at `mostRows` with the rest under More…. */
  rows(kind: string, target: T): readonly MenuItem[] {
    const route = this.#routes.get(kind);
    if (!route) return [];
    // two runs, the shown and More…'s; a contributor's rows go into the run of their `after` row
    const main = [...route.rows(target)];
    const more = [...(route.more?.(target) ?? [])];
    // the last row placed after each anchor: a later contributor goes after it (registration order)
    const last = new Map<string, MenuItem>();
    for (const c of this.#contributors.get(kind) ?? []) {
      const rows = c.rows(target);
      if (!rows.length) continue;
      const after = c.after;
      const placed = after === undefined ? undefined : last.get(after);
      const at = (run: MenuItem[]) =>
        after === undefined ? -1 : placed ? run.indexOf(placed) : run.findIndex((r) => r.id === after);
      const inMain = at(main);
      const inMore = inMain >= 0 ? -1 : at(more);
      if (inMain >= 0) main.splice(inMain + 1, 0, ...rows);
      else if (inMore >= 0) more.splice(inMore + 1, 0, ...rows);
      else {
        main.push(...rows);
        continue;
      }
      if (after !== undefined) last.set(after, rows[rows.length - 1]);
    }
    const most = this.#options.mostRows ?? MenuMostRows;
    const cut = main.length > most ? main.splice(most) : [];
    const rest = [...cut, ...more];
    if (!rest.length) return main;
    // one row past the cut is itself: More… would take its line
    if (cut.length === 1 && !more.length) return [...main, cut[0]];
    // More… a submenu with a hairline above it (context-menu §3)
    return [...main, { id: MoreRowId, label: this.labels.more, separated: true, items: rest }];
  }
}
