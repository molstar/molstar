/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shell's parts (shell §2.2): what a shell has beyond its core (the layout value, its docked tree and the main area),
// each given to the model by the app and writing the layout through it. Windows, bands, layers, placements, the rail, the
// compact mode and dragging are the shell's own (`standard-parts.ts`); an app writes others with the same interface.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { Rect, ShellLayout, ViewRef } from './layout.js';
import type { GroupShows } from './free-rect.js';
import type { PartInsets } from './part-insets.js';
import type { PartView } from './part-view.js';
import type { ShellModel } from './shell-model.js';
import type { ActOptions, Insets, ShellOptions, ShellViewDef, ShowOptions } from './shell-types.js';

/** A part of a shell: `ShellOptions.parts`. One an id: a later one of the same id takes the place of the one before. */
export interface ShellPart {
  readonly id: string;
  /** Its state and what it does to the layout, made with the shell; none: the shell only asks whether the part is there. */
  model?(host: PartHost): PartModel;
  /** What it draws, and where in the shell (`ShellView`); none: nothing of its own. */
  readonly view?: PartView;
}

/** What a part is given. The shell is still being made then: a part reads its states and follows them, and writes later. */
export interface PartHost {
  readonly shell: ShellModel;
  readonly options: ShellOptions;
  /** Writes an operation of the layout as an act of who `options` says: a function of the layout it is given. */
  readonly edit: (options: ActOptions | undefined, op: (l: ShellLayout) => ShellLayout) => void;
  /** The part of the main area no docked part covers, and what they cover of its edges. */
  readonly docked: ReadonlyState<Rect>;
  readonly dockedInsets: ReadonlyState<Insets>;
  /** Whether a group has a view that shows. */
  readonly groupShows: GroupShows;
  /** What the shell keeps for a view goes (its subject, its port): the part drew it and it is nowhere now. */
  forget(ref: ViewRef): void;
}

/**
 * What a part does with a view whose `home` is its (`PartModel.homes`), when it is shown and nowhere yet: `place`, the
 * layout with it; `open`, the part shows it itself, outside the layout.
 */
export type PartHome =
  | {
      place(layout: ShellLayout, ref: ViewRef, def: ShellViewDef, options: ShowOptions): ShellLayout;
      readonly open?: undefined;
    }
  | { open(ref: ViewRef, def: ShellViewDef, options: ShowOptions): void; readonly place?: undefined };

/** A part's model: each member is optional, and what the shell asks of every part alike. */
export interface PartModel {
  /** The part's own operations and states, for who uses it (`ShellModel.part`). */
  readonly api?: unknown;
  /** The layout as the part leaves it at every write (a window inside the main area): the same value when it is so. */
  fit?(layout: ShellLayout): ShellLayout;
  /** The layout as it is kept (`ShellModel.save`), with what the part knows of it. */
  saved?(layout: ShellLayout): ShellLayout;
  /** What it takes of the content's edges; several parts' are added up. */
  readonly insets?: ReadonlyState<PartInsets>;
  /** The view homes (`ShellViewDef.home`) that are the part's. */
  readonly homes?: Readonly<Record<string, PartHome>>;
  // Views the part draws itself, outside the layout
  /** Whether it draws `ref` now. */
  draws?(ref: ViewRef): boolean;
  /** What `draws` reads. */
  readonly drawn?: readonly ReadonlyState<unknown>[];
  /** A view is closed: true when the part did it (the parts are asked in their order, before the layout). */
  close?(ref: ViewRef, options: ActOptions | undefined): boolean;
  /** A view is shown in the layout: what the part has over it leaves. */
  shown?(ref: ViewRef): void;
}

/** The parts of one shell, in the order given. */
export class ShellParts {
  readonly #parts = new Map<string, ShellPart>();
  readonly #models = new Map<string, PartModel>();
  readonly #homes = new Map<string, PartHome>();
  // the models that take part in every write
  readonly #fits: ((l: ShellLayout) => ShellLayout)[] = [];

  constructor(parts: readonly ShellPart[] = []) {
    for (const p of parts) this.#parts.set(p.id, p);
  }

  /** The parts, in the order given. */
  list(): readonly ShellPart[] {
    return [...this.#parts.values()];
  }

  has(id: string): boolean {
    return this.#parts.has(id);
  }

  /** Makes the parts' models; returns what they take of the content's edges. */
  start(host: PartHost): readonly ReadonlyState<PartInsets>[] {
    const insets: ReadonlyState<PartInsets>[] = [];
    for (const p of this.#parts.values()) {
      const m = p.model?.(host);
      if (!m) continue;
      this.#models.set(p.id, m);
      if (m.insets) insets.push(m.insets);
      if (m.fit) this.#fits.push((l) => m.fit!(l));
      for (const id in m.homes) this.#homes.set(id, m.homes[id]);
    }
    return insets;
  }

  model<T extends PartModel>(id: string): T | undefined {
    return this.#models.get(id) as T | undefined;
  }

  home(home: string | undefined): PartHome | undefined {
    return home === undefined ? undefined : this.#homes.get(home);
  }

  fit(l: ShellLayout): ShellLayout {
    let next = l;
    for (let i = 0; i < this.#fits.length; i++) next = this.#fits[i](next);
    return next;
  }

  saved(l: ShellLayout): ShellLayout {
    let next = l;
    for (const m of this.#models.values()) if (m.saved) next = m.saved(next);
    return next;
  }

  /** Whether a part draws `ref` outside the layout. */
  draws(ref: ViewRef): boolean {
    for (const m of this.#models.values()) if (m.draws?.(ref)) return true;
    return false;
  }

  drawn(): ReadonlyState<unknown>[] {
    return [...this.#models.values()].flatMap((m) => m.drawn ?? []);
  }

  close(ref: ViewRef, options: ActOptions | undefined): boolean {
    for (const m of this.#models.values()) if (m.close?.(ref, options)) return true;
    return false;
  }

  shown(ref: ViewRef): void {
    for (const m of this.#models.values()) m.shown?.(ref);
  }
}
