/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { deepEqual } from '@molstar/core/util/object';
import type { HeldClaims } from './holds.js';
import type { MoveRules, Refusal, ShellLayout, ViewMoves, ViewRef } from './layout.js';
import { placesUndone, withPlaces } from './view-places.js';

/** What the person's acts read of the model and do to it. */
export interface PersonActsHost {
  readonly layout: ReadonlyState<ShellLayout>;
  /** A view's `moves`, if any. */
  moves(ref: ViewRef): ViewMoves | undefined;
  /** Whether a view may be removed by the person (`ShellViewDef.removable` is not false). */
  removable(ref: ViewRef): boolean;
  /** The layout as an undo step keeps it (the person's sizes, `save`'s). */
  persisted(): ShellLayout;
  /** What holds have of the layout now (`Holds.claimed`): a step keeps it, so an undo gives back what the person took. */
  held(): HeldClaims | undefined;
  /** How often something was taken from a hold (`Holds.taken`). */
  taken(): number;
  /** The layout without what holds have of it (`ShellModel.unheld`): the same value while nothing of it changes. */
  unheld(): ShellLayout;
  /** Whether the shell has a part (`MoveRules.hasPart`). */
  readonly hasPart: (id: string) => boolean;
  /** An undo step's layout written back under the holds it was under (not a step itself). */
  apply(layout: ShellLayout, held: HeldClaims | undefined): void;
  /** The person's act or gesture changed the layout (once each; an undo too): what is current of it is no more. */
  edited(): void;
}

/** An undo step: the layout as it is kept, and what holds had of it. */
interface Kept {
  readonly kept: ShellLayout;
  readonly held: HeldClaims | undefined;
}

/** A step done: the places its views had after it (what it changed of them is all an undo gives back). */
interface Step extends Kept {
  readonly places: ShellLayout['places'];
}

/** The start of an open step. */
interface Before extends Kept {
  readonly layout: ShellLayout;
  readonly unheld: ShellLayout;
  readonly taken: number;
}

/** Who does an operation (docking L1, Whose moves the locks govern): the person, or the app (the default). */
export type Actor = 'person' | 'app';

/** The layout values an undo keeps by default (docking L2, `layoutUndoDepth`). */
export const DefaultLayoutUndoDepth = 20;

/**
 * The person's acts on the layout (docking L1 Whose moves the locks govern, L2 Undo), a collaborator of `ShellModel`:
 * which views the person may move and the lock, the rules an operation is under (by who does it, said by its caller:
 * no mode), and the undo of the layout values the person's acts wrote, the last `depth` of them. A step is one
 * operation of the person's (`act`) or one gesture over time (`step`, committed at its end); a step opened inside an
 * open one is part of it. The app's own calls are no steps, and a `restore` clears them.
 */
export class PersonActs {
  readonly #host: PersonActsHost;
  readonly #movable: 'chosen' | 'all';
  readonly #depth: number;
  readonly locked: State<boolean>;
  /** The polite status's last words (a new object each time). */
  readonly said = new State<{ readonly text: string } | undefined>(undefined);
  readonly #steps: Step[] = [];
  readonly #canUndo = new State(false);
  /** The steps open now (the outermost records). */
  #open = 0;
  /** The outermost open step's start: the layout then, and as it is kept. */
  #before: Before | undefined;

  constructor(host: PersonActsHost, options: { moves?: 'chosen' | 'all'; locked?: boolean; layoutUndoDepth?: number }) {
    this.#host = host;
    this.#movable = options.moves ?? 'chosen';
    this.#depth = Math.max(0, Math.floor(options.layoutUndoDepth ?? DefaultLayoutUndoDepth));
    this.locked = new State(options.locked ?? false);
  }

  /** The rules a move by `by` is under (docking L1): a view's `moves` for every move; the lock and the chosen views the person's. */
  rules(by: Actor): MoveRules {
    const moves = (r: ViewRef) => this.#host.moves(r);
    const { hasPart } = this.#host;
    if (by !== 'person') return { moves, hasPart };
    const chosen = this.#movable === 'all' ? undefined : (r: ViewRef) => this.#host.moves(r) !== undefined;
    return { locked: this.locked.value, chosen, moves, hasPart, person: true };
  }

  /** Whether the person may move a view: the layout not locked (unless `ignoreLock`), and the view chosen. */
  mayMove(ref: ViewRef, ignoreLock = false): boolean {
    return (ignoreLock || !this.locked.value) && (this.#movable === 'all' || this.#host.moves(ref) !== undefined);
  }

  /** Why a close by `by` is refused (docking L2, a view the person cannot remove): only the person's is. */
  closeRefusal(ref: ViewRef, by: Actor | undefined): Refusal | undefined {
    return by === 'person' && !this.#host.removable(ref) ? { refused: 'cannotRemove', ref } : undefined;
  }

  say(text: string): void {
    this.said.set({ text });
  }

  /** Runs `fn` under `by`'s rules; the person's run is one undo step. */
  act<T>(by: Actor, fn: (rules: MoveRules) => T): T {
    if (by !== 'person') return fn(this.rules(by));
    const commit = this.step();
    try {
      return fn(this.rules(by));
    } finally {
      commit();
    }
  }

  /**
   * Opens one step of the person's over time (a splitter's or a window's drag); returns its commit, which records it
   * when the layout changed (once; a step inside an open one is part of it). It changes no rules: the drag's writes say
   * who does them.
   */
  step(): () => void {
    if (this.#open++ === 0) this.#before = this.#now();
    let done = false;
    return () => {
      if (done) return;
      done = true;
      if (--this.#open > 0) return;
      const before = this.#before;
      this.#before = undefined;
      // nothing written, of what shows or of what a hold gives back
      if (!before || (this.#host.layout.value === before.layout && this.#host.unheld() === before.unheld)) return;
      // a write of the same value (a drag's last frame after its release) is no step; taking what a hold had is one,
      // the same as it is kept (a panel a hold hid, opened: shell §2, Holds)
      const now = this.#host.persisted();
      const same = deepEqual(now, before.kept);
      if (same && this.#host.taken() === before.taken) return;
      if (!same) this.#host.edited();
      if (!this.#depth) return;
      this.#steps.push({ kept: before.kept, held: before.held, places: now.places });
      if (this.#steps.length > this.#depth) this.#steps.shift();
      this.#canUndo.set(true);
    };
  }

  /** Whether a step of the person's is open (a write now is their act or gesture). */
  get inStep(): boolean {
    return this.#open > 0;
  }

  get canUndo(): ReadonlyState<boolean> {
    return this.#canUndo.asReadonly;
  }

  /** The last step taken back: false when there is none, or the layout is locked. */
  undo(): boolean {
    if (this.locked.value || !this.#steps.length) return false;
    const step = this.#steps.pop()!;
    this.#canUndo.set(this.#steps.length > 0);
    // an open step (a drag) starts again from the value undone: the undo is no part of it
    const places = placesUndone(step.kept.places, step.places, this.#host.persisted().places);
    this.#host.apply(withPlaces(step.kept, places), step.held);
    this.#host.edited();
    if (this.#open) this.#before = this.#now();
    return true;
  }

  #now(): Before {
    return {
      layout: this.#host.layout.value,
      unheld: this.#host.unheld(),
      kept: this.#host.persisted(),
      held: this.#host.held(),
      taken: this.#host.taken(),
    };
  }

  /** Every step forgotten (a `restore` from outside: the layout is another one). */
  clear(): void {
    this.#steps.length = 0;
    this.#canUndo.set(false);
  }
}
