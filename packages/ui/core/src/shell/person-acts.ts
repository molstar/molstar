/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { MoveRules, Refusal, ShellLayout, ViewMoves, ViewRef } from './layout.js';

/** What the person's acts read of the model and do to it. */
export interface PersonActsHost {
  readonly layout: ReadonlyState<ShellLayout>;
  /** A view's `moves`, if any. */
  moves(ref: ViewRef): ViewMoves | undefined;
  /** Whether a view may be removed by the person (`ShellViewDef.removable` is not false). */
  removable(ref: ViewRef): boolean;
  /** The layout as an undo step keeps it (the person's sizes, `save`'s). */
  persisted(): ShellLayout;
  /** An undo step's layout written back (not a step itself). */
  apply(layout: ShellLayout): void;
  /** The person's act or gesture changed the layout (once each; an undo too): what is current of it is no more. */
  edited(): void;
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
  readonly #steps: ShellLayout[] = [];
  readonly #canUndo = new State(false);
  /** The steps open now (the outermost records). */
  #open = 0;
  /** The outermost open step's start: the layout then, and as it is kept. */
  #before: { layout: ShellLayout; kept: ShellLayout } | undefined;

  constructor(host: PersonActsHost, options: { moves?: 'chosen' | 'all'; locked?: boolean; layoutUndoDepth?: number }) {
    this.#host = host;
    this.#movable = options.moves ?? 'chosen';
    this.#depth = Math.max(0, Math.floor(options.layoutUndoDepth ?? DefaultLayoutUndoDepth));
    this.locked = new State(options.locked ?? false);
  }

  /** The rules a move by `by` is under (docking L1): a view's `moves` for every move; the lock and the chosen views the person's. */
  rules(by: Actor): MoveRules {
    const moves = (r: ViewRef) => this.#host.moves(r);
    if (by !== 'person') return { moves };
    const chosen = this.#movable === 'all' ? undefined : (r: ViewRef) => this.#host.moves(r) !== undefined;
    return { locked: this.locked.value, chosen, moves, person: true };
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
    if (this.#open++ === 0) this.#before = { layout: this.#host.layout.value, kept: this.#host.persisted() };
    let done = false;
    return () => {
      if (done) return;
      done = true;
      if (--this.#open > 0) return;
      const before = this.#before;
      this.#before = undefined;
      if (!before || this.#host.layout.value === before.layout) return;
      // a write of the same value (a drag's last frame after its release) is no step
      if (JSON.stringify(this.#host.persisted()) === JSON.stringify(before.kept)) return;
      this.#host.edited();
      if (!this.#depth) return;
      this.#steps.push(before.kept);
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
    this.#host.apply(step);
    this.#host.edited();
    if (this.#open) this.#before = { layout: this.#host.layout.value, kept: this.#host.persisted() };
    return true;
  }

  /** Every step forgotten (a `restore` from outside: the layout is another one). */
  clear(): void {
    this.#steps.length = 0;
    this.#canUndo.set(false);
  }
}
