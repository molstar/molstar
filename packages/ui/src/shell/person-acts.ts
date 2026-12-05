/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { MoveRules, ShellLayout, ViewMoves, ViewRef } from './layout.js';

/** What the person's acts read of the model and do to it. */
export interface PersonActsHost {
  readonly layout: ReadonlyState<ShellLayout>;
  /** A view's `moves`, if any. */
  moves(ref: ViewRef): ViewMoves | undefined;
  /** The layout as an undo step keeps it (the person's sizes, `save`'s). */
  persisted(): ShellLayout;
  /** An undo step's layout written back (not a step itself). */
  apply(layout: ShellLayout): void;
}

/** The layout values an undo keeps by default (docking L2, `layoutUndoDepth`). */
export const DefaultLayoutUndoDepth = 20;

/**
 * The person's acts on the layout (docking L1 Whose moves the locks govern, L2 Undo), a collaborator of `ShellModel`:
 * which views the person may move and the lock, the rules a move is under (the person's inside `asPerson`, the app's
 * outside), and the undo of the layout values the person's acts wrote (a move, a close, a fold, a resize at its end, a
 * put back), the last `depth` of them; the app's own calls are no steps, and a `restore` clears them.
 */
export class PersonActs {
  readonly #host: PersonActsHost;
  readonly #movable: 'chosen' | 'all';
  readonly #depth: number;
  readonly locked: State<boolean>;
  readonly #steps: ShellLayout[] = [];
  readonly #canUndo = new State(false);
  /** Inside the person's act: its depth (the outermost one is the step). */
  #acts = 0;
  /** The step the outermost act began with: the layout then, and as it is kept. */
  #before: { layout: ShellLayout; kept: ShellLayout } | undefined;
  /** The current act is no step (a tab switch, an undo). */
  #quiet = false;

  constructor(host: PersonActsHost, options: { moves?: 'chosen' | 'all'; locked?: boolean; layoutUndoDepth?: number }) {
    this.#host = host;
    this.#movable = options.moves ?? 'chosen';
    this.#depth = Math.max(0, Math.floor(options.layoutUndoDepth ?? DefaultLayoutUndoDepth));
    this.locked = new State(options.locked ?? false);
  }

  /**
   * The rules a move is under now (docking L1): a view's `moves` for every move; the lock and the chosen views only for
   * the person's (inside `asPerson`).
   */
  rules(): MoveRules {
    const moves = (r: ViewRef) => this.#host.moves(r);
    if (!this.#acts) return { moves };
    const chosen = this.#movable === 'all' ? undefined : (r: ViewRef) => this.#host.moves(r) !== undefined;
    return { locked: this.locked.value, chosen, moves };
  }

  /** Whether the person may move a view: the layout not locked, and the view chosen. */
  mayMove(ref: ViewRef): boolean {
    return !this.locked.value && (this.#movable === 'all' || this.#host.moves(ref) !== undefined);
  }

  /** Runs `fn` as the person's act: its moves under the person's rules, its layout writes one undo step. */
  asPerson<T>(fn: () => T): T {
    const end = this.begin();
    try {
      return fn();
    } finally {
      end();
    }
  }

  /** Begins one act of the person's (a splitter's drag: one step at its end); returns its end. */
  begin(): () => void {
    if (this.#acts++ === 0) {
      this.#quiet = false;
      this.#before = { layout: this.#host.layout.value, kept: this.#host.persisted() };
    }
    let ended = false;
    return () => {
      if (ended) return;
      ended = true;
      if (--this.#acts > 0) return;
      const before = this.#before;
      this.#before = undefined;
      if (!before || this.#quiet || this.#host.layout.value === before.layout || !this.#depth) return;
      this.#steps.push(before.kept);
      if (this.#steps.length > this.#depth) this.#steps.shift();
      this.#canUndo.set(true);
    };
  }

  /** Runs `fn` inside the person's act as no step (a press that only switches the view shown). */
  quiet<T>(fn: () => T): T {
    if (this.#acts) this.#quiet = true;
    return fn();
  }

  get canUndo(): ReadonlyState<boolean> {
    return this.#canUndo.asReadonly;
  }

  /** The last step taken back: false when there is none, or the layout is locked. */
  undo(): boolean {
    if (this.locked.value || !this.#steps.length) return false;
    const step = this.#steps.pop()!;
    this.#canUndo.set(this.#steps.length > 0);
    // inside a person's act (the command run by the person): the undo is no step of it
    if (this.#acts) this.#quiet = true;
    this.#host.apply(step);
    return true;
  }

  /** Every step forgotten (a `restore` from outside: the layout is another one). */
  clear(): void {
    this.#steps.length = 0;
    this.#canUndo.set(false);
  }
}
