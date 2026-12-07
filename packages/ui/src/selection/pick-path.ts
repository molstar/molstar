/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A pick along a path (selection §2): the steps from the root and the step the pick lands on; widen and narrow move
// along it with no second click. DOM-free; it holds no selection (the app writes its own from `step`).

import { type ReadonlyState, State } from '@molstar/core/reactive';

/** One step of a path from the root: its level, the app's id and its words. */
export interface PickStep<L> {
  readonly level: L;
  readonly id: string;
  readonly label: string;
}

export interface PickPathOptions<L> {
  /** The levels in order, the widest first. */
  levels: readonly L[];
  /** The level a pick lands on at first; the last (the finest) by default. */
  level?: L;
  /** A level by the app's measure (a size, a zoom; its thresholds the app's), for a pick given one. */
  auto?: (metric: number) => L;
}

/** What a path tells: its steps (none with no pick), the step it is at (-1 with none) and the level picks land on. */
export interface PickPathValue<L> {
  readonly steps: readonly PickStep<L>[];
  readonly at: number;
  readonly level: L;
}

const NoSteps: readonly never[] = [];

/** A pick as a path from the root and the step it is at (selection §2). */
export class PickPath<L> {
  readonly levels: readonly L[];
  readonly #auto: ((metric: number) => L) | undefined;
  readonly #value: State<PickPathValue<L>>;

  constructor(options: PickPathOptions<L>) {
    if (!options.levels.length) throw new Error('PickPath: no levels');
    this.levels = options.levels;
    this.#auto = options.auto;
    const level = options.level ?? options.levels[options.levels.length - 1];
    if (!options.levels.includes(level)) throw new Error('PickPath: the level is not one of the levels');
    this.#value = new State<PickPathValue<L>>({ steps: NoSteps, at: -1, level });
  }

  /** Told on each move: a pick, a clear, a widen or a narrow taken. */
  get value(): ReadonlyState<PickPathValue<L>> {
    return this.#value;
  }
  get steps(): readonly PickStep<L>[] {
    return this.#value.value.steps;
  }
  /** The step the pick is at; -1 with no pick. */
  get at(): number {
    return this.#value.value.at;
  }
  /** The step's level, or with no pick the level the next one lands on. */
  get level(): L {
    return this.#value.value.level;
  }
  get step(): PickStep<L> | undefined {
    const { steps, at } = this.#value.value;
    return at < 0 ? undefined : steps[at];
  }

  /**
   * A pick: `steps` from the root, landing on `at` if given, else on the level `auto(metric)` gives for a `metric`,
   * else on the current level; a path not that deep lands on its deepest step above it. An integer `at` is clamped
   * into the path; a non-integer throws.
   */
  pick(steps: readonly PickStep<L>[], options?: { at?: number; metric?: number }): void {
    let at = options?.at;
    // An integer is clamped into the path; anything else is a caller's error (selection §2).
    if (at !== undefined && !Number.isInteger(at)) throw new Error(`PickPath: at ${at} is not an integer`);
    if (!steps.length) {
      this.clear();
      return;
    }
    if (at === undefined) {
      // An `auto` level outside the levels is ignored: the current level stays (selection §2).
      const auto = options?.metric !== undefined && this.#auto ? this.#auto(options.metric) : undefined;
      const level = auto !== undefined && this.levels.includes(auto) ? auto : this.#value.value.level;
      at = this.#landing(steps, this.levels.indexOf(level));
    }
    at = Math.max(0, Math.min(steps.length - 1, at));
    this.#value.set({ steps, at, level: steps[at].level });
  }

  /** No pick; the level stays. */
  clear(): void {
    const v = this.#value.value;
    if (v.at < 0) return;
    this.#value.set({ steps: NoSteps, at: -1, level: v.level });
  }

  /** The level `widen` goes to (a button's name); none at the end. */
  wider(): L | undefined {
    return this.#to(-1);
  }
  /** The level `narrow` goes to; none at the end. */
  narrower(): L | undefined {
    return this.#to(1);
  }
  canWiden(): boolean {
    return this.wider() !== undefined;
  }
  canNarrow(): boolean {
    return this.narrower() !== undefined;
  }
  /** One step up the path (or, with no pick, one level wider); false at the end. */
  widen(): boolean {
    return this.#move(-1);
  }
  /** One step down the path (or, with no pick, one level finer); false at the end. */
  narrow(): boolean {
    return this.#move(1);
  }

  #to(d: -1 | 1): L | undefined {
    const { steps, at, level } = this.#value.value;
    if (at >= 0) return steps[at + d]?.level;
    const i = this.levels.indexOf(level) + d;
    return i >= 0 && i < this.levels.length ? this.levels[i] : undefined;
  }

  #move(d: -1 | 1): boolean {
    const { steps, at, level } = this.#value.value;
    if (at >= 0) {
      const next = at + d;
      if (next < 0 || next >= steps.length) return false;
      this.#value.set({ steps, at: next, level: steps[next].level });
      return true;
    }
    const i = this.levels.indexOf(level) + d;
    if (i < 0 || i >= this.levels.length) return false;
    this.#value.set({ steps, at, level: this.levels[i] });
    return true;
  }

  /** The step of the level at `want` in the levels, else the deepest step above it, else the root. */
  #landing(steps: readonly PickStep<L>[], want: number): number {
    let best = 0;
    for (let i = 0; i < steps.length; i++) {
      const l = this.levels.indexOf(steps[i].level);
      if (l === want) return i;
      if (l >= 0 && l < want) best = i;
    }
    return best;
  }
}
