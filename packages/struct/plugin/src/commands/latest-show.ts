/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';

/**
 * A show or hide whose code loads first: the last asked wins (plugin › Loading › Lazy shows). Compared with what was
 * asked last, never only with what shows: its chunk may still be on its way.
 */
export class LatestShow<T> {
  readonly #pending = new State<{ readonly value: T; readonly done: Promise<boolean> } | undefined>(undefined);
  /** What was asked for last while that is under way, else what shows: what a switch reads. */
  readonly asked: ReadonlyState<T>;
  readonly #shown: ReadonlyState<T>;

  constructor(shown: ReadonlyState<T>) {
    this.#shown = shown;
    this.asked = derive([shown, this.#pending], (now, on) => (on ? on.value : now));
  }

  /**
   * `work` shows `value`, asking `last()` after each await: false once another was asked. False where this call showed
   * nothing: it is so already (`isShown`), it is being shown, or another was asked since.
   */
  async show(
    value: T,
    work: (last: () => boolean) => void | Promise<void>,
    isShown: () => boolean = () => this.#shown.value === value,
  ): Promise<boolean> {
    const on = this.#pending.value;
    if (on) {
      if (on.value === value) return on.done.then(() => false);
    } else if (isShown()) return false;
    const last = () => this.#pending.value === mine;
    // the work starts once this is the last asked (its first `last()` is true)
    let start!: () => void;
    const done: Promise<boolean> = new Promise<void>((r) => (start = r)).then(() => work(last)).then(last);
    const mine = { value, done };
    this.#pending.set(mine);
    start();
    try {
      return await done;
    } finally {
      if (last()) this.#pending.set(undefined);
    }
  }
}
