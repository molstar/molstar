/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { GoneModuleError, loadModule, PerhapsGoneModuleError } from '@molstar/core/util/load-module';

export type LoadState = 'idle' | 'loading' | 'loaded' | 'failed';

/** A module loaded when it is first asked for, once: a load that fails is started again by the next to ask. */
export class LoadOnce<T> {
  /** What was loaded, once it is there: used at once from then on. */
  value: T | undefined;
  /** It failed for good: the page was updated since it was opened, and only a reload brings it (styles §8.6). */
  isGone = false;
  /** It failed, and nothing tells whether for good: both ways out are offered. */
  isPerhapsGone = false;
  #promise: Promise<T> | undefined;
  readonly #state = new State<LoadState>('idle');

  /** Where the load is, for what shows it (`LazyPart`). */
  readonly state: ReadonlyState<LoadState> = this.#state;

  constructor(private readonly from: () => Promise<T>) {}

  load(): Promise<T> {
    if (this.#promise) return this.#promise;
    this.#follow(loadModule(this.from));
    return this.#promise!;
  }

  /** Forgets the load, or takes another in its place (tests). */
  reset(promise?: Promise<T>): void {
    this.value = undefined;
    this.isGone = this.isPerhapsGone = false;
    this.#promise = undefined;
    if (promise) this.#follow(promise);
    else this.#state.set('idle');
  }

  #follow(from: Promise<T>): void {
    this.#state.set('loading');
    const mine: Promise<T> = from.then(
      (v) => {
        // (a reset meanwhile: another load is the one)
        if (this.#promise === mine) {
          this.value = v;
          this.#state.set('loaded');
        }
        return v;
      },
      (e: unknown) => {
        if (this.#promise === mine) {
          this.#promise = undefined;
          this.isGone = e instanceof GoneModuleError;
          this.isPerhapsGone = e instanceof PerhapsGoneModuleError;
          this.#state.set('failed');
        }
        throw e;
      },
    );
    this.#promise = mine;
  }
}
