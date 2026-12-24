/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** A module loaded when it is first asked for, once: a load that fails is started again by the next to ask. */
export class LoadOnce<T> {
  /** What was loaded, once it is there: used at once from then on. */
  value: T | undefined;
  #promise: Promise<T> | undefined;

  constructor(private readonly from: () => Promise<T>) {}

  load(): Promise<T> {
    this.#promise ??= this.from().then(
      (v) => (this.value = v),
      (e: unknown) => {
        this.#promise = undefined;
        throw e;
      },
    );
    return this.#promise;
  }

  /** Forgets the load, or takes another in its place (tests). */
  reset(promise?: Promise<T>): void {
    this.value = undefined;
    this.#promise = promise?.then((v) => (this.value = v));
  }
}
