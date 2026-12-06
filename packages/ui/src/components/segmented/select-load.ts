/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The select a narrow strip falls back to loads on first need (styles §5, a strip in a narrow container): a strip that
// always fits never pays for it. A bundler splits the chunk at this import; a host without one resolves a module.

/** The select's module. */
export type SelectModule = typeof import('../select/select.js');

/** The one load of the select's module: started by the first strip that comes near its narrow width, shared by all. */
export class SelectLoader {
  /** The module, once it arrived: used synchronously from then on. */
  module: SelectModule | undefined;
  /** How many times it was asked for (it is imported once). */
  loads = 0;
  #promise: Promise<SelectModule> | undefined;

  /** Starts the load (once) and resolves with the module. */
  load(): Promise<SelectModule> {
    if (!this.#promise) {
      this.loads++;
      this.#promise = import('../select/select.js').then(
        (m) => (this.module = m),
        (e) => {
          // a failed load can be tried again by the next strip
          this.#promise = undefined;
          throw e;
        },
      );
    }
    return this.#promise;
  }

  /** Forgets the load (tests). The imported module stays in the module cache. */
  reset(): void {
    this.#promise = undefined;
    this.module = undefined;
    this.loads = 0;
  }
}

export const selectLoader = new SelectLoader();
