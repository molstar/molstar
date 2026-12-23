/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Find's answers (the search, its rows) load with the first menu that has find sources (commands §5.6): a menu of
// commands alone never pays for them. A bundler splits the chunk at this import; a host without one resolves a module.

export type FindModule = typeof import('./find-mode.js');

class FindLoader {
  /** The module, once it arrived: used at once from then on. */
  module: FindModule | undefined;
  #promise: Promise<FindModule> | undefined;

  /** Starts the load (once; a failed one can be tried again) and resolves with the module. */
  load(): Promise<FindModule> {
    this.#promise ??= import('./find-mode.js').then(
      (m) => (this.module = m),
      (e) => {
        this.#promise = undefined;
        throw e;
      },
    );
    return this.#promise;
  }

  /** Forgets the load (tests), and may take another way to it. */
  reset(promise?: Promise<FindModule>): void {
    this.module = undefined;
    this.#promise = promise;
  }
}

export const findLoader = new FindLoader();
