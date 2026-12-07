/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The drag's parts load on first use (shell §3.10): the targets, the boxes read, the overlay with its CSS, the hover
// folds. A press on a drag source, or Move to's first read, starts the one `import()`; the shell view keeps only what a
// press needs before the slop. A bundler splits the chunk at this import; a host without a bundler resolves it as a
// module.

/** The drag's chunk. */
export type DockModule = typeof import('./dock-session.js');

/** The one load of the drag's chunk: started by the first use, shared by every shell. */
export class DockLoader {
  /** The chunk, once it arrived: used synchronously from then on. */
  module: DockModule | undefined;
  /** How many times the chunk was asked for (it is imported once). */
  loads = 0;
  #promise: Promise<DockModule> | undefined;

  /** Starts the load (once) and resolves with the chunk. */
  load(): Promise<DockModule> {
    if (!this.#promise) {
      this.loads++;
      this.#promise = import('./dock-session.js').then(
        (m) => (this.module = m),
        (e) => {
          // a failed load (the network) can be tried again by the next press
          this.#promise = undefined;
          throw e;
        },
      );
    }
    return this.#promise;
  }

  /** Whether the load started. */
  get started(): boolean {
    return this.#promise !== undefined;
  }

  /** Forgets the load (tests: the first press loads once, again). The imported module stays in the module cache. */
  reset(): void {
    this.#promise = undefined;
    this.module = undefined;
    this.loads = 0;
  }
}

export const dockLoader = new DockLoader();
