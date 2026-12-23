/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { listen, type ReadonlyState } from '@molstar/core/reactive';
import type { Held, Holds } from './holds.js';
import type { ShellLayout, ViewRef } from './layout.js';
import type { LayoutChanges } from './layout-changes.js';
import type { RegionSizing } from './region-sizing.js';
import type { HoldOptions, LayoutHold } from './shell-types.js';

/** What the holds read of the model and do to it. */
export interface ShellHoldsHost {
  readonly layout: ReadonlyState<ShellLayout>;
  readonly holds: Holds;
  readonly changes: LayoutChanges;
  readonly sizing: RegionSizing;
  /** The model's one layout write, of a layout the holds made. */
  write(layout: ShellLayout): void;
  /** A layout with the cap per edge kept (`BandCap`): what a hold folds by it, it gives back. */
  readonly capped: (layout: ShellLayout) => ShellLayout;
  /** Whether a view is there to own a hold: placed or in a layer, neither hidden nor absent. */
  here(ref: ViewRef): boolean;
  /** What `here` reads beside the layout. */
  readonly sources: readonly ReadonlyState<unknown>[];
}

interface Running {
  readonly held: Held;
  readonly owner?: ViewRef;
  readonly off: () => void;
}

/**
 * The holds an app has on the layout (shell §2, Holds; `ShellModel.hold`), a collaborator of `ShellModel`: one a name,
 * each written as an act of its own (`by: 'hold:<name>'`), released with its owner.
 */
export class ShellHolds {
  readonly #host: ShellHoldsHost;
  readonly #running = new Map<string, Running>();

  constructor(host: ShellHoldsHost) {
    this.#host = host;
    const check = () => {
      // most writes of a shell find no hold: nothing is made nor queued for them
      if (!this.#running.size) return;
      for (const r of this.#running.values()) if (r.owner !== undefined) return host.changes.after(this.#check);
    };
    for (const source of [host.layout, ...host.sources]) listen(source, check);
  }

  hold(name: string, change: (l: ShellLayout) => ShellLayout, options: HoldOptions = {}): LayoutHold {
    const { owner, signal } = options;
    const h = this.#host;
    if (signal?.aborted) return { name, active: false, release() {} };
    if (owner !== undefined && !h.here(owner)) {
      console.warn('hold: its owner is not in the layout or a layer; nothing is held.', name, owner);
      return { name, active: false, release() {} };
    }
    const held = h.changes.as(`hold:${name}`, () => {
      // one a name: the one before lets go in the same write
      const before = this.#running.get(name);
      const l = h.sizing.widened(h.layout.value);
      const back = before ? h.holds.release(before.held, l) : l;
      const next = h.holds.begin(name);
      try {
        const made = h.holds.hold(next, back, change, h.capped);
        if (before) this.#ended(name, before);
        this.#write(l, made);
      } catch (e) {
        // a change that throws holds nothing
        h.holds.release(next, back);
        if (before) this.#ended(name, before);
        this.#write(l, back);
        throw e;
      }
      return next;
    });
    const release = () => this.#release(name, held);
    signal?.addEventListener('abort', release, { once: true });
    this.#running.set(name, { held, owner, off: () => signal?.removeEventListener('abort', release) });
    // its own change may have hidden its owner
    this.#check();
    const running = this.#running;
    return {
      name,
      get active() {
        return running.get(name)?.held === held;
      },
      release,
    };
  }

  #release(name: string, held: Held): void {
    const r = this.#running.get(name);
    if (r?.held !== held) return;
    const h = this.#host;
    this.#ended(name, r);
    h.changes.as(`hold:${name}`, () => {
      const l = h.sizing.widened(h.layout.value);
      this.#write(l, h.holds.release(held, l));
    });
  }

  #ended(name: string, r: Running): void {
    r.off();
    this.#running.delete(name);
  }

  /** A layout the holds made from `l`: the docked sizes fitted again, what a narrow shell took of the others kept. */
  #write(l: ShellLayout, next: ShellLayout): void {
    this.#host.write(this.#host.sizing.refit(l, next));
  }

  /** The holds whose owner is gone released. */
  readonly #check = (): void => {
    for (const [name, r] of [...this.#running]) {
      if (r.owner !== undefined && !this.#host.here(r.owner)) this.#release(name, r.held);
    }
  };
}
