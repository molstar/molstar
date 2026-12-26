/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { pagePainted } from '../../dom/painted.js';
import type { OwnAction } from '../action/action.js';

/**
 * Work a row's control started, by key (a row's), from the press until it settles: a row's async state (styles §8.5).
 * `run` counts the work while it runs (a promise until it settles, either way; a value at once), `busy` says whether
 * any runs for a key: a `Button`'s `busy` (action §5), a `ViewRow`'s `aria-busy`; `action` is the one that does it. DOM-free: a model holds it, a view reads it. One state a key, made at its first ask and kept (a row's
 * view and its model read the same one).
 */
export class Pending<K = string> {
  readonly #counts = new Map<K, State<number>>();
  readonly #busy = new Map<K, ReadonlyState<boolean>>();
  /** Keys a reader holds besides the rows (an inspector's header over a row folded away): `keep` never lets them go. */
  readonly #held = new Map<K, number>();

  #count(key: K): State<number> {
    let n = this.#counts.get(key);
    if (!n) this.#counts.set(key, (n = new State(0)));
    return n;
  }

  /** Whether work runs for `key` now. */
  busy(key: K): ReadonlyState<boolean> {
    let b = this.#busy.get(key);
    if (!b) this.#busy.set(key, (b = derive(this.#count(key), (n) => n > 0)));
    return b;
  }

  /** The keys in `keys` kept, and those still busy; the rest let go (their rows gone). */
  keep(keys: ReadonlySet<K>): void {
    for (const [k, n] of this.#counts)
      if (!keys.has(k) && !this.#held.has(k) && n.value === 0) {
        this.#counts.delete(k);
        this.#busy.delete(k);
      }
  }

  /**
   * Holds `key` while a reader outside the rows reads its `busy` (a header over a row folded away or filtered out), so
   * `keep` does not let it go and a later `run` is the one it reads; returns the release.
   */
  hold(key: K): () => void {
    this.#held.set(key, (this.#held.get(key) ?? 0) + 1);
    let released = false;
    return () => {
      // a second call is a no-op: one hold, one release
      if (released) return;
      released = true;
      const n = (this.#held.get(key) ?? 1) - 1;
      if (n > 0) this.#held.set(key, n);
      else this.#held.delete(key);
    };
  }

  /** Runs `work` for `key`, busy until what it returns settles; returns what it returned. */
  run<T>(key: K, work: () => T): T {
    const n = this.#count(key);
    n.set(n.value + 1);
    let result: T;
    try {
      result = work();
    } catch (e) {
      n.set(n.value - 1);
      throw e;
    }
    if (result && typeof (result as { then?: unknown }).then === 'function') {
      const done = () => n.set(n.value - 1);
      (result as unknown as PromiseLike<unknown>).then(done, done);
    } else n.set(n.value - 1);
    return result;
  }

  /**
   * An action whose `run` takes time (action §5): `busy` from the press until the promise it returns settles, and no
   * second press meanwhile, whichever part it is pressed in. Made once, by the model, so the parts that show it agree.
   * The work starts once the press is painted (`painted`; one that needs the press itself, a file picker, a pop-up,
   * gives none). A rejection is the app's to say in its `run`; one it leaves is the page's unhandled one.
   */
  action(
    key: K,
    action: Omit<OwnAction, 'busy' | 'again' | 'run'> & { run(at?: HTMLElement): unknown },
    painted: () => Promise<void> | undefined = pagePainted,
  ): OwnAction {
    const busy = this.busy(key);
    return {
      ...action,
      busy,
      run: (at) => {
        if (busy.value) return;
        const work = this.run(key, () => {
          const paint = painted();
          return paint ? paint.then(() => action.run(at)) : action.run(at);
        });
        // held by the count, which takes a rejection as an end: told on
        if (work && typeof (work as { then?: unknown }).then === 'function') void Promise.resolve(work).then(() => {});
      },
    };
  }
}
