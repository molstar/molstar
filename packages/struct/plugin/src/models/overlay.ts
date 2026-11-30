/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Committed ⊕ pending (plugin › Models › Overlay; ui commands §4.8): a read model's value is its committed one with each
// open transaction's optimistic value laid over at its key, so every reader sees an edit in the flush it is made and its
// settle or rollback in one flush. With no key open, the committed value as it is (no copy).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Transactions } from '@molstar/ui/commands/transactions';
import { keepSame } from '@molstar/ui/forms/params-form';

/**
 * `committed` with every optimistic value under `prefix` laid over by `apply` (which copies only the records on the
 * key's path): told when either moves; the committed value itself while no key under `prefix` is open.
 */
export function overlay<T>(
  committed: ReadonlyState<T>,
  transactions: Transactions,
  prefix: string,
  apply: (value: T, key: string, optimistic: unknown) => T,
): ReadonlyState<T> {
  return derive([committed, transactions.revision], (value) => {
    const open = transactions.optimistic;
    if (open.size === 0) return value;
    let out = value;
    // keys and values apart: no entry pair made per key (a drag composes this every frame)
    const values = open.values();
    for (const key of open.keys()) {
      const v = values.next().value;
      if (key.startsWith(prefix)) out = apply(out, key, v);
    }
    return out;
  });
}

/**
 * A read model's committed value read from the engine (plugin › Models › Overlay): `reader()` again after each engine
 * write and each `refresh()` (its read command's run), lazily while followed; a read equal to the last keeps the last
 * (`keepSame`), so an unchanged engine tells no reader. Before its reader is set (a lazy chunk's), `empty`.
 */
export class EngineRead<T> {
  readonly #bump = new State(0);
  #last: T;
  /** The engine's value now: set once the area's reader can run (its chunk loaded). */
  reader: (() => T) | undefined;
  readonly value: ReadonlyState<T>;

  constructor(data: ReadonlyState<unknown>, empty: T) {
    this.#last = empty;
    this.value = derive([data, this.#bump], () => {
      try {
        if (this.reader) this.#last = keepSame(this.#last, this.reader());
      } catch {
        // an engine state the reader cannot read (a node going): the last read stays
      }
      return this.#last;
    });
  }

  /** Read again (a read command ran, the reader was set). */
  refresh(): void {
    this.#bump.set(this.#bump.value + 1);
  }
}

/** `value` with `v` at a dotted path (`background.color`), only the records on it copied. */
export function withDotted(value: unknown, path: readonly string[], v: unknown): unknown {
  if (!path.length) return v;
  const record = (value && typeof value === 'object' ? value : {}) as Record<string, unknown>;
  const [head, ...rest] = path;
  const next = withDotted(record[head], rest, v);
  return Object.is(record[head], next) ? record : { ...record, [head]: next };
}

/** The value at a dotted path. */
export function atDotted(value: unknown, path: readonly string[]): unknown {
  let out = value;
  for (const p of path) out = out && typeof out === 'object' ? (out as Record<string, unknown>)[p] : undefined;
  return out;
}
