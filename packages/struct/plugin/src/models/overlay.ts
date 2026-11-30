/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Committed ⊕ pending (plugin › Models › Overlay; ui commands §4.8): a read model's value is its committed one with each
// open transaction's optimistic value laid over at its key, so every reader sees an edit in the flush it is made and its
// settle or rollback in one flush. With no key open, the committed value as it is (no copy).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { Transactions } from '@molstar/ui/commands/transactions';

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
    for (const [key, v] of open) if (key.startsWith(prefix)) out = apply(out, key, v);
    return out;
  });
}
