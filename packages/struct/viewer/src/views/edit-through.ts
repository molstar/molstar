/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Transaction } from '@molstar/ui/commands/transactions';

/**
 * A transaction seen through a mapping (a form's row over a model's field, or a part of one: a cut's scale, a pose's
 * turn): the row's value in, the field's out; its key, phase, gesture and outcome the field's (ui commands §4.8).
 */
export function through<T, U>(tx: Transaction<T>, to: (u: U) => T, from: (t: T) => U): Transaction<U> {
  return {
    get key() {
      return tx.key;
    },
    get gesture() {
      return tx.gesture;
    },
    get base() {
      return from(tx.base);
    },
    get value() {
      return from(tx.value);
    },
    get committed() {
      return from(tx.committed);
    },
    get phase() {
      return tx.phase;
    },
    update: (u) => tx.update(to(u)),
    commit: () => tx.commit(),
    cancel: (reason) => tx.cancel(reason),
    outcome: tx.outcome,
  };
}
