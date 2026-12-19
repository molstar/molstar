/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of the transactions (commands §4.8): an update of an open transaction (its key
// followed, a send in flight) is a small constant, never a send's args (sent once the one in flight resolves); with
// no key open, what a read model asks (`pending`, `has`) allocates nothing.

import { quickCase } from '@molstar/test-harness/quick';
import { State } from '@molstar/core/reactive';
import { expect, it } from 'vitest';
import { Transactions } from '../transactions.js';

let told = 0;

const cases: Record<string, () => (i: number) => void> = {
  /** A drag: an update a step, the key's value followed, one send in flight that never resolves. */
  update() {
    const tx = new Transactions({ endGesture: () => {} });
    const read = new State(0);
    const t = tx.begin({ key: 'cell:1/type.params.alpha', read, send: () => new Promise(() => {}) });
    tx.value('cell:1/type.params.alpha').listen(() => told++);
    return (i) => t.update((i % 100) / 100 + 0.001);
  },
  /** No key open: a read model's check before composing. */
  idleRead() {
    const tx = new Transactions({ endGesture: () => {} });
    return () => {
      if (tx.pending.value === 0 && !tx.has('cell:1/visible')) told++;
    };
  },
};

for (const [name, make] of Object.entries(cases)) {
  it(name, ({ task }) => {
    quickCase(task, `transactions: ${name}`, make());
    expect(told).toBeGreaterThan(0);
  });
}
