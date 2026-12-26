/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { Transactions, type TxSpec } from '@molstar/ui/commands/transactions';
import { joined } from '../joined.js';

// Several edits as one (plugin › Values): the second's send held on its way.

function two() {
  const sends: string[] = [];
  let stop!: () => void;
  const spec = (name: string, holds = false): TxSpec<number> => {
    const read = new State(0);
    return {
      key: `cell:${name}/x`,
      read,
      send: (value, { signal }) => {
        sends.push(`${name}=${value}`);
        if (!holds || value === 0) {
          read.set(value);
          return Promise.resolve({ ok: true });
        }
        return new Promise((resolve) => {
          stop = () => resolve({ ok: false, message: 'Stopped' });
          signal.addEventListener('abort', stop);
        });
      },
    };
  };
  const cells = new Map([
    ['a', {}],
    ['b', {}],
  ]);
  const ctx = { engine: { state: { data: { cells } } }, engineData: new State(0) } as never;
  const all = joined<number>(ctx, ['a', 'b'], [spec('a'), spec('b', true)], {
    agree: (x, y) => x === y,
    spread: (v) => v,
  });
  const transactions = new Transactions({ endGesture: () => {} });
  const tx = transactions.begin(all.spec);
  tx.update(5);
  return { sends, transactions, tx };
}
const flush = () => new Promise((r) => setTimeout(r, 0));

it('stopped on the way: what the first took is put back', async () => {
  const { sends, tx } = two();
  await flush();
  await tx.cancel();
  expect(sends).toEqual(['a=5', 'b=5', 'a=0']);
});

it('dropped on the way (the scene is another): nothing is put back', async () => {
  const { sends, transactions } = two();
  await flush();
  transactions.drop(() => true);
  await flush();
  expect(sends).toEqual(['a=5', 'b=5']);
});
