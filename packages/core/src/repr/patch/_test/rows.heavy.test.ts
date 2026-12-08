/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

import { itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { columnsEqual, hashColumn, type Node, revisionOf } from '../../tree/index.js';
import { applyPatch } from '../apply.js';

// The cost of writing a few rows of a large column (_spec/README.md "Patches"): 1,000 rows, dense and sparse, into a
// 10^7-row float32 column, applying with hashing included, against the column's hash and compare alone (the budget:
// no more than one copy, one hash and one compare of the column). Here as a whole-column `set` of the same rows, the
// writer's copy outside the apply: the floor `set-rows` is measured against.

const Rows = 10_000_000;
const Written = 1_000;

const dense = Array.from({ length: Written }, (_, i) => 5_000_000 + i);
const sparse = Array.from({ length: Written }, (_, i) => i * 10_000 + 7);

function rootOf(column: Float32Array): Node {
  return { kind: 'doc', children: [{ kind: 'atoms', id: 'a', params: { pos: column } }] };
}

function column(): Float32Array {
  const c = new Float32Array(Rows);
  for (let i = 0; i < Rows; i++) c[i] = i * 0.5;
  return c;
}

/** The best of `n` runs of `f`, each given a fresh setup. */
function best<S>(n: number, setup: () => S, f: (s: S) => unknown): number {
  let ms = Number.POSITIVE_INFINITY;
  for (let i = 0; i < n; i++) {
    const s = setup();
    const t0 = performance.now();
    f(s);
    ms = Math.min(ms, performance.now() - t0);
  }
  return ms;
}

describe('repr/patch: rows of a 10^7-row column', () => {
  itWithin(
    'a whole-column set of 1,000 rows, dense and sparse',
    (within) => {
      const old = column();
      const root = rootOf(old);
      revisionOf(root); // a holder's revision is hashed already
      const fig: Record<string, number> = {};
      for (const [name, rows] of [
        ['dense', dense],
        ['sparse', sparse],
      ] as const) {
        const next = () => {
          const c = old.slice();
          for (const r of rows) c[r] = -r;
          return c;
        };
        const r = within(10_000, () =>
          applyPatch(root, { ops: [{ op: 'set', at: ['a'], key: 'pos', value: next() }] }),
        );
        expect(r.ok && r.changed).toBe(true);
        fig[`copy ${name}`] = best(3, () => undefined, next);
        fig[`set ${name}`] = best(3, next, (c) =>
          applyPatch(root, { ops: [{ op: 'set', at: ['a'], key: 'pos', value: c }] }),
        );
      }
      fig.hash = best(3, column, (c) => hashColumn(c));
      fig.compare = best(
        3,
        () => [column(), column()],
        ([a, b]) => columnsEqual(a, b),
      );
      console.info(
        `10^7 float32, 1,000 rows: ${Object.entries(fig)
          .map(([k, v]) => `${k} ${v.toFixed(1)} ms`)
          .join('; ')}`,
      );
    },
    120_000,
  );
});
