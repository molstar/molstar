/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { columnsEqual, hashColumn, type Node, revisionOf } from '../../tree/index.js';
import { applyPatch } from '../apply.js';

// The cost of writing a few rows of a large column (_spec/README.md "Patches", set-rows): `applyPatch` of a `set-rows`
// of 1,000 rows, dense and sparse, into a 10^7-row float32 column, hashing and comparing included, the old root's
// revision hashed already (a holder's is). Its budget: no more than one copy, one hash and one compare of the column,
// measured in the same run. Reported beside it, not asserted: the whole-column `set` of the same rows (the writer's copy
// outside the apply), measured before `set-rows` was: dense 36-44 ms, sparse 22-28 ms; copy 1.5 ms, hash 22 ms,
// compare 38 ms. The quick representative is in rows.test.ts (10^4 rows).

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

const report = (fig: Record<string, number>) =>
  console.info(
    `10^7 float32, 1,000 rows: ${Object.entries(fig)
      .map(([k, v]) => `${k} ${v.toFixed(1)} ms`)
      .join('; ')}`,
  );

describe('repr/patch: rows of a 10^7-row column', () => {
  itWithin(
    'a set-rows of 1,000 rows, dense and sparse: at most a copy, a hash and a compare of the column',
    (within) => {
      const old = column();
      const root = rootOf(old);
      revisionOf(root); // a holder's revision is hashed already
      const budget = {
        copy: best(
          3,
          () => undefined,
          () => old.slice(),
        ),
        hash: 0,
        compare: 0,
      };
      budget.hash = best(3, column, (c) => hashColumn(c));
      budget.compare = best(
        3,
        () => [column(), column()],
        ([a, b]) => columnsEqual(a, b),
      );
      const limit = budget.copy + budget.hash + budget.compare;
      const fig: Record<string, number> = { ...budget };
      for (const [name, rows] of [
        ['dense', { from: dense[0], count: Written }],
        ['sparse', { rows: Int32Array.from(sparse) }],
      ] as const) {
        const values = () => Float32Array.from({ length: Written }, (_, i) => -i);
        const patch = () => ({ ops: [{ op: 'set-rows' as const, at: ['a'], key: 'pos', rows, values: values() }] });
        const r = within(10_000, () => applyPatch(root, patch()));
        expect(r.ok && r.changed).toBe(true);
        expect(r.ok && r.changes.params[0].rows?.[0].rows).toEqual(rows);
        expect(old[dense[0]]).toBe(dense[0] * 0.5);
        fig[`set-rows ${name}`] = best(5, patch, (p) => applyPatch(root, p));
        if (isBounded(within))
          expect(fig[`set-rows ${name}`], `${name}: over a copy, a hash and a compare`).toBeLessThan(limit);
      }
      report(fig);
    },
    120_000,
  );

  itWithin(
    'a whole-column set of the same rows, reported beside it',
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
      report(fig);
    },
    120_000,
  );
});
