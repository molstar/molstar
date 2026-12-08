/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

import { isBounded, itWithin, ratioWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { CategoryColumn, categoryColumn, columnsEqual, hashColumn, type Node, revisionOf } from '../../tree/index.js';
import type { SetRowsOp } from '../patch.js';
import { applyPatch } from '../apply.js';

// The cost of writing a few rows of a large column (_spec/patches.md "Patches", set-rows): `applyPatch` of a `set-rows`
// of 1,000 rows, dense and sparse, into a 10^7-row float32 column, hashing and comparing included, the old root's
// revision hashed already (a holder's is). Its budget, the design's: no more than one copy, one hash and one compare of
// the column. The compare is paid only when the hashes agree (`changes()`), so the bound is a copy and a hash with a
// margin, measured in the same run, and the run counts the whole-column copies and hashes: one each. A category
// column (10^7 rows) the same, and ten writes of it in one patch within 1.5 times one write (its dictionary made
// canonical once, when sealed). Reported beside it, not asserted: the whole-column `set` of the same rows (the
// writer's copy outside the apply), measured before `set-rows` was: dense 36-44 ms, sparse 22-28 ms; copy 1.5 ms,
// hash 22 ms, compare 38 ms. The quick representatives are in rows.test.ts (10^4 rows, copies counted).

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

/**
 * Runs `f` counting the whole-column copies (a `slice()` of a Rows-long column, a category's codes included) and the
 * column hashes (a hash cached on a Rows-long column).
 */
function counted<T>(f: () => T): { result: T; copies: number; hashes: number } {
  let copies = 0;
  let hashes = 0;
  // patched by hand, not spied: a spy keeps its calls in maps of its own
  const f32 = Float32Array.prototype.slice;
  const i32 = Int32Array.prototype.slice;
  const set = WeakMap.prototype.set;
  const copying = <A extends Float32Array | Int32Array>(slice: (this: A, ...a: number[]) => A) =>
    function (this: A, ...a: number[]) {
      if (!a.length && this.length === Rows) copies++;
      return slice.apply(this, a);
    };
  // biome-ignore lint/nursery/noExtendNative: counts copies and hashes; restored in the finally below
  Float32Array.prototype.slice = copying(f32) as typeof f32;
  // biome-ignore lint/nursery/noExtendNative: counts copies and hashes; restored in the finally below
  Int32Array.prototype.slice = copying(i32) as typeof i32;
  // biome-ignore lint/nursery/noExtendNative: counts copies and hashes; restored in the finally below
  WeakMap.prototype.set = function (this: WeakMap<WeakKey, unknown>, k: WeakKey, v: unknown) {
    if (typeof v === 'string' && (k as { length?: number }).length === Rows) hashes++;
    return set.call(this, k, v);
  };
  try {
    return { result: f(), copies, hashes };
  } finally {
    // biome-ignore lint/nursery/noExtendNative: counts copies and hashes; restored in the finally below
    Float32Array.prototype.slice = f32;
    // biome-ignore lint/nursery/noExtendNative: counts copies and hashes; restored in the finally below
    Int32Array.prototype.slice = i32;
    // biome-ignore lint/nursery/noExtendNative: counts copies and hashes; restored in the finally below
    WeakMap.prototype.set = set;
  }
}

const report = (fig: Record<string, number>, what = 'float32') =>
  console.info(
    `10^7 ${what}, 1,000 rows: ${Object.entries(fig)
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
      // the compare is paid only when the hashes agree: a copy and a hash, with a margin
      const limit = (budget.copy + budget.hash) * 1.25 + 2;
      const fig: Record<string, number> = { ...budget };
      for (const [name, rows] of [
        ['dense', { from: dense[0], count: Written }],
        ['sparse', { rows: Int32Array.from(sparse) }],
      ] as const) {
        const values = () => Float32Array.from({ length: Written }, (_, i) => -i);
        const patch = () => ({ ops: [{ op: 'set-rows' as const, at: ['a'], key: 'pos', rows, values: values() }] });
        const { result: r, copies, hashes } = counted(() => within(10_000, () => applyPatch(root, patch())));
        expect(r.ok && r.changed).toBe(true);
        expect(r.ok && r.changes.params[0].rows?.[0].rows).toEqual(rows);
        expect([copies, hashes], `${name}: whole-column copies and hashes`).toEqual([1, 1]);
        expect(old[dense[0]]).toBe(dense[0] * 0.5);
        fig[`set-rows ${name}`] = best(5, patch, (p) => applyPatch(root, p));
        if (isBounded(within)) expect(fig[`set-rows ${name}`], `${name}: over a copy and a hash`).toBeLessThan(limit);
      }
      report(fig);
    },
    120_000,
  );

  itWithin(
    'a set-rows of a category column: one copy, one hash, its dictionary made canonical once a patch',
    (within) => {
      const names = Array.from({ length: 20 }, (_, i) => `n${i}`);
      const root: Node = {
        kind: 'doc',
        params: { n: categoryColumn(Array.from({ length: Rows }, (_, i) => names[i % 20])) },
      };
      revisionOf(root);
      const write = (k: number): SetRowsOp => ({
        op: 'set-rows',
        at: [],
        key: 'n',
        rows: { from: k * Written, count: Written },
        values: categoryColumn(Array.from({ length: Written }, (_, i) => `w${(i + k) % 7}`)),
      });
      const { result: r, copies, hashes } = counted(() => applyPatch(root, { ops: [write(0)] }));
      expect(r.ok && r.changed).toBe(true);
      expect([copies, hashes]).toEqual([1, 1]);
      expect(r.ok && (r.root.params!.n as CategoryColumn).dict.length).toBe(27);
      const ten = Array.from({ length: 10 }, (_, k) => write(k));
      expect(counted(() => applyPatch(root, { ops: ten })).copies).toBe(1);
      ratioWithin(
        within,
        1.5,
        () => applyPatch(root, { ops: [write(0)] }),
        () => applyPatch(root, { ops: ten }),
        3,
      );
      const fig = {
        'one write': best(
          3,
          () => undefined,
          () => applyPatch(root, { ops: [write(0)] }),
        ),
        'ten writes': best(
          3,
          () => undefined,
          () => applyPatch(root, { ops: ten }),
        ),
      };
      report(fig, 'category');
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
