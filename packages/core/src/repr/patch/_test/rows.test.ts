/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { applyPatch, type Op, type SetRowsOp } from '../../patch.js';
import { CategoryColumn, categoryColumn, type Node, revisionOf } from '../../tree/index.js';
import { checkPatches, PatchCases } from '../conformance.js';

// `set-rows` (_spec/patches.md "Patches", set-rows): its conformance cases, the caller's column untouched, the inverse
// at the same rows, the canonical NaN, and the issue paths of its refusals.

const tree = (c: Float32Array): Node => ({ kind: 'doc', children: [{ kind: 'box', id: 'a', params: { c } }] });
const op = (rows: SetRowsOp['rows'], values: SetRowsOp['values']): SetRowsOp => ({
  op: 'set-rows',
  at: ['a'],
  key: 'c',
  rows,
  values,
});
const column = (n: Node) => n.children![0].params!.c as Float32Array;

describe('repr/patch: set-rows', () => {
  it('holds its conformance cases, each element type dense and sparse, with their inverses', () => {
    const cases = PatchCases.filter((c) => c.name.startsWith('set-rows:'));
    expect(cases.length).toBeGreaterThan(40);
    expect(checkPatches(applyPatch, cases)).toEqual([]);
  });

  it("never writes the caller's column, and its inverse is a set-rows of the old values", () => {
    const c = Float32Array.of(1, 2, 3, 4);
    const root = tree(c);
    const r = applyPatch(root, { ops: [op({ rows: Int32Array.of(1, 3) }, Float32Array.of(20, 40))] });
    expect(Array.from(c)).toEqual([1, 2, 3, 4]);
    expect(r.ok && Array.from(column(r.root))).toEqual([1, 20, 3, 40]);
    const inverse = r.ok ? r.inverse!.ops : [];
    expect(inverse).toEqual([op({ rows: Int32Array.of(1, 3) }, Float32Array.of(2, 4))]);
    expect(r.ok && r.changes.params).toEqual([
      { at: ['a'], keys: ['c'], where: 'params', rows: [{ key: 'c', rows: { rows: Int32Array.of(1, 3) } }] },
    ]);
  });

  it('writes the canonical NaN, whatever the payload', () => {
    const odd = new Float32Array(new Uint32Array([0xffc00001]).buffer);
    const r = applyPatch(tree(new Float32Array(2)), { ops: [op({ from: 0, count: 1 }, odd)] });
    const written = r.ok ? new Uint32Array(column(r.root).buffer)[0] : 0;
    expect(written).toBe(new Uint32Array(Float32Array.of(Number.NaN).buffer)[0]);
    expect(r.ok && r.revision).toBe(revisionOf(tree(Float32Array.of(Number.NaN, 0))));
  });

  it("says a refusal at the op's place in the patch tree", () => {
    const root = tree(new Float32Array(3));
    const at = (o: SetRowsOp) => {
      const r = applyPatch(root, { ops: [{ op: 'set', at: ['a'], key: 'k', value: 1 }, o] });
      return r.ok ? undefined : [r.issues[0].code, r.issues[0].path];
    };
    expect(at(op({ from: 2, count: 2 }, new Float32Array(2)))).toEqual([
      'repr.patch.rows',
      ['children', 1, 'params', 'from'],
    ]);
    expect(at(op({ rows: Int32Array.of(2, 0) }, new Float32Array(2)))).toEqual([
      'repr.patch.rows',
      ['children', 1, 'params', 'rows'],
    ]);
    expect(at(op({ from: 0, count: 1 }, new Float64Array(1)))).toEqual([
      'repr.patch.rows',
      ['children', 1, 'params', 'values'],
    ]);
    expect(at({ ...op({ from: 0, count: 1 }, new Float32Array(1)), key: 'none' })).toEqual([
      'repr.patch.rows',
      ['children', 1, 'params', 'key'],
    ]);
    expect(at({ ...op({ from: 0, count: 1 }, new Float32Array(1)), path: ['x'] })).toEqual([
      'repr.patch.rows',
      ['children', 1, 'params', 'path'],
    ]);
  });

  it('copies once a patch, and never writes a column once an op has hashed or compared it', () => {
    const fresh = (...v: number[]) => revisionOf(tree(Float32Array.from(v)));
    // a set of the same key compares the copy whole: a later write copies again
    const viaSet = applyPatch(tree(Float32Array.of(1, 2, 3)), {
      ops: [
        op({ from: 0, count: 1 }, Float32Array.of(9)),
        { op: 'set', at: ['a'], key: 'c', value: Float32Array.of(9, 2, 3) },
        op({ from: 1, count: 1 }, Float32Array.of(8)),
      ],
    });
    expect(viaSet.ok && viaSet.revision).toBe(fresh(9, 8, 3));
    expect(viaSet.ok && revisionOf(structuredClone(viaSet.root))).toBe(fresh(9, 8, 3));
    // a replace above it hashes the node it replaces, the copy in it
    const same: Node = { kind: 'box', id: 'a', params: { c: Float32Array.of(9, 2, 3) } };
    const viaReplace = applyPatch(tree(Float32Array.of(1, 2, 3)), {
      ops: [
        op({ from: 0, count: 1 }, Float32Array.of(9)),
        { op: 'replace', at: ['a'], node: same },
        op({ from: 2, count: 1 }, Float32Array.of(7)),
      ],
    });
    expect(viaReplace.ok && viaReplace.revision).toBe(fresh(9, 2, 7));
    expect(Array.from(same.params!.c as Float32Array)).toEqual([9, 2, 3]);
    // the inverses give the roots back
    for (const r of [viaSet, viaReplace]) {
      const back = r.ok ? applyPatch(r.root, r.inverse!) : undefined;
      expect(back?.ok && back.revision).toBe(fresh(1, 2, 3));
    }
  });

  it('is a no-op by the written rows alone: no copy, no inverse', () => {
    const root = tree(Float32Array.of(1, Number.NaN, 3));
    const r = applyPatch(root, { ops: [op({ rows: Int32Array.of(1, 2) }, Float32Array.of(Number.NaN, 3))] });
    expect(r.ok && [r.changed, r.root === root, r.inverse]).toEqual([false, true, undefined]);
    const other = applyPatch(root, {
      ops: [op({ from: 0, count: 1 }, Float32Array.of(1)), { op: 'set', at: ['a'], key: 'k', value: 1 }],
    });
    expect(other.ok && other.inverse!.ops.map((o) => o.op)).toEqual(['unset']);
    expect(other.ok && column(other.root)).toBe(column(root));
    // -0 is not 0
    const zero = applyPatch(tree(Float32Array.of(0)), { ops: [op({ from: 0, count: 1 }, Float32Array.of(-0))] });
    expect(zero.ok && zero.changed).toBe(true);
  });

  it('writes 1,000 rows of a 10^4-row column, dense and sparse (the heavy test at a quick size)', () => {
    const n = 10_000;
    const c = Float32Array.from({ length: n }, (_, i) => i);
    const root = tree(c);
    const sets: SetRowsOp['rows'][] = [
      { from: 4_000, count: 1_000 },
      { rows: Int32Array.from({ length: 1_000 }, (_, i) => i * 10) },
    ];
    for (const rows of sets) {
      const at = 'rows' in rows ? Array.from(rows.rows) : Array.from({ length: 1_000 }, (_, i) => 4_000 + i);
      const values = Float32Array.from(at, (r) => -r);
      const r = applyPatch(root, { ops: [op(rows, values)] });
      const expected = c.slice();
      for (const x of at) expected[x] = -x;
      expect(r.ok && r.revision).toBe(revisionOf(tree(expected)));
      expect(r.ok && r.changes.params[0].rows).toEqual([{ key: 'c', rows }]);
      const back = r.ok ? applyPatch(r.root, r.inverse!) : undefined;
      expect(back?.ok && back.revision).toBe(revisionOf(root));
    }
  });

  it('refuses category values with a code out of their dictionary', () => {
    const root: Node = { kind: 'doc', params: { n: categoryColumn(['a', 'b', 'c']) } };
    for (const codes of [Int32Array.of(5), Int32Array.of(-2), Int32Array.of(1)]) {
      const r = applyPatch(root, {
        ops: [
          { op: 'set-rows', at: [], key: 'n', rows: { from: 1, count: 1 }, values: new CategoryColumn(['z'], codes) },
        ],
      });
      expect(r.ok ? [] : r.issues.map((i) => [i.code, i.path])).toEqual([
        ['repr.patch.rows', ['children', 0, 'params', 'values']],
      ]);
    }
  });

  it('copies a column once a patch: two writes, a set of another key or a move between them', () => {
    const n = 50;
    /** Whole-column copies of an n-row int32 column while `f` runs. */
    const copies = (f: () => void) => {
      let k = 0;
      const slice = Int32Array.prototype.slice;
      const spy = vi.spyOn(Int32Array.prototype, 'slice').mockImplementation(function (this: Int32Array, ...a) {
        if (!a.length && this.length === n) k++;
        return slice.apply(this, a);
      });
      try {
        f();
      } finally {
        spy.mockRestore();
      }
      return k;
    };
    const w = (at: string[], from: number): SetRowsOp => ({
      op: 'set-rows',
      at,
      key: 'c',
      rows: { from, count: 1 },
      values: Int32Array.of(-1),
    });
    const root = (): Node => ({
      kind: 'doc',
      children: [
        { kind: 'box', id: 'a', params: { c: new Int32Array(n) } },
        { kind: 'box', id: 'b' },
      ],
    });
    const run = (ops: Op[]) => {
      const r = applyPatch(root(), { ops });
      expect(r.ok && r.changed).toBe(true);
    };
    expect(copies(() => run([w(['a'], 0), w(['a'], 1)]))).toBe(1);
    expect(copies(() => run([w(['a'], 0), { op: 'set', at: ['a'], key: 'k', value: 1 }, w(['a'], 1)]))).toBe(1);
    expect(
      copies(() =>
        run([w(['a'], 0), { op: 'move', at: ['a'], parent: ['b'], place: { last: true } }, w(['b', 'a'], 1)]),
      ),
    ).toBe(1);
    // a set of the key reads it whole: the next write copies again
    expect(
      copies(() => run([w(['a'], 0), { op: 'set', at: ['a'], key: 'c', value: new Int32Array(n) }, w(['a'], 1)])),
    ).toBe(2);
  });

  it('makes a category copy canonical once a patch, however many writes it takes', () => {
    // a canonical pass starts its remap of the dictionary (`fill(-1)`): counted while the patch applies
    let passes = 0;
    const fill = Int32Array.prototype.fill;
    const spy = vi.spyOn(Int32Array.prototype, 'fill').mockImplementation(function (this: Int32Array, ...a) {
      if (a[0] === -1) passes++;
      return fill.apply(this, a);
    });
    const root: Node = { kind: 'doc', params: { n: categoryColumn(['a', 'b', 'c', 'a']) } };
    const w = (from: number, v: string): SetRowsOp => ({
      op: 'set-rows',
      at: [],
      key: 'n',
      rows: { from, count: 1 },
      values: categoryColumn([v]),
    });
    let r: ReturnType<typeof applyPatch>;
    try {
      r = applyPatch(root, { ops: [w(0, 'x'), w(1, 'y'), w(2, 'x'), w(3, 'z')] });
    } finally {
      spy.mockRestore();
    }
    expect(passes).toBe(1);
    const n = r.ok ? (r.root.params!.n as CategoryColumn) : undefined;
    expect([n?.dict, Array.from(n?.codes ?? [])]).toEqual([
      ['x', 'y', 'z'],
      [0, 1, 0, 2],
    ]);
    expect(r.ok && r.revision).toBe(revisionOf({ kind: 'doc', params: { n: categoryColumn(['x', 'y', 'x', 'z']) } }));
    const back = r.ok ? applyPatch(r.root, r.inverse!) : undefined;
    expect(back?.ok && back.revision).toBe(revisionOf(root));
  });
});
