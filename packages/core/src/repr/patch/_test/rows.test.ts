/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { applyPatch, type SetRowsOp } from '../../patch.js';
import { type Node, revisionOf } from '../../tree/index.js';
import { checkPatches, PatchCases } from '../conformance.js';

// `set-rows` (_spec/README.md "Patches", set-rows): its conformance cases, the caller's column untouched, the inverse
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
    expect(r.ok && r.changes.params).toEqual([{ at: ['a'], keys: ['c'], where: 'params' }]);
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
});
