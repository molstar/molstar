/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Columns of 64-bit ids (_spec/README.md "Values", Typed columns): `uint64`, its items read in an id's one form, no
// other column's hash moved by it; as a declared column, a table's key and rows a patch sets. Every codec runs one in
// the conformance suite (`codec/conformance.ts`).

import { describe, expect, it } from 'vitest';
import { applyPatch, diff } from '../../patch.js';
import { checkLanguage, type Language, normalize, validate } from '../../schema/index.js';
import {
  categoryColumn,
  columnItem,
  columnMisfit,
  columnsEqual,
  columnType,
  columnValues,
  hashColumn,
  integerId,
  isColumn,
  matchesForm,
  type Node,
  toColumn,
} from '../index.js';
import { MsgPackCodec } from '../../codecs/msgpack/index.js';

const A = 720575940623626001n;

const Ids: Language = {
  id: 'ids',
  version: 1,
  root: 'doc',
  kinds: {
    doc: {
      doc: 'A table of ids.',
      parents: [],
      params: {
        ids: { type: 'column', of: 'uint64', doc: 'Ids.' },
        rows: {
          type: 'table',
          key: 'id',
          columns: { id: { type: 'column', of: 'uint64', required: true, doc: 'The id.' } },
          doc: 'Rows.',
        },
      },
    },
  },
} as unknown as Language;

describe('a uint64 column', () => {
  it('is a column of ids, each read in its one form; signed 64-bit is none', () => {
    const c = BigUint64Array.of(5n, A, 2n ** 53n);
    expect(columnType(c)).toBe('uint64');
    expect(columnValues(c)).toEqual([5, A, 2n ** 53n]);
    expect([0, 1].map((i) => columnItem(c, i))).toEqual([5, A]);
    expect(columnItem(categoryColumn(['a', null]), 1)).toBeNull();
    expect(isColumn(new BigInt64Array(1))).toBe(false);
  });

  it('takes ids only: no fraction, no sign, no rounded number, nothing missing', () => {
    expect(toColumn('uint64', [5, 6n, A])).toEqual(BigUint64Array.of(5n, 6n, A));
    for (const bad of [1.5, -1, -1n, 2 ** 53, 2n ** 64n, null, '5', Number.NaN]) {
      expect(toColumn('uint64', [5, bad])).toBeUndefined();
      expect(columnMisfit('uint64', [5, bad])).toBe(1);
    }
  });

  it('equal and hashed by its bytes, apart from the same bytes in another type', () => {
    expect(columnsEqual(BigUint64Array.of(A), BigUint64Array.of(A))).toBe(true);
    expect(columnsEqual(BigUint64Array.of(A), BigUint64Array.of(A + 1n))).toBe(false);
    const bytes = BigUint64Array.of(A);
    expect(hashColumn(bytes)).not.toBe(hashColumn(new Float64Array(bytes.buffer.slice(0))));
  });

  it('declared: a plain list is made one; a misfit and a missing value are refused', () => {
    const doc = (ids: unknown) => ({ kind: 'doc', params: { ids } }) as unknown as Node;
    expect(checkLanguage(Ids)).toEqual([]);
    expect(normalize(Ids, doc([5, A])).params?.ids).toEqual(BigUint64Array.of(5n, A));
    expect(validate(Ids, doc([5, null]))).not.toEqual([]);
    const missing = structuredClone(Ids) as unknown as { kinds: { doc: { params: { ids: { missing?: boolean } } } } };
    missing.kinds.doc.params.ids.missing = true;
    expect(checkLanguage(missing as unknown as Language).map((i) => i.code)).toEqual(['repr.schema.language.column']);
  });

  it('keys a table: an id given twice is said, two neighbours are not', () => {
    const doc = (id: bigint[]) =>
      ({ kind: 'doc', params: { rows: { id: BigUint64Array.from(id) } } }) as unknown as Node;
    expect(validate(Ids, doc([A, A + 1n]))).toEqual([]);
    expect(validate(Ids, doc([A, 5n, A]))).toHaveLength(1);
  });

  it('rows of one are set, found by the difference and undone', () => {
    const doc = (ids: BigUint64Array): Node => ({ kind: 'doc', params: { ids } });
    const a = doc(BigUint64Array.from({ length: 64 }, (_, i) => A + BigInt(i)));
    const next = (a.params!.ids as BigUint64Array).slice();
    next[3] = 9n;
    next[40] = 2n ** 64n - 1n;
    const b = doc(next);
    const r = applyPatch(a, { ops: diff(a, b).ops });
    expect(r.ok && r.root).toEqual(b);
    const op = { op: 'set-rows', at: [], key: 'ids', rows: { rows: Int32Array.of(3, 40) } } as const;
    // a plain list is read by the column declared there
    const set = applyPatch(a, { ops: [{ ...op, values: [9, 2n ** 64n - 1n] }] }, { language: Ids });
    expect(set.ok && set.root).toEqual(b);
    const range = applyPatch(a, {
      ops: [{ op: 'set-rows', at: [], key: 'ids', rows: { from: 0, count: 2 }, values: BigUint64Array.of(1n, 2n) }],
    });
    expect(range.ok && columnItem(range.root.params!.ids as BigUint64Array, 1)).toBe(2);
  });

  it('a list no schema types keeps each atom as given: an id is looked up in it by `integerId`', () => {
    const list = [A, 7n, 9];
    const at = (id: unknown) => list.findIndex((v) => integerId(v) === integerId(id));
    expect([at(7), at(7n), at(A), at(9n), at(8)]).toEqual([1, 1, 0, 2, -1]);
    // as it stands, 7 is not in it; the column the same list makes reads each in its one form
    expect(list.includes(7)).toBe(false);
    expect(columnValues(toColumn('uint64', list)!).includes(7)).toBe(true);
    // a child's selection compares atoms as written: a slot that holds ids is declared (`long`), and normalized
    const child = (id: unknown) => ({ kind: 'doc', params: { id } }) as unknown as Node;
    expect(matchesForm(child(7), child(7n))).toBe(false);
    expect(matchesForm(child(7), child(integerId(7n)))).toBe(true);
  });

  it('read from bytes at an odd offset', () => {
    const node: Node = { kind: 'doc', params: { ids: BigUint64Array.of(A, 1n) } };
    const bytes = MsgPackCodec.encode(node);
    for (let k = 0; k < 8; k++) {
      const at = new Uint8Array(bytes.length + k);
      at.set(bytes, k);
      expect(MsgPackCodec.decode(at.subarray(k)).node).toEqual(node);
    }
  });
});
