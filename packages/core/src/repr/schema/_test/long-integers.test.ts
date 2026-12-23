/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What each param type does with a long integer (_spec/schema.md "Schema", A long integer): validated and normalized, a
// case a row of the table, and never rounded where it is an id.

import { describe, expect, it } from 'vitest';
import { parseJson, printJson } from '../../codecs/json/index.js';
import { parseSexpr, printSexpr } from '../../codecs/sexpr/index.js';
import { applyPatch, patchFromNode, patchToNode } from '../../patch.js';
import { type Node, quantity, sym, type Value } from '../../tree/index.js';
import {
  defineLanguage,
  type Language,
  languageToMarkdown,
  normalize,
  normalizeValue,
  type ParamType,
  validate,
} from '../index.js';
import { unionMember, validateValue } from '../validate.js';

const Long = 720575940623626001n;
const Near = 720575940623626000;

const read = (type: ParamType, v: Value) => {
  const issues = validateValue(type, v);
  return issues.length ? issues[0] : { value: normalizeValue(type, v) };
};
const admits = (type: ParamType, v: Value, as: Value) => expect(read(type, v)).toEqual({ value: as });
const refuses = (type: ParamType, v: Value, issue: object = {}) => expect(read(type, v)).toMatchObject(issue);
const PastRange = {
  code: 'repr.schema.param.range',
  message: 'This integer is too large to be exact here (past 2^53 − 1)',
};
const type = { code: 'repr.schema.param.type' };

describe('repr/schema: a long integer by the type of its slot', () => {
  it('number: the nearest number, its range read', () => {
    admits({ type: 'number' }, Long, Near);
    admits({ type: 'number', unit: 'nm' }, Long, Near);
    admits({ type: 'number' }, 5n, 5);
    refuses({ type: 'number', max: 10 }, Long, { code: 'repr.schema.param.range' });
  });

  it('integer: refused, never rounded', () => {
    refuses({ type: 'integer' }, Long, PastRange);
    refuses({ type: 'integer' }, -Long, PastRange);
    refuses({ type: 'integer' }, 5n, type);
    admits({ type: 'integer' }, 2 ** 53 - 1, 2 ** 53 - 1);
  });

  it('a long integer: an id in its one form, its range the type’s and an id’s', () => {
    const id: ParamType = { type: 'integer', long: true };
    admits(id, Long, Long);
    admits(id, 5n, 5);
    admits(id, 5, 5);
    admits(id, 2n ** 64n - 1n, 2n ** 64n - 1n);
    for (const v of [2n ** 64n, -1n, -1, 2 ** 60]) refuses(id, v, { code: 'repr.schema.param.range' });
    refuses(id, 1.5, type);
    refuses({ ...id, max: 10 }, Long, { code: 'repr.schema.param.range' });
    refuses({ ...id, min: 10 }, 5n, { code: 'repr.schema.param.range' });
  });

  it('any: as it is', () => {
    admits({ type: 'any' }, Long, Long);
    admits({ type: 'any' }, 5n, 5n);
  });

  it('string and symbol: refused, with what to write', () => {
    for (const t of ['string', 'symbol'] as const)
      refuses({ type: t }, Long, { ...type, hint: 'quote it to write it as text' });
  });

  it('boolean, bytes, ref, node, record, map and list: refused; a list and a map ask their item type', () => {
    const others: ParamType[] = [
      { type: 'boolean' },
      { type: 'bytes' },
      { type: 'ref' },
      { type: 'ref', in: 'x' },
      { type: 'node', language: 'x' },
      { type: 'record', fields: {} },
      { type: 'map', of: { type: 'any' } },
      { type: 'list', of: { type: 'any' } },
      { type: 'quantity' },
    ];
    for (const t of others) refuses(t, Long, type);
    admits({ type: 'list', of: { type: 'number' } }, [1, Long], [1, Near]);
    admits({ type: 'list', of: { type: 'integer', long: true } }, [1n, Long], [1, Long]);
    refuses({ type: 'list', of: { type: 'integer' } }, [1, Long], { ...PastRange, path: [1] });
    admits({ type: 'map', of: { type: 'number' } }, { a: Long }, { a: Near });
    admits({ type: 'record', fields: { a: { type: 'number', doc: '' } } }, { a: Long }, { a: Near });
  });

  it('union: the member that admits it, one that keeps it before one that rounds it', () => {
    const [number, integer, long, string] = [
      { type: 'number' },
      { type: 'integer' },
      { type: 'integer', long: true },
      { type: 'string' },
    ] as const satisfies ParamType[];
    admits({ type: 'union', of: [string, number] }, Long, Near);
    admits({ type: 'union', of: [integer, number] }, Long, Near);
    admits({ type: 'union', of: [number, long] }, Long, Long);
    admits({ type: 'union', of: [number, { type: 'any' }] }, Long, Long);
    refuses({ type: 'union', of: [string, integer] }, Long, type);
  });

  it('union: as exact at any depth, in a column, a list, a map, a record, a table and a union', () => {
    const number: ParamType = { type: 'number' };
    const long: ParamType = { type: 'integer', long: true };
    const list = (of: ParamType): ParamType => ({ type: 'list', of });
    const either = (...of: ParamType[]): ParamType => ({ type: 'union', of });
    const float: ParamType = { type: 'column', of: 'float64' };
    const ids: ParamType = { type: 'column', of: 'uint64' };
    admits(either(float, ids), [Long, 5], BigUint64Array.of(Long, 5n));
    admits(either(float, ids), BigUint64Array.of(Long), BigUint64Array.of(Long));
    admits(either(float, list({ type: 'any' })), [Long, 5], [Long, 5]);
    admits(either(list(number), list(long)), [5, Long], [5, Long]);
    admits(either(list(list(number)), list(list(long))), [[5], [Long]], [[5], [Long]]);
    admits(either(list(either(number)), list(either(number, long))), [Long], [Long]);
    admits(either({ type: 'map', of: number }, { type: 'map', of: long }), { a: Long }, { a: Long });
    const record = (t: ParamType): ParamType => ({ type: 'record', fields: { a: { ...t, doc: '' } } });
    admits(either(record(number), record(long)), { a: Long }, { a: Long });
    const table = (t: ParamType) => ({ type: 'table', columns: { a: { ...t, doc: '' } } }) as ParamType;
    admits(either(table(float), table(ids)), { a: [Long], b: [Long] }, { a: BigUint64Array.of(Long), b: [Long] });
    // nothing past the exact range: the first that fits, as ever
    admits(either(float, ids), [1, 5], Float64Array.of(1, 5));
    admits(either(list(number), list(long)), [1, 5n], [1, 5]);
    // no member keeps it: the first that takes it
    admits(either(list(long), float), [Long, 1.5], Float64Array.of(Near, 1.5));
  });

  it('union: the member that rounds the fewest, the first on a tie', () => {
    const [number, long] = [{ type: 'number' }, { type: 'integer', long: true }] as const;
    const record = (a: ParamType, b: ParamType): ParamType => ({
      type: 'record',
      fields: { a: { ...a, doc: '' }, b: { ...b, doc: '' } },
    });
    const either = (...of: ParamType[]): ParamType => ({ type: 'union', of });
    const both = { a: Long, b: Long };
    admits(either(record(number, number), record(number, long)), both, { a: Near, b: Long });
    admits(either(record(number, long), record(long, number)), both, { a: Near, b: Long });
    const nested = either({ type: 'list', of: number }, { type: 'list', of: either(number, long) });
    admits(nested, [Long], [Long]);
  });

  /** A type that counts its reads and gives up past a bound: work, with no clock. */
  const counted = (t: ParamType, reads: { n: number }): ParamType =>
    Object.defineProperty({ ...t }, 'type', {
      enumerable: true,
      get: () => {
        if (++reads.n > 1000) throw new Error('read over 1000 times');
        return t.type;
      },
    });

  it('union: nested 30 deep, read a bounded number of times', () => {
    const long: ParamType = { type: 'integer', long: true };
    const deep = (n: number, up: (t: ParamType) => ParamType, leaf: (reads: { n: number }) => ParamType) => {
      const reads = { n: 0 };
      let t = leaf(reads);
      for (let i = 0; i < n; i++) t = up(t);
      return { t, reads };
    };
    const list = (of: ParamType): ParamType => ({ type: 'list', of });
    const lists = (x: Value) => {
      let v = x;
      for (let i = 0; i < 30; i++) v = [v];
      return v;
    };
    const cases: [ParamType, { n: number }, Value, Value][] = [];
    // one member a level; two, both rounding; the first rounding beside what the second keeps
    for (const members of [1, 2]) {
      const { t, reads } = deep(
        30,
        (x) => ({ type: 'union', of: Array.from({ length: members }, () => list(x)) }),
        (r) => ({ type: 'union', of: [counted({ type: 'number' }, r)] }),
      );
      cases.push([t, reads, lists(Long), lists(Near)]);
    }
    const record = (a: ParamType, b: ParamType): ParamType => ({
      type: 'record',
      fields: { a: { ...a, doc: '' }, b: { ...b, doc: '' } },
    });
    // `a` one type object in both members, as a language writes it
    const { t, reads } = deep(
      30,
      (x) => {
        const [number, id] = [record(x, { type: 'number' }), record(x, long)] as { fields: Record<string, unknown> }[];
        id.fields.a = number.fields.a;
        return { type: 'union', of: [number, id] as unknown as ParamType[] };
      },
      (r) => ({ type: 'union', of: [counted({ type: 'number' }, r), long] }),
    );
    let v: Value = Long;
    for (let i = 0; i < 30; i++) v = { a: v, b: Long };
    cases.push([t, reads, v, v]);
    for (const [type, r, value, as] of cases) {
      admits(type, value, as);
      expect(r.n).toBeGreaterThan(0);
    }
  });

  it('union: a list or record with no long integer is walked once', () => {
    const number: ParamType = { type: 'number' };
    const long: ParamType = { type: 'integer', long: true };
    let reads = 0;
    const item = { enumerable: true, get: () => (reads++, 5) };
    const list = Object.defineProperty([1, 0, 3], 1, item) as unknown as Value;
    const of = (a: ParamType, b: ParamType): ParamType[] => [
      { type: 'list', of: a },
      { type: 'list', of: b },
    ];
    expect(unionMember(of(number, long), list)).toEqual({ type: 'list', of: number });
    expect(reads).toBe(1);
    unionMember(
      [
        { type: 'column', of: 'float64' },
        { type: 'column', of: 'uint64' },
      ],
      list,
    );
    expect(reads).toBe(2);
  });

  it('union: a column of ids comes back from JSON and an S-expression as itself', () => {
    const type: ParamType = {
      type: 'union',
      of: [
        { type: 'column', of: 'float64' },
        { type: 'column', of: 'uint64' },
      ],
    };
    const U = defineLanguage({
      id: 'u',
      version: '1',
      root: 'doc',
      doc: '',
      kinds: { doc: { doc: '', parents: [], params: { ids: { ...type, doc: '' } } } },
    });
    const node: Node = { kind: 'doc', params: { ids: BigUint64Array.of(Long, 5n) } };
    for (const read of [
      parseJson(printJson(node, { language: U })),
      parseSexpr(printSexpr(node, { language: U })),
      parseJson(printJson(node)),
      parseSexpr(printSexpr(node)),
    ]) {
      expect(read.issues).toEqual([]);
      expect(validate(U, read.node!)).toEqual([]);
      expect(normalize(U, read.node!)).toEqual(node);
    }
  });

  it('column: a float column the nearest number, any other refused', () => {
    admits({ type: 'column', of: 'float64' }, [1, Long, null], Float64Array.of(1, Near, Number.NaN));
    admits({ type: 'column', of: 'float32' }, [Long], Float32Array.of(Near));
    for (const of of ['int32', 'uint32', 'uint8', 'category'] as const)
      refuses({ type: 'column', of }, [Long], { code: 'repr.schema.column.type', path: [0] });
  });

  it('table: an undeclared column keeps it; a key is compared in one form', () => {
    const table: ParamType = {
      type: 'table',
      key: 'id',
      columns: { id: { type: 'list', of: { type: 'any' }, doc: '' } },
    };
    admits(table, { id: ['a', 'b'], other: [Long, 5] }, { id: ['a', 'b'], other: [Long, 5] });
    admits(table, { id: [Long, Long + 1n] }, { id: [Long, Long + 1n] });
    refuses(table, { id: [5, 5n] }, { code: 'repr.schema.table.key' });
    refuses(table, { id: [Long, Long] }, { code: 'repr.schema.table.key' });
  });

  const L: Language = defineLanguage({
    id: 'l',
    version: '1',
    root: 'doc',
    doc: '',
    kinds: {
      doc: {
        doc: '',
        parents: [],
        params: {
          id: { type: 'integer', long: true, default: Long, doc: 'An id.' },
          score: { type: 'number', doc: '' },
          of: { type: 'any', doc: '' },
          b: { type: 'column', of: 'float64', doc: '' },
        },
      },
    },
  });

  it('is said so in the docs, its default whole', () => {
    expect(languageToMarkdown(L)).toMatch(/`id` \| long integer \| `"720575940623626001"`/);
  });

  it('a normalized tree is the same object again', () => {
    const node: Node = { kind: 'doc', params: { id: Long, score: Long, of: [Long, sym('a'), quantity(1, 'nm')] } };
    expect(validate(L, node)).toEqual([]);
    const once = normalize(L, node);
    expect(once.params).toEqual({ ...node.params, score: Near });
    expect(normalize(L, once)).toBe(once);
  });

  it('a patch’s rows may hold one', () => {
    const root: Node = { kind: 'doc', params: { b: Float64Array.of(0, 0) } };
    const op = { op: 'set-rows', at: [], key: 'b', rows: { from: 1, count: 1 }, values: [Long] } as const;
    const { patch, issues } = patchFromNode(patchToNode({ ops: [op] }));
    expect(issues).toEqual([]);
    const r = applyPatch(root, patch!, { language: L });
    expect(r.ok && r.root.params!.b).toEqual(Float64Array.of(0, Near));
  });
});
