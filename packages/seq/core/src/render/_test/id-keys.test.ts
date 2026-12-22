/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A row's key beside a long id (_spec/data.md "Data", Long integers): the row written 7 is found by 7 through every way
// a row gets its key (inline ranges and pairs, records, tables with a `uint64` column, a file of text, seq data) and
// every way a key is asked for (a filter, `except`, a query, an address read back, a story, a template, a structure's
// rows), and 7 and "7" written in one source stay two.

import { parseSexpr, printSexpr } from '@molstar/core/repr/codecs/sexpr';
import { categoryColumn, type Node, type Value } from '@molstar/core/repr/tree';
import { inlineSeq, SeqRuntime, seqToValue } from '@molstar/seq-core/data';
import { RecordsRuntime } from '@molstar/seq-core/data/records';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { addressFor, evaluateQuery } from '@molstar/seq-core/query';
import { resolveSpec } from '@molstar/seq-core/resolve';
import { stateOf, storeSteps, withSteps } from '@molstar/seq-core/story';
import { structureReads } from '@molstar/seq-core/structure/model';
import { annotationItems } from '@molstar/seq-core/structure/rows';
import { describe, expect, it } from 'vitest';
import type { RangesLay } from '../index.js';
import { prepare } from '../pairs-lay.js';
import { settle } from './helpers.js';
import { letters, pairRows } from './pairs-fixtures.js';

const A = 720575940623626001n;
const B = 720575940623626002n;
const Size = { width: 800, height: 240 };
const Starts = [0, 10, 20, 30];
const Ends = [5, 15, 25, 35];

type Id = string | number | bigint | null;

/** One way a list of ids gets into a layer: its data's params. */
type Way = (ids: readonly Id[]) => Record<string, unknown>;

const text = (ids: readonly Id[]) => ids.map((v) => (v === null ? null : String(v)));
const columns = (ids: readonly Id[]) => ({ start: Starts.slice(0, ids.length), end: Ends.slice(0, ids.length) });
const records = (ids: readonly Id[]) => ids.map((id, i) => ({ start: Starts[i], end: Ends[i], id }));
const json = (v: unknown) => JSON.stringify(v, (_, x) => (typeof x === 'bigint' ? `#${x}#` : x)).replace(/"#|#"/g, '');

/** Sources that hold an id as it was written. */
const Written: Record<string, Way> = {
  'records in the spec': (ids) => ({ format: 'json', value: records(ids) }),
  'a table in the spec': (ids) => ({ format: 'json', value: { ...columns(ids), id: [...ids] } }),
  'a JSON text': (ids) => ({ format: 'json', base: 0, ends: 'exclusive', value: json(records(ids)) }),
};

/** Sources that hold every id as text. */
const Textual: Record<string, Way> = {
  'a table with a text column': (ids) => ({
    format: 'json',
    value: { ...columns(ids), id: categoryColumn(text(ids)) },
  }),
  'a TSV file': (ids) => ({
    format: 'tsv',
    base: 0,
    ends: 'exclusive',
    value: ['start\tend\tid', ...ids.map((v, i) => `${Starts[i]}\t${Ends[i]}\t${v ?? ''}`)].join('\n'),
  }),
  'seq data': (ids) => ({
    format: 'seq',
    value: seqToValue(
      inlineSeq({ name: 's', length: 48 }, {
        ranges: {
          form: 'list',
          start: Int32Array.from(Starts.slice(0, ids.length)),
          end: Int32Array.from(Ends.slice(0, ids.length)),
          id: categoryColumn(text(ids)),
          row: Int32Array.from(ids, (_, i) => i),
        },
      } as never),
    ),
  }),
};

/** A layer of ranges over a source (or inline rows), with a query after its data. */
function sourced(source: Record<string, unknown> | undefined, query = '', rows?: Record<string, unknown>): Node {
  const b = createSeqSpec();
  const s = b.data.sequence('s', { alphabet: 'rna', letters: letters(48) });
  const r = b.data.ranges('r', {
    target: s,
    ...(source
      ? { source: b.data.source('f', (source.format === 'seq' ? source : { ...source, system: 's' }) as never) }
      : { rows }),
  } as never);
  b.views.view('v', (v) =>
    v
      .section('s', { of: s })
      .track('r')
      .layer('l', { type: 'ranges', data: `${r}${query}` }),
  );
  return b.build();
}

async function keysOf(spec: Node): Promise<(string | number)[]> {
  const f = await (await settle(spec, [RecordsRuntime, SeqRuntime])).frame({ size: Size, settled: true });
  expect(f.layout.issues.filter((i) => i.severity !== 'info')).toEqual([]);
  const lay = f.layout.sections[0].tracks.find((t) => t.layers.length)!.layers[0].lay as RangesLay;
  // in the order of the rows' starts
  return Array.from({ length: lay.items }, (_, i) => i)
    .sort((x, y) => lay.starts[x] - lay.starts[y])
    .map((i) => lay.keys[i]);
}

/** The rows each operand finds, by their place in the list. */
const Asked: readonly [string, number][] = [
  ['7', 2],
  ['7n', 2],
  [`${A}`, 0],
  [`${B}`, 1],
  [`"${B}"`, 1],
];

describe('a source that holds ids as they were written', () => {
  for (const [name, way] of Object.entries(Written)) {
    it(`${name}: the row written 7 has the key 7, a long id its digits`, async () => {
      expect(await keysOf(sourced(way([A, B, 7])))).toEqual([`${A}`, `${B}`, 7]);
      // the same row, whatever else its list holds
      expect(await keysOf(sourced(way([5, 6n, 7].map(Number))))).toEqual([5, 6, 7]);
      expect(await keysOf(sourced(way(['a', 'b', '7'])))).toEqual(['a', 'b', '7']);
    });

    it(`${name}: is found by the number, and left out by it`, async () => {
      const keys = [`${A}`, `${B}`, 7];
      for (const [q, k] of Asked) {
        expect(await keysOf(sourced(way([A, B, 7]), `/(item :id ${q})`)), q).toEqual([keys[k]]);
        expect(await keysOf(sourced(way([A, B, 7]), `/(except :of (item :id ${q}))`)), q).toEqual(
          keys.filter((_, i) => i !== k),
        );
      }
      expect(await keysOf(sourced(way([A, B, 7]), `/(item :id [${A} 7])`))).toEqual([`${A}`, 7]);
    });

    it(`${name}: 7 and "7" are two elements, each found by its own form`, async () => {
      const both = way([A, 7, '7']);
      expect(await keysOf(sourced(both))).toEqual([`${A}`, 7, '7']);
      expect(await keysOf(sourced(both, '/(item :id 7)'))).toEqual([7]);
      expect(await keysOf(sourced(both, '/(item :id "7")'))).toEqual(['7']);
    });
  }

  it('a `uint64` column: as a list of ids', async () => {
    const source = { format: 'json', value: { ...columns([A, B, 7]), id: BigUint64Array.of(A, B, 7n) } };
    expect(await keysOf(sourced(source))).toEqual([`${A}`, `${B}`, 7]);
    for (const [q, k] of Asked)
      expect(await keysOf(sourced(source, `/(item :id ${q})`)), q).toEqual([[`${A}`, `${B}`, 7][k]]);
  });

  it('a typed column of numbers too, in the file’s order or another', async () => {
    const source = { format: 'json', value: { start: [20, 10, 0], end: [25, 15, 5], id: Int32Array.of(7, 8, 9) } };
    expect(await keysOf(sourced(source, '/(item :id 7)'))).toEqual([7]);
    expect(await keysOf(sourced(source))).toEqual([9, 8, 7]);
  });

  it('a row with no id is no row whose id is its number', async () => {
    for (const way of [...Object.values(Written), ...Object.values(Textual)]) {
      const keys = await keysOf(sourced(way([1, null, A])));
      expect(new Set(keys).size).toBe(3);
      expect(await keysOf(sourced(way([1, null, A]), '/(item :id 1)'))).toEqual([keys[0]]);
      expect(await keysOf(sourced(way([1, null, A]), `/(item :id "${keys[1]}")`))).toEqual([keys[1]]);
    }
  });
});

describe('a source that holds ids as text', () => {
  for (const [name, way] of Object.entries(Textual))
    it(`${name}: an integer finds the id of its digits`, async () => {
      const keys = [`${A}`, `${B}`, '7'];
      expect(await keysOf(sourced(way([A, B, 7])))).toEqual(keys);
      for (const [q, k] of [...Asked, ['"7"', 2] as const]) {
        expect(await keysOf(sourced(way([A, B, 7]), `/(item :id ${q})`)), q).toEqual([keys[k]]);
        expect(await keysOf(sourced(way([A, B, 7]), `/(except :of (item :id ${q}))`)), q).toEqual(
          keys.filter((_, i) => i !== k),
        );
      }
      expect(await keysOf(sourced(way([5, 6, 7]), '/(item :id 7)'))).toEqual(['7']);
      expect(await keysOf(sourced(way([5, 6, 7]), '/(item :id 7.5)'))).toEqual([]);
    });
});

describe('inline ids, which the language takes as text', () => {
  const ids = [`${A}`, `${B}`, '7'];
  const pairs = {
    ...pairRows([
      [2, 40],
      [5, 30],
      [8, 20],
    ]),
    id: ids,
  };
  const ranges = { ...columns(ids), id: ids };
  const spec = (query = '') => {
    const b = createSeqSpec();
    const s = b.data.sequence('s', { alphabet: 'rna', letters: letters(48) });
    const r = b.data.ranges('r', { target: s, rows: ranges } as never);
    const p = b.data.pairs('p', { a: s, rows: pairs } as never);
    b.views.view('v', (v) => {
      v.section('s', { of: s })
        .track('r')
        .layer('l', { type: 'ranges', data: `${r}${query}` });
      v.section('t', { of: s })
        .track('p')
        .layer('a', { type: 'pairs', data: `${p}${query}` });
    });
    return b;
  };
  const found = (tree: Node, address: string) => {
    const r = evaluateQuery(tree, resolveSpec(tree), address, { limit: 10 });
    expect(r.issues).toEqual([]);
    return r.result?.type === 'keys' ? r.result.keys.keys.map((k) => k.key) : undefined;
  };

  it('numbers are refused, at the one that is none', () => {
    const b = createSeqSpec();
    const s = b.data.sequence('s', { alphabet: 'rna', letters: letters(48) });
    b.data.ranges('r', { target: s, rows: { ...columns([1, 2]), id: ['a', 7] } } as never);
    const issues = b.check().filter((i) => i.severity === 'error');
    expect(issues.map((i) => i.code)).toEqual(['repr.schema.column.type']);
  });

  it('are found by an integer’s digits in a query, a filter and what it leaves out', async () => {
    const tree = spec().build();
    for (const [q, k] of Asked) {
      for (const a of ['r', 'p']) {
        expect(found(tree, `/data/${a}/(item :id ${q})`), `${a} ${q}`).toEqual([ids[k]]);
        expect(found(tree, `/data/${a}/(except :of (item :id ${q}))`)?.length).toBe(2);
      }
      const s = await settle(spec(`/(item :id ${q})`).build());
      const lay = (await s.frame({ size: Size, settled: true })).layout.sections[0].tracks.find((t) => t.layers.length)!
        .layers[0].lay as RangesLay;
      expect(lay.keys.slice(0, lay.items)).toEqual([ids[k]]);
      const arcs = prepare(s.view.sections[1].tracks[0].layers[0], s.model);
      expect([...arcs.shown]).toEqual(ids.map((_, i) => (i === k ? 1 : 0)));
    }
  });

  it('a row’s number is no text: rows with no ids keep their own', () => {
    const b = createSeqSpec();
    const s = b.data.sequence('s', { alphabet: 'rna', letters: letters(48) });
    b.data.ranges('r', { target: s, rows: columns([1, 2, 3]) } as never);
    expect(found(b.build(), '/data/r/(item :id 1)')).toEqual([1]);
    expect(found(b.build(), '/data/r/(item :id "1")')).toEqual([]);
  });

  it('an address made from a key, a saved spec and a story’s step find the row again', async () => {
    const tree = spec().build();
    const model = resolveSpec(tree);
    for (const [q, k] of Asked) {
      const result = evaluateQuery(tree, model, `/data/r/(item :id ${q})`, { limit: 10 }).result!;
      expect(found(tree, addressFor(tree, model, result)!)).toEqual([ids[k]]);
    }
    const saved = (query: string) => parseSexpr(printSexpr(sourced(Written['a JSON text']([A, B, 7]), query))).node!;
    expect(await keysOf(saved('/(item :id 7)'))).toEqual([7]);
    const root = sourced(Written['records in the spec']([A, B, 7]));
    const step = sourced(Written['records in the spec']([A, B, 7]), '/(item :id 7)');
    const story = withSteps(root, storeSteps(root, [{ id: 'one', root: step }]));
    expect(await keysOf(stateOf(story, 'one')!.root)).toEqual([7]);
  });
});

describe('a structure’s rows', () => {
  it('have the keys of the rows drawn, 7 and "7" apart where they start together', async () => {
    const value = [7, '7', A].map((id) => ({ start: 0, end: 5, id })) as unknown as Value;
    const s = await settle(sourced({ format: 'json', value }), [RecordsRuntime]);
    await s.frame({ size: Size, settled: true });
    const read = annotationItems(structureReads(s.model as never), s.model as never, s.store as never, '/data/r');
    expect(read?.items.map((i) => i.key)).toEqual([7, '7', `${A}`]);
  });
});
