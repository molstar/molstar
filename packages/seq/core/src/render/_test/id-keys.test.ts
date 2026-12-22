/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An element asked for by an integer (_spec/data.md "Data", Long integers): the row written 7 is found by 7 whether or not
// its list holds a long id or any other row, through every way a row gets its key (inline ranges and pairs, records, a
// `uint64` column, a file of text, seq data) and every way a key is asked for (a filter, `except`, a query, an address
// read back, a saved spec, a story). Text finds text only.

import { parseSexpr, printSexpr } from '@molstar/core/repr/codecs/sexpr';
import { categoryColumn, type Node } from '@molstar/core/repr/tree';
import { inlineSeq, SeqRuntime, seqToValue, type StoreSettings } from '@molstar/seq-core/data';
import { RecordsRuntime } from '@molstar/seq-core/data/records';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { addressFor, evaluateQuery } from '@molstar/seq-core/query';
import { resolveSpec } from '@molstar/seq-core/resolve';
import { stateOf, storeSteps, withSteps } from '@molstar/seq-core/story';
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

const Ids = [A, B, 7];
const Keys = [`${A}`, `${B}`, '7'];

type Id = string | number | bigint | null;

/** One way a list of ids gets into a layer: its data's params. */
type Way = (ids: readonly Id[]) => Record<string, unknown>;

const text = (ids: readonly Id[]) => ids.map((v) => (v === null ? null : String(v)));
const columns = (ids: readonly Id[]) => ({ start: Starts.slice(0, ids.length), end: Ends.slice(0, ids.length) });
const records = (ids: readonly Id[]) => ids.map((id, i) => ({ start: Starts[i], end: Ends[i], id }));
const json = (v: unknown) => JSON.stringify(v, (_, x) => (typeof x === 'bigint' ? `#${x}#` : x)).replace(/"#|#"/g, '');

/** Sources of records, their ids as each was written. */
const Records: Record<string, Way> = {
  'records in the spec': (ids) => ({ format: 'json', value: records(ids) }),
  'a table in the spec': (ids) => ({ format: 'json', value: { ...columns(ids), id: [...ids] } }),
  'a JSON text': (ids) => ({ format: 'json', base: 0, ends: 'exclusive', value: json(records(ids)) }),
};

/** Sources that hold every id as text. */
const Texts: Record<string, Way> = {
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

async function keysOf(spec: Node, store: Partial<StoreSettings> = {}): Promise<(string | number)[]> {
  const f = await (await settle(spec, [RecordsRuntime, SeqRuntime], {}, {}, store)).frame({
    size: Size,
    settled: true,
  });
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
  ['"7"', 2],
];

describe.each(Object.entries({ ...Records, ...Texts }))('rows of %s', (_, way) => {
  it('are keyed by their ids as text, and found by the integer, by its text, and left out by either', async () => {
    expect(await keysOf(sourced(way(Ids)))).toEqual(Keys);
    for (const [q, k] of Asked) {
      expect(await keysOf(sourced(way(Ids), `/(item :id ${q})`)), q).toEqual([Keys[k]]);
      expect(await keysOf(sourced(way(Ids), `/(except :of (item :id ${q}))`)), q).toEqual(
        Keys.filter((_, i) => i !== k),
      );
    }
    expect(await keysOf(sourced(way(Ids), `/(item :id [${A} 7])`))).toEqual([Keys[0], '7']);
    expect(await keysOf(sourced(way(Ids), '/(item :id 7.5)'))).toEqual([]);
  });

  it('answer the same whatever other rows are beside them', async () => {
    for (const others of [[], [5], ['a'], [A], [5, 'a', A]] as Id[][])
      for (const id of [7, '7'])
        for (const q of ['7', '7n', '"7"'])
          expect(await keysOf(sourced(way([...others, id]), `/(item :id ${q})`)), `${others} ${q}`).toEqual(['7']);
  });

  it('are found in the tiles they cross, once', async () => {
    const tiles = { tileBins: 16 };
    // the fourth row crosses the edge at 32, so it is in two tiles
    expect(await keysOf(sourced(way([A, 7, 5]), '/(item :id 7)'), tiles)).toEqual(['7']);
    expect(await keysOf(sourced(way([A, 'a', 5, 7]), '/(item :id 7)'), tiles)).toEqual(['7']);
    expect(await keysOf(sourced(way([A, 'a', 5, 7]), '/(except :of (item :id 7))'), tiles)).toHaveLength(3);
  });

  it('are found in a spec saved by either form of the address', async () => {
    for (const q of ['7', '"7"', `${A}`]) {
      const saved = parseSexpr(printSexpr(sourced(way([A, 5, 7]), `/(item :id ${q})`))).node!;
      expect(await keysOf(saved), q).toEqual([q === `${A}` ? q : '7']);
    }
  });
});

describe('rows of records', () => {
  it('with a `uint64` column or a typed one are asked for as those of a list', async () => {
    const source = { format: 'json', value: { ...columns(Ids), id: BigUint64Array.of(A, B, 7n) } };
    expect(await keysOf(sourced(source))).toEqual(Keys);
    for (const [q, k] of Asked) expect(await keysOf(sourced(source, `/(item :id ${q})`)), q).toEqual([Keys[k]]);
    const typed = { format: 'json', value: { ...columns([7, 8]), id: Int32Array.of(7, 8) } };
    expect(await keysOf(sourced(typed, '/(item :id 7)'))).toEqual(['7']);
  });

  it('on two sequences of one file are found on each, whatever the other’s ids are', async () => {
    const b = createSeqSpec();
    const value = [
      { target: 's', start: 0, end: 5, id: 7 },
      { target: 's', start: 10, end: 15, id: A },
      { target: 't', start: 0, end: 5, id: '7' },
      { target: 't', start: 10, end: 15, id: 'a' },
    ];
    const file = b.data.source('f', { format: 'json', value } as never);
    b.views.view('v', (v) => {
      for (const name of ['s', 't']) {
        const s = b.data.sequence(name, { alphabet: 'rna', letters: letters(48) });
        const r = b.data.ranges(`${name}-rows`, { target: s, source: file });
        v.section(name, { of: s })
          .track('r')
          .layer('l', { type: 'ranges', data: `${r}/(item :id 7)` });
      }
    });
    const s = await settle(b.build(), [RecordsRuntime]);
    const f = await s.frame({ size: { width: 800, height: 600 }, settled: true });
    const found = f.layout.sections.map((x) => {
      const lay = x.tracks[0].layers[0].lay as RangesLay;
      return lay.keys.slice(0, lay.items);
    });
    expect(found).toEqual([['7'], ['7']]);
  });

  it('that wrote 7 and "7", or have a row 7 with no id, give both to the integer', async () => {
    for (const way of Object.values(Records)) {
      const both = await keysOf(sourced(way([7, '7', A]), '/(item :id 7)'));
      expect(both).toEqual(['7', '7']);
      // the row at 1 has no id: its key is its number
      expect(await keysOf(sourced(way([1, null, A])))).toEqual(['1', 1, `${A}`]);
      expect(await keysOf(sourced(way([1, null, A]), '/(item :id 1)'))).toEqual(['1', 1]);
      expect(await keysOf(sourced(way([1, null, A]), '/(item :id "1")'))).toEqual(['1']);
    }
  });

  it('are found by a story’s step', async () => {
    const root = sourced(Records['records in the spec'](Ids));
    for (const q of ['7', '"7"']) {
      const step = sourced(Records['records in the spec'](Ids), `/(item :id ${q})`);
      const story = withSteps(root, storeSteps(root, [{ id: 'one', root: step }]));
      expect(await keysOf(stateOf(story, 'one')!.root), q).toEqual(['7']);
    }
  });
});

describe('inline rows', () => {
  const spec = (query = '') => {
    const b = createSeqSpec();
    const s = b.data.sequence('s', { alphabet: 'rna', letters: letters(48) });
    const r = b.data.ranges('r', { target: s, rows: { ...columns(Ids), id: Keys } } as never);
    const ends: [number, number][] = [
      [2, 40],
      [5, 30],
      [8, 20],
    ];
    const p = b.data.pairs('p', { a: s, rows: { ...pairRows(ends), id: Keys } } as never);
    b.views.view('v', (v) => {
      v.section('s', { of: s })
        .track('r')
        .layer('l', { type: 'ranges', data: `${r}${query}` });
      v.section('t', { of: s })
        .track('p')
        .layer('a', { type: 'pairs', data: `${p}${query}` });
    });
    return b.build();
  };
  const found = (tree: Node, address: string) => {
    const r = evaluateQuery(tree, resolveSpec(tree), address, { limit: 10 });
    expect(r.issues).toEqual([]);
    return r.result?.type === 'keys' ? r.result.keys.keys.map((k) => k.key) : undefined;
  };

  it('are found by the integer in a query, a filter and what it leaves out', async () => {
    const tree = spec();
    for (const [q, k] of Asked) {
      for (const a of ['r', 'p']) {
        expect(found(tree, `/data/${a}/(item :id ${q})`), `${a} ${q}`).toEqual([Keys[k]]);
        expect(found(tree, `/data/${a}/(except :of (item :id ${q}))`)).toHaveLength(2);
      }
      const filtered = spec(`/(item :id ${q})`);
      expect(await keysOf(filtered)).toEqual([Keys[k]]);
      const s = await settle(filtered);
      const arcs = prepare(s.view.sections[1].tracks[0].layers[0], s.model);
      expect([...arcs.shown]).toEqual(Keys.map((_, i) => (i === k ? 1 : 0)));
    }
  });

  it('with no ids are found by their number, never by its text', () => {
    const b = createSeqSpec();
    const s = b.data.sequence('s', { alphabet: 'rna', letters: letters(48) });
    b.data.ranges('r', { target: s, rows: columns([1, 2, 3]) } as never);
    expect(found(b.build(), '/data/r/(item :id 1)')).toEqual([1]);
    expect(found(b.build(), '/data/r/(item :id "1")')).toEqual([]);
  });

  it('are found again by the address made from what was found', () => {
    const tree = spec();
    const model = resolveSpec(tree);
    for (const [q, k] of Asked) {
      const result = evaluateQuery(tree, model, `/data/r/(item :id ${q})`, { limit: 10 }).result!;
      expect(found(tree, addressFor(tree, model, result)!)).toEqual([Keys[k]]);
    }
  });
});
