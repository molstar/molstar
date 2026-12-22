/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Integers past 2^53 - 1 (_spec/data.md "Data", Long integers): two neighbouring ids, one number as a double, through
// every slot no schema types: a pairs column, a ranges column, inline records, a rule, a filter, a query, a template's
// filter and order, a story. Each draws, finds the right one of the two, and shows every digit.

import { printSexpr } from '@molstar/core/repr/codecs/sexpr';
import type { Node, Value } from '@molstar/core/repr/tree';
import { DefaultOpenLimits, type NodeEntry, nodeKey, SeqRuntime } from '@molstar/seq-core/data';
import { readRecords } from '@molstar/seq-core/data/records';
import { createSeqSpec, measure, theme } from '@molstar/seq-core/lang';
import { heldAtom, measured, orderValue } from '@molstar/seq-core/theme/ids';
import { evaluateQuery } from '@molstar/seq-core/query';
import { buildOverlay, resolveSpec } from '@molstar/seq-core/resolve';
import { readPairs } from '@molstar/seq-core/resolve/held';
import { stateOf, storeSteps, withSteps } from '@molstar/seq-core/story';
import {
  builtInSchemes,
  type Channel,
  compileChannel,
  type ThemeBody,
  type ThemeDatum,
} from '@molstar/seq-core/theme/index';
import { templateNodes } from '@molstar/seq-core/view/templates';
import { resolveViews } from '@molstar/seq-core/view';
import { describe, expect, it } from 'vitest';
import { LightTokens, type RangesLay } from '../index.js';
import { pairEnv } from '../pairs-lay.js';
import { numericValues, orderValues } from '../rows-model.js';
import { settle } from './helpers.js';
import { letters, pairRows } from './pairs-fixtures.js';

const A = 720575940623626001n;
const B = 720575940623626002n;
const Size = { width: 800, height: 240 };
const Red = '#ff0000';
const Blue = '#0000ff';

/** Pairs' ends as a spec's normalization leaves them. */
const typedPairs = (pairs: [number, number][]) =>
  Object.fromEntries(
    Object.entries(pairRows(pairs)).map(([k, v]) => [k, k === 'id' ? v : Int32Array.from(v as number[])]),
  );

interface Field {
  readonly name: string;
  readonly column: { get?(i: number): unknown } & Float64Array;
}

/** Ranges with a column of ids, one short, and pairs with one; the ranges colored by a rule on `B`. */
function spec(query = '') {
  const b = createSeqSpec();
  const s = b.data.sequence('s', { alphabet: 'rna', letters: letters(48) });
  const r = b.data.ranges('r', {
    target: s,
    rows: { start: [0, 10, 20], end: [5, 15, 25], id: ['a', 'b', 'c'], cell: [A, B, 7] },
  } as never);
  const p = b.data.pairs('p', {
    a: s,
    rows: {
      ...pairRows([
        [2, 40],
        [5, 30],
      ]),
      cell: [A, B],
    },
  } as never);
  const color = theme.rules([theme.rule([theme.eq('cell', B)], Red)], Blue);
  b.views.view('v', (v) => {
    v.section('s', { of: s })
      .track('r')
      .layer('ranges', { type: 'ranges', data: `${r}${query}`, color });
    v.section('t', { of: s }).track('p').layer('arcs', { type: 'pairs', data: p, color });
  });
  return b;
}

const rangesLay = async (query = '') => {
  const f = await (await settle(spec(query).build())).frame({ size: Size, settled: true });
  return { f, lay: f.layout.sections[0].tracks.find((t) => t.layers.length)!.layers[0].lay as RangesLay };
};

describe('a long id', () => {
  it('has one form in a field: a number while exact, else its digits', () => {
    expect([5, 5n, A, 'x', null].map((v) => heldAtom(v))).toEqual([5, 5, `${A}`, 'x', null]);
    expect([5n, A, 'x'].map((v) => measured(v))).toEqual([5, Number(A), 'x']);
    expect(['12', ' 1e20 ', `${A}`, 'x', '', 3].map((v) => orderValue(v))).toEqual([
      12,
      1e20,
      A,
      undefined,
      undefined,
      3,
    ]);
  });

  it('in a column and a rule draws, and colors the right one of two neighbours', async () => {
    expect(
      spec()
        .check()
        .filter((i) => i.severity === 'error'),
    ).toEqual([]);
    const { f, lay } = await rangesLay();
    expect(f.layout.issues).toEqual([]);
    const fill = (k: string) => lay.fills[lay.keys.indexOf(k)];
    expect(fill('b')).not.toBe(fill('a'));
    expect(fill('a')).toBe(fill('c'));
  });

  it('in a filter keeps the right one', async () => {
    const { lay } = await rangesLay(`/(item :cell ${B})`);
    expect(lay.keys.slice(0, lay.items)).toEqual(['b']);
    const { lay: both } = await rangesLay(`/(item :cell [${A} ${B}])`);
    expect([...both.keys.slice(0, both.items)].sort()).toEqual(['a', 'b']);
  });

  it('in a query finds the right one', () => {
    const root = createSeqSpec();
    const s = root.data.sequence('s', { alphabet: 'rna', letters: letters(48) });
    root.data.ranges('r', { target: s, rows: { start: [0, 10], end: [5, 15], id: [`${A}`, `${B}`] } } as never);
    const tree = root.build();
    const r = evaluateQuery(tree, resolveSpec(tree), `/data/r/(item :id ${B})`, { limit: 10 });
    expect(r.issues).toEqual([]);
    expect(r.result?.type === 'keys' && r.result.keys.keys.map((k) => k.key)).toEqual([`${B}`]);
  });

  it('in a pairs column keeps its digits', () => {
    const d = readPairs({
      kind: 'pairs',
      params: { rows: { ...typedPairs([[2, 40]]), cell: [A], weight: [5n] } as unknown as Value },
    });
    expect(d.extra).toMatchObject({ cell: [`${A}`], weight: [5] });
  });

  it('among short ones makes a pairs field text whole: never a number to color, sum or size by', () => {
    const ends: [number, number][] = [
      [2, 40],
      [5, 30],
      [7, 20],
    ];
    const read = (cell: Value) =>
      readPairs({
        kind: 'pairs',
        params: { rows: { ...typedPairs(ends), cell, weight: [1, 2, 3] } as unknown as Value },
      });
    const d = read([5, A, B]);
    expect(d.extra).toMatchObject({ cell: ['5', `${A}`, `${B}`], weight: [1, 2, 3] });
    expect(read([null, 5n, A]).extra).toMatchObject({ cell: [null, '5', `${A}`] });
    expect(read([5, 5n, null]).extra).toMatchObject({ cell: [5, 5, null] });
    expect([pairEnv(d).numeric('cell'), pairEnv(d).numeric('weight')]).toEqual([false, true]);
    const c = compileChannel('color', theme.field('cell') as unknown as ThemeBody, 'token:range', {
      tokens: LightTokens,
      schemes: builtInSchemes(),
      numeric: pairEnv(d).numeric,
    } as never);
    const at = (k: number) =>
      c.at({ value: Number.NaN, letter: '', start: 0, end: 1, field: () => d.extra!.cell[k] } as unknown as ThemeDatum);
    expect(at(1)).not.toBe(at(2));
  });

  it('in inline records makes its field text, wherever it stands; a measured value is its nearest number', () => {
    const rows = [
      { start: 0, end: 2, cell: 7, v: 1.5 },
      { start: 2, end: 4, cell: A, v: 2 },
      { start: 4, end: 6, cell: B, v: 3 },
    ];
    const r = readRecords({ value: rows as unknown as Value }, {}, { system: 's', limits: DefaultOpenLimits });
    expect(r.issues).toEqual([]);
    const answer = r.data!.pairs[0].answer as unknown as { tables: { ranges: { fields: Field[] } } };
    const field = (k: string) => answer.tables.ranges.fields.find((f) => f.name === k)!.column;
    expect([0, 1, 2].map((i) => field('cell').get!(i))).toEqual(['7', `${A}`, `${B}`]);
    expect(field('v')).toBeInstanceOf(Float64Array);
    const declared = readRecords(
      { value: rows as unknown as Value },
      { types: { cell: 'float64' } },
      { system: 's', limits: DefaultOpenLimits },
    );
    const at = declared.data!.pairs[0].answer as unknown as typeof answer;
    expect([...at.tables.ranges.fields.find((f) => f.name === 'cell')!.column]).toEqual([7, Number(A), Number(B)]);
  });

  it('in a template’s filter and order finds and orders the nodes', () => {
    const S = '/data/genes';
    const setup = (forEach: Record<string, unknown>) => {
      const b = createSeqSpec();
      const genes = b.data.source('genes', { format: 'seq', uri: 'genes.seq' });
      b.data.sequence('gene', { alphabet: 'dna', letters: 'ACGT' });
      b.views.view('main', (v) =>
        v
          .section('gene', { of: '/data/gene' })
          .track('t', { for_each: { source: genes, node_kind: 'ranges', ...forEach } as never })
          .layer('marks', { type: 'ranges' }),
      );
      const model = resolveSpec(b.build(), { runtimes: [SeqRuntime] });
      const rows = { start: Int32Array.of(0), end: Int32Array.of(2) };
      const nodes = new Map<string, NodeEntry>();
      for (const [key, cell] of [
        ['x', B],
        ['y', A],
        ['z', 7],
      ] as const) {
        const node = { kind: 'ranges', params: { target: '/data/gene', rows, 'lab:cell': cell } } as unknown as Node;
        nodes.set(nodeKey(S, key), { source: S, key, node, version: 1 });
      }
      const o = buildOverlay(model, { nodes, nodeVersion: { value: 1 } } as never);
      return templateNodes(resolveViews(model)[0].sections[0].tracks[0], o).map((n) => n.key);
    };
    expect(setup({ order: 'lab:cell' })).toEqual(['z', 'y', 'x']);
    expect(setup({ filter: { 'lab:cell': `${B}` } })).toEqual(['x']);
  });

  it('in a story’s spec is stored with it', () => {
    const root = spec().build();
    const story = withSteps(root, storeSteps(root, [{ id: 'one', root: spec(`/(item :cell ${B})`).build() }]));
    const step = stateOf(story, 'one')!;
    expect(step.applies).toBe(true);
    const column = (step.root.children!.find((n) => n.kind === 'data') ?? step.root) as Node;
    expect(printSexpr(column)).toContain(`${A} ${B}`);
  });
});

describe('a theme with a long integer', () => {
  const channel = (body: Node): Channel =>
    compileChannel('color', body as unknown as ThemeBody, 'token:range', {
      tokens: LightTokens,
      schemes: builtInSchemes(),
    });
  const datum = (cell: string | number, value = Number.NaN): ThemeDatum => ({
    value,
    letter: '',
    start: 0,
    end: 1,
    field: () => cell,
  });

  it('compares and labels by its digits; a bound is its nearest number', () => {
    const c = channel(theme.rules([theme.rule([theme.eq('cell', B)], Red)], Blue));
    expect(c.at(datum(`${B}`))).not.toBe(c.at(datum(`${A}`)));
    expect(JSON.stringify(c.legend)).toContain(`${B}`);
    const ne = channel(theme.rules([theme.rule([theme.ne('cell', B)], Red)], Blue));
    expect(ne.at(datum(`${A}`))).not.toBe(ne.at(datum(`${B}`)));
    const ge = channel(theme.rules([theme.rule([theme.ge(measure.value(), B as never)], Red)], Blue));
    expect(ge.at(datum('', 1e18))).not.toBe(ge.at(datum('', 1)));
  });

  it('takes a domain’s end as its nearest number', () => {
    const of = (hi: number | bigint) =>
      channel(theme.field('v', { domain: [0, hi] as never, palette: theme.continuous({ colors: 'viridis' }) }));
    for (const v of [0, 3e17, 7e17]) expect(of(B).at(datum(v))).toBe(of(Number(B)).at(datum(v)));
  });
});

describe('text ids in the rows', () => {
  it('stay text when digits past 2^53 - 1, and order exactly; exponent text is a number', () => {
    expect(numericValues([`${A}`, `${B}`])).toBeUndefined();
    expect(orderValues([`${B}`, null, '7'])).toEqual([B, null, 7]);
    expect(numericValues(['1e20', '3'])).toEqual([1e20, 3]);
  });
});
