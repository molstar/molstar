/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A column of 64-bit ids (`uint64`) in a spec's inline data (_spec/data.md "Data", Long integers): text wherever a field
// is read, as a list of ids; refused in a seq file by its name.

import type { Node, Value } from '@molstar/core/repr/tree';
import { DefaultOpenLimits } from '@molstar/seq-core/data';
import { readRecords } from '@molstar/seq-core/data/records';
import { inlineSeq, readSeq, seqToValue } from '@molstar/seq-core/data/seq-format';
import { createSeqSpec, theme } from '@molstar/seq-core/lang';
import { rowTypes } from '@molstar/seq-core/lang/theme-check';
import { readPairs } from '@molstar/seq-core/resolve/held';
import { rowsFields } from '@molstar/seq-core/resolve/model-entries';
import { describe, expect, it } from 'vitest';
import type { RangesLay } from '../index.js';
import { settle } from './helpers.js';
import { letters, pairRows } from './pairs-fixtures.js';

const A = 720575940623626001n;
const B = 720575940623626002n;
const Ids = BigUint64Array.of(A, B, 7n);

/** Pairs' ends as a spec's normalization leaves them. */
const typedPairs = (pairs: [number, number][]) =>
  Object.fromEntries(
    Object.entries(pairRows(pairs)).map(([k, v]) => [k, k === 'id' ? v : Int32Array.from(v as number[])]),
  );

describe('a column of 64-bit ids', () => {
  it('colors ranges by the right one of two neighbours, and by category by default', async () => {
    const lay = async (color: Node) => {
      const b = createSeqSpec();
      const s = b.data.sequence('s', { alphabet: 'rna', letters: letters(48) });
      const r = b.data.ranges('r', {
        target: s,
        rows: { start: [0, 10, 20], end: [5, 15, 25], id: ['a', 'b', 'c'], cell: Ids },
      } as never);
      b.views.view('v', (v) => v.section('s', { of: s }).track('r').layer('l', { type: 'ranges', data: r, color }));
      expect(b.check().filter((i) => i.severity === 'error')).toEqual([]);
      const f = await (await settle(b.build())).frame({ size: { width: 800, height: 120 }, settled: true });
      expect(f.layout.issues).toEqual([]);
      const l = f.layout.sections[0].tracks.find((t) => t.layers.length)!.layers[0].lay as RangesLay;
      return ['a', 'b', 'c'].map((k) => l.fills[l.keys.indexOf(k)]);
    };
    const [a, b, c] = await lay(theme.rules([theme.rule([theme.eq('cell', B)], '#ff0000')], '#0000ff'));
    expect(b).not.toBe(a);
    expect(a).toBe(c);
    expect(new Set(await lay(theme.field('cell'))).size).toBe(3);
  });

  it('is text to a theme’s check, the pairs, the rows’ fields and inline records', () => {
    expect(rowTypes({ cell: Ids, n: Int32Array.of(1) })('cell')).toBe('text');
    const d = readPairs({
      kind: 'pairs',
      params: {
        rows: {
          ...typedPairs([
            [1, 9],
            [2, 8],
            [3, 7],
          ]),
          cell: Ids,
        } as unknown as Value,
      },
    });
    expect(d.extra).toMatchObject({ cell: [`${A}`, `${B}`, '7'] });
    expect(rowsFields({ cell: Ids })).toEqual({ cell: [A, B, 7] });
    const rows = { start: Int32Array.of(0, 2, 4), end: Int32Array.of(2, 4, 6), cell: Ids };
    const r = readRecords({ value: rows as unknown as Value }, {}, { system: 's', limits: DefaultOpenLimits });
    const { fields } = (r.data!.pairs[0].answer as unknown as { tables: { ranges: { fields: { column: unknown }[] } } })
      .tables.ranges;
    expect(fields[0].column).toMatchObject({ dict: [`${A}`, `${B}`, '7'] });
  });

  it('is refused in seq data, by its name', () => {
    const data = inlineSeq({ name: 's', length: 10 }, {
      ranges: {
        form: 'list',
        start: Int32Array.of(0),
        end: Int32Array.of(2),
        fields: [{ name: 'cell', column: BigUint64Array.of(A) }],
      },
    } as never);
    const r = readSeq(seqToValue(data));
    expect(r.data).toBeUndefined();
    expect(JSON.stringify(r.issues)).toContain('uint64');
  });
});
