/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { describe, expect, it } from 'vitest';
import { rowsOf } from '../alignment.js';
import { type Formats, partOf, partsOf } from '../formats.js';

const all: Formats = JSON.parse(
  readFileSync(resolve(import.meta.dirname, '../../../../data/examples/antibody/formats.json'), 'utf8'),
);

describe('the table of formats', () => {
  it('every domain is a run of its chain, one after another', () => {
    for (const format of all.formats)
      for (const { sequence, domains } of format.chains) {
        let last = 0;
        for (const { from, to } of domains) {
          expect(from).toBeGreaterThan(last);
          expect(to).toBeGreaterThan(from);
          last = to;
        }
        expect(sequence.length).toBeGreaterThanOrEqual(last);
      }
  });

  it('the six loops are the same letters in every format, in both of its domains', () => {
    const reference = all.formats.find((f) => f.id === all.reference)!;
    for (const kind of ['VH', 'VL'] as const) {
      const lead = partOf(reference, kind, 'trastuzumab')!;
      for (const format of all.formats) {
        const own = partsOf(format).filter(({ domain }) => domain.kind === kind && domain.of === 'trastuzumab');
        expect(own.length).toBeGreaterThan(0);
        for (const { chain, domain } of own)
          for (const [from, to] of Object.values(all.loops[kind])) {
            const loop = (p: typeof lead) =>
              p.chain.sequence.slice(p.domain.from - 1 + from - 1, p.domain.from - 1 + to);
            expect(loop({ chain, domain })).toBe(loop(lead));
          }
      }
    }
  });
});

describe('the rows of the alignment', () => {
  it("each letter keeps its residue in the chain; pertuzumab's third heavy loop is one shorter", () => {
    const rows = rowsOf(all, 'VH');
    expect(rows.map((r) => r.name)).toEqual([...all.formats.map((f) => f.name), 'Pertuzumab']);
    for (const { letters, residues, format, chain } of rows) {
      expect(letters).toHaveLength(rows[0].letters.length);
      const { sequence } = format.chains.find((c) => c.id === chain)!;
      [...letters].forEach((letter, i) => {
        expect(residues[i] === undefined ? '-' : sequence[residues[i]! - 1]).toBe(letter);
      });
    }
    const [from, to] = all.loops.VH.H3;
    const gaps = [...rows.at(-1)!.letters].flatMap((letter, i) => (letter === '-' ? [i + 1] : []));
    expect(gaps).toHaveLength(1);
    expect(gaps[0]).toBeGreaterThanOrEqual(from);
    expect(gaps[0]).toBeLessThanOrEqual(to);
  });
});
