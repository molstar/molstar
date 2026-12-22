/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a person reads for an item system (_spec/resolve.md "Overlay", Item systems): its id, told apart where two have
// one; an item with none by what and where it is, never its row's index.

import { categoryColumn, type Node } from '@molstar/core/repr/tree';
import { type NodeEntry, nodeKey, SeqRuntime } from '@molstar/seq-core/data';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { buildOverlay, itemAddress, nodeAddress, resolveSpec } from '@molstar/seq-core/resolve';
import { describe, expect, it } from 'vitest';
import { systemName } from '../index.js';

type Rows = Record<string, readonly (number | string)[]>;

/** The words of each of `names` (its source, node key and item) with these coding nodes held, a list a source. */
function words(sources: Record<string, Record<string, Rows>>, names: [string, string, string | number][]) {
  const b = createSeqSpec({ title: 'names' });
  const nodes = new Map<string, NodeEntry>();
  for (const [id, held] of Object.entries(sources)) {
    b.data.source(id, { format: 'seq', value: '' });
    for (const [key, r] of Object.entries(held)) {
      const rows: Record<string, unknown> = {
        start: Int32Array.from(r.start as number[]),
        end: Int32Array.from(r.end as number[]),
      };
      for (const c of ['id', 'strand']) if (r[c]) rows[c] = categoryColumn(r[c] as string[]);
      if (r.label) rows.label = r.label;
      const node = { kind: 'ranges', params: { target: '/data/chr', map: 'codon', rows } } as unknown as Node;
      nodes.set(nodeKey(`/data/${id}`, key), { source: `/data/${id}`, key, node, version: 1 });
    }
  }
  b.data.sequence('chr', { alphabet: 'dna', letters: 'ACGT'.repeat(500), name: 'chr17' });
  b.data.sequence('p', { alphabet: 'protein', letters: 'MKV', name: 'P1' });
  const model = resolveSpec(b.build(), { runtimes: [SeqRuntime] });
  const overlay = buildOverlay(model, { nodes, nodeVersion: { value: 1 } } as never);
  return names.map(([source, key, id]) =>
    systemName(model, itemAddress(nodeAddress(`/data/${source}`, key), id), overlay),
  );
}

describe('an item system’s words', () => {
  it('its id, and by its source’s name where another source’s item or a sequence of the spec has the same', () => {
    const t = (id: string): Rows => ({ start: [100], end: [400], id: [id], strand: ['+'] });
    expect(
      words({ genes: { a: t('T1'), b: t('T2'), c: t('P1') }, curated: { a: t('T1') } }, [
        ['genes', 'a', 'T1'],
        ['curated', 'a', 'T1'],
        ['genes', 'b', 'T2'],
        ['genes', 'c', 'P1'],
      ]),
    ).toEqual(['T1 (genes)', 'T1 (curated)', 'T2', 'P1 (genes)']);
  });

  it('two of one source’s nodes with one id: by where each is', () => {
    const t = (start: number[], end: number[]): Rows => ({
      start,
      end,
      id: start.map(() => 'T1'),
      strand: start.map(() => '+'),
    });
    expect(
      words({ genes: { a: t([100, 480], [400, 900]), b: t([1200], [1500]) } }, [
        ['genes', 'a', 'T1'],
        ['genes', 'b', 'T1'],
      ]),
    ).toEqual(['T1 (chr17 101–900)', 'T1 (chr17 1,201–1,500)']);
  });

  it('with no id: its label, else what it is and where, never its row’s index', () => {
    const at = { start: [100, 480], end: [400, 900], strand: ['+', '+'] };
    expect(
      words({ genes: { a: at, b: { ...at, label: ['orf A', 'orf B'] } } }, [
        ['genes', 'a', 0],
        ['genes', 'a', 1],
        ['genes', 'b', 1],
      ]),
    ).toEqual(['protein (chr17 101–400)', 'protein (chr17 481–900)', 'orf B']);
  });
});
