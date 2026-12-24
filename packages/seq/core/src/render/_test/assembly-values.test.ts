/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Node } from '@molstar/core/repr/tree';
import { assembly, checkSeqSpec, createSeqSpec, genome } from '@molstar/seq-core/lang';
import { loadGenome, resolveSpec } from '@molstar/seq-core/resolve';
import { beforeAll, describe, expect, it } from 'vitest';
import type { ValuesLay } from '../values.js';
import { settle } from './helpers.js';

// Values over a genome's sequences (_spec/resolve.md "Resolve", Assemblies: data over an assembly; a target on one
// derived sequence): inline values over an assembly naming each value's sequence (`name`), and a values node whose
// target is one derived sequence, by its form or by the assembly's override, each drawn on its block.

beforeAll(async () => {
  await loadGenome();
});

const Toy = [
  { name: 'chr1', length: 100 },
  { name: 'chr2', length: 60 },
];
const Size = { width: 720, height: 300 };

type Builder = ReturnType<typeof createSeqSpec>;

/** A genome section of the toy assembly with one values track over `data` (made with the assembly). */
function spec(data: (b: Builder, g: ReturnType<Builder['data']['assembly']>) => unknown, over?: (a: never) => void) {
  const b = createSeqSpec({ title: 'values over a genome' });
  const g = b.data.assembly('toy', assembly('Toy', Toy, { order: 'source' }), over as never);
  const values = data(b, g);
  b.views.view('main', (v) =>
    genome(v, 'genome', g, {}, (s) => s.track('signal').layer('signal', { type: 'values', data: values as never })),
  );
  return b.build();
}

/** The values each block's layer drew, by its system (the bars' values, NaN left out), in the blocks' order. */
async function drawn(root: Node): Promise<Record<string, number[]>> {
  const s = await settle(root);
  const f = await s.frame({ size: Size, settled: true });
  const out: Record<string, number[]> = {};
  for (const band of f.layout.sections[0].lays)
    for (const l of band) {
      const lay = l.lay as ValuesLay;
      if (!lay.v) continue;
      const values = new Set<number>();
      for (let j = 0; j < lay.n; j++) if (!Number.isNaN(lay.v[j])) values.add(lay.v[j]);
      out[lay.system] = [...values].sort();
    }
  return out;
}

const Chr1 = '/data/toy/(sequence :name chr1)';
const Chr2 = '/data/toy/(sequence :name chr2)';

describe('inline values over an assembly: a value a position of the sequence its `name` is', () => {
  /**
   * chr1's positions 1 and chr2's 2 (chr2 named `2`: the names rule), interleaved; then `extra` more of chr2's (past its
   * end) and `unnamed` naming nothing.
   */
  const values = (extra = 0, unnamed = 0) => {
    const name: (string | null)[] = [];
    for (let i = 0; i < 60; i++) name.push('chr1', '2');
    for (let i = 0; i < 40; i++) name.push('chr1');
    for (let i = 0; i < extra; i++) name.push('chr2');
    for (let i = 0; i < unnamed; i++) name.push(null);
    return { values: Float32Array.from(name, (n) => (n === 'chr1' ? 1 : 2)), name };
  };

  it('each sequence’s values its positions in order, drawn on its block; nothing said', async () => {
    const root = spec((b, g) => b.data.values('vals', { target: g, ...values() } as never));
    expect(checkSeqSpec(root)).toEqual([]);
    const m = resolveSpec(root);
    expect(m.issues.filter((i) => i.address === '/data/vals')).toEqual([]);
    expect([...(m.annotations.get('/data/vals')?.bySystem?.keys() ?? [])]).toEqual([Chr1, Chr2]);
    expect(await drawn(root)).toEqual({ [Chr1]: [1], [Chr2]: [2] });
  });

  it('values past a sequence’s length and values naming no sequence: left out, counted', () => {
    const root = spec((b, g) => b.data.values('vals', { target: g, ...values(3, 2) } as never));
    const said = resolveSpec(root)
      .issues.filter((i) => i.address === '/data/vals')
      .map((i) => `${i.code}: ${i.message}`);
    expect(said).toEqual([
      'seq.resolve.assembly.name: 2 values name no sequence: left out',
      'seq.resolve.assembly.bounds: 3 values are past their sequence’s length: left out',
    ]);
  });

  it('the language: `name` required over an assembly, one a value; refused on a sequence', () => {
    const codes = (root: Node) => checkSeqSpec(root).map((i) => `${i.code} ${i.path?.at(-1)}`);
    const missing = spec((b, g) => b.data.values('vals', { target: g, values: new Float32Array(160) } as never));
    expect(codes(missing)).toEqual(['seq.lang.data.names 1']);
    const short = spec((b, g) =>
      b.data.values('vals', { target: g, values: new Float32Array(160), name: ['chr1'] } as never),
    );
    expect(codes(short)).toEqual(['seq.lang.data.names name']);
    const b = createSeqSpec();
    const s = b.data.sequence('s', { alphabet: 'dna', letters: 'ACGT' });
    b.data.values('vals', { target: s, values: new Float32Array(4), name: ['s', 's', 's', 's'] } as never);
    expect(codes(b.build())).toEqual(['seq.lang.data.names name']);
  });
});

describe('a values node on one derived sequence of an assembly', () => {
  const on = (target: string) => (b: Builder) =>
    b.data.values('vals', { target: target as never, values: new Float32Array(60).fill(5) });

  it('by its form, by a name the names rule knows, by the assembly’s override: that system, drawn on its block', async () => {
    for (const target of [Chr2, '/data/toy/(sequence :name 2)']) {
      const root = spec(on(target));
      const m = resolveSpec(root);
      expect(
        m.issues.filter((i) => i.address === '/data/vals'),
        target,
      ).toEqual([]);
      expect(m.annotations.get('/data/vals')?.target, target).toBe(Chr2);
      expect(await drawn(root), target).toEqual({ [Chr2]: [5] });
    }
    // an override child of the assembly, by its id (its name the sequence's) or its `name`
    for (const [id, name] of [
      ['chr2', undefined],
      ['second', 'chr2'],
    ] as const) {
      const root = spec(on(`/data/toy/${id}`), ((a: { sequence(id: string, p: object): unknown }) =>
        a.sequence(id, name ? { name } : {})) as never);
      const m = resolveSpec(root);
      expect(
        m.issues.filter((i) => i.address === '/data/vals'),
        id,
      ).toEqual([]);
      expect(m.annotations.get('/data/vals')?.target, id).toBe(Chr2);
    }
  });

  it('a sequence the assembly lacks is still missing; a pending assembly waits, saying nothing', () => {
    const m = resolveSpec(spec(on('/data/toy/(sequence :name chr9)')));
    expect(m.issues.filter((i) => i.address === '/data/vals').map((i) => i.code)).toEqual(['seq.resolve.ref.missing']);
    const b = createSeqSpec();
    const src = b.data.source('src', { format: 'seq', uri: 'never-opened' });
    b.data.assembly('toy', { name: 'Toy', source: src } as never);
    b.data.values('vals', { target: Chr2 as never, values: new Float32Array(60) });
    const pending = resolveSpec(b.build());
    expect(pending.annotations.get('/data/vals')).toBeUndefined();
    expect(pending.issues.filter((i) => i.address === '/data/vals')).toEqual([]);
  });
});
