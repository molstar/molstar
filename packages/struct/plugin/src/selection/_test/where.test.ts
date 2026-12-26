/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { atomLoci, type PointerTestPlugin, pointerTestPlugin } from '../../features/hover/_test/pointer-fixture.js';
import { nodeWords, targetWords } from '../../commands/target-words.js';
import { placeOf } from '../place.js';
import type { Where } from '../types.js';

// A command's target is a where (plugin › Targets › Places): what a page writes in a part, and what an event gives.

let p: PointerTestPlugin;
beforeAll(async () => {
  p = await pointerTestPlugin();
});
afterAll(() => p.dispose());

const Residue45 = MS.struct.generator.atomGroups({ 'residue-test': MS.core.rel.eq([MS.ammp('auth_seq_id'), 45]) });
const count = (where: Where) => p.plugin.targets.resolve(where).count;
const run = (id: string, args: object) => p.plugin.commands.run(id as never, args as never) as Promise<any>;
const why = (input: unknown) => {
  try {
    p.plugin.targets.resolve(input as Where);
  } catch (e) {
    return (e as Error).message;
  }
  return undefined;
};

describe('a where as a target', () => {
  it('a place in either names, what is around one, MolQL, a list', () => {
    expect(count({ chain: 'A', residue: 45 })).toEqual(count('chain A and resi 45'));
    expect(count({ auth_asym_id: 'A', auth_seq_id: 45 })).toEqual(count('chain A and resi 45'));
    expect(count({ structure: '1cbs' })).toEqual(count('all'));
    expect(count(Residue45)).toEqual(count('resi 45'));
    expect(count({ around: 'ligand', radius: 5 }).residues).toBeGreaterThan(10);
    expect(count({ around: { around: { name: 'REA' }, radius: 3 }, radius: 3 }).residues).toBeGreaterThan(10);
    expect(count([{ residue: 45 }, 'resi 46', Residue45, [{ residues: [50, 51] }]]).residues).toBe(4);
    expect(count([]).atoms).toBe(0);
  });

  it('a list over structures is each one its own part', () => {
    const { targets } = p.plugin;
    const read = (targets as never as { readInput(w: Where): object }).readInput.bind(targets);
    const { structureRef: ref } = p;
    expect(read([{ structure: '1cbs', residue: 45 }, { residue: 46 }])).toMatchObject({ structures: [ref] });
    expect(count([{ structure: '1cbs', residue: 45 }, { residue: 46 }]).residues).toBe(2);
    expect(count({ around: { structure: '1cbs', name: 'REA' }, radius: 5 })).toEqual(
      count({ around: { name: 'REA' }, radius: 5 }),
    );
  });

  it("a pick's place goes straight into a command, and the step says it", async () => {
    const { at, component } = placeOf(p.engine, atomLoci(p.structure, 3))!;
    for (const target of [at, component]) {
      const r = await run('selection.set', { target, granularity: 'element' });
      expect(r.ok, r.message).toBe(true);
      expect(p.plugin.targets.resolve('selection').count.atoms).toBe(1);
    }
    for (const [id, more] of [
      ['focus.set', {}],
      ['highlight.mark', { owner: 'page' }],
      ['hover.set', {}],
    ] as const) {
      const r = await run(id, { target: at, ...more });
      expect([id, r.ok, r.message]).toEqual([id, true, r.message]);
    }
  });

  it("a target's expression is checked as a where's, wherever it is in it", () => {
    const value = MS.struct.generator.atomGroups({ 'residue-test': MS.ammp('auth_seq_id') as any });
    const round: any = MS.struct.generator.atomGroups({});
    round.args['atom-test'] = round;
    let deep: any = Residue45;
    for (let i = 0; i < 3000; i++) deep = MS.struct.modifier.union([deep]);
    for (const [expression, says] of [
      [value, 'is a test, not a number'],
      [round, 'contains itself'],
      [deep, 'nested more than'],
    ] as const) {
      expect(why(expression)).toContain(says);
      const select = { expression };
      for (const s of [select, { combine: 'union', of: [select] }, { around: select, radius: 5 }])
        expect(why({ select: s })).toContain(says);
    }
    expect(count({ select: { expression: Residue45 } } as never)).toEqual(count('resi 45'));
  });

  it('is said in words, never as data', () => {
    const words = (w: Where) => targetWords(w, nodeWords(p.plugin.models.scene));
    expect(words({ chain: 'A', residue: 45 })).toBe('residue 45 of chain A');
    expect(words({ chain: 'A', residue: 52, insertion: 'A', name: 'ARG', atom: 'CA' })).toBe('ARG 52A CA of chain A');
    expect(words({ auth_asym_id: 'A', beg_auth_seq_id: 4, end_auth_seq_id: 9 })).toBe('residues 4-9 of chain A');
    expect(words({ chain: 'A', residues: [4, { from: 7, to: 9 }] })).toBe('residues 4, 7-9 of chain A');
    expect(words({ around: 'ligand', radius: 5 })).toBe('within 5 Å of ligand');
    expect(words(Residue45)).toBe('the query');
    expect(words(['ligand', { chain: 'B' }, { name: 'ZN' }, 'water'])).toBe('ligand, chain B, ZN and 1 more');
    expect(words({ structure: '1CBS' })).toBe('1CBS');
  });

  it('is told from a target by its own keys: of both or of neither is refused with the line to write', () => {
    expect(why({ chain: 'A', select: { all: true } })).toMatch(/'chain' is of a place and 'select' of a target: write/);
    expect(why({ chain: 'A', structures: 'current' })).toMatch(/'chain' is of a place and 'structures' of a target/);
    expect(why({})).toMatch(/^Not a target: it is empty: write a text/);
    expect(why({ keyword: 'ligand' })).toMatch(/^Not a target: it has keyword: write a text/);
    expect(why({ around: 'ligand' })).toMatch(/radius: undefined is none/);
    expect(why({ around: 'ligand', radius: 5, chain: 'A' })).toMatch(/around a place has no 'chain'/);
    expect(why({ around: { select: { all: true } }, radius: 5 })).toMatch(/write what is in its `select`/);
    expect(why(MS.core.rel.eq([1, 2]))).toMatch(/a value.*residue-test/);
    expect(why(MS.internal.generator.current())).toMatch(/'selection'/);
    expect(why([{ residue: 45 }, 5])).toMatch(/5 is none/);
  });

  it('a wrong one is refused before the run, on its field', async () => {
    expect(await run('selection.set', { target: { chain: 'A', resi: 5 } })).toMatchObject({
      ok: false,
      code: 'invalid',
    });
  });

  it("a structure's number is a viewer's, so a command reads it", () => {
    expect(count('chimerax: #1/A:45')).toEqual(count('resi 45'));
    expect(count(['chimerax: #1/A:45', { residue: 46 }]).residues).toBe(2);
  });
});
