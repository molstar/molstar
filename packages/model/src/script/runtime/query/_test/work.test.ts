/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { beforeAll, describe, expect, it } from 'vitest';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import { transpiler as pymol } from '@molstar/struct-query-language/transpilers/pymol/parser';
import { transpiler as vmd } from '@molstar/struct-query-language/transpilers/vmd/parser';
import {
  isTooMuchTogether,
  QueryContext,
  QueryTurns,
  QueryWork,
  Structure,
  StructureQuery,
  StructureSelection,
} from '@molstar/model/model/structure';
import { countedFile } from '../../../_test/count.js';
import { compile } from '../compiler.js';

// What a query costs, and that asking less finds the same.

/** (as a document has it: no pattern of it is code's own) */
const copy = (e: Expression): Expression => JSON.parse(JSON.stringify(e));
const { rel, str, logic, set, type } = MS.core;
const atoms = (key: string, test: Expression) => MS.struct.generator.atomGroups({ [key]: test });
const m = MS.ammp as (name: string) => Expression;

const run = (e: Expression, s: Structure, work?: QueryWork) =>
  StructureSelection.unionStructure(compile(copy(e), work)(new QueryContext(s, { work })) as StructureSelection);
const setOf = (s: Structure) => new Set(s.units.flatMap((u) => Array.from(u.elements, (e) => `${u.id}:${e}`)));

let seed = 7;
const below = (n: number) => {
  seed = (Math.imul(seed, 1103515245) + 12345) & 0x7fffffff;
  return (seed >> 8) % n;
};
const of = <T>(xs: readonly T[]) => xs[below(xs.length)];

const textOf = (file: string) =>
  readFileSync(new URL(`../../../../../../../data/examples/${file}`, import.meta.url), 'utf8');
async function structureOf(text: string) {
  const parsed = await CIF.parseText(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0]).run();
  return trajectory.frameCount > 1
    ? Structure.ofTrajectory(trajectory, SyncRuntimeContext)
    : Structure.ofModel(trajectory.representative);
}

type Made = { readonly query: Expression; readonly is: (s: Structure) => Set<string> };

/** One test alone, asked of each atom; what it selects is what the rest is held to. */
const leaf = (): Expression => of(isCoarse ? Coarse : [...Coarse, ...Atomic])();
/** (of atoms alone: any other property throws for a sphere) */
let isCoarse = false;
const Coarse = [
  () => rel.eq([m('label_asym_id'), of(['A', 'B', 'C'])]),
  () => str.match([MS.re(of(['a', 'protein', 'q']), 'i'), m('entityDescription')]),
  () => rel.eq([m('entityType'), of(['polymer', 'water'])]),
];
const Atomic = [
  () => rel.eq([m('auth_asym_id'), of(['A', 'B', 'C'])]),
  () => rel.eq([m('auth_seq_id'), below(140)]),
  () => set.has([type.set([below(140), below(140), 'x']), m('auth_seq_id')]),
  () => rel.gr([m('auth_seq_id'), below(140)]),
  () => rel.eq([m('label_atom_id'), of(['CA', 'N', 'O', 'P'])]),
  () => str.match([MS.re(of(['^C', 'A$', '^[NO]$', 'Q'])), m('label_atom_id')]),
  () => str.match([MS.re(of(['^A', 'E$', 'HOH'])), m('label_comp_id')]),
  () => str.match([MS.re('1$'), type.str([m('auth_seq_id')])]),
  () => rel.gr([m('B_iso_or_equiv'), below(60)]),
];
const Kept = new Map<string, Set<string>>();
const made = (depth: number): Made => {
  const kind = depth ? below(7) : 0;
  if (kind < 2) {
    const test = leaf();
    const query = atoms('atom-test', test);
    const is = (s: Structure) => {
      const key = `${s.hashCode} ${s.elementCount} ${JSON.stringify(query)}`;
      if (!Kept.has(key)) Kept.set(key, setOf(run(query, s)));
      return Kept.get(key)!;
    };
    return { query, is };
  }
  const parts = Array.from({ length: 2 + below(3) }, () => made(depth - 1));
  const queries = parts.map((p) => p.query);
  const any = (s: Structure) => new Set(parts.flatMap((p) => [...p.is(s)]));
  const all = (s: Structure) => parts.map((p) => p.is(s)).reduce((a, b) => new Set([...a].filter((x) => b.has(x))));
  if (kind < 5) return { query: MS.struct.combinator.merge(queries), is: any };
  return { query: queries.reduce((a, by) => MS.struct.modifier.intersectBy({ 0: a, by })), is: all };
};

describe('a query written another way', () => {
  // (atoms of one model; of several; spheres among them)
  it.each([
    ['1cbs_updated.cif', 200],
    ['1grm_updated.cif', 40],
    ['ihm-coarse-8zzh.cif', 40],
  ])('selects what its parts say, %s', async (file, count) => {
    const structure = await structureOf(textOf(file));
    isCoarse = file.startsWith('ihm');
    for (let i = 0; i < count; i++) {
      const { query, is } = made(1 + below(3));
      expect([...setOf(run(query, structure))].sort(), JSON.stringify(query)).toEqual([...is(structure)].sort());
    }
  });

  it('asks tests of any level, in any order, and of atoms alone', async () => {
    const { structure } = await countedFile('1cbs_updated.cif');
    const pairs: [Expression, Expression][] = [
      [atoms('residue-test', rel.eq([m('auth_seq_id'), 5])), atoms('residue-test', rel.eq([m('auth_seq_id'), 6]))],
      [atoms('chain-test', rel.eq([m('auth_asym_id'), 'A'])), atoms('atom-test', rel.eq([m('label_atom_id'), 'CA']))],
      [atoms('entity-test', rel.eq([m('entityType'), 'water'])), atoms('residue-test', rel.gr([m('auth_seq_id'), 9]))],
    ];
    for (const [a, b] of pairs) {
      const [of, by] = [setOf(run(a, structure)), setOf(run(b, structure))];
      const both = [...of].filter((x) => by.has(x)).sort();
      expect([...setOf(run(MS.struct.modifier.intersectBy({ 0: a, by: b }), structure))].sort()).toEqual(both);
      expect(setOf(run(MS.struct.combinator.merge([a, b]), structure))).toEqual(new Set([...of, ...by]));
    }
  });

  it('keeps the sets of more atoms apart', async () => {
    const { structure } = await countedFile('1cbs_updated.cif');
    const residues = MS.struct.generator.atomGroups({
      'residue-test': rel.inRange([m('auth_seq_id'), 5, 9]),
      'group-by': MS.struct.atomProperty.macromolecular.residueKey(),
    });
    const sets = (e: Expression) =>
      StructureSelection.structureCount(compile(copy(e))(new QueryContext(structure)) as StructureSelection);
    expect(sets(residues)).toBe(5);
    expect(sets(MS.struct.combinator.merge([residues, residues]))).toBe(5);
    expect(
      sets(MS.struct.combinator.merge([residues, atoms('atom-test', rel.eq([m('auth_seq_id'), 5]))])),
    ).toBeGreaterThan(5);
  });
});

describe('a query run in parts', () => {
  it('finds what it finds in one go, and stops where a turn is due', async () => {
    const structure = await structureOf(textOf('1cbs_updated.cif'));
    isCoarse = false;
    const near = MS.struct.modifier.includeSurroundings({
      0: atoms('residue-test', rel.eq([m('auth_seq_id'), 200])),
      radius: 5,
      'as-whole-residues': true,
    });
    const bonded = MS.struct.modifier.includeConnected({ 0: near, 'layer-count': 2 });
    const sets = MS.struct.generator.atomGroups({ 'group-by': MS.struct.atomProperty.macromolecular.residueKey() });
    const picked = MS.struct.filter.pick({ 0: sets, test: rel.gr([MS.struct.atomSet.atomCount(), 6]) });
    const all = MS.struct.generator.all();
    const heavy = [
      near,
      bonded,
      sets,
      picked,
      MS.struct.filter.within({ 0: sets, target: near, 'max-radius': 4 }),
      MS.struct.modifier.exceptBy({ 0: all, by: near }),
      MS.struct.modifier.expandProperty({ 0: near, property: m('label_comp_id') }),
      MS.struct.combinator.merge([sets, near]),
      MS.struct.modifier.union([sets]),
      pymol('byres (name CA) around 3'),
    ];
    for (let i = 0; i < 60; i++) heavy.push(made(1 + below(3)).query);
    let stops = 0;
    for (const e of heavy) {
      const turns = new QueryTurns();
      const query = compile(copy(e)) as StructureQuery;
      const parts = StructureQuery.parts(query, new QueryContext(structure, { turns }));
      turns.isDue = true;
      let part = parts.next();
      for (; !part.done; part = parts.next()) {
        stops++;
        // (a turn at a time: due again at once)
        turns.taken();
        turns.isDue = true;
      }
      const whole = query(new QueryContext(structure));
      expect(StructureSelection.structureCount(part.value), JSON.stringify(e)).toBe(
        StructureSelection.structureCount(whole),
      );
      expect(setOf(StructureSelection.unionStructure(part.value))).toEqual(
        setOf(StructureSelection.unionStructure(whole)),
      );
    }
    expect(stops).toBeGreaterThan(1000);
  });
});

/** Of so many chains, residues and atoms: each chain an entity, as in a ribosome. */
function madeCif(chains: number, residues: number, names: readonly string[]) {
  const id = (c: number) => `${String.fromCharCode(65 + (c % 26))}${Math.floor(c / 26)}`;
  const comps = ['ALA', 'GLY', 'LEU', 'SER', 'LYS'];
  const out = ['data_MADE', 'loop_', '_entity.id', '_entity.type', '_entity.pdbx_description'];
  for (let c = 0; c < chains; c++) out.push(`${c + 1} polymer '50S ribosomal protein L${c + 1}'`);
  out.push('loop_');
  for (const f of ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id'])
    out.push(`_atom_site.${f}`);
  for (const f of ['label_entity_id', 'label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_seq_id', 'auth_asym_id'])
    out.push(`_atom_site.${f}`);
  let n = 0;
  for (let c = 0; c < chains; c++)
    for (let r = 1; r <= residues; r++)
      for (let a = 0; a < names.length; a++) {
        const at = `${a % 4}.0 ${r * 4}.0 ${c * 9 + (a >> 2)}.0`;
        out.push(`ATOM ${++n} ${names[a][0]} ${names[a]} . ${comps[r % 5]} ${id(c)} ${c + 1} ${r} ${at} ${r} ${id(c)}`);
      }
  return `${out.join('\n')}\n`;
}

describe('the work of queries', () => {
  it('counts the calls, not only the letters; one with too many is not begun', async () => {
    const { structure } = await countedFile('1cbs_updated.cif');
    const compared = (n: number) =>
      atoms('atom-test', logic.and(Array.from({ length: n }, (_, i) => rel.neq([m('id'), 1e7 + i]))));
    const work = new QueryWork();
    expect(run(compared(10), structure, work).elementCount).toBe(structure.elementCount);
    // (three calls a comparison, about a step each)
    expect(work.steps).toBeGreaterThan(structure.elementCount * 10);
    expect(() => run(compared(20_000), structure)).toThrow(/^The query asks and compares too much/);
    const first = atoms('atom-test', rel.eq([MS.core.math.add(Array.from({ length: 200_000 }, () => m('id'))), 1]));
    const begun = new QueryWork();
    expect(() => run(first, structure, begun)).toThrow(/^The query asks and compares too much/);
    expect(begun.steps).toBeLessThan(100_000);
  });

  it('of one load is one; another has its own', async () => {
    const { structure } = await countedFile('1cbs_updated.cif');
    const heavy = (i: number) =>
      atoms('atom-test', logic.and(Array.from({ length: 1200 }, (_, k) => rel.neq([m('id'), 1e7 + i + k]))));
    const work = new QueryWork();
    const said: string[] = [];
    for (let i = 0; i < 40; i++) {
      try {
        run(heavy(i), structure, work);
      } catch (e) {
        said.push((e as Error).message);
      }
    }
    expect(said.length).toBeGreaterThan(5);
    expect(said.length).toBeLessThan(35);
    expect(said.every(isTooMuchTogether)).toBe(true);
    expect(run(heavy(0), structure, new QueryWork()).elementCount).toBe(structure.elementCount);
    expect(run(heavy(0), structure).elementCount).toBe(structure.elementCount);
  });

  describe('of a scene of the size of a ribosome', { tags: ['medium'] }, () => {
    let structure: Structure;
    beforeAll(async () => {
      const names = ['N', 'CA', 'C', 'O', 'CB', 'CG', 'CD', 'CE', 'NZ', 'OXT', 'CD1', 'CD2'];
      structure = await structureOf(madeCif(55, 360, names));
      expect(structure.elementCount).toBe(237_600);
    });
    /** What a load may take of a structure so large, the page having its turns. */
    const Most = 40_000_000 + 10_000 * 237_600;
    const Tenth = Most / 10;

    const Honest: [string, (i: number) => Expression][] = [
      ['residue number', (i) => atoms('atom-test', rel.eq([m('auth_seq_id'), i % 360]))],
      [
        'residue number, as text',
        (i) => atoms('atom-test', str.match([MS.re(`^${i}$`), type.str([m('auth_seq_id')])])),
      ],
      ['entity name', (i) => atoms('atom-test', str.match([MS.re(`protein L${i}$`, 'i'), m('entityDescription')]))],
      ['atom name', (i) => atoms('atom-test', str.match([MS.re(`^C[A-Z]?${i % 9}$`), m('label_atom_id')]))],
      ['PyMOL', (i) => pymol(`chain A${i % 3} and name C*`)],
      ['PyMOL, a list', (i) => pymol(`resi ${i}+${i + 1} or resn ALA and name CA`)],
    ];
    it.each(Honest)('five hundred parts by %s are all made, with room for ten times', (_, part) => {
      const work = new QueryWork();
      // (a fifth of them: the work grows with their number)
      for (let i = 0; i < 100; i++) run(part(i), structure, work);
      expect(work.steps * 5).toBeLessThan(Tenth);
    });

    it.each([
      ['VMD protein', () => vmd('protein')],
      ['PyMOL byres … around', (i: number) => pymol(`byres (chain A${i} and resi ${i + 1}-${i + 9}) around 5`)],
    ])('three hundred parts by %s are all made', (_, part) => {
      const work = new QueryWork();
      for (let i = 0; i < 6; i++) run(part(i), structure, work);
      expect(work.steps * 50).toBeLessThan(Most);
    });

    it('five hundred comparisons for each atom end; where that is known before, they are not begun', () => {
      const numbers = Array.from({ length: 500 }, (_, i) => i);
      const compared = logic.or(numbers.map((i) => rel.gr([m('id'), 1e7 + i])));
      expect(() => run(atoms('atom-test', compared), structure)).toThrow(/^The query asks and compares too much/);
      const work = new QueryWork();
      const added = rel.eq([MS.core.math.add(numbers.map(() => m('id'))), 1]);
      expect(() => run(atoms('atom-test', added), structure, work)).toThrow(/^The query asks and compares too much/);
      expect(work.steps).toBeLessThan(100_000);
    });
  });
});
