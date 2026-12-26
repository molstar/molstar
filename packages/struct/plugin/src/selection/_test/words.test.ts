/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's words (plugin › Selection, Words): where, then how many; one residue by its name; in author
// numbering with insertion codes; several structures each named; the first three ranges then "+N more"; the summary,
// the history and the hover's line over several residues in them; 10,000 residues worded from their runs.

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { SymmetryOperator } from '@molstar/core/math/geometry/symmetry-operator';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { Selection } from '../../features/selection/index.js';
import { Superposition } from '../../features/superposition/index.js';
import { QueryLanguages } from '../languages.js';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { StructTargetReader } from '../reader.js';
import { lociWords } from '../words.js';

type Atom = [
  group: string,
  atom: string,
  comp: string,
  asym: string,
  entity: number,
  seq: string,
  auth: string,
  n: string,
];

/**
 * Chain A: ALA 20–70 (N, CA, C; 45A an insertion after 45), HEM 501 (four atoms), HOH 601–603; chain B: ALA 1–10.
 * Label numbers count from 1 per chain.
 */
function wordsCif(): string {
  const atoms: Atom[] = [];
  const residue = (
    asym: string,
    entity: number,
    comp: string,
    seq: string,
    auth: string,
    n: string,
    names: string[],
  ) => {
    for (const name of names) atoms.push([entity === 1 ? 'ATOM' : 'HETATM', name, comp, asym, entity, seq, auth, n]);
  };
  let seq = 1;
  for (let n = 20; n <= 70; n++) {
    residue('A', 1, 'ALA', `${seq++}`, 'A', `${n}`, ['N', 'CA', 'C']);
    if (n === 45) residue('A', 1, 'ALA', `${seq++}`, 'A', '45A', ['N', 'CA', 'C']);
  }
  for (let n = 1; n <= 10; n++) residue('B', 1, 'ALA', `${n}`, 'B', `${n}`, ['N', 'CA', 'C']);
  // chain C: 10, 11, 13 (12 missing), 100, 1001 (a jump); chain D: 22, 23, 23A, 23B, 24 (insertion codes); chain E:
  // 30, 31 twice (ALA and SER: microheterogeneity), 32
  for (const [i, n] of ['10', '11', '13', '100', '1001'].entries()) residue('E', 1, 'ALA', `${i + 1}`, 'C', n, ['CA']);
  for (const [i, n] of ['22', '23', '23A', '23B', '24'].entries()) residue('F', 1, 'ALA', `${i + 1}`, 'D', n, ['CA']);
  for (const [i, [comp, n]] of [
    ['ALA', '30'],
    ['ALA', '31'],
    ['SER', '31'],
    ['ALA', '32'],
  ].entries())
    residue('G', 1, comp, `${i < 3 ? Math.min(i + 1, 2) : 3}`, 'E', n, ['CA']);
  residue('C', 2, 'HEM', '.', 'A', '501', ['FE', 'C1', 'C2', 'C3']);
  for (let n = 601; n <= 603; n++) residue('D', 3, 'HOH', '.', 'A', `${n}`, ['O']);
  return cif('WORDS', atoms);
}

/** One chain of `count` one-atom residues (ALA 1…count). */
function longCif(count: number): string {
  const atoms: Atom[] = [];
  for (let n = 1; n <= count; n++) atoms.push(['ATOM', 'CA', 'ALA', 'A', 1, `${n}`, 'A', `${n}`]);
  return cif('LONG', atoms);
}

function cif(id: string, atoms: Atom[]): string {
  const lines = [
    `data_${id}`,
    `_entry.id ${id}`,
    'loop_',
    '_entity.id',
    '_entity.type',
    '1 polymer',
    '2 non-polymer',
    '3 water',
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id'])
      .concat(['pdbx_PDB_ins_code', 'pdbx_PDB_model_num'])
      .map((c) => `_atom_site.${c}`),
  ];
  atoms.forEach(([group, atom, comp, asym, entity, seq, auth, n], i) => {
    const m = /^(-?\d+)([A-Z]?)$/.exec(n)!;
    const x = (i * 1.5).toFixed(1);
    // (off one line: atoms on it do not say how they are turned, and a superposition refuses them)
    const [y, z] = [(i % 2) / 2, ((i >> 1) % 2) / 2];
    lines.push(
      `${group} ${i + 1} ${atom[0]} ${atom} ${comp} ${asym} ${entity} ${seq} ${x} ${y} ${z} ${auth} ${m[1]} ${m[2] || '?'} 1`,
    );
  });
  return `${lines.join('\n')}\n`;
}

let p: SceneTestPlugin;
let one: string;
let two: string;
let targets: StructTargetReader;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Superposition] });
  one = (await load1cbs(p.engine, 'one', wordsCif())).structure;
  two = (await load1cbs(p.engine, 'two', wordsCif())).structure;
  targets = (p.plugin as unknown as { targets: StructTargetReader }).targets;
});
afterAll(() => p.dispose());

/** The summary's words after selecting `address` in the structures given (the first by default). */
async function said(address: string, structures = [one]): Promise<string> {
  await p.run('selection.clear');
  await p.run('selection.set', { target: { structures, select: { address } }, granularity: 'element' });
  return p.models.selection.summary.value.label;
}

describe('the selection’s words: where, then how many', () => {
  it('ranges by chain, then the count', async () => {
    expect(await said('A:23-38, A:52-60, B:7')).toBe('A 23–38, 52–60 · B 7 · 26 residues');
  });

  it('the first three ranges, then how many more', async () => {
    expect(await said('A:21, A:23, A:25, A:27, A:29, B:2, B:4')).toBe('A 21, 23, 25 · +4 more ranges · 7 residues');
    expect(await said('A:21, A:23, A:25, A:27')).toBe('A 21, 23, 25 · +1 more range · 4 residues');
    // a component's name: the ranges, never "+N more": the first one, "…" where more follow
    expect(p.models.selection.summary.value.name).toBe('A 21… · 4 residues');
    expect(await said('A:23-38')).toBe('A 23–38 · 16 residues');
    expect(p.models.selection.summary.value.name).toBe('A 23–38 · 16 residues');
  });

  it('one residue by its name, chain and atoms; a ligand by its name and number', async () => {
    expect(await said('A:23')).toBe('ALA 23 A (3 atoms)');
    expect(await said('A:501')).toBe('HEM 501 A');
  });

  it('atoms of one residue: the residue, then how many; one atom by its name', async () => {
    expect(await said('A:23.N, A:23.CA')).toBe('ALA 23 A · 2 atoms');
    expect(await said('A:23.CA')).toBe('ALA 23 A · atom CA');
  });

  it('author numbers with insertion codes; non-polymers by name among a chain’s ranges', async () => {
    expect(await said('A:45A')).toBe('ALA 45A A (3 atoms)');
    expect(await said('A:44-46')).toBe('A 44–46 · 4 residues');
    expect(await said('A:37-38, A:501')).toBe('A 37–38, HEM 501 · 3 residues');
    expect(await said('A:601-603')).toBe('A HOH 601–603 · 3 residues');
  });

  it('several structures each named; the panel’s part per structure its own words', async () => {
    expect(await said('A:23-24', [one, two])).toBe('WORDS A 23–24 · WORDS (2) A 23–24 · 4 residues');
    expect(p.models.selection.byStructure.value.get(two)?.words).toBe('A 23–24 · 2 residues');
  });

  it('the history’s entries and the status words say it the same way', async () => {
    await said('A:23-38');
    const r = await p.run('selection.clear');
    expect(p.models.selection.previous.value[0].label).toBe('A 23–38 · 16 residues');
    expect((await p.run('selection.previous')).message).toBe('Restored A 23–38 · 16 residues');
    expect(r.changed).toBe(true);
  });

  it('a gap in the numbering starts a range: a missing residue, a jump; insertion codes go on; one number is one', async () => {
    expect(await said('C:10-1001')).toBe('C 10–11, 13, 100 · +1 more range · 5 residues');
    const loci = targets.resolveLoci({ structures: [one], select: { address: 'C:10-1001' } }).loci.get(one)!;
    expect(lociWords(loci, { atoms: 5, residues: 5, chains: 1 }, 'auth', 2)).toBe(
      'C 10–11, 13 · more ranges · 5 residues',
    );
    expect(await said('D:22-24')).toBe('D 22–24 · 5 residues');
    expect(await said('D:23A-23B')).toBe('D 23A–23B · 2 residues');
    expect(await said('D:23B-24')).toBe('D 23B–24 · 2 residues');
    // two residues of one number (microheterogeneity): one residue in the words
    expect(await said('E:30-32')).toBe('E 30–32 · 3 residues');
    expect(await said('E:31')).toBe('ALA 31 E (2 atoms)');
  });

  it('a moved structure (superposed) is its chains as they are: no operator in its words', async () => {
    const away = Mat4.mul(
      Mat4(),
      Mat4.fromTranslation(Mat4(), [30, -10, 5]),
      Mat4.fromRotation(Mat4(), 1.1, [0, 1, 0]) as never,
    );
    await p.run('structure.transform', { structure: two, matrix: away });
    await p.run('superposition.by-atoms', {
      reference: one,
      target: { structures: [one, two], select: { address: 'A:20-40' } },
    });
    expect(await said('A:23-24, B:7', [two])).toBe('A 23–24 · B 7 · 3 residues');
    // a symmetry or assembly copy beside another: its operator named
    const s = p.engine.state.data.cells.get(two)!.obj!.data as Structure;
    const unit = s.units[0];
    const copy = (id: number, name: string) =>
      unit.applyOperator(
        id,
        SymmetryOperator.create(name, Mat4.fromTranslation(Mat4(), [id * 40, 0, 0]), {
          assembly: { id: '1', operId: id, operList: [`${id}`] },
        }),
      );
    const assembly = Structure.create([copy(0, 'ASM-1'), copy(1, 'ASM-2')]);
    const loci = StructureElement.Loci(
      assembly,
      assembly.units.map((u) => ({ unit: u, indices: OrderedSet.ofBounds(0 as never, 3 as never) })),
    );
    expect(lociWords(loci, { atoms: 6, residues: 2, chains: 2 }, 'auth', 3)).toMatch(/^A \(ASM-1\) .* · A \(ASM-2\) /);
  });

  it('words kept with their numbering are made again when it changes', async () => {
    expect(await said('A:23-24')).toBe('A 23–24 · 2 residues');
    const config = (p.plugin as unknown as { config: { targets: { numbering: 'auth' | 'label' } } }).config;
    const part = p.models.selection.byStructure.value.get(one)!;
    expect(part.words).toBe('A 23–24 · 2 residues');
    config.targets.numbering = 'label';
    try {
      expect(p.models.selection.summary.value.label).toBe('A 4–5 · 2 residues');
      expect(part.words).toBe('A 4–5 · 2 residues');
    } finally {
      config.targets.numbering = 'auth';
    }
    expect(part.words).toBe('A 23–24 · 2 residues');
  });

  it('in label numbering where asked (the hover’s line: `config.targets.numbering`)', () => {
    const r = targets.resolveLoci({ structures: [one], select: { address: 'A:23-24, B:7' } });
    const loci = r.loci.get(one)!;
    const count = { atoms: 9, residues: 3, chains: 2 };
    expect(lociWords(loci, count, 'label')).toBe('A 4–5 · B 7 · 3 residues');
    expect(lociWords(loci, count)).toBe('A 23–24 · B 7 · 3 residues');
  });
});

describe('the words of a large selection', () => {
  itWithin(
    '10,000 residues: their runs walked once (every other one: 5,000 ranges), the words built well under a second',
    async (within) => {
      const long = (await load1cbs(p.engine, 'long', longCif(10_000))).structure;
      const every = targets.resolveLoci({ structures: [long], select: { all: true } });
      const odd = targets.resolveLoci({
        structures: [long],
        select: {
          expression: {
            head: { name: 'structure-query.generator.atom-groups' },
            args: {
              'residue-test': {
                head: { name: 'core.rel.eq' },
                args: [
                  {
                    head: { name: 'core.math.mod' },
                    args: [{ head: { name: 'structure-query.atom-property.macromolecular.auth_seq_id' } }, 2],
                  },
                  1,
                ],
              },
            },
          },
        },
      });
      await p.run('selection.clear');
      p.models.selection.apply('set', every, 'element');
      expect(within(isBounded(within) ? 50 : 1000, () => p.models.selection.summary.value.label)).toBe(
        'A 1–10000 · 10000 residues',
      );
      p.models.selection.apply('set', odd, 'element');
      expect(within(isBounded(within) ? 50 : 1000, () => p.models.selection.summary.value.label)).toBe(
        'A 1, 3, 5 · +4997 more ranges · 5000 residues',
      );
      await p.run('structure.remove', { structure: long });
    },
    60_000,
  );
});
