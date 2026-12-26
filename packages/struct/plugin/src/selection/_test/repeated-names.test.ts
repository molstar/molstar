/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Atoms that share their whole name (plugin › Selection, Structures change; Measurements, Another entry): an SDF's, a
// MOL2's or an XYZ's carbons, waters without numbers. Measured on the atoms picked; the file read again gives the same
// ones back; another count, another molecule or another protein under the same id gives none. No DOM.

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../load/types.js';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { pickTarget } from '../pick.js';
import { fakeFont } from './font.js';
import { type NumberedChain, numberedCif } from './numbered.js';

beforeAll(fakeFont);
afterAll(() => {
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

let p: StructPluginInternals | undefined;
let structure: string;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function run(id: string, args: object = {}) {
  const r = await p!.commands.run(id as never, args as never);
  if (!r.ok) throw new Error(`${id}: ${r.message}`);
  await p!.settle();
  return r.value as any;
}
async function load(data: string, format: string) {
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features!,
    replace: true,
  })) as StructPluginInternals;
  structure = ((await run('data.load-data', { data, format })) as LoadResult).structures[0];
}
async function replace(text: string) {
  const { data } = p!.host.engine.state;
  const raw = [...data.cells.values()].find((c) => typeof (c.transform.params as any)?.data === 'string')!;
  const params = { ...(raw.transform.params as object), data: text };
  await p!.host.engine.runTask(data.updateTree(data.build().to(raw.transform.ref).update(params)));
  await p!.settle();
}
/** The atom at a place in the file, as a pick gives it: exactly. */
function pick(index: number) {
  const s = p!.models.scene.structureData(structure)!;
  for (const unit of s.units) {
    const i = (unit.elements as ArrayLike<number>).length ? Array.from(unit.elements as any).indexOf(index) : -1;
    if (i < 0) continue;
    const loci = StructureElement.Loci(s, [{ unit, indices: new Int32Array([i]) as never }]);
    return {
      structures: [structure],
      select: { bundle: StructureElement.Bundle.fromLoci(loci), structureHash: `${s.hashCode}` },
    };
  }
  throw new Error(`no atom ${index}`);
}
const indexOf = (target: any) => {
  const at: number[] = [];
  for (const l of p!.targets.resolveLoci(target).loci.values())
    StructureElement.Loci.forEachLocation(l, (x) => void at.push(x.element));
  return at;
};
const measured = async () => {
  const [{ value, points, madeOn, why }] = await run('measurement.list');
  return { value: value?.normalize('NFKC'), at: points.flatMap((x: any) => indexOf(x.target)), madeOn, why };
};
const measure = (a: number, b: number) => run('measurement.add-distance', { a: pick(a), b: pick(b) });

/** Atoms on a line, 2 Å apart. */
const line = (names: string) => [...names].map((el, i) => ({ el, x: i * 2 }));
const sdf = (
  names: string,
  bonds = line(names)
    .slice(1)
    .map((_, i) => [i + 1, i + 2]),
) =>
  [
    'mol',
    '  made up',
    '',
    `${`${names.length}`.padStart(3)}${`${bonds.length}`.padStart(3)}  0  0  0  0  0  0  0  0999 V2000`,
    ...line(names).map(
      ({ el, x }) =>
        `${x.toFixed(4).padStart(10)}${'0.0000'.padStart(10)}${'0.0000'.padStart(10)} ${el}   0  0  0  0  0`,
    ),
    ...bonds.map(([a, b]) => `${`${a}`.padStart(3)}${`${b}`.padStart(3)}  1  0  0  0  0`),
    'M  END',
    '$$$$',
    '',
  ].join('\n');
const mol2 = (names: string) =>
  [
    '@<TRIPOS>MOLECULE',
    'mol',
    ` ${names.length} ${names.length - 1} 1`,
    'SMALL',
    'NO_CHARGES',
    '',
    '@<TRIPOS>ATOM',
    ...line(names).map(({ el, x }, i) => `${i + 1} ${el} ${x.toFixed(4)} 0.0000 0.0000 ${el}.3 1 UNK 0.0000`),
    '@<TRIPOS>BOND',
    ...line(names)
      .slice(1)
      .map((_, i) => `${i + 1} ${i + 1} ${i + 2} 1`),
    '',
  ].join('\n');
const xyz = (names: string) =>
  [names.length, 'mol', ...line(names).map(({ el, x }) => `${el} ${x} 0 0`), ''].join('\n');
/** Waters that all have one number. */
const waters = (n: number) =>
  [
    'data_W',
    '_entry.id W',
    'loop_',
    '_entity.id',
    '_entity.type',
    '1 water',
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id'],
    ...['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'],
  ]
    .map((l, i) => (i > 6 ? `_atom_site.${l}` : l))
    .concat(
      line('O'.repeat(n)).map(({ x }, i) => `HETATM ${i + 1} O O HOH A 1 . ${x} 0 0 A . 1`),
      '',
    )
    .join('\n');

describe.each<[string, (names: string) => string]>([
  ['sdf', sdf],
  ['mol2', mol2],
  ['xyz', xyz],
  ['mmcif', (names) => waters(names.length)],
])('%s: atoms that share a name', (format, file) => {
  it('measured on those picked; the same with the file read again; none with another count', async () => {
    await load(file('CCCCCC'), format);
    await measure(1, 4);
    expect(await measured()).toMatchObject({ value: '6.00 Å', at: [1, 4] });
    await run('hover.set', { target: pick(3), surface: 'command' });
    await run('focus.set', { target: pick(3) });
    await run('selection.set', { target: pick(3), granularity: 'element' });
    await replace(`${file('CCCCCC')}\n`);
    expect(await measured()).toMatchObject({ value: '6.00 Å', at: [1, 4] });
    expect(indexOf(p!.models.hover.current.value!.target)).toEqual([3]);
    expect(indexOf((await run('focus.history'))[0])).toEqual([3]);
    expect(indexOf(p!.models.selection.asTarget())).toEqual([3]);
    await replace(file('CCCCC'));
    expect(await measured()).toMatchObject({ value: undefined, at: [] });
    await replace(file('CCCCCC'));
    expect(await measured()).toMatchObject({ value: '6.00 Å', at: [1, 4] });
  });
});

it('another molecule of the same id and atoms, bonded otherwise: none of its atoms', async () => {
  await load(sdf('CCOC'), 'sdf');
  await measure(0, 3);
  expect(await measured()).toMatchObject({ value: '6.00 Å' });
  await replace(
    sdf('CCOC', [
      [1, 2],
      [2, 3],
      [2, 4],
    ]),
  );
  expect(await measured()).toMatchObject({ value: undefined, at: [] });
});

describe('an id that two files share', () => {
  const Letters = ['ALA', 'GLY', 'SER', 'LEU', 'LYS', 'GLU', 'VAL', 'THR'];
  /** A protein of 40 residues, `by` its own. */
  const protein = (by: number, more: Partial<NumberedChain> = {}): NumberedChain => ({
    label: 'A',
    residues: 40,
    comp: (i) => (i === 9 || i === 12 ? 'ALA' : Letters[(i * i * by + i * 3 + by) % 8]),
    ...more,
  });
  const at = (address: string) => ({ structures: [structure], select: { address } });
  const file = (...chains: NumberedChain[]) => numberedCif({ id: 'model', chains });

  it('another protein: another entry; a few residues changed or gone: the same', async () => {
    await load(file(protein(1)), 'mmcif');
    await run('measurement.add-distance', { a: at('A:9.CA'), b: at('A:12.CA') });
    await replace(file(protein(5, { y: 3 })));
    expect(await measured()).toMatchObject({ value: undefined, madeOn: 'model', why: 'made on model' });
    const same = protein(1);
    const changed = (i: number) => (i === 20 || i === 30 ? 'TRP' : same.comp!(i));
    await replace(file(protein(1, { comp: changed, without: [1, 2, 25] })));
    expect(await measured()).toMatchObject({ value: '11.40 Å' });
  });

  it('a residue put in near the end, those after it numbered anew: not the one that has its number now', async () => {
    const c = protein(1);
    // 37 and 38 are of one kind: the next at the number of the one before it
    const comp = (i: number) => (i === 37 || i === 38 ? 'ALA' : c.comp!(i));
    await load(file({ ...c, comp }), 'mmcif');
    await run('measurement.add-distance', { a: at('A:9.CA'), b: at('A:38.CA') });
    await replace(file({ ...c, residues: 41, comp: (i) => (i < 34 ? comp(i) : i === 34 ? 'TRP' : comp(i - 1)) }));
    expect(await measured()).toMatchObject({ value: undefined });
  });

  it('two chains whose letters are changed over: not the other’s residues', async () => {
    const two = (a: number, b: number) => file(protein(a), protein(b, { label: 'B' }));
    await load(two(1, 5), 'mmcif');
    await run('measurement.add-distance', { a: at('A:9.CA'), b: at('A:12.CA') });
    await replace(two(5, 1));
    expect(await measured()).toMatchObject({ value: undefined });
  });
});

it('ligands of one number, told by the file’s chain alone: not the one left under another letter', async () => {
  const chain = numberedCif({ chains: [{ label: 'A', residues: 20 }] });
  const polymer = chain.replace('1 polymer\n', '1 polymer\n2 non-polymer\n');
  // C1 and C2 of each, by the file's chain: at 100, 200 …
  const ligands = (...of: [label: string, x: number][]) =>
    polymer +
    of.flatMap(([l, x]) => [1, 2].map((n) => `HETATM ${x + n} C C${n} LIG ${l} 2 . ${x + n} 0 0 A 200 1\n`)).join('');
  const at = (address: string) => ({ structures: [structure], select: { address } });
  await load(ligands(['L', 100], ['M', 200]), 'mmcif');
  await run('measurement.add-distance', { a: at('label:M.C1'), b: at('label:M.C2') });
  expect(await measured()).toMatchObject({ value: '1.00 Å' });
  await replace(ligands(['X', 100]));
  expect(await measured()).toMatchObject({ value: undefined });
  await replace(ligands(['M', 200]));
  expect(await measured()).toMatchObject({ value: '1.00 Å' });
});

describe('a water that gets its hydrogens', () => {
  const water = (h: boolean) => {
    const atoms = [0, 1, 2].flatMap((n) => [
      ['O', n + 1, n * 10],
      ...(h
        ? [
            ['H1', n + 1, n * 10 + 1],
            ['H2', n + 1, n * 10 + 1.5 * n],
          ]
        : []),
    ]);
    const head = waters(1).split('\n').slice(0, -2);
    const row = ([name, n, x]: (string | number)[], i: number) =>
      `HETATM ${i + 1} ${`${name}`[0]} ${name} HOH A 1 . ${x} 0 0 A ${n} 1`;
    return [...head, ...atoms.map(row), ''].join('\n');
  };

  it('its O picked, or typed: the O', async () => {
    await load(water(false), 'mmcif');
    await measure(0, 1);
    await run('measurement.add-distance', {
      a: { structures: [structure], select: { address: 'A:1' } },
      b: { structures: [structure], select: { address: 'A:3' } },
    });
    await run('focus.set', { target: pick(1) });
    await run('selection.set', { target: pick(1), granularity: 'element' });
    await replace(water(true));
    const values = (await run('measurement.list')).map((m: any) => m.value?.normalize('NFKC'));
    expect(values).toEqual(['10.00 Å', '20.00 Å']);
    expect(indexOf((await run('focus.history'))[0])).toEqual([3]);
    expect(indexOf(p!.models.selection.asTarget())).toEqual([3]);
  });

  it('picked as a residue: the residue', async () => {
    await load(water(false), 'mmcif');
    const residue = (i: number) => {
      const s = p!.models.scene.structureData(structure)!;
      const loci = StructureElement.Loci(s, [{ unit: s.units[0], indices: new Int32Array([i]) as never }]);
      return pickTarget(p!.host.engine, loci, 'residue')!;
    };
    await run('measurement.add-distance', { a: residue(0), b: residue(1) });
    await run('focus.set', { target: residue(1) });
    await run('selection.set', { target: pick(1), granularity: 'residue' });
    await replace(water(true));
    expect((await measured()).at).toEqual([0, 1, 2, 3, 4, 5]);
    expect(indexOf((await run('focus.history'))[0])).toEqual([3, 4, 5]);
    expect(indexOf(p!.models.selection.asTarget())).toEqual([3, 4, 5]);
  });
});

it('what a session has that does not read is as nothing: the measurement is of the structure there', async () => {
  await load(numberedCif({ chains: [{ label: 'A', residues: 20 }] }), 'mmcif');
  const at = (address: string) => ({ structures: [structure], select: { address } });
  await run('measurement.add-distance', { a: at('A:9.CA'), b: at('A:12.CA') });
  const { data } = p!.host.engine.state;
  const tagged = () =>
    [...data.cells.values()].find((c) => c.transform.tags?.some((t) => t.startsWith('made-on:')))!.transform;
  const kinds = [
    '',
    'x',
    'null',
    '1',
    '{}',
    '{"is":1}',
    '{"is":"num x"}',
    '{"is":"num x","of":"N","places":{"at":[{}]}}',
  ];
  for (const bad of [
    ...kinds,
    '{"is":"num x","of":"N","places":{"at":[{"m":1,"op":"","l":"A","a":"A","r":[{"n":9}]}]}}',
  ]) {
    const { ref, tags } = tagged();
    const b = data.build();
    b.to(ref).untag([...tags!]);
    b.to(ref).tag(['a', 'b'].map((k) => `made-on:${k}:${bad}`));
    await p!.host.engine.runTask(data.updateTree(b));
    expect(tagged().tags).toEqual([`made-on:a:${bad}`, `made-on:b:${bad}`]);
    const { bytes } = await run('session.save');
    await run('session.clear', { confirm: true });
    await run('session.open', { data: bytes });
    expect(tagged().tags).toContain(`made-on:a:${bad}`);
    expect(await measured(), bad).toMatchObject({ value: '11.40 Å' });
  }
});

it('a whole chain that lacks a residue: the residue by its name', async () => {
  const chain = { label: 'A', residues: 90 };
  await load(numberedCif({ chains: [chain] }), 'mmcif');
  await run('measurement.add-label', { target: { structures: [structure], select: { address: 'A' } } });
  await replace(numberedCif({ chains: [{ ...chain, without: [77] }] }));
  expect(await measured()).toMatchObject({ why: 'ALA 77 · A is not in the structure' });
});
