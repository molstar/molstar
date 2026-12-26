/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import * as parts from '../index.js';
import { flat, layOut } from '../scene/layout.js';
import { formatOf, readSource } from '../scene/source.js';

// The values (`_spec` §2, §3): what throws and what it says, what a text reads as, the list's laws.

const { angle, background, color, distance, focus, label, mvs, Parts, show, structure, words } = parts;

describe('what is written first', () => {
  // the line as an agent guesses it, and what the message must have in it
  const said: [string, () => unknown, string][] = [
    ["show('ribbon')", () => show('ribbon' as never), 'there is cartoon'],
    ["show('Cartoon')", () => show('Cartoon' as never, 'polymer'), "did you mean 'cartoon'"],
    ["show('balls-and-sticks')", () => show('balls-and-sticks' as never), "did you mean 'ball_and_stick'"],
    ['show(…, { colour })', () => show('cartoon', 'polymer', { colour: 'red' } as never), "did you mean 'color'"],
    ["label('ligand')", () => (label as (t: string) => unknown)('ligand'), "label('ligand', 'ligand')"],
    ["label({ … }, 'text')", () => label({ residue: 5 } as never, 'text'), 'The text first'],
    ['{ resi: 45 }', () => color('red', { resi: 45 } as never), '{ residue: 45 }'],
    ["{ resn: 'REA' }", () => focus({ resn: 'REA' } as never), "{ name: 'REA' }"],
    ['color(fn)', () => color((() => 'red') as never), 'rows.map'],
    ['color({ rows })', () => color({ rows: [] } as never), 'rows.map'],
    ['focus()', () => (focus as () => unknown)(), "focus('ligand')"],
    ['distance(a)', () => (distance as (a: string) => unknown)('a'), 'between 2 atoms'],
    ['{ around } alone', () => show('sticks', { around: 'ligand' } as never), 'radius: 5'],
    ["structure('1cbs', 'cartoon')", () => structure('1cbs', 'cartoon' as never), 'is not a part'],
    ['structure({ id })', () => structure({ id: '1cbs' } as never), "has no 'id'"],
    ['structure({ format })', () => structure({ format: 'pdb' } as never), 'one of entry, url and data'],
    [
      "superpose('1cbr', '1cbs')",
      () => parts.superpose('1cbr', '1cbs' as never),
      "structure('1cbr', superpose('1cbs'))",
    ],
    [
      "show('sticks', a, b)",
      () => (show as any)('sticks', 'chain A', 'resi 5'),
      "show('sticks', 'chain A and resi 5')",
    ],
    ["color('red', a, b)", () => (color as any)('red', 'chain A', 'resi 5'), "color('red', 'chain A and resi 5')"],
    ["color('resi 45', 'red')", () => color('resi 45', 'red'), "color('red', 'resi 45')"],
    [
      "show(…, 'red')",
      () => (show as any)('cartoon', 'polymer', 'red'),
      "show('cartoon', 'polymer', { color: 'red' })",
    ],
    ['show(…, { color: 5 })', () => show('cartoon', 'polymer', { color: 5 } as never), '5 is no color'],
    ["structure('1cbs', { format })", () => structure('1cbs', { format: 'pdb' } as never), "Write: structure('1cbs')"],
    ['structure({ entry, format })', () => structure({ entry: '1cbs', format: 'pdb' } as never), "leave 'format' out"],
    ['color(…, { opacity })', () => (color as any)('red', 'chain A', { opacity: 0.2 }), "show('cartoon', 'chain A', {"],
    ['label(…, a, b)', () => (label as any)('Here', 'chain A', 'resi 5'), "label('Here', 'chain A and resi 5')"],
    ['focus(a, b)', () => (focus as any)('chain A', 'resi 5'), "focus('chain A and resi 5')"],
    ['background(a, b)', () => (background as any)('white', 'black'), "background('white')"],
    ['{ around, chain }', () => show('sticks', { around: 'ligand', radius: 4, chain: 'A' } as never), "no 'chain'"],
    [
      "show('sticks', { colour })",
      () => show('sticks', { color: 'red', opacty: 1 } as never),
      "did you mean 'opacity'",
    ],
    [
      "structure('1cbs', { type })",
      () => structure('1cbs', { type: 'model' } as never),
      "structure({ entry: '1cbs', type: 'model' })",
    ],
    ["structure('1cbs', '1crn')", () => structure('1cbs', '1crn' as never), "structure('1cbs'), structure('1crn')"],
    ["structure('1cbs', 'cartoon')", () => structure('1cbs', 'cartoon' as never), "show('cartoon')"],
    ["structure('1cbs', 'ligand')", () => structure('1cbs', 'ligand' as never), "show('sticks', 'ligand')"],
    ["structure('1cbs', 'white')", () => structure('1cbs', 'white' as never), "background('white')"],
    [
      'structure(…, { theme })',
      () => structure('1cbs', { theme: 'chain-id' } as never),
      "color({ theme: 'chain-id' })",
    ],
    ['structure({ url, data })', () => structure({ url: './a.pdb', data: 'x' } as never), 'one of entry, url and data'],
    ['definePart(…)', () => parts.definePart({} as never), 'A function that returns parts'],
    ['words(a text)', () => words('pocket' as never), 'is no word'],
    ['background()', () => background(undefined as never), "background('white')"],
  ];
  it.each(said)('%s throws with the line to write', (_, write, line) => expect(write).toThrow(line));

  it('does not compile either', () => {
    const { mount } = parts;
    const written = [
      // @ts-expect-error a text is a structure's, or the address of a document
      () => mount('app', '1cbs'),
      () => mount('app', structure('1cbs'), { readAs: 'host' }),
      () => mount('app', './scene.mvsj'),
      // @ts-expect-error a file is read or given
      () => structure({ url: './a.pdb', data: 'x' }),
      // @ts-expect-error one place
      () => color('red', 'chain A', 'resi 5'),
      () => show('sticks', { residues: [1, { from: 5, to: 9 }, '12-14'] }),
    ];
    expect(written).toHaveLength(6);
  });

  it('options with no place before them are of everything', () => {
    expect(show('cartoon', { color: 'red' })).toEqual(show('cartoon', ...([] as []), { color: 'red' }));
    expect(show('cartoon', { color: 'red' })).not.toHaveProperty('isGiven');
    expect(show('cartoon', undefined, { color: 'red' })).toHaveProperty('isGiven');
  });

  it("what is no part is refused with the parts' line; a document among them too", async () => {
    const scene = Parts.open({ plugin: () => Promise.reject(new Error('not asked')), origin: 'host' });
    const why = (v: unknown) => scene.show([v as never], {}).then(String, (e: Error) => e.message);
    expect(await why(['1cbs'])).toContain("structure('1cbs')");
    expect(await why([structure('1cbs'), 'white'])).toContain("background('white')");
    expect(await why([{ entry: '1cbs', type: 'model' }])).toContain("structure({ entry: '1cbs', type: 'model' })");
    expect(await why([{ theme: 'chain-id' }])).toContain("color({ theme: 'chain-id' })");
    expect(await why([{ structure: '1cbs' }])).toContain("structure('1cbs')");
    expect(await why([structure('1cbs'), mvs({ url: './a.mvsj' })])).toContain('a scene of its own');
    const other = { ...show('cartoon'), [Symbol.for('molstar.part')]: 2 };
    expect(await why([other])).toContain('two copies');
  });
});

describe('what a structure reads', () => {
  const origin = (s: Parameters<typeof readSource>[0]) => readSource(s).origin;
  it.each([
    ['1cbs', 'pdb'],
    ['1CBS ', 'pdb'],
    ['pdb_00001cbs', 'pdb'],
    ['PDBDEV_00000012', 'pdb-ihm'],
    ['AF-P04637-F1', 'afdb'],
    ['AF-P04637-F1-model_v4', 'afdb'],
    ['AF-0000000066074510', 'afdb'],
  ])('%s is an entry of %s', (text, source) => expect(origin(text)).toMatchObject({ entry: { source } }));

  it.each([
    ['./my.cif', 'mmcif'],
    ['my.pdb', 'pdb'],
    ['https://files.rcsb.org/download/1cbs.bcif', 'bcif'],
    ['https://x.org/a/MODEL.PDB.GZ', 'pdb'],
    ['/data/run.ent.gz?token=a.b#x', 'pdb'],
    ['https://x.org/ligand.sdf?v=1.2', 'sdf'],
  ])('%s is a file, %s', (url, format) => expect(origin(url)).toEqual({ url, format }));

  it('a name that says no format asks for it, and never says the address', () => {
    for (const url of ['https://x.org/get?id=5&file=a.pdb', 'https://x.org/v1/model', 'https://x.org/a.gz']) {
      expect(formatOf(url)).toBeUndefined();
      expect(() => readSource(url)).toThrow("format: 'pdb'");
    }
    expect(() => readSource('https://x.org/secret/model?key=abc')).toThrow(/^(?!.*(?:secret|abc))/);
    expect(origin({ url: 'https://x.org/model', format: 'cif' })).toMatchObject({ format: 'mmcif' });
    expect(() => readSource({ url: './a.cif', format: 'cfi' })).toThrow('there is mmcif');
    expect(() => readSource({ data: 'ATOM' })).toThrow('What is the data?');
  });

  it('an accession and a word say what to write', () => {
    expect(() => readSource('P04637')).toThrow("structure('AF-P04637-F1')");
    expect(() => readSource('hemoglobin')).toThrow("'1cbs'");
  });

  it('an entry and a file show their assembly, a prediction its model; the file as it is on request', () => {
    expect(readSource('1cbs').type).toBe('assembly');
    expect(readSource('./a.pdb').type).toBe('assembly');
    expect(readSource('AF-P04637-F1').type).toBe('model');
    expect(readSource({ entry: '1cbs', type: 'model' }).type).toBe('model');
    expect(readSource({ entry: '1cbs', assembly_id: '2' }).assembly).toBe('2');
  });
});

describe('a list of parts', () => {
  const [a, b, c] = [structure('1cbs', show('cartoon')), color('red'), focus('ligand')];
  it('is a monoid: nothing is nothing, grouping never matters, order does', () => {
    expect(flat([null, false, undefined, []])).toEqual([]);
    expect(flat([[a, b], c])).toEqual(flat([a, [b, [c, null]]]));
    expect(layOut([[a, [b]], c])).toEqual(layOut([a, b, c]));
    expect(flat([b, c])).not.toEqual(flat([c, b]));
  });

  it('a structure is known by what it reads, not by what is said of it or where it stands', () => {
    const name = (...p: parts.Part[]) => layOut(p).structures.map((s) => s.name);
    expect(name(a)).toEqual(name(structure({ entry: '1cbs' }), b));
    expect(name(structure('1crn'), a)[1]).toBe(name(a)[0]);
    expect(name(structure({ entry: '1cbs', type: 'model' }))).not.toEqual(name(a));
  });

  it('angles and distances are of parts of one kind', () => {
    const [x, y, z] = ['N', 'CA', 'C'].map((atom) => ({ residue: 5, atom }));
    expect(angle(x, y, z, { color: 'red' })).toMatchObject({ kind: 'angle', ends: [x, y, z] });
    expect(distance(x, y)).toMatchObject({ kind: 'distance', ends: [x, y], options: {} });
  });
});
