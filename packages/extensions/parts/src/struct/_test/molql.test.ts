/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureElement } from '@molstar/model/model/structure';
import { StructureSelectionQueries } from '@molstar/engine/state/queries/structure/catalog';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import {
  color,
  definePart,
  distance,
  focus,
  label,
  type Part,
  show,
  structure,
  superpose,
  type Where,
  words,
} from '../parts.js';
import { Page, textCanvas } from './page.js';

// A place in MolQL, as the builder gives it (`_spec` §4).

let page: Page | undefined;
textCanvas(beforeEach, afterEach);
afterEach(async () => {
  await page?.close();
  page = undefined;
});
const open = async () => (page = await Page.open());
const told = async (...parts: Part[]) =>
  (await page!.show(structure('1cbs', ...parts))).issues.map(({ message, hint }) =>
    hint ? `${message} | ${hint}` : message,
  );

const { generator, modifier } = MS.struct;
const { rel } = MS.core;
const residue = (n: number) => generator.atomGroups({ 'residue-test': rel.eq([MS.ammp('auth_seq_id'), n]) });
const named = (name: string) => generator.atomGroups({ 'residue-test': rel.eq([MS.ammp('auth_comp_id'), name]) });
const atom = (n: number, name: string) =>
  generator.atomGroups({
    'residue-test': rel.eq([MS.ammp('auth_seq_id'), n]),
    'atom-test': rel.eq([MS.ammp('label_atom_id'), name]),
  });

const nested = (levels: number, args: (e: Where) => Where[]) => {
  let e = generator.all();
  for (let i = 0; i < levels; i++) e = MS.struct.combinator.merge(args(e) as never);
  return e;
};

describe('MolQL is a place', () => {
  it('in every part: the document has it as it is, once', async () => {
    const p = await open();
    const rea = named('REA');
    await p.shown(
      structure('1cbs', show('sticks', rea), color('red', rea), label('Here', rea), focus(rea, { radius: 0 })),
    );
    expect(p.nodes('component')[0].params!.selector).toEqual({ molql: rea });
    expect(p.primitives('label')).toHaveLength(1);
    expect(p.primitives('label')[0].position).toEqual({ molql: rea });
  });

  it('as the ends of a distance, the middle of what is around, one of a list', async () => {
    const p = await open();
    await p.shown(
      structure(
        '1cbs',
        distance(atom(132, 'NE'), { residue: 200, atom: 'O1' }),
        show('sticks', { around: named('REA'), radius: 4 }),
        show('ball_and_stick', [residue(111), 'resi 132', { residue: 134 }]),
      ),
    );
    expect(p.primitives('distance_measurement')).toHaveLength(1);
    const said = await p.show(structure('1cbs', show('sticks', [residue(111), residue(999)])));
    expect(said.issues[0].message).toMatch(/MolQL \(structure-query\.generator.* is not in 1CBS; the rest is as said$/);
  });

  it('selects what the text of the same does', async () => {
    const p = await open();
    const atoms = async (where: Where) => {
      await p.shown(structure('1cbs', label({ each: 'residue' }, where)));
      return p.primitives('label').map((l) => l.position);
    };
    const near = modifier.includeSurroundings({ 0: named('REA'), radius: 4, 'as-whole-residues': true });
    expect(await atoms(near)).toEqual(await atoms({ around: 'resn REA', radius: 4 }));
    const helix = generator.atomGroups({
      'residue-test': MS.core.flags.hasAny([
        MS.ammp('secondaryStructureFlags'),
        MS.struct.type.secondaryStructureFlags(['helix']),
      ]),
    });
    expect((await atoms(helix)).length).toBeGreaterThan(5);
  });

  it('as a word, in superpose, in the args of a part of ones own', async () => {
    const p = await open();
    const seen: string[] = [];
    const own = definePart<Where>({
      name: 'own',
      async make({ run, structure: s }, where) {
        const r = await run('component.add', { structures: [s.ref], target: where, label: 'Site' });
        seen.push(String(r.ok));
      },
    });
    const chain = generator.atomGroups({ 'chain-test': rel.eq([MS.ammp('auth_asym_id'), 'A']) });
    await p.shown(
      words({ name: 'pocket', select: residue(111), about: 'Holds it' }),
      structure({ entry: '1cbs', ref: 'a' }, show('sticks', 'pocket'), own(residue(111))),
      structure({ entry: '1cbs', ref: 'b' }, superpose('a', { from: chain, to: chain })),
    );
    expect(seen).toEqual(['true']);
  });

  it('the same expression again changes nothing', async () => {
    const p = await open();
    await p.shown(structure('1cbs', show('sticks', named('REA'))));
    const before = p.cells().map((c) => c.transform.version);
    await p.shown(structure('1cbs', show('sticks', named('REA'))));
    expect(p.cells().map((c) => c.transform.version)).toEqual(before);
  });

  it('nor does it with its arguments in another order', async () => {
    const p = await open();
    const [chain, residue] = [true, rel.eq([MS.ammp('auth_comp_id'), 'REA'])];
    const one = generator.atomGroups({ 'chain-test': chain, 'residue-test': residue });
    const other = generator.atomGroups({ 'residue-test': residue, 'chain-test': chain });
    await p.shown(structure('1cbs', show('sticks', one), label('Here', one)));
    const before = p.cells().map((c) => c.transform.version);
    await p.shown(structure('1cbs', show('sticks', other), label('Here', other)));
    expect(p.cells().map((c) => c.transform.version)).toEqual(before);
  });
});

describe('what is wrong in it is an issue of its part', () => {
  it.each<[string, () => Where, RegExp]>([
    [
      'a symbol nothing has',
      () => ({ head: { name: 'structure-query.generator.atom-group' } }),
      /^show\('sticks', MolQL \(.*\): .*Unknown callable symbol .*Did you mean 'structure-query.generator.atom-groups'\?/,
    ],
    [
      'an argument it has not',
      () => generator.atomGroups({ 'resid-test': true } as never),
      /Unknown argument 'resid-test'.*Did you mean 'residue-test'\?/,
    ],
    [
      'an argument left out',
      () => modifier.includeSurroundings({ 0: named('REA') }),
      /include-surroundings' needs 'radius'/,
    ],
    ['one left out deep inside', () => generator.atomGroups({ 'atom-test': rel.eq([1]) }), /'core.rel.eq' needs '1'/],
    [
      'a number for a test',
      () => generator.atomGroups({ 'residue-test': MS.ammp('auth_seq_id') }),
      /'residue-test' of symbol '.*atom-groups' is a test, not a number: MS\.core\.rel\.eq/,
    ],
    [
      'a text for a number',
      () => modifier.includeSurroundings({ 0: named('REA'), radius: '5' }),
      /'radius' of symbol '.*' is a number, not a text: 5/,
    ],
    ['a text beside a number', () => residue('45' as never), /is a text and '0' a number: they are never the same/],
    ['no selection', () => rel.eq([MS.ammp('auth_seq_id'), 1]), /is a value, not a selection.*atomGroups/],
    ['a symbol nothing runs', () => modifier.unionBy({ 0: named('REA'), by: named('REA') }), /is not implemented/],
    ['what a person selected', () => MS.internal.generator.current(), /'selection'/],
    [
      'an argument that came out undefined',
      () => generator.atomGroups({ 'chain-test': undefined }),
      /Argument 'chain-test' of symbol 'structure-query.generator.atom-groups' is undefined/,
    ],
  ])('%s', async (_, where, message) => {
    await open();
    const issues = await told(show('cartoon', 'polymer'), show('sticks', where()));
    expect(issues).toHaveLength(1);
    expect(issues[0]).toMatch(message);
    expect(issues[0]).not.toMatch(/Cannot read|expression\b.*:/);
  });

  it('a word of it', async () => {
    await open();
    const issues = await told(
      words({ name: 'pocket', select: modifier.includeSurroundings({ 0: named('REA') }), about: 'Near it' }),
    );
    expect(issues[0]).toMatch(/^words\(…\): .*needs 'radius'/);
  });

  it('nothing there', async () => {
    await open();
    expect((await told(show('sticks', named('HEM'))))[0]).toMatch(/^show\('sticks', MolQL .*: no such place in 1CBS/);
  });

  it('no argument at all is everything, as the builder has it', async () => {
    const p = await open();
    await p.shown(structure('1cbs', show('sticks', generator.atomGroups())));
  });
});

describe('what is meant as one is refused with the line to write', () => {
  const loci = StructureElement.Loci({} as never, []);
  it.each<[string, () => unknown, string]>([
    [
      'a query of 5.x',
      () => show('sticks', { language: 'vmd', expression: 'resname REA' } as never),
      "'vmd: resname REA'",
    ],
    [
      'MolScript of 5.x',
      () => focus({ language: 'mol-script', expression: '(sel.atom.all)' } as never),
      "'molscript: (sel.atom.all)'",
    ],
    ['PyMOL of 5.x', () => color('red', { language: 'pymol', expression: 'resn REA' } as never), "'resn REA'"],
    ['the function', () => show('sticks', generator.all as never), 'MS.struct.generator.all()'],
    [
      'a function inside',
      () => show('sticks', generator.atomGroups({ 'atom-test': MS.struct.atomProperty.core.elementSymbol as never })),
      'MS.struct.atomProperty.core.elementSymbol()',
    ],
    ['a loci', () => label('x', loci as never), 'StructureElement.Loci.toExpression(loci)'],
    ['a query of the engine', () => show('sticks', StructureSelectionQueries.ligand as never), '.expression'],
    ['a selector of MolViewSpec', () => show('sticks', { molql: generator.all() } as never), '.molql'],
    [
      'one that contains itself',
      () => {
        const e = modifier.union([]) as { args: unknown[] };
        e.args.push(e);
        return show('sticks', e as never);
      },
      'It contains itself.',
    ],
    [
      'one nested without end',
      () =>
        show(
          'sticks',
          nested(100_000, (e) => [e]),
        ),
      'more than 1000 calls deep',
    ],
    ['one of its own parts again and again', () => focus(nested(60, (e) => [e, e])), 'use each part once'],
    ['a word', () => words({ name: 'w', select: generator.all as never, about: '' }), 'MS.struct.generator.all()'],
    ['among the parts', () => structure('1cbs', generator.all() as never), "show('sticks', MolQL)"],
  ])('%s', (_, make, line) => {
    expect(make).toThrow(expect.objectContaining({ code: 'struct.parts.not-a-part' }));
    expect(make).toThrow(line);
  });
});
