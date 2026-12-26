/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { MolScriptBuilder as B } from '../builder.js';
import { Expression } from '../expression.js';
import { CustomPropSymbol } from '../symbol.js';
import { SymbolMap } from '../symbol-table.js';
import { Type } from '../type.js';
import { expressionValidationIssues as issues } from '../validation.js';

describe('MolQL syntax and field names', () => {
  it('accepts nested queries, positional arrays/maps, and bare-symbol string values', () => {
    const expression = B.struct.generator.atomGroups({
      'chain-test': B.core.rel.eq({ 0: B.ammp('label_asym_id'), 1: Expression.Symbol('A') }),
      'atom-test': B.core.logic.and([B.core.rel.eq([B.acp('elementSymbol'), B.es('C')])]),
    });
    expect(issues(expression)).toBeUndefined();
    expect(issues(B.re('^C'))).toBeUndefined();
    expect(issues(JSON.parse(JSON.stringify(B.re('^C'))))).toBeUndefined();
  });

  it.each([
    null,
    [],
    {},
    { head: null },
    { head: 'call' },
    { head: { name: 1 } },
    { head: { name: 'core.math.add' }, args: 1 },
  ])('rejects malformed syntax %p', (expression) => expect(issues(expression)).toBeDefined());

  it('rejects unexpected expression fields even in syntax-only mode', () => {
    expect(
      issues({ head: { name: 'custom.call', extra: true }, args: [], arguments: [] }, { syntaxOnly: true })?.join('\n'),
    ).toContain("Unknown application field 'arguments'");
    expect(issues({ name: 'A', args: [] })?.join('\n')).toContain("Unknown symbol field 'args'");
    expect(issues({ head: { name: 'core.math.add' }, args: [Infinity] })?.join('\n')).toContain('Expected a literal');
  });

  it('accepts null and lists of values as arguments (the columns of a table), not as an expression of their own', () => {
    const table = B.struct.type.schemaItem({
      label_asym_id: ['A', null, 'B'],
      label_seq_id: [1, 2, null],
      auth_seq_id: null,
    });
    expect(issues(B.struct.generator.elementSchema([table]))).toBeUndefined();
    expect(issues(JSON.parse(JSON.stringify(B.struct.generator.elementSchema([table]))))).toBeUndefined();
    expect(issues(B.struct.type.schemaItem({ label_seq_id: [1, Infinity] }))?.join('\n')).toContain(
      'expression.args["label_seq_id"][1]: Expected a string, a finite number, a boolean or null in a list of values.',
    );
    expect(issues(B.struct.type.schemaItem({ label_seq_id: [1, [2]] as any }))).toBeDefined();
    expect(issues(B.struct.type.schemaItem({ label_seq_id: [1, { name: 'A' }] as any }))).toBeDefined();
    expect(issues([1, 2])).toBeDefined();
    expect(issues(null)).toBeDefined();
  });

  it('accepts a list of values or null only where the argument can be one', () => {
    // (a list or a missing value is not a boolean)
    expect(issues(B.struct.generator.atomGroups({ 'residue-test': [false] as any }))?.join('\n')).toContain(
      'expression.args["residue-test"]: This argument is not a list of values, or a missing value (null).',
    );
    expect(issues(B.struct.generator.atomGroups({ 'chain-test': null as any }))).toBeDefined();
    expect(issues(B.core.math.add([[1, 2], 1] as any))).toBeDefined();
    // (a list is what a list, a set and a field of an item which can be a column are)
    expect(issues(B.core.type.list([[1, 2], null] as any))).toBeUndefined();
    expect(issues(B.core.type.set([[1, 2]] as any))).toBeUndefined();
    expect(issues(B.struct.type.schemaItem({ label_seq_id: [1, null], label_asym_id: null }))).toBeUndefined();
    // (and of any type)
    expect(issues(B.struct.generator.atomGroups({ 'group-by': [1, 2] as any }))).toBeUndefined();
    // (nothing is known about a symbol which is not looked up)
    expect(issues({ head: { name: 'custom.call' }, args: { x: [1, null] } }, { syntaxOnly: true })).toBeUndefined();
    // (and the elements of the generator are items, not lists)
    expect(issues(B.struct.generator.elementSchema([[1, 2]] as any))).toBeDefined();
  });

  it('rejects unknown nested callable symbols with their paths', () => {
    const expression = B.struct.generator.atomGroups({ 'atom-test': { head: { name: 'unknown' } } });
    expect(issues(expression)?.join('\n')).toContain('expression.args["atom-test"].head.name');
    expect(issues(expression)?.join('\n')).toContain("Unknown callable symbol 'unknown'");
    expect(issues(expression, { syntaxOnly: true })).toBeUndefined();
  });

  it('rejects misspelled and undeclared argument keys', () => {
    expect(issues(B.struct.generator.atomGroups({ 'atom-tset': true } as any))?.join('\n')).toContain(
      "Unknown argument 'atom-tset'",
    );
    expect(issues(B.core.rel.eq([1, 2, 3]))?.join('\n')).toContain("Unknown argument '2'");
    expect(issues(B.core.math.add({ typo: 1 }))?.join('\n')).toContain("Unknown argument 'typo'");
    expect(issues(B.core.math.add({ 0: 1, 1: 2 }))).toBeUndefined();
  });

  it('checks required arguments where asked', () => {
    const needs = (e: unknown) => issues(e, { requiredArguments: true })?.join('\n');
    expect(needs(B.struct.filter.pick({ 0: B.struct.generator.all() }))).toContain("pick' needs 'test'");
    expect(needs(B.struct.generator.atomGroups({ 'atom-test': B.core.rel.eq([1]) }))).toContain("needs '1'");
    expect(needs(B.core.logic.and([]))).toContain('needs an argument');
    expect(needs(B.struct.generator.atomGroups())).toBeUndefined();
    expect(needs(B.struct.combinator.merge([]))).toBeUndefined();
  });

  it('says the name that was meant, and the argument that is undefined', () => {
    expect(issues(B.struct.generator.atomGroups({ 'atom-tset': true } as any))).toEqual([
      expect.stringMatching(/Did you mean 'atom-test'\?$/),
    ]);
    expect(issues(B.struct.generator.atomGroups({ 'atom-test': undefined }))?.[0]).toContain("'atom-test' of symbol");
  });

  describe('argument types, where asked', () => {
    const wrong = (e: unknown) => issues(e, { argumentTypes: true });
    const G = B.struct.generator;
    const residues = (test: any) => G.atomGroups({ 'residue-test': test });
    const seq = B.ammp('auth_seq_id');

    it.each([
      ['a number for a test', residues(seq), "'residue-test'", 'is a test, not a number: MS.core.rel.eq('],
      ['a literal number for a test', residues(5), "'residue-test'", 'is a test, not a number'],
      ['a text for a test', residues('x'), "'residue-test'", 'is a test, not a text'],
      ['a selection for a test', residues(G.all()), "'residue-test'", 'is a test, not a selection'],
      [
        'a text for a number',
        B.struct.modifier.includeSurroundings({ 0: G.all(), radius: '5' }),
        "'radius'",
        'is a number, not a text: 5',
      ],
      [
        'a value for a query',
        B.struct.modifier.union([seq]),
        "'0'",
        'is a selection, not a number: MS.struct.generator.all()',
      ],
      [
        'a text for a regular expression',
        residues(B.core.str.match(['^C', B.ammp('label_atom_id')])),
        "'0'",
        "is a regular expression, not a text: MS.re('^C')",
      ],
      ['a list for a set', residues(B.core.set.has([B.list(1, 2), seq])), "'0'", 'is a set, not a list: MS.set(1, 2)'],
      ['a list of values for a set', residues(B.core.set.has([[1, 2] as any, seq])), "'0'", 'is a set, not a list'],
      ['a selection for a value', residues(B.core.rel.eq([G.all(), 1])), "'0'", 'is a value, not a selection'],
      [
        'a text beside a number',
        residues(B.core.rel.eq([seq, '45'])),
        "'1'",
        "is a text and '0' a number: they are never the same",
      ],
      ['a number among texts', residues(B.core.set.has([B.set('45', '46'), seq])), "'1'", "is a number and '0' a text"],
    ])('%s', (_, e, key, why) => {
      expect(wrong(e)).toHaveLength(1);
      expect(wrong(e)![0]).toContain(`Argument ${key} of symbol '`);
      expect(wrong(e)![0]).toContain(why);
      expect(issues(e)).toBeUndefined();
    });

    it('says nothing where a type is not certain, or fits', () => {
      const custom = CustomPropSymbol('custom', 'any', Type.Any);
      const getSymbol = (name: string) => (name === custom.id ? custom : SymbolMap[name]);
      for (const e of [
        residues(custom()),
        residues(true),
        residues(B.core.ctrl.if([true, false, true])),
        residues(B.core.rel.eq([B.ammp('label_atom_id'), 'CA'])),
        residues(B.core.rel.eq([B.ammp('label_atom_id'), B.atomName('CA')])),
        residues(B.core.rel.eq([B.ammp('label_comp_id'), Expression.Symbol('ALA')])),
        residues(B.core.rel.eq([B.ammp('label_comp_id'), B.core.type.empty()])),
        residues(B.core.rel.gr([B.ammp('auth_asym_id'), 'A'])),
        residues(B.core.rel.eq(['any', 1])),
        residues(B.core.set.has([B.set(1, 'A'), seq])),
        residues(B.core.set.has([B.set(), seq])),
        G.atomGroups({ 'group-by': 0 }),
        G.atomGroups({ 'group-by': B.ammp('residueKey') }),
        G.atomGroups({
          'atom-test': B.core.flags.hasAny([B.ammp('secondaryStructureFlags'), B.core.type.bitflags([2])]),
        }),
        B.struct.type.schemaItem({ label_seq_id: [1, null], label_asym_id: null, auth_asym_id: 'A' }),
        B.struct.combinator.merge([G.all(), B.struct.modifier.wholeResidues([G.rings()])]),
        B.struct.filter.withSameAtomProperties({ 0: G.all(), source: G.all(), property: seq }),
      ])
        expect(issues(e, { argumentTypes: true, getSymbol }), JSON.stringify(e)).toBeUndefined();
    });
  });

  it('says a nesting nothing could follow, before anything recurses', () => {
    const nested = (depth: number) => {
      let e = B.struct.generator.all();
      for (let i = 1; i < depth; i++) e = B.struct.modifier.wholeResidues([e]);
      return e;
    };
    expect(issues(nested(1000))).toBeUndefined();
    for (const depth of [1001, 100_000])
      expect(issues(nested(depth))).toEqual(['expression: It is nested more than 1000 calls deep.']);
    // (met first where it is not deep)
    const shared = nested(700);
    let deep: any = shared;
    for (let i = 0; i < 700; i++) deep = B.struct.modifier.wholeResidues([deep]);
    expect(issues(B.struct.combinator.merge([shared, deep]))?.[0]).toContain('nested more than');
  });

  it('reads an object used many times once, and refuses one that is run without end', () => {
    const doubled = (levels: number) => {
      let e = B.struct.generator.atomGroups({ 'atom-tset': true } as any);
      for (let i = 0; i < levels; i++) e = B.struct.combinator.merge([e, e]);
      return e;
    };
    expect(issues(doubled(10))).toHaveLength(1);
    expect(issues(doubled(60))?.[0]).toContain('uses its own parts again so often');
    const many = Array.from({ length: 30_000 }, () => B.struct.generator.all());
    expect(issues(B.struct.combinator.merge(many))).toBeUndefined();
  });

  it('does not check required arguments, value types, result types, or runtime support', () => {
    expect(issues(B.struct.filter.pick({}))).toBeUndefined();
    expect(issues(B.struct.generator.atomGroups({ 'atom-test': 'a string' }))).toBeUndefined();
    expect(issues(B.core.math.add([1, 2]))).toBeUndefined();
    expect(issues(B.core.ctrl.fn([1]))).toBeUndefined();
  });

  it('accepts explicitly supplied custom symbol definitions', () => {
    const custom = CustomPropSymbol('custom', 'value', Type.Num);
    const expression = B.core.rel.eq([custom(), 1]);
    expect(issues(expression)).toBeDefined();
    expect(
      issues(expression, { getSymbol: (name) => (name === custom.id ? custom : SymbolMap[name]) }),
    ).toBeUndefined();
  });

  it('rejects cycles without rejecting shared expression objects', () => {
    const expression: any = B.core.math.add([]);
    expression.args.push(expression);
    expect(issues(expression)?.join('\n')).toContain('It contains itself');
    const shared = B.ammp('label_asym_id');
    expect(issues(B.core.rel.eq([shared, shared]))).toBeUndefined();
  });

  it('rejects sparse argument arrays and properties lost during JSON serialization', () => {
    expect(issues(B.core.math.add(new Array(1)))?.join('\n')).toContain('expression.args["0"]');
    const args: any = [1];
    args.typo = 2;
    expect(issues(B.core.math.add(args), { syntaxOnly: true })?.join('\n')).toContain("Unknown array field 'typo'");
  });
});

describe('a text that a property has as a list', () => {
  it('is matched and joined, as the engine runs it', () => {
    const description = B.ammp('entityDescription');
    const check = (test: Expression) =>
      issues(B.struct.generator.atomGroups({ 'entity-test': test }), { requiredArguments: true, argumentTypes: true });
    expect(check(B.core.str.match([B.re('RETINOIC'), description]))).toBeUndefined();
    expect(check(B.core.str.match([B.re('R'), B.core.str.concat([description])]))).toBeUndefined();
    expect(check(B.core.str.match([B.re('R'), 5 as any]))?.join()).toContain('not a number');
  });
});
