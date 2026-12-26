/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { describe, expect, it } from 'vitest';
import { expressionProblem } from '../molscript.js';

describe('why an expression made in code is not tried', () => {
  const { generator: G, modifier } = MS.struct;

  it('an argument of another type than declared, with what to write', () => {
    expect(expressionProblem(G.atomGroups({ 'residue-test': MS.ammp('auth_seq_id') }))).toBe(
      "Argument 'residue-test' of symbol 'structure-query.generator.atom-groups' is a test, not a number: MS.core.rel.eq([MS.ammp('auth_seq_id'), 45]).",
    );
    expect(expressionProblem(modifier.includeSurroundings({ 0: G.all(), radius: '5' }))).toContain(
      'is a number, not a text: 5',
    );
  });

  it('one that contains itself, or is nested too deep', () => {
    const cyclic: any = modifier.union([]);
    cyclic.args.push(cyclic);
    expect(expressionProblem(cyclic)).toContain('It contains itself');
    let deep = G.all();
    for (let i = 0; i < 100_000; i++) deep = modifier.wholeResidues([deep]);
    expect(expressionProblem(deep)).toContain('nested more than 1000 calls deep');
  });
});
