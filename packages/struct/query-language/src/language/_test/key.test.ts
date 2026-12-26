/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { MolScriptBuilder as B } from '../builder.js';
import { expressionKey, sortedExpression } from '../key.js';

it('sortedExpression: equal expressions are the same JSON', () => {
  const { generator } = B.struct;
  const a = generator.atomGroups({ 'residue-test': true, 'atom-test': B.core.rel.eq([1, 2]) });
  const b = generator.atomGroups({ 'atom-test': B.core.rel.eq([1, 2]), 'residue-test': true });
  expect(JSON.stringify(sortedExpression(a))).toBe(JSON.stringify(sortedExpression(b)));
  expect(sortedExpression(a)).toEqual(a);
});

describe('expressionKey', () => {
  const G = B.struct.generator;

  it('is the same for the same expression: fields in any order, objects shared or not', () => {
    const test = () => B.core.rel.eq([B.ammp('auth_seq_id'), 45]);
    const a = G.atomGroups({ 'residue-test': test(), 'chain-test': true });
    expect(expressionKey(G.atomGroups({ 'chain-test': true, 'residue-test': test() }))).toBe(expressionKey(a));
    const shared = test();
    expect(expressionKey([shared, shared])).toBe(expressionKey([test(), test()]));
  });

  it('differs where the expressions do', () => {
    const keys = [
      G.all(),
      G.atomGroups(),
      G.atomGroups({ 'residue-test': true }),
      G.atomGroups({ 'residue-test': 'true' }),
      G.atomGroups({ 'residue-test': undefined }),
      [1, 2],
      [2, 1],
      { 0: 1, 1: 2 },
      '#0',
      [{}],
      ['#0', {}],
      [{}, {}],
      NaN,
      null,
      undefined,
    ].map(expressionKey);
    expect(new Set(keys).size).toBe(keys.length);
  });

  it('costs its parts, however often they are used', () => {
    let e = G.all();
    for (let i = 0; i < 200; i++) e = B.struct.combinator.merge([e, e]);
    expect(expressionKey(e).length).toBeLessThan(200 * 200);
  });
});
