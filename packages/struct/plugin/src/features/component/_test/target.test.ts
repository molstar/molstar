/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { compileAddress, readTarget, toExpression } from '../target.js';

describe('targets a component reads', () => {
  it('reads keywords (with their aliases), all, a node and a MolScript query', () => {
    expect(readTarget('ions')).toEqual({ select: { keyword: 'ion' } });
    expect(readTarget('all')).toEqual({ select: { all: true } });
    expect(readTarget('@abc')).toEqual({ select: { node: 'abc' } });
    expect(readTarget('(sel.atom.all)')).toEqual({ select: { query: '(sel.atom.all)', language: 'mol-script' } });
  });

  it('a keyword no component type has is refused', () => {
    expect(() => compileAddress({ keyword: 'nope' }, () => undefined)).toThrow(
      expect.objectContaining({ code: 'struct.target.unknown-keyword' }),
    );
  });

  it('a stored static type with no query cannot be combined', () => {
    expect(() => toExpression({ name: 'static', params: 'atomic-het' })).toThrow(
      expect.objectContaining({ code: 'struct.target.cannot-combine' }),
    );
    expect(toExpression({ name: 'static', params: 'ligand' })).toBeTypeOf('object');
  });
});

describe('a node a target names', () => {
  it('a structure is all of it, a component its target, anything else not-found', () => {
    expect(compileAddress({ node: 's' }, () => 'structure')).toEqual({ name: 'static', params: 'all' });
    expect(compileAddress({ node: 'c' }, () => ({ select: { keyword: 'water' } }))).toEqual({
      name: 'static',
      params: 'water',
    });
    expect(() => compileAddress({ node: 'nope' }, () => undefined)).toThrow(
      expect.objectContaining({ code: 'struct.scene.not-found' }),
    );
  });
});
