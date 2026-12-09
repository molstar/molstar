/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Relative addresses (_spec/README.md "Addresses", Relative addresses): the grammar, read only where a reader asks for
// it; the atoms, printed canonically, equal and hashed by their text; and resolution against a holder. Expected
// patterns are written out by hand, never printed by the code under test.

import { describe, expect, it } from 'vitest';
import {
  type AddressPattern,
  address,
  hashNode,
  exactAddress,
  isAddressAtom,
  isExactAddress,
  matchesAddress,
  type Node,
  parseAddress,
  printAddressAtom,
  printPattern,
  resolveRelative,
  selectAddress,
  valuesEqual,
} from '../index.js';
import { patternIssue } from '../address.js';

const rel = (text: string) => parseAddress(text, { relative: true });
const codes = (r: { issues: readonly { code: string }[] }) => r.issues.map((i) => i.code);

describe('the relative grammar', () => {
  it('reads every form of the grammar, with its up count and segments', () => {
    const cases: [string, AddressPattern][] = [
      ['.', { segments: [], subtree: false, up: 0 }],
      ['./a', { segments: ['a'], subtree: false, up: 0 }],
      ['./a/b', { segments: ['a', 'b'], subtree: false, up: 0 }],
      ['..', { segments: [], subtree: false, up: 1 }],
      ['../c', { segments: ['c'], subtree: false, up: 1 }],
      ['../../c', { segments: ['c'], subtree: false, up: 2 }],
      ['../../..', { segments: [], subtree: false, up: 3 }],
      ['./*', { segments: [], subtree: true, up: 0 }],
      ['../*', { segments: [], subtree: true, up: 1 }],
      ['../a/*', { segments: ['a'], subtree: true, up: 1 }],
      ['../a/(r :to 2 :from 1)', { segments: ['a', { kind: 'r', params: { to: 2, from: 1 } }], subtree: false, up: 1 }],
    ];
    for (const [text, want] of cases) expect(rel(text), text).toEqual({ pattern: want, issues: [] });
  });

  it('prints canonically: a form keys sorted, the up steps as written', () => {
    expect(printPattern(rel('../a/(r :to 2 :from 1)').pattern!)).toBe('../a/(r :from 1 :to 2)');
    expect(printPattern({ segments: [], subtree: false, up: 0 })).toBe('.');
    expect(printPattern({ segments: ['x'], subtree: true, up: 2 })).toBe('../../x/*');
    expect(printPattern({ segments: ['x'], subtree: false })).toBe('/x');
  });

  it('refuses what the grammar does not hold', () => {
    for (const t of ['./', '../', './..', '../a/..', './.', '.../a', '.a', '..x', './a//b', '.././a', '/a/./b', '/..'])
      expect(rel(t).pattern, t).toBeUndefined();
  });

  it('is repr.tree.address.relative where a reader does not ask for it', () => {
    for (const t of ['.', '..', './a', '../../c/*'])
      expect(codes(parseAddress(t)), t).toEqual(['repr.tree.address.relative']);
    expect(parseAddress('/a/b').pattern).toEqual({ segments: ['a', 'b'], subtree: false });
  });

  it('is repr.tree.address.relative inside a form of another address (./b, ../c), absolute or relative', () => {
    for (const t of ['/a/(f :x ./b)', '/a/(f :x ../c)', '/a/(f [../../c])', './a/(f :x ./b)'])
      expect(codes(rel(t)), t).toEqual(['repr.tree.address.relative']);
    // `.5` stays a number, `.x` a word, and a bare `.` or `..` a word (a blank insertion code is `.`)
    expect(rel('/a/(f :x .5 :y .x :z . :w ..)').pattern?.segments[1]).toEqual({
      kind: 'f',
      params: { x: 0.5, y: '.x', z: '.', w: '..' },
    });
  });

  it('checks a relative pattern built in code: up a count of levels', () => {
    expect(patternIssue({ segments: ['a'], subtree: false, up: 1 })).toBeUndefined();
    for (const up of [-1, 0.5, Number.NaN])
      expect(patternIssue({ segments: ['a'], subtree: false, up })?.code).toBe('repr.tree.address.syntax');
  });
});

describe('relative address atoms', () => {
  it('are made by address(), their text canonical, their pattern relative and frozen', () => {
    const a = address('../a/(r :to 2 :from 1)');
    expect(isAddressAtom(a)).toBe(true);
    expect(a.text).toBe('../a/(r :from 1 :to 2)');
    expect(a.pattern.up).toBe(1);
    expect(Object.isFrozen(a.pattern)).toBe(true);
    expect(address('.').text).toBe('.');
    for (const t of ['./', '../a/..', 'a']) expect(() => address(t)).toThrow();
  });

  it('are equal by text, never to an absolute address of the same segments', () => {
    expect(valuesEqual(address('./a'), address('./a'))).toBe(true);
    expect(valuesEqual(address('../a/(r :to 2 :from 1)'), address('../a/(r :from 1 :to 2)'))).toBe(true);
    expect(valuesEqual(address('./a'), address('/a'))).toBe(false);
    expect(valuesEqual(address('./a'), address('../a'))).toBe(false);
    expect(valuesEqual(address('./a'), './a')).toBe(false);
  });

  it('hash by text: a relative ref hashes apart from the absolute one and alike when equal', () => {
    const doc = (v: unknown): Node => ({ kind: 'doc', params: { any: v as never } });
    expect(hashNode(doc(address('./a')))).toBe(hashNode(doc(address('./a'))));
    expect(hashNode(doc(address('./a')))).not.toBe(hashNode(doc(address('/a'))));
    expect(hashNode(doc(address('./a')))).not.toBe(hashNode(doc(address('../a'))));
    expect(hashNode(doc(address('./a')))).not.toBe(hashNode(doc('./a')));
  });
});

describe('resolveRelative', () => {
  const resolve = (text: string, holder: readonly string[] | undefined) =>
    resolveRelative(address(text).pattern, holder);

  it('names from the holder: up levels above it, then the segments', () => {
    expect(resolve('.', ['a', 'b']).pattern).toEqual({ segments: ['a', 'b'], subtree: false });
    expect(resolve('./c', ['a']).pattern).toEqual({ segments: ['a', 'c'], subtree: false });
    expect(resolve('../c', ['a', 'b']).pattern).toEqual({ segments: ['a', 'c'], subtree: false });
    expect(resolve('../../c/*', ['a', 'b']).pattern).toEqual({ segments: ['c'], subtree: true });
    expect(resolve('..', ['a']).pattern).toEqual({ segments: [], subtree: false });
    expect(resolve('../(r :from 1)', ['a', 'b']).pattern).toEqual({
      segments: ['a', { kind: 'r', params: { from: 1 } }],
      subtree: false,
    });
  });

  it('gives an absolute pattern back as it is', () => {
    const p = address('/x/y').pattern;
    expect(resolveRelative(p, ['a']).pattern).toBe(p);
    expect(resolveRelative(p, undefined).pattern).toBe(p);
  });

  it('is repr.tree.address.relative above the root, and with no holder (content without an address)', () => {
    expect(codes(resolve('../..', ['a']))).toEqual(['repr.tree.address.relative']);
    expect(codes(resolve('..', []))).toEqual(['repr.tree.address.relative']);
    expect(codes(resolve('./a', undefined))).toEqual(['repr.tree.address.relative']);
  });
});

describe('an unresolved relative pattern is never read from the root', () => {
  const root: Node = { kind: 'doc', children: [{ kind: 'x', id: 'a', children: [{ kind: 'x', id: 'b' }] }] };

  it('is no exact address', () => {
    expect(isExactAddress(address('./a').pattern)).toBe(false);
    expect(isExactAddress(address('.').pattern)).toBe(false);
    expect(exactAddress(address('./a'))).toBeUndefined();
    expect(exactAddress('./a')).toBeUndefined();
    expect(exactAddress('../a/b')).toBeUndefined();
  });

  it('selects nothing: repr.tree.address.relative, as a pattern and as text', () => {
    for (const a of [address('./a').pattern, address('../a/*').pattern, './a', '.'])
      expect(codes(selectAddress(root, a, { limit: 10 })), String(a)).toEqual(['repr.tree.address.relative']);
    expect(selectAddress(root, address('./a').pattern, { limit: 10 }).matches).toEqual([]);
  });

  it('matches no address', () => {
    expect(matchesAddress(address('./a').pattern, ['a'])).toBe(false);
    expect(matchesAddress(address('./a/*').pattern, ['a', 'b'])).toBe(false);
  });

  it('prints as itself under typed, never as an address from the root', () => {
    expect(printAddressAtom(address('../a/(r :from 1)'), 'typed')).toBe('../a/(r :from 1)');
    expect(printAddressAtom(address('.'), 'typed')).toBe('.');
  });
});

describe('a tree with no relative ref keeps its text and hash', () => {
  it('a relative-looking string in a form stays quoted: the text and hash as before relative addresses', () => {
    const a = address('/x/(r :p "./a")');
    expect(a.text).toBe('/x/(r :p "./a")');
    // pinned from the revision before relative addresses
    expect(hashNode({ kind: 'n', params: { a } })).toBe('6cae59a9eee12209257a0690d4d1808d');
    expect(address('/x/(r :q "../b" :s .)').text).toBe('/x/(r :q "../b" :s .)');
    expect(printAddressAtom(address('/x/(r :s (:$sym .))'), 'typed')).toBe('/x/(r :s .)');
  });
});
