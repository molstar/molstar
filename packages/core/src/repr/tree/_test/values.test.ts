/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The four atom objects (_spec/README.md "Values"): their constructors, guards, interning and freezing; misuse as type
// errors (`@ts-expect-error`, checked when the tests are type-checked).

import { describe, expect, it } from 'vitest';
import {
  type AddressAtom,
  type Atom,
  address,
  type Bytes,
  bytes,
  isAddressAtom,
  isBytes,
  isQuantity,
  isSym,
  type Quantity,
  quantity,
  type Sym,
  sym,
  type Value,
  hashNode,
  isRecord,
  type Node,
  valuesEqual,
} from '../index.js';
import { addressAtomOf } from '../address.js';
import { addressAtomMint } from '../values.js';

describe('repr/tree: the atom objects', () => {
  it('interns a symbol: one object a name', () => {
    expect(sym('cytoplasm')).toBe(sym('cytoplasm'));
    expect(sym('a')).not.toBe(sym('b'));
    expect(sym('a').name).toBe('a');
    expect(sym('')).toBe(sym(''));
  });

  it('freezes each, and a guard tells each by its class only', () => {
    const atoms = [sym('a'), quantity(7.1, 'uM'), address('/data/p53'), bytes(new Uint8Array([1, 2]))];
    for (const a of atoms) expect(Object.isFrozen(a)).toBe(true);
    const guards = [isSym, isQuantity, isAddressAtom, isBytes];
    guards.forEach((g, i) => atoms.forEach((a, j) => expect(g(a)).toBe(i === j)));
    // a record shaped as one is no atom
    for (const g of guards) {
      expect(g({ name: 'a' })).toBe(false);
      expect(g({ value: 1, unit: 'uM' })).toBe(false);
      expect(g({ text: '/a', pattern: { segments: ['a'], subtree: false } })).toBe(false);
      expect(g({ data: new Uint8Array(1) })).toBe(false);
      expect(g('a')).toBe(false);
      expect(g(new Uint8Array(1))).toBe(false);
    }
    expect(() => {
      (sym('a') as { name: string }).name = 'b';
    }).toThrow();
  });

  it('keeps a quantity as written and refuses a unit that is no unit word', () => {
    const q = quantity(1.5, 'uM');
    expect([q.value, q.unit]).toEqual([1.5, 'uM']);
    expect(quantity(Number.NaN, 'kT/nm2').unit).toBe('kT/nm2');
    for (const u of ['um3', 'eV', 'A', 'Å', 'm^-1', 'kg*m/s', '/h', '/Å', '/nm2']) expect(quantity(1, u).unit).toBe(u);
    for (const u of ['', '3m', '/', '//s', '/3', '/-m', 'u M', '-m']) expect(() => quantity(1, u)).toThrow();
  });

  it('prints an address canonically and refuses a malformed one', () => {
    const a = address('/data/p53/(range :to 292 :from 94)');
    expect(a.text).toBe('/data/p53/(range :from 94 :to 292)');
    expect(a.pattern.segments.length).toBe(3);
    expect(address('/').text).toBe('/');
    expect(address('/a/*').pattern.subtree).toBe(true);
    for (const t of ['', 'a/b', '/a/', '/a b']) expect(() => address(t)).toThrow();
  });

  it('makes an address atom only from a checked pattern, frozen to its leaves: none forged', () => {
    expect(() => addressAtomMint()).toThrow();
    const a = address('/a/(r :x [1 [2]] :f (g :y 1))');
    const form = a.pattern.segments[1] as Node;
    const frozen = [a.pattern, a.pattern.segments, form, form.params, form.params!.x, (form.params!.x as Value[])[1]];
    frozen.push((form.params!.f as Node).params!);
    for (const o of frozen) expect(Object.isFrozen(o)).toBe(true);
    const b = addressAtomOf({ segments: ['a', { kind: 'r', params: { to: 2, from: 1 } }], subtree: false });
    expect(b.text).toBe('/a/(r :from 1 :to 2)');
    expect(() => addressAtomOf({ segments: ['a b'], subtree: false })).toThrow();
  });

  it('refuses an atom object of another copy of the module: never read as a record', () => {
    const foreign = Object.assign(Object.create({ [Symbol.for('molstar.repr.atom')]: true }), { name: 'a' });
    expect(() => isRecord(foreign)).toThrow(/another copy/);
    expect(() => hashNode({ kind: 'x', params: { v: foreign } })).toThrow(/another copy/);
    expect(() => valuesEqual(foreign, { name: 'a' })).toThrow(/another copy/);
    expect(isRecord({ name: 'a' })).toBe(true);
  });

  it('owns the bytes it is given: no copy', () => {
    const data = new Uint8Array([1, 2, 3]);
    expect(bytes(data).data).toBe(data);
    expect(() => bytes([1, 2] as unknown as Uint8Array)).toThrow();
  });

  it('types: the four are atoms, and nothing else is one of them', () => {
    const atoms: Atom[] = [sym('a'), quantity(1, 'uM'), address('/a'), bytes(new Uint8Array(0))];
    const values: Value[] = atoms;
    expect(values.length).toBe(4);
    const misuse = () => {
      // @ts-expect-error: a record is no symbol
      const s: Sym = { name: 'a' };
      // @ts-expect-error: nor a quantity
      const q: Quantity = { value: 1, unit: 'uM' };
      // @ts-expect-error: nor an address
      const a: AddressAtom = { text: '/a', pattern: { segments: ['a'], subtree: false } };
      // @ts-expect-error: nor bytes
      const b: Bytes = { data: new Uint8Array(0) };
      // @ts-expect-error: a symbol is no string
      const t: string = sym('a');
      // @ts-expect-error: a symbol is named by a string
      sym(1);
      // @ts-expect-error: a quantity's number is a number
      quantity('1', 'uM');
      // @ts-expect-error: bytes are a Uint8Array
      bytes([1]);
      return [s, q, a, b, t];
    };
    expect(typeof misuse).toBe('function');
  });
});

describe('repr/tree: an address atom as a string', () => {
  it('String and a template literal give its canonical text (a safety net for a ref read as text)', () => {
    const a = address('/a/(range :to 9 :from 1)');
    expect(String(a)).toBe('/a/(range :from 1 :to 9)');
    expect(`${a}`).toBe(a.text);
    expect(Object.keys(a)).toEqual(['text', 'pattern']);
  });
});
