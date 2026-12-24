/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Integer ids (_spec/README.md "Values", Integer ids; _spec/codecs.md "Atoms' spelling"): one form an id, and digits past
// 2^53 - 1 read and printed as they are, in a text and in an address, never rounded to a neighbour's.

import { describe, expect, it } from 'vitest';
import { PCG } from '../../../data/util/hash-functions.js';
import { parseSexpr, printSexpr } from '../../codecs/sexpr/index.js';
import {
  type Atom,
  address,
  hashNode,
  integerId,
  isQuantity,
  isWholePastExact,
  type Node,
  nodesEqual,
  parseAddress,
  printAddress,
  printAtom,
  quantity,
  readWord,
  selectAddress,
} from '../index.js';

const A = 720575940623626001n;
const B = 720575940623626002n;

describe('repr/tree: integer ids', () => {
  it('has one form an id: a number while exact, a bigint past it', () => {
    expect(integerId(5)).toBe(5);
    expect(integerId(5n)).toBe(5);
    expect(Object.is(integerId(-0), 0)).toBe(true);
    expect(integerId(2 ** 53 - 1)).toBe(2 ** 53 - 1);
    expect(integerId(2n ** 53n - 1n)).toBe(2 ** 53 - 1);
    expect(integerId(2n ** 53n)).toBe(2n ** 53n);
    expect(integerId(2n ** 64n - 1n)).toBe(2n ** 64n - 1n);
    // a number past the exact range may be a neighbour's id, rounded
    for (const v of [-1, -1n, 1.5, 2 ** 53, 2n ** 64n, Number.NaN, '5', null, undefined])
      expect(integerId(v), String(v)).toBeUndefined();
  });

  it('reads digits past the exact range as they are, both signs', () => {
    for (const atoms of ['strings', 'typed'] as const) {
      expect(readWord('9007199254740991', atoms)).toBe(2 ** 53 - 1);
      expect(readWord('9007199254740992', atoms)).toBe(2n ** 53n);
      expect(readWord('9007199254740993', atoms)).toBe(2n ** 53n + 1n);
      expect(readWord('-9007199254740991', atoms)).toBe(-(2 ** 53 - 1));
      expect(readWord('-9007199254740993', atoms)).toBe(-(2n ** 53n) - 1n);
      expect(readWord('+720575940623626001', atoms)).toBe(A);
      // a point or an exponent is a number's
      expect(readWord('720575940623626001.0', atoms)).toBe(720575940623626000);
      expect(readWord('1e20', atoms)).toBe(1e20);
    }
    const q = readWord('720575940623626001nm', 'typed');
    expect(isQuantity(q) && q.value).toBe(720575940623626000);
  });

  it('prints what reads back: an id its digits, a whole number past the range an exponent', () => {
    expect(printAtom(A)).toBe('720575940623626001');
    expect(printAtom(-A)).toBe('-720575940623626001');
    expect(printAtom(2n ** 53n - 1n)).toBe('9007199254740991n');
    expect(printAtom(-7n)).toBe('-7n');
    expect(printAtom(2 ** 60)).toBe('1.152921504606847e+18');
    expect(printAtom('720575940623626001')).toBe('"720575940623626001"');
    const back = (v: Atom) => {
      const text = printAtom(v);
      expect(readWord(text), text).toBe(v);
    };
    for (const v of [2 ** 53, 2 ** 60, 1e20, -1e20, 1e21, Number.MAX_VALUE, A, -A, 5n, 2n ** 53n]) back(v);
    const rng = new PCG(11);
    for (let i = 0; i < 2000; i++) {
      const v = (rng.float() - 0.5) * 2 ** (54 + (rng.int() % 60));
      if (isWholePastExact(v)) back(v);
    }
  });

  it('keeps a measure a number: in a quantity, tagged or not, and in a float column', () => {
    const q = (text: string) => parseSexpr(`(a :x ${text})`, { atoms: 'typed' }).node!.params!.x;
    for (const text of ['(:$q 720575940623626001 nm)', '720575940623626001nm'])
      expect(q(text)).toEqual(quantity(720575940623626000, 'nm'));
    const f = parseSexpr('(a :x (:$column float64 :values [720575940623626001 1]))').node!.params!.x;
    expect(f).toEqual(Float64Array.of(720575940623626000, 1));
    for (const x of [
      quantity(2 ** 60, 'e5'),
      quantity(1e20, 'nm'),
      Float64Array.of(2 ** 60, 1e20, Number.MAX_VALUE),
      Float32Array.of(2 ** 60, 1e20, 3.4e38),
      2 ** 60,
    ])
      for (const atoms of ['strings', 'typed'] as const) {
        const node: Node = { kind: 'a', params: { x } };
        const text = printSexpr(node, { atoms });
        expect(text).not.toMatch(/[0-9]{17}/);
        expect(nodesEqual(parseSexpr(text, { atoms }).node!, node), text).toBe(true);
      }
  });

  it('tells two neighbours apart: text, hash, equality and address', () => {
    const [a, b]: Node[] = [A, B].map((id) => parseSexpr(`(item :id ${id})`).node!);
    expect(a.params!.id).toBe(A);
    expect(printSexpr(a)).toBe('(item :id 720575940623626001)');
    expect(hashNode(a)).not.toBe(hashNode(b));
    expect(nodesEqual(a, b)).toBe(false);
    const text = '/x/(item :id 720575940623626001)';
    const p = parseAddress(text).pattern!;
    expect(printAddress(p.segments)).toBe(text);
    expect(address(text)).not.toBe(address('/x/(item :id 720575940623626002)'));
    const items = [A, B].map((key, i): Node => ({ kind: 'item', id: `n${i}`, params: { key } }));
    const found = selectAddress({ kind: 'root', children: items }, '/(item :key 720575940623626002)', { limit: 9 });
    expect(found.matches.map((m) => printAddress(m.address))).toEqual(['/n1']);
  });
});
