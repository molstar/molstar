/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The two text dialects (_spec/codecs.md "Atoms' spelling"): the table of words both ways (read, and printed back), the
// tagged forms read the same in both, ids, kinds and keys always strings, and round trips by hash in both.

import { describe, expect, it } from 'vitest';
import { checkCodec } from '../../../codec/index.js';
import {
  type Atom,
  type AtomsDialect,
  address,
  bytes,
  hashNode,
  type Node,
  parseAddress,
  printAddress,
  quantity,
  sym,
  type Value,
  valuesEqual,
} from '../../../tree/index.js';
import { parseSexpr, printSexprLine, sexprCodec } from '../index.js';

/** A word, what it reads as under `strings` and under `typed`. */
const Table: readonly [string, Atom, Atom][] = [
  ['true', true, true],
  ['nil', null, null],
  ['nan', Number.NaN, Number.NaN],
  ['-inf', Number.NEGATIVE_INFINITY, Number.NEGATIVE_INFINITY],
  ['123n', 123n, 123n],
  ['-0', -0, -0],
  ['1e5', 1e5, 1e5],
  ['cytoplasm', 'cytoplasm', sym('cytoplasm')],
  ['GO:0005737', 'GO:0005737', sym('GO:0005737')],
  ['0x10', '0x10', sym('0x10')],
  ['7.1uM', '7.1uM', quantity(7.1, 'uM')],
  ['2eV', '2eV', quantity(2, 'eV')],
  ['0.05um3', '0.05um3', quantity(0.05, 'um3')],
  ['1.50uM', '1.50uM', quantity(1.5, 'uM')],
  ['2kT/nm2', '2kT/nm2', quantity(2, 'kT/nm2')],
  // a unit opening with `/` then a letter (a rate); `/` then no letter is no unit
  ['0.51/s', '0.51/s', quantity(0.51, '/s')],
  ['0.01/h', '0.01/h', quantity(0.01, '/h')],
  ['2/nm2', '2/nm2', quantity(2, '/nm2')],
  ['1/2', '1/2', sym('1/2')],
  ['1//h', '1//h', sym('1//h')],
  ['94/', '94/', sym('94/')],
  ['"text"', 'text', 'text'],
  ['/a/b', '/a/b', address('/a/b')],
  // the word rule: a relative address reads as /a/b does
  ['.', '.', address('.')],
  ['..', '..', address('..')],
  ['./a', './a', address('./a')],
  ['../../c/(r :from 1)', '../../c/(r :from 1)', address('../../c/(r :from 1)')],
  ['.5', 0.5, 0.5],
  ['.x', '.x', sym('.x')],
  ['94A', '94A', quantity(94, 'A')],
  ['(:$sym a)', sym('a'), sym('a')],
  ['(:$sym "a b")', sym('a b'), sym('a b')],
  ['(:$q nan uM)', quantity(Number.NaN, 'uM'), quantity(Number.NaN, 'uM')],
  ['(:$q 2 "kT/nm2")', quantity(2, 'kT/nm2'), quantity(2, 'kT/nm2')],
  ['(:$addr "/a/b")', address('/a/b'), address('/a/b')],
  ['(:$bytes "AQI=")', bytes(new Uint8Array([1, 2])), bytes(new Uint8Array([1, 2]))],
];

const read = (word: string, atoms: AtomsDialect): Value | undefined => {
  const r = parseSexpr(`(x :v ${word})`, { atoms });
  expect(r.issues, word).toEqual([]);
  return r.node!.params!.v;
};

const print = (v: Value, atoms: AtomsDialect) => {
  const line = printSexprLine({ kind: 'x', params: { v } }, { atoms });
  return line.slice('(x :v '.length, -1);
};

describe('repr/codecs/sexpr: the text dialects', () => {
  it.each(Table)('reads %s in both dialects', (word, strings, typed) => {
    expect(valuesEqual(read(word, 'strings'), strings), 'strings').toBe(true);
    expect(valuesEqual(read(word, 'typed'), typed), 'typed').toBe(true);
  });

  it.each(Table)('prints what %s reads as so that its dialect reads it back', (_word, strings, typed) => {
    for (const [v, atoms] of [
      [strings, 'strings'],
      [typed, 'typed'],
    ] as const) {
      const text = print(v, atoms);
      expect(valuesEqual(read(text, atoms), v), `${atoms}: ${text}`).toBe(true);
    }
  });

  it('prints bare only where the reader gives the atom back, else quoted or tagged', () => {
    const cases: [Value, string, string][] = [
      [sym('cytoplasm'), '(:$sym cytoplasm)', 'cytoplasm'],
      [sym('0x10'), '(:$sym 0x10)', '0x10'],
      [sym('true'), '(:$sym true)', '(:$sym true)'],
      [sym('7uM'), '(:$sym 7uM)', '(:$sym 7uM)'],
      [sym('0.51/s'), '(:$sym "0.51/s")', '(:$sym "0.51/s")'],
      ['cytoplasm', 'cytoplasm', '"cytoplasm"'],
      ['94A', '94A', '"94A"'],
      ['/a/b', '/a/b', '"/a/b"'],
      ['./a', './a', '"./a"'],
      ['.', '.', '"."'],
      [sym('.'), '(:$sym .)', '(:$sym .)'],
      [sym('..'), '(:$sym ..)', '(:$sym ..)'],
      [quantity(7.1, 'uM'), '(:$q 7.1 uM)', '7.1uM'],
      [quantity(2, 'kT/nm2'), '(:$q 2 "kT/nm2")', '2kT/nm2'],
      [quantity(0.01, '/h'), '(:$q 0.01 "/h")', '0.01/h'],
      [quantity(1e21, '/s'), '(:$q 1e+21 "/s")', '1e+21/s'],
      [quantity(94, 'A'), '(:$q 94 A)', '94A'],
      [quantity(Number.NaN, 'uM'), '(:$q nan uM)', '(:$q nan uM)'],
      [quantity(Number.POSITIVE_INFINITY, 'uM'), '(:$q +inf uM)', '(:$q +inf uM)'],
      [quantity(-0, 'uM'), '(:$q -0 uM)', '(:$q -0 uM)'],
      [quantity(2, 'e5'), '(:$q 2 e5)', '(:$q 2 e5)'],
      [address('/a/b'), '(:$addr "/a/b")', '/a/b'],
      [address('../c'), '(:$addr "../c")', '../c'],
      [bytes(new Uint8Array([1, 2])), '(:$bytes "AQI=")', '(:$bytes "AQI=")'],
    ];
    for (const [v, strings, typed] of cases) {
      expect(print(v, 'strings')).toBe(strings);
      expect(print(v, 'typed')).toBe(typed);
    }
  });

  it('reads ids, kinds and keys as strings in both dialects; a keyword value follows the dialect', () => {
    const text = '(doc p53 :key cytoplasm (item 94A :id A) (chain :id A))';
    for (const atoms of ['strings', 'typed'] as const) {
      const node = parseSexpr(text, { atoms }).node!;
      expect([node.kind, node.id, node.children![0].kind, node.children![0].id]).toEqual(['doc', 'p53', 'item', '94A']);
      expect(Object.keys(node.params!)).toEqual(['key']);
      expect(node.children![1].params!.id).toBe(atoms === 'typed' ? sym('A') : 'A');
      expect(node.params!.key).toBe(atoms === 'typed' ? sym('cytoplasm') : 'cytoplasm');
    }
  });

  it('reads an address in a dialect: id steps strings, a form value by the dialect, a nested address a string', () => {
    const text = '/cell/p53/(chain :id A :c 7uM :in /x/(r :k B))';
    const strings = parseAddress(text).pattern!;
    const typed = parseAddress(text, { atoms: 'typed' }).pattern!;
    expect(typed.segments.slice(0, 2)).toEqual(['cell', 'p53']);
    const [sf, tf] = [strings.segments[2] as Node, typed.segments[2] as Node];
    expect([sf.params!.id, sf.params!.c]).toEqual(['A', '7uM']);
    expect(tf.params!.id).toBe(sym('A'));
    expect(valuesEqual(tf.params!.c, quantity(7, 'uM'))).toBe(true);
    expect(tf.params!.in).toBe('/x/(r :k B)');
    // the canonical text reads back the same in both: its atom objects tagged
    expect(printAddress(typed.segments)).toBe('/cell/p53/(chain :c (:$q 7 uM) :id (:$sym A) :in /x/(r :k B))');
    expect(printAddress(typed.segments, false, 'typed')).toBe('/cell/p53/(chain :c 7uM :id A :in "/x/(r :k B)")');
    for (const atoms of ['strings', 'typed'] as const)
      expect(parseAddress(printAddress(typed.segments), { atoms }).pattern).toEqual(typed);
    expect(parseAddress(printAddress(typed.segments, false, 'typed'), { atoms: 'typed' }).pattern).toEqual(typed);
  });

  it('writes a unit with / tagged inside an address, bare outside it', () => {
    const q = quantity(2, 'kT/nm2');
    const a = address('/a/(r :e (:$q 2 "kT/nm2"))');
    expect(valuesEqual((a.pattern.segments[1] as Node).params!.e, q)).toBe(true);
    expect(printAddress(a.pattern.segments, false, 'typed')).toBe('/a/(r :e (:$q 2 "kT/nm2"))');
    expect(print(q, 'typed')).toBe('2kT/nm2');
    expect(print(a, 'typed')).toBe('/a/(r :e (:$q 2 "kT/nm2"))');
    // read leniently when written bare inside one
    const bare = parseAddress('/a/(r :e 2kT/nm2)', { atoms: 'typed' }).pattern!;
    expect(valuesEqual((bare.segments[1] as Node).params!.e, q)).toBe(true);
  });

  it('round-trips the conformance trees by hash in both dialects', () => {
    expect(checkCodec(sexprCodec(), { remarks: false })).toEqual([]);
    expect(checkCodec(sexprCodec({ atoms: 'typed' }), { remarks: false })).toEqual([]);
    // a text written for `strings` reads as written under it, and as atom objects under `typed`
    const text = '(doc :a cytoplasm :b 7.1uM :c /a/b :d "x")';
    const s = parseSexpr(text).node!;
    const t = parseSexpr(text, { atoms: 'typed' }).node!;
    expect(s.params).toEqual({ a: 'cytoplasm', b: '7.1uM', c: '/a/b', d: 'x' });
    expect(hashNode(t)).toBe(
      hashNode({
        kind: 'doc',
        params: { a: sym('cytoplasm'), b: quantity(7.1, 'uM'), c: address('/a/b'), d: 'x' },
      }),
    );
  });

  it('refuses a tagged form, a list, a node or a column as custom data: a record only', () => {
    for (const custom of [
      '(:$sym a)',
      '(:$q 1 uM)',
      '(:$addr "/a")',
      '(:$bytes "AQI=")',
      '(:$column int32 :values [1])',
      '[1]',
      '(x)',
    ])
      for (const atoms of ['strings', 'typed'] as const)
        expect(
          parseSexpr(`(n :$custom ${custom})`, { atoms }).issues.map((i) => i.code),
          custom,
        ).toEqual(['repr.codec.sexpr.shape']);
    expect(parseSexpr('(n :$custom (:a (:$sym a)))').node!.custom).toEqual({ a: sym('a') });
  });

  it('refuses an address atom inside an address: a nested address is part of it', () => {
    for (const atoms of ['strings', 'typed'] as const)
      expect(parseAddress('/a/(r :in (:$addr "/b"))', { atoms }).issues.map((i) => i.code)).toEqual([
        'repr.tree.address.form',
      ]);
    expect(parseAddress('/a/(r :in /b)').pattern).toBeDefined();
    const form: Node = { kind: 'r', params: { in: address('/b') } };
    expect(() => printAddress(['a', form])).toThrow(/nested address/);
  });

  it('refuses a malformed tagged form in both dialects: repr.tree.value.tag', () => {
    for (const atoms of ['strings', 'typed'] as const)
      for (const word of [
        '(:$sym)',
        '(:$sym a b)',
        '(:$q 1)',
        '(:$q x uM)',
        '(:$q 1 3m)',
        '(:$addr "a")',
        '(:$bytes "AQ")',
      ])
        expect(
          parseSexpr(`(x :v ${word})`, { atoms }).issues.map((i) => i.code),
          `${atoms} ${word}`,
        ).toEqual(['repr.tree.value.tag']);
    expect(parseAddress('/a/(r :v (:$q 1))').issues.map((i) => i.code)).toEqual(['repr.tree.value.tag']);
  });
});
