/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The word rule (_spec/README.md "Atoms' spelling"): a word `.`, `..`, `./…` or `../…` reads as `/a/b` does: a string
// under `strings`, an address atom under `typed` and in a plain `ref` slot. Under `typed`, `.` and `..` were symbols.

import { describe, expect, it } from 'vitest';
import { defineLanguage, normalize, validate } from '../../../schema/index.js';
import { address, isAddressAtom, type Node, sym } from '../../../tree/index.js';
import { parseSexpr, printSexprLine } from '../index.js';

const Refs = defineLanguage({
  id: 'rel',
  version: '0.0.0',
  root: 'doc',
  doc: 'A ref slot.',
  kinds: {
    doc: {
      doc: 'The root.',
      parents: [],
      params: {
        link: { type: 'ref', doc: 'A ref.' },
        ins: { type: 'string', doc: 'An insertion code.' },
        mark: { type: 'symbol', doc: 'A mark.' },
      },
    },
    box: { doc: 'A box.', parents: ['doc'], ids: 'required', params: { link: { type: 'ref', doc: 'A ref.' } } },
  },
});

describe('the word rule', () => {
  it('under typed, . and .. read as address atoms, no longer symbols', () => {
    const node = parseSexpr('(x :a . :b .. :c ./a)', { atoms: 'typed' }).node!;
    expect(node.params).toEqual({ a: address('.'), b: address('..'), c: address('./a') });
    expect(node.params!.a).not.toBe(sym('.'));
  });

  it('a malformed relative word is an address issue, as a malformed /a/ is', () => {
    for (const t of ['./', '../a/..', './.'])
      expect(
        parseSexpr(`(x :a ${t})`).issues.map((i) => i.code),
        t,
      ).toEqual(['repr.tree.address.syntax']);
    // an unclosed form in a relative word, as in an absolute one
    for (const t of ['./(r :from 1', '/a/(r :from 1'])
      expect(
        parseSexpr(`(x :a ${t}`).issues.map((i) => i.code),
        t,
      ).toEqual(['repr.codec.sexpr.syntax']);
  });

  it('under typed, . and .. in a string or a symbol slot are the text they were (a blank insertion code)', () => {
    const read = parseSexpr('(doc :ins . :mark ..)', { atoms: 'typed' }).node!;
    expect(read.params).toEqual({ ins: address('.'), mark: address('..') });
    const n = normalize(Refs, read);
    expect(n.params).toEqual({ ins: '.', mark: sym('..') });
    expect(validate(Refs, read).filter((i) => i.severity === 'error')).toEqual([]);
    expect(validate(Refs, n).filter((i) => i.severity === 'error')).toEqual([]);
  });

  it('in a plain ref slot, a relative word normalizes to its atom and validates', () => {
    const read = parseSexpr('(doc (box b :link ../a/x))').node!;
    expect(read.children![0].params!.link).toBe('../a/x');
    const n = normalize(Refs, read);
    const link = n.children![0].params!.link;
    expect(isAddressAtom(link) && link.text).toBe('../a/x');
    expect(validate(Refs, n).filter((i) => i.severity === 'error')).toEqual([]);
    expect(validate(Refs, read).filter((i) => i.severity === 'error')).toEqual([]);
  });

  it('prints a relative ref in a plain ref slot as a word with the language, and reads it back', () => {
    const n: Node = normalize(Refs, {
      kind: 'doc',
      children: [{ kind: 'box', id: 'b', params: { link: address('./x') } }],
    });
    for (const atoms of ['strings', 'typed'] as const) {
      const text = printSexprLine(n, { language: Refs, atoms });
      expect(text, atoms).toBe('(doc (box b :link ./x))');
      const back = normalize(Refs, parseSexpr(text, { atoms }).node!);
      expect(String(back.children![0].params!.link)).toBe('./x');
    }
  });
});
