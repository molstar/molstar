/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { address, type AtomsDialect, MaxDepth, type Node, OperatorKinds, sym } from '../../../tree/index.js';
import { formToValue, parseSexpr, printSexpr, readForms } from '../index.js';

const both: readonly AtomsDialect[] = ['strings', 'typed'];

/** The value of `:t` in `(doc :t <text>)`, or the codes of its issues. */
function read(text: string, atoms: AtomsDialect, dataForms?: ReadonlySet<string>) {
  const d = parseSexpr(`(doc :t ${text})`, { atoms, dataForms });
  return d.node ? d.node.params!.t : d.issues.map((i) => i.code);
}

describe('repr/codecs/sexpr: operator forms', () => {
  it('reads every operator head as a data form with no language, in both dialects', () => {
    for (const atoms of both)
      for (const kind of OperatorKinds) {
        const word = atoms === 'typed' ? sym('a') : 'a';
        expect(read(`(${kind} a 1)`, atoms)).toEqual({ kind, args: [word, 1] });
        expect(parseSexpr(`(${kind} a 1)`, { atoms }).node).toEqual({ kind, args: [word, 1] });
      }
  });

  it('reads `(/ a b)` as division and `(/ /a /b)` as two addresses divided, in both dialects', () => {
    expect(read('(/ a b)', 'strings')).toEqual({ kind: '/', args: ['a', 'b'] });
    expect(read('(/ a b)', 'typed')).toEqual({ kind: '/', args: [sym('a'), sym('b')] });
    expect(read('(/ /a /b)', 'strings')).toEqual({ kind: '/', args: ['/a', '/b'] });
    expect(read('(/ /a /b)', 'typed')).toEqual({ kind: '/', args: [address('/a'), address('/b')] });
  });

  it('reads the head token whole: a head that is an address or a longer word is no operator', () => {
    for (const atoms of both) {
      for (const text of ['(/(x) 1)', '(/a 1)', '(->a b)', '(=> a b)'])
        expect(read(text, atoms)).toContain('repr.tree.node.kind');
    }
  });

  it('reads operator words, numbers and the root address where an atom is read, as before', () => {
    expect(read('(+ - * -> ? / -1 -0.5)', 'strings')).toEqual({
      kind: '+',
      args: ['-', '*', '->', '?', '/', -1, -0.5],
    });
    expect(read('(- -1)', 'typed')).toEqual({ kind: '-', args: [-1] });
    expect(read('(?)', 'strings')).toEqual({ kind: '?' });
  });

  it('reads an operator form as a child and as the root, in both dialects', () => {
    for (const atoms of both) {
      const word = (w: string) => (atoms === 'typed' ? sym(w) : w);
      expect(parseSexpr('(doc (> a b) (item x))', { atoms }).node).toEqual({
        kind: 'doc',
        children: [
          { kind: '>', args: [word('a'), word('b')] },
          { kind: 'item', id: 'x' },
        ],
      });
      expect(parseSexpr('(?)', { atoms }).node).toEqual({ kind: '?' });
    }
  });

  it('reads operator forms nested to MaxDepth, and refuses one level past it', () => {
    const text = (n: number) => `${'(- '.repeat(n)}1${')'.repeat(n)}`;
    const d = parseSexpr(text(MaxDepth));
    expect(d.issues).toEqual([]);
    let depth = 0;
    for (let v: unknown = d.node; v && typeof v === 'object'; v = (v as Node).args?.[0]) depth++;
    expect(depth).toBe(MaxDepth);
    expect(parseSexpr(text(MaxDepth + 1)).issues.map((i) => i.code)).toEqual(['repr.tree.depth_exceeded']);
  });

  it('refuses a namespaced operator: an operator has no namespace', () => {
    expect(read('(ext:> a b)', 'strings')).toContain('repr.tree.node.kind');
  });

  it("joins the caller's data forms with the operators, never replacing them", () => {
    const dataForms = new Set(['expr']);
    expect(read('(> (expr x) 60)', 'strings', dataForms)).toEqual({
      kind: '>',
      args: [{ kind: 'expr', args: ['x'] }, 60],
    });
    // without the caller's set, a word kind reads an id; an operator never does
    expect(read('(> (expr x) 60)', 'strings')).toEqual({ kind: '>', args: [{ kind: 'expr', id: 'x' }, 60] });
  });

  it("anchors a comment after an operator head at its first arg, as a declared data form's", () => {
    const d = parseSexpr('(doc :t (>\n  ; first\n  a b))', { remarks: true });
    expect(d.issues).toEqual([]);
    expect(d.node!.params!.t).toEqual({
      kind: '>',
      args: ['a', 'b'],
      remarks: [{ type: 'comment', text: 'first', at: { arg: 0 } }],
    });
  });

  it('reads an operator form through formToValue, as a spelling over the tree does', () => {
    const { forms } = readForms('(* 2 (- r 1))');
    expect(formToValue(forms[0]).value).toEqual({ kind: '*', args: [2, { kind: '-', args: ['r', 1] }] });
  });

  it('prints an operator form as a data form, and reads it back', () => {
    const t: Node = {
      kind: '->',
      args: [
        { kind: '/', args: ['/a', '/b'] },
        { kind: 'item', id: 'n' },
      ],
      params: { weight: 2 },
    };
    const node: Node = { kind: 'doc', params: { t } };
    for (const atoms of both) {
      const text = printSexpr(node, { atoms });
      expect(text).toBe(
        atoms === 'strings'
          ? '(doc :t (-> :weight 2 (/ /a /b) (item n)))'
          : '(doc :t (-> :weight 2 (/ "/a" "/b") (item n)))',
      );
      expect(parseSexpr(text, { atoms }).node).toEqual(node);
    }
  });
});
