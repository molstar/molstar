/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Remarks in the S-expression (_spec/codecs.md "Codecs", Remarks): printed as `;` runs and `(@type …)` forms, read
// back as written by a reader asked to (`ReadOptions.remarks`), skipped by the default reader.

import { describe, expect, it } from 'vitest';
import { type Codec, ConformanceLanguage, checkCodec, conformanceTrees } from '../../../codec/index.js';
import { type AtomsDialect, hashNode, type Node, type Remark, revisionOf } from '../../../tree/index.js';
import { parseSexpr, type PrintOptions, printSexpr, printSexprLine, sexprCodec } from '../index.js';

/** The S-expression codec with a reader of remarks. */
const reading = (options: PrintOptions = {}): Codec<string> => ({
  ...sexprCodec(options),
  decode: (text, o = {}) => parseSexpr(text, { ...o, atoms: options.atoms, remarks: true }),
});

const remarked = conformanceTrees().find((t) => t.name.startsWith('remarks'))!.node;
const dataForms = new Set(['expr']);

describe('repr/codecs/sexpr: remarks', () => {
  it('a reader of remarks gives the conformance trees back by revision, in both dialects and with a language', () => {
    for (const atoms of ['strings', 'typed'] as AtomsDialect[]) {
      expect(checkCodec(reading({ atoms }))).toEqual([]);
      expect(checkCodec(reading({ atoms, language: ConformanceLanguage }))).toEqual([]);
    }
  });

  it('the default reader skips them: `;` comments and `(@…)` forms', () => {
    const text = printSexpr(remarked);
    expect(text).toMatch(/^; the root\n/);
    expect(text).toContain('(@comment "a second at the head")');
    const read = parseSexpr(text, { dataForms });
    expect(read.issues).toEqual([]);
    expect(hashNode(read.node!)).toBe(hashNode(remarked));
    expect(revisionOf(read.node!)).toBe(hashNode(remarked));
  });

  it('prints them where they sit, a comment as `;` lines', () => {
    const c = (text: string, at: Remark['at'] = 'head'): Remark => ({ type: 'comment', text, at });
    const node: Node = {
      kind: 'doc',
      params: { a: 1, slot: { kind: 'track', remarks: [c('the slot')] } },
      custom: { k: 2 },
      remarks: [
        c('top\n\n indented'),
        c('on a', { key: 'a' }),
        c('on k', { key: 'k', where: 'custom' }),
        c('end', 'tail'),
      ],
      children: [{ kind: 'item', id: 'x', remarks: [c('x'), { type: 'editor', data: { fold: true }, at: 'tail' }] }],
    };
    expect(printSexpr(node)).toBe(
      [
        '; top',
        ';',
        ';  indented',
        '(doc',
        '  ; on a',
        '  :a 1',
        '  :slot',
        '    ; the slot',
        '    (track)',
        '  :$custom',
        '    (; on k',
        '     :k 2)',
        '  ; x',
        '  (item x (@editor :fold true))',
        '  ; end',
        ')',
      ].join('\n'),
    );
    const back = parseSexpr(printSexpr(node), { remarks: true }).node!;
    expect(revisionOf(back)).toBe(revisionOf(node));
    // on one line: comments as forms
    const line = printSexprLine(node);
    expect(line).not.toContain(';');
    expect(revisionOf(parseSexpr(line, { remarks: true }).node!)).toBe(revisionOf(node));
    // a people's view: comments only; none at all
    expect(printSexpr(node, { remarks: 'comments' })).not.toContain('@editor');
    expect(printSexpr(node, { remarks: false })).toBe('(doc :a 1 :slot (track) :$custom (:k 2) (item x))');
  });

  it('reads hand-written comments at the anchors their places give', () => {
    const text = [
      ';; a title',
      '(doc',
      '  ; before a',
      '  :a [1 ; inside a list',
      '      2]',
      '  :q (expr 1 ; before the second arg',
      '          2 (@x "t" :$at (:key "gone")))',
      '  ; first child',
      '  (item a) ; a trailing one, before b',
      '  (item b)',
      '  ; at the end',
      ')',
    ].join('\n');
    const r = parseSexpr(text, { remarks: true, dataForms });
    expect(r.issues).toEqual([]);
    const node = r.node!;
    expect(node.remarks).toEqual([
      { type: 'comment', text: '; a title', at: 'head' },
      { type: 'comment', text: 'before a', at: { key: 'a' } },
      { type: 'comment', text: 'inside a list', at: { key: 'a' } },
      { type: 'comment', text: 'at the end', at: 'tail' },
    ]);
    expect((node.params!.q as Node).remarks).toEqual([
      { type: 'comment', text: 'before the second arg', at: { arg: 1 } },
      { type: 'x', text: 't', at: { key: 'gone' } },
    ]);
    expect(node.children!.map((c) => c.remarks)).toEqual([
      [{ type: 'comment', text: 'first child', at: 'head' }],
      [{ type: 'comment', text: 'a trailing one, before b', at: 'head' }],
    ]);
    // the default reader: no remarks, the same meaning
    expect(hashNode(parseSexpr(text, { dataForms }).node!)).toBe(hashNode(node));
    expect(parseSexpr(text, { dataForms }).node!.remarks).toBeUndefined();
  });

  it('refuses a malformed remark form where remarks are read', () => {
    for (const bad of ['(doc (@Bad))', '(doc (@x :$at "middle"))', '(doc (@x "t" 1))']) {
      const r = parseSexpr(bad, { remarks: true });
      expect(
        r.issues.map((i) => i.code),
        bad,
      ).toEqual(['repr.codec.sexpr.shape']);
      // skipped by the default reader
      expect(parseSexpr(bad).issues, bad).toEqual([]);
    }
  });

  it('prints a comment a `;` line cannot carry as a form', () => {
    const node: Node = { kind: 'doc', remarks: [{ type: 'comment', text: 'a\r\nb\rc', at: 'head' }] };
    const text = printSexpr(node);
    expect(text).toBe('(@comment "a\\r\\nb\\rc") (doc)');
    expect(revisionOf(parseSexpr(text, { remarks: true }).node!)).toBe(revisionOf(node));
  });
});
