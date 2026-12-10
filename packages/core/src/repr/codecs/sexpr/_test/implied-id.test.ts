/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An implied id (_spec/codecs.md "Codecs", An implied id; _spec/schema.md "Schema", `idIsHead`): a kind's id left out
// of the text where it equals the head, given back by a reader told the kind. Round trips with and without a language,
// equal by both hashes.

import { describe, expect, it } from 'vitest';
import { checkLanguage, defineLanguage, idIsHeadOf, type KindSpec, type Language } from '../../../schema/index.js';
import { hashNode, hashRemarks, type Node } from '../../../tree/index.js';
import { parseSexpr, printSexpr, sexprCodec } from '../index.js';
import { printSexprLine } from '../print.js';

const doc = 'A kind.';

/** A language whose sections are named by their head, beside a kind whose ids always print. */
const Sections = defineLanguage({
  id: 'sections',
  version: '1.0.0',
  root: 'model',
  doc: 'Sections by head.',
  kinds: {
    model: {
      doc,
      parents: [],
      params: {
        inner: { type: 'node', language: 'inner', doc: 'A node of another language.' },
        self: { type: 'node', language: 'sections', doc: 'A node of this language.' },
        many: { type: 'list', of: { type: 'node', language: 'sections' }, doc: 'Nodes of this language.' },
        anyp: { type: 'any', doc: 'Anything.' },
      },
    },
    cell: { doc, parents: ['model'], ids: 'required', idIsHead: true, params: { size: { type: 'number', doc } } },
    part: { doc, parents: ['cell', 'model'] },
  },
});

/** A language a slot names, with its own implied kind, and a `cell` of its own whose id is optional. */
const Inner = defineLanguage({
  id: 'inner',
  version: '1.0.0',
  root: 'box',
  doc: 'A slot language.',
  kinds: { box: { doc, parents: [], ids: 'required', idIsHead: true }, cell: { doc, parents: ['box'] } },
});

const languages = (id: string) => (id === 'inner' ? Inner : id === 'sections' ? Sections : undefined);
const idIsHead = idIsHeadOf([Sections]);

const Tree: Node = {
  kind: 'model',
  id: 'm',
  params: { inner: { kind: 'box', id: 'box' } },
  children: [
    { kind: 'cell', id: 'cell', params: { size: 2 }, children: [{ kind: 'part', id: 'p1' }] },
    { kind: 'cell', id: 'other', children: [{ kind: 'part', id: 'cell' }] },
    { kind: 'part', id: 'part' },
  ],
};

const same = (a: Node, b: Node) => {
  expect(hashNode(b)).toBe(hashNode(a));
  expect(hashRemarks(b)).toBe(hashRemarks(a));
};

describe('repr/codecs/sexpr: an implied id', () => {
  it('leaves out an id equal to the head of an idIsHead kind, and writes every other', () => {
    const text = printSexpr(Tree, { language: Sections, languages });
    expect(text).toContain('(cell :size 2 (part p1))');
    expect(text).toContain('(cell other (part cell))');
    // a kind without the rule writes its id even when it is the head
    expect(text).toContain('(part part)');
    // a node held as a value writes its id: only the tree's own nodes leave it implied
    expect(text).toContain(':inner (box box)');
  });

  it('reads the head back as the id where none is written: the same tree by both hashes', () => {
    const text = printSexpr(Tree, { language: Sections, languages });
    const read = parseSexpr(text, { idIsHead });
    expect(read.issues).toEqual([]);
    expect(read.node).toEqual(Tree);
    same(Tree, read.node!);
  });

  it('without a language prints every id, which reads back with or without the kinds', () => {
    const text = printSexpr(Tree);
    expect(text).toContain('(cell cell :size 2');
    expect(text).toContain('(box box)');
    for (const options of [{}, { idIsHead }, { idIsHead: idIsHeadOf([Sections, Inner]) }])
      same(Tree, parseSexpr(text, options).node!);
  });

  it('reads a written id as written, and an unwritten one as none without the kinds', () => {
    expect(parseSexpr('(cell x)', { idIsHead }).node).toEqual({ kind: 'cell', id: 'x' });
    expect(parseSexpr('(cell :size 1)', { idIsHead }).node).toEqual({ kind: 'cell', id: 'cell', params: { size: 1 } });
    expect(parseSexpr('(cell)').node).toEqual({ kind: 'cell' });
    // remarks before the params leave the id implied; a data form is never given one
    expect(parseSexpr('(cell ; a note\n :size 1)', { idIsHead, remarks: true }).node).toEqual({
      kind: 'cell',
      id: 'cell',
      params: { size: 1 },
      remarks: [{ type: 'comment', text: 'a note', at: { key: 'size' } }],
    });
    expect(parseSexpr('(f 1)', { idIsHead: new Set(['f']), dataForms: new Set(['f']) }).node).toEqual({
      kind: 'f',
      args: [1],
    });
    // a kind that is no id is never an id, whatever the caller's set says
    expect(parseSexpr('(a:b)', { idIsHead: new Set(['a:b']) }).node).toEqual({ kind: 'a:b' });
  });

  it('round-trips through the codec given its language, in both printings and both dialects', () => {
    for (const stored of [false, true])
      for (const atoms of ['strings', 'typed'] as const) {
        const codec = sexprCodec({ language: Sections, languages, stored, atoms });
        const text = codec.encode(Tree);
        expect(text).not.toContain('(cell cell');
        const back = codec.decode(text);
        expect(back.issues).toEqual([]);
        same(Tree, back.node!);
      }
  });

  it('leaves a node held as a value as it is: its id written, none given where none is written', () => {
    const held: Node = {
      kind: 'model',
      id: 'm',
      params: {
        self: { kind: 'cell', id: 'cell' },
        many: [{ kind: 'cell' }, { kind: 'cell', id: 'cell' }, { kind: 'cell', id: 'x' }],
        anyp: { kind: 'cell' },
        inner: { kind: 'box', id: 'box', children: [{ kind: 'cell' }] },
      },
      custom: { x: { kind: 'cell' }, y: { kind: 'cell', id: 'cell', children: [{ kind: 'cell' }] } },
      remarks: [{ type: 'note', text: 'r', data: { n: { kind: 'cell' } }, at: 'tail' }],
    };
    for (const stored of [false, true])
      for (const atoms of ['strings', 'typed'] as const) {
        const codec = sexprCodec({ language: Sections, languages, stored, atoms });
        const text = codec.encode(held);
        expect(text).toContain(':self (cell cell)');
        const back = codec.decode(text);
        expect(back.issues).toEqual([]);
        expect(hashNode(back.node!)).toBe(hashNode(held));
        if (stored) expect(hashRemarks(back.node!)).toBe(hashRemarks(held));
      }
    // the reader alike, given the kinds of both languages
    const all = idIsHeadOf([Sections, Inner]);
    expect(parseSexpr('(model m :anyp (cell) :$custom (:x (cell)))', { idIsHead: all }).node).toEqual({
      kind: 'model',
      id: 'm',
      params: { anyp: { kind: 'cell' } },
      custom: { x: { kind: 'cell' } },
    });
  });

  it('keeps remarks where they were, around an implied id, in both printings and on one line', () => {
    const remarked: Node = {
      kind: 'model',
      id: 'm',
      children: [
        {
          kind: 'cell',
          id: 'cell',
          params: { size: 1 },
          remarks: [
            { type: 'comment', text: 'the head', at: 'head' },
            { type: 'comment', text: 'its size', at: { key: 'size' } },
            { type: 'note', text: 'last', at: 'tail' },
          ],
        },
      ],
    };
    const codec = sexprCodec({ language: Sections, stored: true });
    const text = codec.encode(remarked);
    expect(text).not.toContain('(cell cell');
    same(remarked, codec.decode(text).node!);
    const line = printSexprLine(remarked, { language: Sections });
    expect(line).not.toContain('(cell cell');
    same(remarked, parseSexpr(line, { idIsHead, remarks: true }).node!);
  });

  it('refuses to print a node of an idIsHead kind with no id: it would read back with one', () => {
    expect(() => printSexpr({ kind: 'model', children: [{ kind: 'cell' }] }, { language: Sections })).toThrow(
      /whose id is its head/,
    );
    // without the language there is no rule: it prints, and reads back without an id
    expect(printSexpr({ kind: 'model', children: [{ kind: 'cell' }] })).toBe('(model (cell))');
  });
});

describe('repr/schema: idIsHead in a language', () => {
  const withKind = (spec: KindSpec, kind = 'sec'): Language => ({
    ...Sections,
    kinds: { ...Sections.kinds, [kind]: spec },
  });
  const codes = (l: Language) => checkLanguage(l).map((i) => [i.code, i.address]);

  it('takes it on an id kind with a required id', () => {
    expect(checkLanguage(Sections)).toEqual([]);
    expect([...idIsHeadOf([Sections])]).toEqual(['cell']);
    expect([...idIsHeadOf([])]).toEqual([]);
  });

  it('refuses it on an optional or forbidden id, a data form, or a kind that is no id', () => {
    const name = 'repr.schema.language.name';
    expect(codes(withKind({ doc, parents: [], idIsHead: true }))).toEqual([[name, '/sec']]);
    expect(codes(withKind({ doc, parents: [], ids: 'optional', idIsHead: true }))).toEqual([[name, '/sec']]);
    expect(codes(withKind({ doc, parents: [], ids: 'forbidden', idIsHead: true }))).toEqual([[name, '/sec']]);
    const data = { args: [{ name: 'x', type: 'number', doc }] } as const;
    expect(codes(withKind({ doc, parents: [], ids: 'required', idIsHead: true, data }))).toEqual([[name, '/sec']]);
    expect(codes(withKind({ doc, parents: [], ids: 'required', idIsHead: true }, 'ns:sec')).map(([c]) => c)).toEqual([
      name,
    ]);
  });
});
