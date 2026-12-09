/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { address, type Node } from '../../tree/index.js';
import { checkLanguage, defineLanguage, type Language, validate } from '../index.js';
import { Lab } from './defs-fixtures.js';

const any = { type: 'any', doc: 'Anything.' } as const;
const num = (name: string) => ({ name, type: 'number', doc: 'A number.' }) as const;

/** A language with expressions: two operators declared as data forms, a dotted id, its own dotted kind. */
const Expr = defineLanguage({
  id: 'org.expr',
  version: '1.0.0',
  root: 'doc',
  doc: 'Expressions held as values.',
  kinds: {
    doc: {
      doc: 'The root.',
      parents: [],
      params: {
        test: { type: 'node', language: 'org.expr', doc: 'A predicate.' },
        at: { type: 'ref', doc: 'A ref.' },
        any,
      },
    },
    item: { doc: 'An item.', parents: ['doc'] },
    'org.expr:group': { doc: 'Its own kind in its namespace.', parents: ['doc'] },
    '>': { doc: 'Greater than.', parents: [], data: { args: [num('a'), num('b')] } },
    '?': { doc: 'Optional.', parents: [], ids: 'forbidden', data: { args: [{ name: 'x', ...any }], min: 0 } },
    value: {
      doc: 'A value by name.',
      parents: [],
      data: { args: [{ name: 'name', type: 'string', doc: 'Its name.' }] },
    },
  },
});

const languages = (id: string) => (id === 'org.expr' ? Expr : undefined);
const codes = (root: Node, language: Language = Expr) =>
  validate(language, root, { languages }).map((i) => [i.code, i.severity]);

describe('repr/schema: operator kinds in a language', () => {
  it('takes an operator kind declared as a data form, and refuses one without data or with ids', () => {
    expect(checkLanguage(Expr)).toEqual([]);
    const broken = {
      ...Expr,
      kinds: {
        ...Expr.kinds,
        '<': { doc: 'No data.', parents: [] },
        '=': { doc: 'Ids.', parents: [], ids: 'optional', data: { args: [num('a'), num('b')] } },
        '=>': { doc: 'No operator.', parents: [], data: { args: [num('a')] } },
      },
    } as unknown as Language;
    expect(checkLanguage(broken).map((i) => i.code)).toEqual([
      'repr.schema.language.name',
      'repr.schema.language.name',
      'repr.schema.language.name',
    ]);
  });

  it('takes a dotted exposed step, and refuses an operator one', () => {
    const exposed = (step: string) =>
      checkLanguage({ ...Lab, definitions: { ...Lab.definitions!, exposed: step } }).map((i) => i.code);
    expect(exposed('org.lab:exposed')).toEqual([]);
    expect(exposed('>')).toEqual(['repr.schema.language.definitions']);
  });

  it('lets a language whose id is no namespace write its kinds bare', () => {
    const Bare = defineLanguage({
      id: 'Ab',
      version: '1.0.0',
      root: 'doc',
      doc: 'An id outside the namespace grammar.',
      kinds: { doc: { doc: 'The root.', parents: [] }, item: { doc: 'An item.', parents: ['doc'] } },
    });
    expect(validate(Bare, { kind: 'doc', children: [{ kind: 'item' }] })).toEqual([]);
    expect(validate(Bare, { kind: 'doc', children: [{ kind: 'other' }] }).map((i) => i.code)).toEqual([
      'repr.schema.kind.unknown',
    ]);
  });

  it('validates a declared operator form as a data form, and reports an undeclared one as an unknown kind', () => {
    expect(codes({ kind: 'doc', params: { test: { kind: '>', args: [1, 2] } } })).toEqual([]);
    expect(codes({ kind: 'doc', params: { test: { kind: '?' } } })).toEqual([]);
    expect(codes({ kind: 'doc', params: { test: { kind: '>', args: [1, 'a'] } } })).toEqual([
      ['repr.schema.param.type', 'error'],
    ]);
    expect(codes({ kind: 'doc', params: { test: { kind: '*', args: [1, 2] } } })).toEqual([
      ['repr.schema.kind.unknown', 'error'],
    ]);
    // a value of no type is not read: an operator there is data
    expect(codes({ kind: 'doc', params: { any: { kind: '*', args: [1, 2] } } })).toEqual([]);
  });

  it('leaves the forms inside an address to their resolver, declared or not', () => {
    expect(codes({ kind: 'doc', params: { at: address('/x/(f :test (* (value a) 2))') } })).toEqual([]);
  });

  it("compares a kind's namespace whole: its own id, or foreign", () => {
    expect(codes({ kind: 'doc', children: [{ kind: 'org.expr:group' }] })).toEqual([]);
    expect(codes({ kind: 'doc', children: [{ kind: 'org.expr:other' }] })).toEqual([
      ['repr.schema.kind.unknown', 'error'],
    ]);
    for (const kind of ['org.expr.sub:x', 'org:x', 'expr:x'])
      expect(codes({ kind: 'doc', children: [{ kind }] })).toEqual([['repr.schema.kind.extension', 'warning']]);
    // an extension's param key in a dotted namespace rides along unchecked
    expect(codes({ kind: 'doc', params: { 'org.tool:k': 1 } })).toEqual([]);
    expect(codes({ kind: 'doc', params: { 'org.expr:k': 1 } })).toEqual([['repr.schema.param.unknown', 'error']]);
  });
});
