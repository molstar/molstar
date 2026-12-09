/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Record kinds (_spec/schema.md "Definitions", Record kinds): a language names a kind whose node, held at a def's
// parameters, a use's arguments or a body root's exposed names, is read as the record of its params; `checkLanguage`
// checks it and the declarations of the keys, and one reader reads the keys.

import { describe, expect, it } from 'vitest';
import type { Node } from '../../tree/index.js';
import { keyRecord, paramSpecOf } from '../definitions.js';
import { checkLanguage, type Language } from '../index.js';
import { fields, Lab, n, NodeLab, RecLab } from './defs-fixtures.js';

const misfits = (l: Language) => checkLanguage(l).filter((i) => i.code === 'repr.schema.language.definitions').length;

describe('repr/schema: a record kind, checked by checkLanguage', () => {
  it('is a kind of the language with no id, no positional values, no params and no other role', () => {
    expect(checkLanguage(RecLab)).toEqual([]);
    expect(checkLanguage(NodeLab)).toEqual([]);
    const defs = RecLab.definitions;
    const withKind = (spec: object) => ({ ...RecLab, kinds: { ...RecLab.kinds, fields: spec } }) as Language;
    const base = RecLab.kinds.fields;
    expect(misfits({ ...RecLab, definitions: { ...defs, recordKind: 'nope' } })).toBe(1);
    expect(misfits(withKind({ ...base, ids: undefined }))).toBe(0); // ids absent
    expect(misfits(withKind({ ...base, ids: 'optional' }))).toBe(1);
    expect(misfits(withKind({ ...base, ids: 'required' }))).toBe(1);
    expect(misfits(withKind({ ...base, params: { x: { type: 'number', doc: '' } } }))).toBe(1);
    expect(misfits(withKind({ ...base, params: {} }))).toBe(0);
    expect(
      misfits(withKind({ ...base, data: { args: [{ name: 'x', type: 'string', required: true, doc: '' }] } })),
    ).toBe(1);
    // another role of definitions: a kind or form named twice
    for (const role of ['def', 'use', 'arg'])
      expect(misfits({ ...RecLab, definitions: { ...defs, recordKind: role } })).toBeGreaterThan(0);
  });

  it('lets parameters and arguments be declared any, a map of any, or a node slot of the record kind alone', () => {
    const declare = (l: Language, def: object, w: object) =>
      ({
        ...l,
        kinds: {
          ...l.kinds,
          def: { ...l.kinds.def, params: { params: { ...def, doc: '' } } },
          use: { ...l.kinds.use, params: { ...l.kinds.use.params, with: { ...w, doc: '' } } },
        },
      }) as Language;
    const any = { type: 'any' };
    const map = { type: 'map', of: { type: 'any' } };
    const slot = (kinds: string[], language = 'lab') => ({ type: 'node', language, kinds });
    expect(misfits(declare(RecLab, any, any))).toBe(0);
    expect(misfits(declare(RecLab, map, map))).toBe(0);
    expect(misfits(declare(RecLab, slot(['fields']), slot(['fields'])))).toBe(0);
    expect(misfits(declare(RecLab, slot(['fields', 'group']), any))).toBe(1);
    expect(misfits(declare(RecLab, any, slot(['group'])))).toBe(1);
    expect(misfits(declare(RecLab, { type: 'node', language: 'lab' }, any))).toBe(1);
    expect(misfits(declare(RecLab, any, slot(['fields'], 'lab.override')))).toBe(1);
    expect(misfits(declare(RecLab, { type: 'map', of: { type: 'number' } }, any))).toBe(1);
    // with no record kind, a node slot holds no record
    const { recordKind: _, ...plain } = RecLab.definitions;
    expect(misfits(declare({ ...RecLab, definitions: plain }, slot(['fields']), any))).toBe(1);
    expect(misfits(declare({ ...RecLab, definitions: plain }, any, slot(['fields'])))).toBe(1);
  });
});

describe('repr/schema: the record reader', () => {
  const def = (params: unknown): Node => ({ kind: 'def', id: 'g', params: { params: params as never } });
  const MapLab = {
    ...RecLab,
    kinds: { ...RecLab.kinds, def: { ...RecLab.kinds.def, params: { params: Lab.kinds.def.params.params } } },
  } as Language;

  it('reads a record as itself and a node of the record kind as its params', () => {
    const r = { a: { type: 'number' } };
    expect(keyRecord(RecLab, def(r), 'params')).toEqual({ record: r });
    const f = fields(r);
    expect(keyRecord(RecLab, def(f), 'params')).toEqual({ record: r, node: f });
    expect(keyRecord(NodeLab, def(f), 'params')).toEqual({ record: r, node: f });
    // an empty node is the empty record
    expect(keyRecord(RecLab, def({ kind: 'fields' }), 'params')).toEqual({ record: {}, node: { kind: 'fields' } });
    expect(keyRecord(RecLab, n('def', 'g'), 'params')).toBeUndefined();
  });

  it('refuses another value, another kind, a record-kind node with an id, children or args, or one at a map', () => {
    for (const v of [
      'x',
      [1],
      n('group', undefined, { a: 1 }),
      { ...fields({ a: 1 }), id: 'f' },
      { ...fields({ a: 1 }), children: [n('group', 'c')] },
      { ...fields({ a: 1 }), args: [1] },
    ])
      expect(keyRecord(RecLab, def(v), 'params')).toBe('malformed');
    expect(keyRecord(MapLab, def(fields({ a: 1 })), 'params')).toBe('malformed');
    expect(keyRecord(MapLab, def({ a: 1 }), 'params')).toEqual({ record: { a: 1 } });
    // a language with no record kind reads records only
    expect(keyRecord(Lab, def(fields({ a: 1 })), 'params')).toBe('malformed');
  });

  it("reads a parameter's type with the record kind at every record position, never in a default", () => {
    const d = RecLab.definitions;
    const t = fields({
      type: 'union',
      of: [
        fields({ type: 'list', of: fields({ type: 'number' }) }),
        fields({ type: 'record', fields: fields({ x: fields({ type: 'string' }) }) }),
        fields({ type: 'map', of: fields({ type: 'boolean' }) }),
        fields({ type: 'table', columns: fields({ c: fields({ type: 'column', of: 'float' }) }) }),
      ],
      default: fields({ a: 1 }),
    });
    const spec = paramSpecOf(t, d);
    expect(spec).toEqual({
      type: 'union',
      doc: '',
      of: [
        { type: 'list', doc: '', of: { type: 'number', doc: '' } },
        { type: 'record', doc: '', fields: { x: { type: 'string', doc: '' } } },
        { type: 'map', doc: '', of: { type: 'boolean', doc: '' } },
        { type: 'table', doc: '', columns: { c: { type: 'column', of: 'float', doc: '' } } },
      ],
      default: fields({ a: 1 }),
    });
    // with no record kind, a node is no type
    expect(paramSpecOf(t)).toBeUndefined();
    expect(paramSpecOf({ ...fields({ type: 'number' }), id: 'x' }, d)).toBeUndefined();
  });
});
