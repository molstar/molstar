/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Record kinds (_spec/schema.md "Definitions", Record kinds): a language names a kind whose node, held at a def's
// parameters, a use's arguments or a body root's exposed names, is read as the record of its params; `checkLanguage`
// checks it and the declarations of the keys, and one reader reads the keys.

import { describe, expect, it } from 'vitest';
import {
  address,
  hashNode,
  type Issue,
  isAddressAtom,
  type Node,
  type Value,
  type ValueRecord,
} from '../../tree/index.js';
import { sym } from '../../tree/values.js';
import { keyRecord, paramSpecOf } from '../definitions.js';
import { checkLanguage, type Language, normalize, type ParamSpec, validate, validateChanges } from '../index.js';
import { doc, fields, hole, Lab, n, NodeLab, RecLab, set, use } from './defs-fixtures.js';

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

/** RecLab with its def's parameters declared a map of any: records only. */
const MapLab = {
  ...RecLab,
  kinds: { ...RecLab.kinds, def: { ...RecLab.kinds.def, params: { params: Lab.kinds.def.params.params } } },
} as Language;

describe('repr/schema: the record reader', () => {
  const def = (params: unknown): Node => ({ kind: 'def', id: 'g', params: { params: params as never } });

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
    // a node slot of the record kind takes its nodes only
    expect(keyRecord(NodeLab, def({ a: 1 }), 'params')).toBe('malformed');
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

  it("keeps a record-kind node at a type's other keys a node, as the counts and ref holders read it", () => {
    const d = RecLab.definitions;
    const node = fields({ a: sym('x') });
    const spec = paramSpecOf(fields({ type: 'string', x: node, y: { z: [node] } }), d) as unknown as {
      x: unknown;
      y: unknown;
    };
    expect(spec.x).toBe(node);
    expect(spec.y).toEqual({ z: [node] });
    // an enum is a list of texts: a node there is no type in either reading
    expect(paramSpecOf(fields({ type: 'string', enum: [node] }), d)).toBeUndefined();
    // the placed-value counts read it as a node of any kind there: a group of the same params counts alike
    const count = (x: Node) => {
      for (let maxNodes = 1; ; maxNodes++) {
        const l = { ...RecLab, definitions: { ...RecLab.definitions, maxNodes } } as Language;
        const t = doc([n('def', 'g', { params: { p: { type: 'any', x } } }, n('group', 'b'))]);
        if (!validate(l, t).some((i) => i.code === 'repr.schema.def.nodes')) return maxNodes;
      }
    };
    expect(count(node)).toBe(count(n('group', undefined, { a: sym('x') })));
  });

  it('reads a field or a column named `default` as a type, in a union too, in both spellings', () => {
    const d = RecLab.definitions;
    for (const R of [(r: Record<string, Value>): Value => r, fields]) {
      const t = R({
        type: 'union',
        of: [
          R({ type: 'record', fields: R({ default: R({ type: 'number', default: R({ a: 1 }) }) }) }),
          R({ type: 'table', columns: R({ default: R({ type: 'column', of: 'float32' }) }) }),
        ],
      });
      expect(paramSpecOf(t, d)).toEqual({
        type: 'union',
        doc: '',
        of: [
          { type: 'record', doc: '', fields: { default: { type: 'number', doc: '', default: R({ a: 1 }) } } },
          { type: 'table', doc: '', columns: { default: { type: 'column', of: 'float32', doc: '' } } },
        ],
      });
    }
  });
});

describe('repr/schema: validation reads a record-kind node as the record of its params', () => {
  const at = (issues: readonly Issue[]) => issues.map((i) => `${i.code} ${(i.path ?? []).join('.')}`);
  const ok = n('group', 'b');
  /** A def `g`'s issues with these parameters, in both spellings: the record's, and the node's (`params` added). */
  const both = (params: Record<string, unknown>, l: Language = RecLab) => {
    const v = (p: unknown) => at(validate(l, doc([n('def', 'g', { params: p as never }, ok)])));
    return { record: v(params), node: v(fields(params as never)) };
  };
  const P = 'children.0.children.0.params.params';

  it("reads a def's parameters in either spelling, each issue at the record's path", () => {
    expect(both({ a: { type: 'number', min: 0, default: 1 }, b: { type: 'string', required: true } })).toEqual({
      record: [],
      node: [],
    });
    expect(both({ a: { type: 'nope' } })).toEqual({
      record: [`repr.schema.def.parameter ${P}.a`],
      node: [`repr.schema.def.parameter ${P}.params.a`],
    });
    expect(both({ a: { type: 'number', min: 0, default: -1 } })).toEqual({
      record: [`repr.schema.def.default ${P}.a`],
      node: [`repr.schema.def.default ${P}.params.a`],
    });
    // a hole in a default is outside every body: found inside the node too
    expect(both({ a: { type: 'any', default: hole('q') } })).toEqual({
      record: [`repr.schema.def.hole_outside ${P}.a.default`],
      node: [`repr.schema.def.hole_outside ${P}.params.a.default`],
    });
    // a parameter's type written with the record kind at its record positions
    const listOf = fields({
      type: 'list',
      of: fields({ type: 'record', fields: fields({ x: fields({ type: 'number' }) }) }),
    });
    expect(both({ a: listOf })).toEqual({ record: [], node: [] });
    // node slots of the record kind take the node alone: no unknown param of the record kind
    expect(at(validate(NodeLab, doc([n('def', 'g', { params: fields({ a: listOf }) }, ok)])))).toEqual([]);
  });

  it('reads a field and a column named `default` as types: validated, typing arguments, counted alike', () => {
    const R = (r: Record<string, Value>): Value => r;
    const typeOf = (S: (r: Record<string, Value>) => Value) => ({
      r: S({ type: 'record', fields: S({ default: S({ type: 'number', min: 0 }) }) }),
      t: S({ type: 'table', columns: S({ default: S({ type: 'column', of: 'float32' }) }) }),
    });
    expect(both(typeOf(R))).toEqual({ record: [], node: [] });
    expect(both(typeOf(fields))).toEqual({ record: [], node: [] });
    expect(both({ r: fields({ type: 'record', fields: fields({ default: fields({ type: 'nope' }) }) }) })).toEqual({
      record: [`repr.schema.def.parameter ${P}.r`],
      node: [`repr.schema.def.parameter ${P}.params.r`],
    });
    // the arguments typed by it, in both spellings of the def's parameters
    const W = 'children.1.params.with';
    const host = (S: (r: Record<string, Value>) => Value, w: Value) =>
      at(
        validate(
          RecLab,
          doc([n('def', 'g', { params: S(typeOf(S)) as never }, ok)], use('u', 'g', { with: w as never })),
        ),
      );
    for (const S of [R, fields]) {
      expect(host(S, { r: { default: 1 }, t: { default: new Float32Array([1]) } })).toEqual([]);
      expect(host(S, { r: { default: -1 }, t: { default: 'x' } })).toEqual([
        `repr.schema.param.range ${W}.r.default`,
        `repr.schema.param.type ${W}.t.default`,
      ]);
    }
    // the placed-value counts read it as a type: both spellings meet the bound at one edge
    const edge = (S: (r: Record<string, Value>) => Value) => {
      for (let maxNodes = 1; ; maxNodes++) {
        const l = { ...RecLab, definitions: { ...RecLab.definitions, maxNodes } } as Language;
        const issues = validate(l, doc([n('def', 'g', { params: S(typeOf(S)) as never }, ok)]));
        if (!issues.some((i) => i.code === 'repr.schema.def.nodes')) return { maxNodes, issues: at(issues) };
      }
    };
    expect(edge(fields)).toEqual(edge(R));
    expect(edge(R).issues).toEqual([]);
  });

  it('refuses a malformed parameters record with its one issue, never a slot issue beside it', () => {
    const v = (l: Language, p: unknown) => at(validate(l, doc([n('def', 'g', { params: p as never }, ok)])));
    const one = [`repr.schema.def.parameter ${P}`];
    expect(v(RecLab, 'x')).toEqual(one);
    expect(v(RecLab, n('group', undefined, { a: 1 }))).toEqual(one);
    expect(v(RecLab, { ...fields({ a: { type: 'number' } }), id: 'f' })).toEqual(one);
    expect(v(RecLab, { ...fields({ a: { type: 'number' } }), children: [n('group', 'c')] })).toEqual(one);
    expect(v(NodeLab, { a: { type: 'number' } })).toEqual(one);
    expect(v(NodeLab, n('group', undefined, { a: 1 }))).toEqual(one);
    expect(v(MapLab, fields({ a: { type: 'number' } }))).toEqual(one);
  });

  const leafDef = (params: unknown = { r: { type: 'number', min: 0, required: true } }) =>
    n('def', 'l', { params: params as never }, n('leaf', 'x', { radius: hole('r') }));
  const host = (w: unknown, l: Language = RecLab, def = leafDef()) =>
    at(validate(l, doc([def], n('group', 'h', undefined, use('u', 'l', { with: w as never })))));
  const W = 'children.1.children.0.params.with';

  it("reads a use's arguments in either spelling, each issue at the record's path", () => {
    expect(host({ r: 1 })).toEqual([]);
    expect(host(fields({ r: 1 }))).toEqual([]);
    const nodeDef = leafDef(fields({ r: fields({ type: 'number', min: 0, required: true }) }));
    expect(host(fields({ r: 1 }), NodeLab, nodeDef)).toEqual([]);
    expect(host({ r: -1, nope: 1 })).toEqual([
      `repr.schema.param.range ${W}.r`,
      `repr.schema.def.arg_unknown ${W}.nope`,
    ]);
    expect(host(fields({ r: -1, nope: 1 }))).toEqual([
      `repr.schema.param.range ${W}.params.r`,
      `repr.schema.def.arg_unknown ${W}.params.nope`,
    ]);
    expect(host({})).toEqual([`repr.schema.def.arg_missing ${W}.r`]);
    expect(host(fields({}))).toEqual([`repr.schema.def.arg_missing ${W}.params.r`]);
    // the def's parameters in the node spelling type the arguments alike
    const def = leafDef(fields({ r: fields({ type: 'number', min: 0, required: true }) }));
    expect(host(fields({ r: -1 }), RecLab, def)).toEqual([`repr.schema.param.range ${W}.params.r`]);
    expect(host({ r: -1 }, RecLab, def)).toEqual([`repr.schema.param.range ${W}.r`]);
  });

  it('refuses malformed arguments with their one issue (a required one then missing, as of any malformed record)', () => {
    const one = [`repr.schema.param.type ${W}`, `repr.schema.def.arg_missing ${W}.r`];
    expect(host('x')).toEqual(one);
    expect(host(n('group', undefined, { r: 1 }))).toEqual(one);
    expect(host({ ...fields({ r: 1 }), args: [1] })).toEqual(one);
    const nodeDef = leafDef(fields({ r: fields({ type: 'number', min: 0, required: true }) }));
    expect(host({ r: 1 }, NodeLab, nodeDef)).toEqual(one);
    // arguments declared a map of any take records only: a record-kind node there is the one issue
    const MapWith = {
      ...RecLab,
      kinds: { ...RecLab.kinds, use: { ...RecLab.kinds.use, params: Lab.kinds.use.params } },
    } as Language;
    expect(host(fields({ r: 1 }), MapWith)).toEqual(one);
    expect(host({ r: 1 }, MapWith)).toEqual([]);
  });

  it('finds the holes and uses inside a record-kind node of arguments in a body', () => {
    const groupDef = n('def', 'g', undefined, n('group', 'b', { color: 'red' }));
    const outer = (w: Node) =>
      n(
        'def',
        'o',
        { params: fields({ s: fields({ type: 'number', min: 0, required: true }) }) },
        n('group', 'r', undefined, use('x', 'l', { with: w })),
      );
    const v = (w: Node) => at(validate(RecLab, doc([leafDef(), groupDef, outer(w)])));
    const X = 'children.0.children.2.children.0.children.0.params.with.params';
    expect(v(fields({ r: hole('s') }))).toEqual([]);
    expect(v(fields({ r: hole('nope') }))).toEqual([`repr.schema.def.hole_unknown ${X}.r.args.0`]);
    // a use in an unknown argument is scanned as an untyped value: its holes found
    expect(v(fields({ r: 1, extra: use(undefined, 'g', { color: hole('nope') }) }))).toEqual([
      `repr.schema.def.arg_unknown ${X}.extra`,
      `repr.schema.def.hole_unknown ${X}.extra.params.color.args.0`,
    ]);
  });

  it("reads a body root's exposed names in either spelling", () => {
    const g = (exposes: unknown) =>
      n(
        'def',
        'g',
        undefined,
        n('group', 'b', { exposes: exposes as never }, n('group', 'c', undefined, n('leaf', 'd', { radius: 1 }))),
      );
    const tip = (exposes: unknown, value = 2) =>
      at(
        validate(
          RecLab,
          doc(
            [g(exposes)],
            use('u', 'g', {
              set: set(n('set', undefined, { at: './(exposed tip)', key: 'radius', value })),
            }),
          ),
        ),
      );
    expect(tip({ tip: address('./c/d') })).toEqual([]);
    expect(tip(fields({ tip: address('./c/d') }))).toEqual([]);
    // a name it does not expose is off the surface, in either spelling
    const S = 'repr.schema.def.surface children.1.params.set.children.0.params.at';
    expect(tip({ top: address('./c/d') })).toEqual([S]);
    expect(tip(fields({ top: address('./c/d') }))).toEqual([S]);
    const E = 'children.0.children.0.children.0.params.exposes';
    expect(tip(fields({ tip: address('./c/d'), up: address('../x'), abs: address('/defs') }))).toEqual([
      `repr.schema.def.outward ${E}.params.up`,
      `repr.schema.ref.address ${E}.params.abs`,
    ]);
    expect(tip(fields({ tip: address('./c/d'), off: address('./c/x') }))).toEqual([]);
    expect(tip(n('group', undefined, { tip: address('./c/d') }))).toEqual([`repr.schema.param.type ${E}`, S]);
    // a record-kind node with an id, children or args is no record: the one issue, the name then unknown
    const named = fields({ tip: address('./c/d') });
    for (const bad of [
      { ...named, id: 'f' },
      { ...named, children: [n('group', 'z')] },
      { ...named, args: [1] },
    ])
      expect(tip(bad)).toEqual([`repr.schema.param.type ${E}`, S]);
  });
});

describe('repr/schema: normalization and change validation of a record-kind node', () => {
  const body = (exposes: Value) =>
    n('group', 'b', { exposes }, n('group', 'c', undefined, n('leaf', 'd', { radius: 1 })));
  const tree = (exposes: Value) => doc([n('def', 'g', undefined, body(exposes))]);

  it("normalizes a body root's exposed names in a record-kind node, the node kept as written", () => {
    const out = normalize(RecLab, tree(fields({ tip: './c/d' })));
    const ex = out.children![0].children![0].children![0].params!.exposes as Node;
    expect(ex.kind).toBe('fields');
    expect(isAddressAtom(ex.params!.tip)).toBe(true);
    // the record-kind node's remarks are its own, kept
    const remarked = { ...fields({ tip: './c/d' }), remarks: [{ text: 'mine' }] } as Node;
    const kept = normalize(RecLab, tree(remarked)).children![0].children![0].children![0].params!.exposes as Node;
    expect(kept.remarks).toEqual([{ text: 'mine' }]);
    // normalized once, the tree comes back as it is
    expect(normalize(RecLab, out)).toBe(out);
    // the record spelling as before; the two spellings are two values with two hashes
    const asRecord = normalize(RecLab, tree({ tip: './c/d' }));
    expect(isAddressAtom((asRecord.children![0].children![0].children![0].params!.exposes as ValueRecord).tip)).toBe(
      true,
    );
    expect(hashNode(asRecord)).not.toBe(hashNode(out));
    // a malformed one is left as written
    const other = n('group', undefined, { tip: './c/d' });
    expect(normalize(RecLab, tree(other)).children![0].children![0].children![0].params!.exposes).toBe(other);
  });

  const none = { made: [], params: [], children: [], removed: [], moved: [] };
  const changed = (at: string[], key: string) => ({ ...none, params: [{ at, keys: [key], where: 'params' as const }] });

  it("checks a def's changed parameters, a use's changed arguments and a body root's changed names by their role", () => {
    const leaf = (params: Value, w: Value, exposes: Value) =>
      doc(
        [n('def', 'l', { params }, n('leaf', 'x', { radius: hole('r'), exposes }))],
        n('group', 'h', undefined, use('u', 'l', { with: w })),
      );
    const P = fields({ r: fields({ type: 'number', min: 0, required: true }) });
    const ok = leaf(P, fields({ r: 1 }), fields({ me: address('.') }));
    expect(validate(RecLab, ok)).toEqual([]);
    const v = (t: Node, at: string[], key: string) =>
      validateChanges(RecLab, t, changed(at, key)).map((i) => `${i.code} ${(i.path ?? []).join('.')}`);
    expect(v(ok, ['defs', 'l'], 'params')).toEqual([]);
    expect(
      v(leaf(fields({ r: fields({ type: 'nope' }) }), fields({ r: 1 }), undefined as never), ['defs', 'l'], 'params'),
    ).toEqual(['repr.schema.def.parameter children.0.children.0.params.params.params.r']);
    expect(v(leaf(n('group', undefined, {}), fields({ r: 1 }), undefined as never), ['defs', 'l'], 'params')).toEqual([
      'repr.schema.def.parameter children.0.children.0.params.params',
    ]);
    expect(v(leaf(P, fields({ r: -1 }), undefined as never), ['h', 'u'], 'with')).toEqual([
      'repr.schema.param.range children.1.children.0.params.with.params.r',
    ]);
    expect(v(leaf(P, fields({ r: 1 }), fields({ me: address('../x') })), ['defs', 'l', 'x'], 'exposes')).toEqual([
      'repr.schema.def.outward children.0.children.0.children.0.params.exposes.params.me',
    ]);
  });
});

describe('repr/schema: a parameter type held at many places, read once an object', () => {
  const at = (issues: readonly Issue[]) => issues.map((i) => `${i.code} ${(i.path ?? []).join('.')}`);
  /** A record type of two fields, each the type one level down: 2^k places, k + 1 objects. */
  const doubled = (k: number, spell: (r: Record<string, Value>) => Value) => {
    let t = spell({ type: 'number' });
    for (let i = 0; i < k; i++) t = spell({ type: 'record', fields: spell({ a: t, b: t }) });
    return t;
  };
  const spellings = [(r: Record<string, Value>): Value => r, (r: Record<string, Value>): Value => fields(r)];

  const cases = [
    [Lab, spellings[0]],
    [RecLab, spellings[0]],
    [RecLab, spellings[1]],
  ] as const;
  const def = (k: number, spell: (r: Record<string, Value>) => Value, l: Language) =>
    at(validate(l, doc([n('def', 'g', { params: spell({ x: doubled(k, spell) }) as never }, n('group', 'b'))])));
  const bound = (l: Language, maxNodes: number) => ({ ...l, definitions: { ...l.definitions!, maxNodes } }) as Language;

  it('reads it as a type once an object, in both spellings', () => {
    for (const spell of spellings) {
      const spec = paramSpecOf(doubled(12, spell), RecLab.definitions);
      expect(spec?.type).toBe('record');
      const f = (spec as { fields: Record<string, ParamSpec> }).fields;
      expect(f.a).toBe(f.b);
    }
  });

  it("bounds a def's parameters before reading them as types, at the same edge in both spellings", () => {
    // 2^12 places of a few objects: past a bound of 1000, never walked at each
    for (const [l, spell] of cases) {
      expect(def(6, spell, bound(l, 1000))).toEqual([]);
      expect(def(12, spell, bound(l, 1000))).toEqual(['repr.schema.def.nodes children.0.children.0.params.params']);
    }
  });

  it('refuses 2^40 places at the default bound, reading its distinct objects', () => {
    for (const [l, spell] of cases)
      expect(def(40, spell, l)).toEqual(['repr.schema.def.nodes children.0.children.0.params.params']);
  });
});
