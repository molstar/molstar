/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patches' conformance cases of definitions with a record kind (_spec/schema.md "Definitions", Record kinds;
// _spec/patches.md "Patches", Link integrity), part of `PatchCases` through the definitions' cases, in a language of
// their own (`pcr`, its def's parameters and its use's arguments untyped, so both spellings are written): each case
// twice, its records written as records and as nodes of the record kind. A ref argument (absolute, and relative from
// its use) followed through a move and a rename; an exposed name reached through a name a record-kind node declares,
// kept by link integrity, its node renamed; a chain's exposed names; a relative ref in a parameter's default, its type
// written with the record kind, and one in a field and a column named `default`; a def's parameter renamed and its uses
// re-validated, the renamed hole set into a typed slot of the body (one of another type, or naming no parameter,
// refused); arguments of a record type and of a list of records re-validated after a `set` of the key; a record-kind
// node at a same-named key of another kind, and at another key of a parameter's type, a node like any other. The
// expected trees are written by hand.

import { defineLanguage, type Language } from '../schema/index.js';
import { address, type Node, type Value } from '../tree/index.js';
import type { PatchCase } from './conformance.js';
import type { ApplyOptions, Op } from './patch.js';

const any = { type: 'any', doc: 'Anything.' } as const;

/** Defs in a container, groups and leaves, a use, a hole, and the record kind `rec`. */
export const PatchRecordsLanguage: Language = defineLanguage({
  id: 'pcr',
  version: '1.0.0',
  root: 'doc',
  doc: "The patches' conformance trees with definitions and a record kind.",
  kinds: {
    doc: { doc: 'The root.', parents: [] },
    defs: { doc: 'Where definitions live.', parents: ['doc'], ids: 'required' },
    def: { doc: 'A definition.', parents: ['defs'], ids: 'required', params: { params: any } },
    use: {
      doc: 'A use.',
      parents: [],
      params: {
        def: { type: 'ref', required: true, doc: 'The definition.' },
        with: any,
        set: { type: 'node', language: 'pcr.override', doc: 'The overrides.' },
      },
    },
    group: {
      doc: 'A group.',
      parents: ['doc', 'group'],
      ids: 'required',
      params: {
        label: { type: 'string', doc: 'A label.' },
        target: { type: 'ref', doc: 'A ref.' },
        extra: any,
        // keys named as definitions' are, on a kind that is no def or use: a record-kind node there is a node
        with: any,
        params: any,
      },
    },
    leaf: {
      doc: 'A leaf.',
      parents: ['group'],
      ids: 'required',
      params: { label: { type: 'string', doc: 'A label.' } },
    },
    arg: {
      doc: 'A hole.',
      parents: [],
      data: { args: [{ name: 'name', type: 'string', required: true, doc: 'The parameter.' }] },
    },
    rec: { doc: 'A record, written as a node.', parents: [], ids: 'forbidden' },
  },
  definitions: {
    def: 'def',
    use: 'use',
    param: 'arg',
    exposed: 'exposed',
    keys: { parameters: 'params', exposes: 'exposes', def: 'def', with: 'with', set: 'set' },
    recordKind: 'rec',
  },
});

type P = Record<string, Value>;
/** A record as a spelling writes it: itself, or a node of the record kind. */
type Spell = (fields: P) => Value;
const asRecord: Spell = (fields) => fields;
const asNode: Spell = (fields) => ({ kind: 'rec', params: fields });

const nd = (kind: string, id?: string, params?: P, ...children: Node[]): Node => ({
  kind,
  ...(id !== undefined ? { id } : {}),
  ...(params ? { params } : {}),
  ...(children.length ? { children } : {}),
});
const group = (id: string, params?: P, ...children: Node[]) => nd('group', id, params, ...children);
const leaf = (id: string, params?: P) => nd('leaf', id, params);
const use = (id: string, def: string, extra: P = {}) => nd('use', id, { def: address(def), ...extra });
const hole = (name: string): Node => ({ kind: 'arg', args: [name] });
const doc = (defs: readonly Node[], ...rest: Node[]): Node =>
  nd('doc', undefined, undefined, nd('defs', 'defs', undefined, ...defs), ...rest);
const move = (at: string[], parent: string[], rename?: string): Op => ({
  op: 'move',
  at,
  parent,
  place: { last: true },
  ...(rename ? { rename } : {}),
});
const rename = (path: string[], to: string): Op => move(path, path.slice(0, -1), to);

/** The cases, each written in both spellings of its records. */
export function recordKindCases(): PatchCase[] {
  const lang: ApplyOptions = { language: PatchRecordsLanguage };
  const at = address;
  const cases: PatchCase[] = [];
  for (const [spelling, R] of [
    ['records', asRecord],
    ['record-kind nodes', asNode],
  ] as const) {
    const name = (s: string) => `${s} (${spelling})`;
    const no = (n: string, root: Node, ops: Op[], codes: string[]): PatchCase => ({
      name: name(n),
      root,
      patch: { ops },
      options: lang,
      expect: { ok: false, codes },
    });
    const ok = (n: string, root: Node, ops: Op[], result: Node): PatchCase => ({
      name: name(n),
      root,
      patch: { ops },
      options: lang,
      expect: { ok: true, root: result, codes: [] },
    });
    /** A parameter `t` (a ref), `n` (a record of a number), `l` (a list of records of a string), by type as data. */
    const params = (t = 't') =>
      R({
        [t]: R({ type: 'ref' }),
        n: R({ type: 'record', fields: R({ x: R({ type: 'number' }) }) }),
        l: R({ type: 'list', of: R({ type: 'record', fields: R({ y: R({ type: 'string' }) }) }), default: [] }),
      });
    /** d: r { target ← t, extra ← [n]; exposes tip → ./g/b } → a, g → b, c. */
    const D = (o: { g?: string; tip?: string; t?: string } = {}) =>
      nd(
        'def',
        'd',
        { params: params(o.t) },
        group(
          'r',
          {
            target: hole(o.t ?? 't'),
            extra: [hole('n')],
            exposes: R({ tip: at(o.tip ?? `./${o.g ?? 'g'}/b`) }),
          },
          leaf('a'),
          group(o.g ?? 'g', undefined, leaf('b'), leaf('c')),
        ),
      );
    /** c: a chain on d, its body root the use r exposing deep → ./a. */
    const C = (deep = './a', t = '/k/p') =>
      nd(
        'def',
        'c',
        { params: R({}) },
        use('r', '/defs/d', { with: R({ t: at(t), n: { x: 2 } }), exposes: R({ deep: at(deep) }) }),
      );
    const args = (t: string, n: Value = { x: 1 }, l: Value = [{ y: 'a' }]) => R({ t: at(t), n, l });
    /** host h holding `extra` and a use u of d with `with`; k holding p, a ref argument's target; a use w of c. */
    const tree = (o: { d?: Node; c?: Node; w?: Value; extra?: Value; k?: Node[]; p?: string } = {}) =>
      doc(
        [o.d ?? D(), o.c ?? C()],
        group(
          'h',
          o.extra !== undefined ? { extra: o.extra } : {},
          use('u', '/defs/d', { with: o.w ?? args('/k/p') }),
          use('w', '/defs/c'),
        ),
        group('k', undefined, ...(o.k ?? [group(o.p ?? 'p'), group('q')])),
      );

    cases.push(
      ok(
        'a record-kind node at a key named as a use’s arguments, on a kind that is no use, is a node: no holder',
        doc([], group('g', { with: R({ x: at('./a') }), params: R({ y: at('./a') }) }, group('a'), group('b'))),
        [move(['g', 'a'], ['g', 'b'])],
        doc(
          [],
          group(
            'g',
            spelling === 'records'
              ? { with: R({ x: at('./b/a') }), params: R({ y: at('./b/a') }) }
              : { with: R({ x: at('./a') }), params: R({ y: at('./a') }) },
            group('b', undefined, group('a')),
          ),
        ),
      ),
      ok(
        'a relative ref in a parameter’s default, its type written with the record kind, follows a rename',
        doc(
          [
            nd(
              'def',
              'm',
              {
                params: R({
                  t: R({ type: 'ref', default: at('./r/a') }),
                  n: R({ type: 'record', fields: R({ x: R({ type: 'ref', default: at('./r/a') }) }) }),
                }),
              },
              group('r', { target: hole('t') }, leaf('a')),
            ),
          ],
          group('h'),
        ),
        [rename(['defs', 'm', 'r', 'a'], 'a2')],
        doc(
          [
            nd(
              'def',
              'm',
              {
                params: R({
                  t: R({ type: 'ref', default: at('./r/a2') }),
                  n: R({ type: 'record', fields: R({ x: R({ type: 'ref', default: at('./r/a2') }) }) }),
                }),
              },
              group('r', { target: hole('t') }, leaf('a2')),
            ),
          ],
          group('h'),
        ),
      ),
      ok(
        'a relative ref in a field named `default`, and in a column so named, follows a rename',
        doc(
          [
            nd(
              'def',
              'm',
              {
                params: R({
                  n: R({ type: 'record', fields: R({ default: R({ type: 'ref', default: at('./r/a') }) }) }),
                  t: R({
                    type: 'table',
                    columns: R({ default: R({ type: 'list', of: R({ type: 'ref' }), x: at('./r/a') }) }),
                  }),
                }),
              },
              group('r', { extra: hole('n') }, leaf('a')),
            ),
          ],
          group('h'),
        ),
        [rename(['defs', 'm', 'r', 'a'], 'a2')],
        doc(
          [
            nd(
              'def',
              'm',
              {
                params: R({
                  n: R({ type: 'record', fields: R({ default: R({ type: 'ref', default: at('./r/a2') }) }) }),
                  t: R({
                    type: 'table',
                    columns: R({ default: R({ type: 'list', of: R({ type: 'ref' }), x: at('./r/a2') }) }),
                  }),
                }),
              },
              group('r', { extra: hole('n') }, leaf('a2')),
            ),
          ],
          group('h'),
        ),
      ),
      ok(
        'a record-kind node at another key of a parameter’s type is a node: its relative ref has no holder',
        doc(
          [
            nd(
              'def',
              'm',
              { params: R({ t: R({ type: 'any', x: asNode({ r: at('./r/a') }) }) }) },
              group('r', undefined, leaf('a')),
            ),
          ],
          group('h'),
        ),
        [rename(['defs', 'm', 'r', 'a'], 'a2')],
        doc(
          [
            nd(
              'def',
              'm',
              { params: R({ t: R({ type: 'any', x: asNode({ r: at('./r/a') }) }) }) },
              group('r', undefined, leaf('a2')),
            ),
          ],
          group('h'),
        ),
      ),
      ...boundCases(R, name),
      ok(
        'a ref argument is followed through a move',
        tree(),
        [move(['k', 'p'], ['k', 'q'])],
        tree({ w: args('/k/q/p'), k: [group('q', undefined, group('p'))], c: C('./a', '/k/q/p') }),
      ),
      ok(
        'a ref argument is followed through a rename, a chain’s argument too',
        tree(),
        [rename(['k', 'p'], 'p2')],
        doc(
          [D(), C('./a', '/k/p2')],
          group('h', {}, use('u', '/defs/d', { with: args('/k/p2') }), use('w', '/defs/c')),
          group('k', undefined, group('q'), group('p2')),
        ),
      ),
      ok(
        'a relative ref argument, from its use, is followed through a move',
        tree({ w: args('../../k/p') }),
        [move(['k', 'p'], ['k', 'q'])],
        tree({ w: args('../../k/q/p'), k: [group('q', undefined, group('p'))], c: C('./a', '/k/q/p') }),
      ),
      no(
        'removing a ref argument’s target is refused: it dangles',
        tree(),
        [{ op: 'remove', at: ['k', 'p'] }],
        ['repr.patch.dangling'],
      ),
      ok(
        'renaming a body node an exposed name reaches rewrites the name’s address',
        tree({ extra: [at('/h/u/(exposed tip)')] }),
        [rename(['defs', 'd', 'r', 'g'], 'g2')],
        tree({ d: D({ g: 'g2' }), extra: [at('/h/u/(exposed tip)')] }),
      ),
      no(
        'removing an exposed name a ref reaches is refused',
        tree({ extra: [at('/h/u/(exposed tip)')] }),
        [{ op: 'set', at: ['defs', 'd', 'r'], key: 'exposes', value: R({ top: at('./g/b') }) }],
        ['repr.patch.dangling'],
      ),
      no(
        'removing an exposed node a ref reaches through its name is refused',
        tree({ extra: [at('/h/u/(exposed tip)')] }),
        [{ op: 'remove', at: ['defs', 'd', 'r', 'g', 'b'] }],
        ['repr.patch.dangling'],
      ),
      ok(
        'a chain’s exposed name is followed through a rename of the inner body node it names',
        tree({ extra: [at('/h/w/(exposed deep)')] }),
        [rename(['defs', 'd', 'r', 'a'], 'a2')],
        doc(
          [
            nd(
              'def',
              'd',
              { params: params() },
              group(
                'r',
                { target: hole('t'), extra: [hole('n')], exposes: R({ tip: at('./g/b') }) },
                group('g', undefined, leaf('b'), leaf('c')),
                leaf('a2'),
              ),
            ),
            C('./a2'),
          ],
          group(
            'h',
            { extra: [at('/h/w/(exposed deep)')] },
            use('u', '/defs/d', { with: args('/k/p') }),
            use('w', '/defs/c'),
          ),
          group('k', undefined, group('p'), group('q')),
        ),
      ),
      no(
        'a def’s parameter renamed: its uses are re-validated, the body’s hole too',
        tree(),
        [{ op: 'set', at: ['defs', 'd'], key: 'params', value: params('t2') }],
        ['repr.schema.def.arg_unknown', 'repr.schema.def.hole_unknown'],
      ),
      ok(
        'a def’s parameter renamed with its hole and its uses’ arguments in one patch',
        tree(),
        [
          { op: 'set', at: ['defs', 'd'], key: 'params', value: params('t2') },
          { op: 'set', at: ['defs', 'd', 'r'], key: 'target', value: hole('t2') },
          { op: 'set', at: ['h', 'u'], key: 'with', value: R({ t2: at('/k/p'), n: { x: 1 }, l: [{ y: 'a' }] }) },
          {
            op: 'set',
            at: ['defs', 'c', 'r'],
            key: 'with',
            value: R({ t2: at('/k/p'), n: { x: 2 } }),
          },
        ],
        doc(
          [
            D({ t: 't2' }),
            nd(
              'def',
              'c',
              { params: R({}) },
              use('r', '/defs/d', { with: R({ t2: at('/k/p'), n: { x: 2 } }), exposes: R({ deep: at('./a') }) }),
            ),
          ],
          group(
            'h',
            {},
            use('u', '/defs/d', { with: R({ t2: at('/k/p'), n: { x: 1 }, l: [{ y: 'a' }] }) }),
            use('w', '/defs/c'),
          ),
          group('k', undefined, group('p'), group('q')),
        ),
      ),
      no(
        'a hole of another type set into a typed slot inside a body is refused',
        tree(),
        [{ op: 'set', at: ['defs', 'd', 'r'], key: 'label', value: hole('n') }],
        ['repr.schema.def.hole_type'],
      ),
      no(
        'a hole naming no parameter set into a typed slot inside a body is refused',
        tree(),
        [{ op: 'set', at: ['defs', 'd', 'r'], key: 'target', value: hole('nope') }],
        ['repr.schema.def.hole_unknown'],
      ),
      no(
        'an argument of a record type set wrong is refused',
        tree(),
        [{ op: 'set', at: ['h', 'u'], key: 'with', value: args('/k/p', { x: 'one' }) }],
        ['repr.schema.param.type'],
      ),
      no(
        'an argument of a list of records set wrong is refused',
        tree(),
        [{ op: 'set', at: ['h', 'u'], key: 'with', value: args('/k/p', { x: 1 }, [{ y: 1 }]) }],
        ['repr.schema.param.type'],
      ),
      ok(
        'arguments of a record type and of a list of records set anew',
        tree(),
        [{ op: 'set', at: ['h', 'u'], key: 'with', value: args('/k/p', { x: 3 }, [{ y: 'b' }, { y: 'c' }]) }],
        tree({ w: args('/k/p', { x: 3 }, [{ y: 'b' }, { y: 'c' }]) }),
      ),
      no(
        'arguments that are no record are refused',
        tree(),
        [{ op: 'set', at: ['h', 'u'], key: 'with', value: group('x') }],
        ['repr.schema.param.type'],
      ),
    );
  }
  return cases;
}

/** A language of the cases with a bound of 20 placed values. */
const Bounded: ApplyOptions = {
  language: { ...PatchRecordsLanguage, definitions: { ...PatchRecordsLanguage.definitions!, maxNodes: 20 } },
};

/**
 * A def's own values bounded again when a change writes its params or its custom data (the parameters' 2, a and its
 * type, beside them): another param and a custom key past the bound, and parameters under it alone, over it with the
 * rest.
 */
function boundCases(R: Spell, name: (s: string) => string): PatchCase[] {
  const items = (k: number) => Array.from({ length: k }, (_, i) => i);
  const def = (params: P, extra: P = {}) => nd('def', 'm', { params: R(params), ...extra }, group('r'));
  const one = { a: R({ type: 'number' }) };
  const tree = (extra: P = {}) => doc([def(one, extra)], group('h'));
  const no = (n: string, root: Node, ops: Op[]): PatchCase => ({
    name: name(n),
    root,
    patch: { ops },
    options: Bounded,
    expect: { ok: false, codes: ['repr.schema.def.nodes'] },
  });
  const six: P = {};
  for (const k of ['a', 'b', 'c', 'd', 'e', 'f']) six[k] = R({ type: 'number' });
  return [
    {
      name: name('a def’s other param set within the bound'),
      root: tree(),
      patch: { ops: [{ op: 'set', at: ['defs', 'm'], key: 'ext:big', value: items(10) }] },
      options: Bounded,
      expect: { ok: true, root: tree({ 'ext:big': items(10) }), codes: [] },
    },
    no('a def’s other param set past the bound is refused', tree(), [
      { op: 'set', at: ['defs', 'm'], key: 'ext:big', value: items(20) },
    ]),
    no('a def’s custom data set past the bound is refused', tree(), [
      { op: 'set', at: ['defs', 'm'], key: 'note', where: 'custom', value: items(20) },
    ]),
    no(
      'a def’s parameters set under the bound alone, past it with its other values, are refused',
      tree({ 'ext:big': items(10) }),
      [{ op: 'set', at: ['defs', 'm'], key: 'params', value: R(six) }],
    ),
  ];
}
