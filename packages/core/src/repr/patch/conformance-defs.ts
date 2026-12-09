/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patches' conformance cases of definitions (_spec/patches.md "Patches", The override patch language, Link
// integrity), part of `PatchCases`, in a language of their own (`pcd`, with definitions): a use's override written with
// each op; removing and renaming a def in use; renaming and moving a body node a use's override or a ref through the
// use names, directly and through a nested use; removing one; a ref through a use written on and off the surface, and
// re-judged when the use's `def` or `set` changes; exposed names a ref reaches; a def resolver's addresses; the uses an
// edit of a def reaches, re-validated; relative refs in an override's values; and the record kind's cases
// (conformance-records.ts). The expected trees are written by hand.

import { defineLanguage, type DefResolver, type Language } from '../schema/index.js';
import { address, type Node, type Value } from '../tree/index.js';
import type { PatchCase } from './conformance.js';
import { recordKindCases } from './conformance-records.js';
import type { ApplyOptions, Op } from './patch.js';

const any = { type: 'any', doc: 'Anything.' } as const;

/** Defs in a container, groups and leaves, a use and a hole. */
export const PatchDefsLanguage: Language = defineLanguage({
  id: 'pcd',
  version: '1.0.0',
  root: 'doc',
  doc: "The patches' conformance trees with definitions.",
  kinds: {
    doc: { doc: 'The root.', parents: [] },
    defs: { doc: 'Where definitions live.', parents: ['doc'], ids: 'required' },
    def: {
      doc: 'A definition.',
      parents: ['defs', 'group'],
      ids: 'required',
      params: { params: { type: 'map', of: any, doc: 'Its parameters.' } },
    },
    use: {
      doc: 'A use.',
      parents: [],
      params: {
        def: { type: 'ref', required: true, doc: 'The definition.' },
        with: { type: 'map', of: any, doc: 'The arguments.' },
        set: { type: 'node', language: 'pcd.override', doc: 'The overrides.' },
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
        slot: { type: 'node', language: 'pcd', doc: 'A node held in a slot: a use.' },
      },
    },
    leaf: {
      doc: 'A leaf.',
      parents: ['group'],
      ids: 'required',
      params: { label: { type: 'string', doc: 'A label.' }, size: { type: 'number', doc: 'A size.' } },
    },
    item: {
      doc: 'An item without an id.',
      parents: ['group'],
      ids: 'forbidden',
      params: { label: { type: 'string', doc: 'A label.' } },
    },
    arg: {
      doc: 'A hole.',
      parents: [],
      data: { args: [{ name: 'name', type: 'string', required: true, doc: 'The parameter.' }] },
    },
  },
  definitions: {
    def: 'def',
    use: 'use',
    param: 'arg',
    exposed: 'exposed',
    keys: { parameters: 'params', exposes: 'exposes', def: 'def', with: 'with', set: 'set' },
  },
});

type P = Record<string, Value>;
const nd = (kind: string, id?: string, params?: P, ...children: Node[]): Node => ({
  kind,
  ...(id !== undefined ? { id } : {}),
  ...(params ? { params } : {}),
  ...(children.length ? { children } : {}),
});
const group = (id: string, params?: P, ...children: Node[]) => nd('group', id, params, ...children);
const leaf = (id: string, params?: P) => nd('leaf', id, params);
const use = (id: string | undefined, def: string, extra: P = {}) => nd('use', id, { def: address(def), ...extra });
const set = (...ops: Node[]): Node => ({ kind: 'patch', children: ops });
const op = (kind: string, params: P) => nd(kind, undefined, params);
const def = (id: string, body: Node, params?: P) => nd('def', id, params, body);
const doc = (defs: readonly Node[], ...rest: Node[]): Node =>
  nd('doc', undefined, undefined, nd('defs', 'defs', undefined, ...defs), ...rest);
const move = (at: string[], parent: string[], rename?: string): Op => ({
  op: 'move',
  at,
  parent,
  place: { last: true },
  ...(rename ? { rename } : {}),
});

/** d: r { exposes tip → ./g/b } → a, g → b, c. */
const D = (a = 'a', tip = './g/b', g: Node[] = [leaf('b'), leaf('c')], extra: Node[] = []) =>
  def('d', group('r', { exposes: { tip: address(tip) } }, leaf(a), group('g', undefined, ...g), ...extra));
/** e: s → x, a use of d. */
const E = (set?: Node) => def('e', group('s', undefined, use('x', '/defs/d', set ? { set } : {})));

export function defsCases(): PatchCase[] {
  const lang: ApplyOptions = { language: PatchDefsLanguage };
  const at = address;
  /** host h holding `target` and a use u of d with `set` (and a use v of e). */
  const tree = (o: { d?: Node; target?: string; extra?: Value; uSet?: Node; v?: P; e?: Node } = {}) =>
    doc(
      [o.d ?? D(), o.e ?? E()],
      group(
        'h',
        { ...(o.target ? { target: at(o.target) } : {}), ...(o.extra !== undefined ? { extra: o.extra } : {}) },
        use('u', '/defs/d', o.uSet ? { set: o.uSet } : {}),
        ...(o.v ? [use('v', '/defs/e', o.v)] : []),
      ),
    );
  const rename = (path: string[], to: string): Op => move(path, path.slice(0, -1), to);
  const cases: PatchCase[] = [];
  const no = (name: string, root: Node, ops: Op[], codes: string[], options: ApplyOptions = lang): PatchCase => ({
    name,
    root,
    patch: { ops },
    options,
    expect: { ok: false, codes },
  });
  const ok = (
    name: string,
    root: Node,
    ops: Op[],
    result: Node,
    options: ApplyOptions = lang,
    codes: string[] = [],
  ) => ({
    name,
    root,
    patch: { ops },
    options,
    expect: { ok: true, root: result, codes },
  });

  // a use's override, each op written by a patch
  const overrides: [string, Node][] = [
    ['set', op('set', { at: './a', key: 'label', value: 'x' })],
    ['unset', op('unset', { at: '.', key: 'label' })],
    ['insert', op('insert', { parent: './g', after: 'b', node: leaf('n') })],
    ['remove', op('remove', { at: './a' })],
    ['move', op('move', { at: './(exposed tip)', parent: '.', last: true, rename: 'b2' })],
    ['replace', op('replace', { at: './g', node: group('g') })],
    ['remark', op('remark', { at: './(exposed tip)', remarks: [{ type: 'note', text: 'n', at: 'head' }] })],
  ];
  for (const [name, o] of overrides)
    cases.push(
      ok(
        `a use's override written with ${name}`,
        tree(),
        [{ op: 'set', at: ['h', 'u'], key: 'set', value: set(o) }],
        tree({ uSet: set(o) }),
      ),
    );
  // an instance's children without ids, inserted among and removed by index; a later op names what an earlier one put
  const items = (...labels: string[]) => labels.map((label) => nd('item', undefined, { label }));
  const byIndex = set(
    op('insert', { parent: './g', index: 1, node: leaf('n') }),
    op('set', { at: './g/n', key: 'label', value: 'x' }),
    op('remove', { at: './g', child: 0 }),
    op('move', { at: './g', child: 1, parent: './g', index: 0 }),
  );
  const listed = D('a', './a', items('p', 'q'));
  // a child with an id taken by index is judged on the surface as by its address: a root child is on it, at `.` too;
  // below, an exposed one is, another is not
  const taking = (at: string, child: number) => set(op('remove', { at, child }));
  for (const [name, at, child] of [
    ["a root child taken by index at the instance's root", '.', 0],
    ['an exposed child taken by index below the root', './g', 0],
  ] as const)
    cases.push(
      ok(
        `a use's override: ${name} is on the surface`,
        tree(),
        [{ op: 'set', at: ['h', 'u'], key: 'set', value: taking(at, child) }],
        tree({ uSet: taking(at, child) }),
      ),
    );
  cases.push(
    no(
      "a use's override: a child off the surface taken by index is refused",
      tree(),
      [{ op: 'set', at: ['h', 'u'], key: 'set', value: taking('./g', 1) }],
      ['repr.schema.def.surface'],
    ),
  );
  cases.push(
    ok(
      "a use's override inserting and removing by index among its instance's children without ids",
      tree({ d: listed }),
      [{ op: 'set', at: ['h', 'u'], key: 'set', value: byIndex }],
      tree({ d: listed, uSet: byIndex }),
    ),
  );
  cases.push(
    no(
      "an override's address from the root is repr.patch.op",
      tree(),
      [{ op: 'set', at: ['h', 'u'], key: 'set', value: set(op('remove', { at: '/a' })) }],
      ['repr.patch.op'],
    ),
    no(
      "an override's address naming no node of the instance dangles",
      tree(),
      [{ op: 'set', at: ['h', 'u'], key: 'set', value: set(op('remove', { at: './zz' })) }],
      ['repr.patch.dangling'],
    ),
  );

  // a def in use: removed, renamed
  cases.push(
    no(
      'removing a def in use is refused: its uses’ def refs dangle',
      tree(),
      [{ op: 'remove', at: ['defs', 'd'] }],
      ['repr.patch.dangling'],
    ),
    ok(
      'renaming a def rewrites every use’s def, a nested one’s too',
      tree({ v: {} }),
      [rename(['defs', 'd'], 'd2')],
      doc(
        [def('e', group('s', undefined, use('x', '/defs/d2'))), def('d2', D().children![0])],
        group('h', {}, use('u', '/defs/d2'), use('v', '/defs/e')),
      ),
    ),
  );

  // a body node renamed or moved: the overrides and the refs through uses that name it follow, transitively
  const uSet = set(
    op('set', { at: './a', key: 'label', value: 'x' }),
    op('insert', { parent: './g', last: true, node: leaf('n') }),
  );
  const vSet = set(op('set', { at: './x/a', key: 'label', value: 'y' }));
  cases.push(
    ok(
      'renaming a body node rewrites the overrides and the refs through uses that name it, transitively',
      tree({ target: '/h/u/a', extra: [at('/h/v/x/a'), at('/h/u/g/n')], uSet, v: { set: vSet } }),
      [rename(['defs', 'd', 'r', 'a'], 'a2'), rename(['defs', 'd', 'r', 'g'], 'g2')],
      doc(
        [
          def(
            'd',
            group('r', { exposes: { tip: at('./g2/b') } }, leaf('a2'), group('g2', undefined, leaf('b'), leaf('c'))),
          ),
          E(),
        ],
        group(
          'h',
          { target: at('/h/u/a2'), extra: [at('/h/v/x/a2'), at('/h/u/g2/n')] },
          use('u', '/defs/d', {
            set: set(
              op('set', { at: './a2', key: 'label', value: 'x' }),
              op('insert', { parent: './g2', last: true, node: leaf('n') }),
            ),
          }),
          use('v', '/defs/e', { set: set(op('set', { at: './x/a2', key: 'label', value: 'y' })) }),
        ),
      ),
    ),
    ok(
      'moving a body node to the body root rewrites an override that named it through its exposed parent',
      tree({ uSet: set(op('set', { at: './(exposed tip)', key: 'label', value: 'x' })), target: '/h/u/g/b' }),
      [move(['defs', 'd', 'r', 'g', 'b'], ['defs', 'd', 'r'])],
      doc(
        [
          def('d', group('r', { exposes: { tip: at('./b') } }, leaf('a'), group('g', undefined, leaf('c')), leaf('b'))),
          E(),
        ],
        group(
          'h',
          { target: at('/h/u/b') },
          use('u', '/defs/d', { set: set(op('set', { at: './(exposed tip)', key: 'label', value: 'x' })) }),
        ),
      ),
    ),
    ok(
      'renaming a nested use in a body rewrites a ref to a node an override inserted into its instance',
      tree({
        v: { set: set(op('insert', { parent: './x', last: true, node: leaf('i0') })) },
        extra: [at('/h/v/x/i0')],
      }),
      [rename(['defs', 'e', 's', 'x'], 'x2')],
      doc(
        [D(), def('e', group('s', undefined, use('x2', '/defs/d')))],
        group(
          'h',
          { extra: [at('/h/v/x2/i0')] },
          use('u', '/defs/d'),
          use('v', '/defs/e', { set: set(op('insert', { parent: './x2', last: true, node: leaf('i0') })) }),
        ),
      ),
    ),
    ok(
      'an override an earlier op wrote follows a later rename in the same patch',
      tree(),
      [
        { op: 'set', at: ['h', 'u'], key: 'set', value: set(op('set', { at: './a', key: 'label', value: 'x' })) },
        rename(['defs', 'd', 'r', 'a'], 'a2'),
      ],
      tree({
        d: def(
          'd',
          group('r', { exposes: { tip: at('./g/b') } }, group('g', undefined, leaf('b'), leaf('c')), leaf('a2')),
        ),
        uSet: set(op('set', { at: './a2', key: 'label', value: 'x' })),
      }),
    ),
    ok(
      'a rename in a body no use names changes no use',
      tree({ uSet: set(op('set', { at: './a', key: 'label', value: 'x' })) }),
      [rename(['defs', 'd', 'r', 'g', 'c'], 'c2')],
      tree({
        d: D('a', './g/b', [leaf('b'), leaf('c2')]),
        uSet: set(op('set', { at: './a', key: 'label', value: 'x' })),
      }),
    ),
  );

  // relative refs in a use's overrides follow a rename or a move inside the body, from the node their op writes
  const relSet = (g: string, a: string) =>
    set(
      op('set', { at: `./${g}/b`, key: 'target', value: at(`../../${a}`) }),
      op('insert', { parent: '.', last: true, node: group('z', { target: at(`../${a}`) }) }),
    );
  cases.push(
    ok(
      'renaming a body node rewrites the relative refs in an override’s value and embedded node that name it',
      tree({ uSet: relSet('g', 'a') }),
      [rename(['defs', 'd', 'r', 'a'], 'a2')],
      tree({
        d: def(
          'd',
          group('r', { exposes: { tip: at('./g/b') } }, group('g', undefined, leaf('b'), leaf('c')), leaf('a2')),
        ),
        uSet: relSet('g', 'a2'),
      }),
    ),
    ok(
      'renaming the body node an op writes at reprints a relative ref in its value from where it writes now',
      tree({ uSet: relSet('g', 'a') }),
      [rename(['defs', 'd', 'r', 'g'], 'g2'), rename(['defs', 'd', 'r', 'a'], 'a2')],
      tree({
        d: def(
          'd',
          group('r', { exposes: { tip: at('./g2/b') } }, group('g2', undefined, leaf('b'), leaf('c')), leaf('a2')),
        ),
        uSet: relSet('g2', 'a2'),
      }),
    ),
    ok(
      'moving a body node rewrites a relative ref in an override’s value that names it through its exposure',
      tree({ uSet: set(op('set', { at: './a', key: 'target', value: at('../g/b') })) }),
      [move(['defs', 'd', 'r', 'g', 'b'], ['defs', 'd', 'r'])],
      tree({
        d: def(
          'd',
          group('r', { exposes: { tip: at('./b') } }, leaf('a'), group('g', undefined, leaf('c')), leaf('b')),
        ),
        uSet: set(op('set', { at: './a', key: 'target', value: at('../b') })),
      }),
    ),
    ok(
      'moving the body node an op writes at reprints a relative ref in its value that would leave the instance from there',
      tree({ uSet: set(op('set', { at: './g/b', key: 'target', value: at('../../a') })) }),
      [move(['defs', 'd', 'r', 'g', 'b'], ['defs', 'd', 'r'])],
      tree({
        d: def(
          'd',
          group('r', { exposes: { tip: at('./b') } }, leaf('a'), group('g', undefined, leaf('c')), leaf('b')),
        ),
        uSet: set(op('set', { at: './b', key: 'target', value: at('../a') })),
      }),
    ),
    ok(
      'renaming a body node off the surface rewrites a relative ref in an override’s value that names it',
      tree({ uSet: set(op('set', { at: './g/b', key: 'target', value: at('../c') })) }),
      [rename(['defs', 'd', 'r', 'g', 'c'], 'c2')],
      tree({
        d: D('a', './g/b', [leaf('b'), leaf('c2')]),
        uSet: set(op('set', { at: './g/b', key: 'target', value: at('../c2') })),
      }),
    ),
    no(
      'removing a body node a relative ref in an override’s value names is refused',
      tree({ uSet: relSet('g', 'a') }),
      [{ op: 'remove', at: ['defs', 'd', 'r', 'a'] }],
      ['repr.patch.dangling'],
    ),
    no(
      'removing the body node a relative ref off the surface in an override’s value names is refused',
      tree({ uSet: set(op('set', { at: './g/b', key: 'target', value: at('../c') })) }),
      [{ op: 'remove', at: ['defs', 'd', 'r', 'g', 'c'] }],
      ['repr.patch.dangling'],
    ),
  );

  // another node at the address a ref through a use or an override names: a rebind
  const insertA: Op = { op: 'insert', parent: ['defs', 'd', 'r'], place: { last: true }, node: leaf('a') };
  cases.push(
    no(
      'removing a body node a ref through a use names and inserting another at its id is a rebind',
      tree({ target: '/h/u/a' }),
      [{ op: 'remove', at: ['defs', 'd', 'r', 'a'] }, insertA],
      ['repr.patch.rebound'],
    ),
    no(
      'removing a body node a ref through a use names and moving another to its id is a rebind',
      tree({ target: '/h/u/a' }),
      [{ op: 'remove', at: ['defs', 'd', 'r', 'a'] }, move(['defs', 'd', 'r', 'g', 'c'], ['defs', 'd', 'r'], 'a')],
      ['repr.patch.rebound'],
    ),
    no(
      'removing a body node an override names and inserting another at its id is a rebind',
      tree({ uSet: set(op('set', { at: './a', key: 'label', value: 'x' })) }),
      [{ op: 'remove', at: ['defs', 'd', 'r', 'a'] }, insertA],
      ['repr.patch.rebound'],
    ),
    {
      name: 'an override rebound with allowRebind is accepted, its inverse allowed to dangle and rebind',
      root: tree({ uSet: set(op('set', { at: './a', key: 'label', value: 'x' })) }),
      patch: { ops: [{ op: 'remove', at: ['defs', 'd', 'r', 'a'] }, insertA] },
      options: { ...lang, allowRebind: true },
      expect: {
        ok: true,
        root: tree({
          d: def(
            'd',
            group('r', { exposes: { tip: at('./g/b') } }, group('g', undefined, leaf('b'), leaf('c')), leaf('a')),
          ),
          uSet: set(op('set', { at: './a', key: 'label', value: 'x' })),
        }),
        codes: [],
        inverseNeeds: { allowRebind: true, allowDangling: true },
      },
    },
  );

  // a body node removed: the overrides and refs through uses that name it dangle
  cases.push(
    no(
      'removing a body node a use’s override names is refused',
      tree({ uSet: set(op('set', { at: './a', key: 'label', value: 'x' })) }),
      [{ op: 'remove', at: ['defs', 'd', 'r', 'a'] }],
      ['repr.patch.dangling'],
    ),
    no(
      'removing a body node a ref through a use names is refused',
      tree({ target: '/h/u/a' }),
      [{ op: 'remove', at: ['defs', 'd', 'r', 'a'] }],
      ['repr.patch.dangling'],
    ),
    no(
      'removing a body node a ref through a nested use names is refused',
      tree({ target: '/h/v/x/a', v: {} }),
      [{ op: 'remove', at: ['defs', 'd', 'r', 'a'] }],
      ['repr.patch.dangling'],
    ),
    {
      name: 'removing a body node a ref through a use names, allowed to dangle: a warning, its inverse rebinds',
      root: tree({ target: '/h/u/a' }),
      patch: { ops: [{ op: 'remove', at: ['defs', 'd', 'r', 'a'] }] },
      options: { ...lang, allowDangling: true },
      expect: {
        ok: true,
        root: tree({
          target: '/h/u/a',
          d: def('d', group('r', { exposes: { tip: at('./g/b') } }, group('g', undefined, leaf('b'), leaf('c')))),
        }),
        codes: ['repr.patch.dangling'],
        inverseNeeds: { allowRebind: true },
      },
    },
  );

  // a ref through a use written, and re-judged when the use's def or set changes
  const setTarget = (v: string): Op => ({ op: 'set', at: ['h'], key: 'target', value: at(v) });
  const D3 = () => def('d', group('r', undefined, leaf('a'), group('g', undefined, group('k', undefined, leaf('q')))));
  cases.push(
    ok('a ref through a use on its surface: a root child', tree(), [setTarget('/h/u/g')], tree({ target: '/h/u/g' })),
    ok(
      'a ref through a use on its surface: an exposed descendant by its ids',
      tree(),
      [setTarget('/h/u/g/b')],
      tree({ target: '/h/u/g/b' }),
    ),
    ok(
      'a ref through a use to a node its override inserted',
      tree({ uSet: set(op('insert', { parent: '.', last: true, node: group('z') })) }),
      [setTarget('/h/u/z')],
      tree({ uSet: set(op('insert', { parent: '.', last: true, node: group('z') })), target: '/h/u/z' }),
    ),
    no(
      'a ref through a use naming no node of the instance dangles',
      tree(),
      [setTarget('/h/u/zz')],
      ['repr.patch.dangling'],
    ),
    no(
      'a ref through a use off its surface is repr.schema.def.surface',
      tree({ d: D3() }),
      [setTarget('/h/u/g/k/q')],
      ['repr.schema.def.surface'],
    ),
    no(
      'a ref through a use off its surface stays an error with allowDangling',
      tree({ d: D3() }),
      [setTarget('/h/u/g/k/q')],
      ['repr.schema.def.surface'],
      { ...lang, allowDangling: true },
    ),
    no(
      'a ref through a use is re-judged when the use’s set removes what it names',
      tree({ target: '/h/u/a' }),
      [{ op: 'set', at: ['h', 'u'], key: 'set', value: set(op('remove', { at: './a' })) }],
      ['repr.patch.dangling'],
    ),
    no(
      'a ref through a use is re-judged when the use’s def changes',
      tree({ target: '/h/u/g/b', e: def('e', group('s', undefined, leaf('a'))) }),
      [{ op: 'set', at: ['h', 'u'], key: 'def', value: at('/defs/e') }],
      ['repr.patch.dangling'],
    ),
    no(
      'a ref through a use is re-judged when its def’s body changes: a root child moved off the surface',
      tree({ target: '/h/u/a', d: D3() }),
      [move(['defs', 'd', 'r', 'a'], ['defs', 'd', 'r', 'g', 'k'])],
      ['repr.schema.def.surface'],
    ),
  );

  // exposed names a ref reaches
  cases.push(
    no(
      'removing an exposed name a ref reaches is refused',
      tree({ extra: [at('/h/u/(exposed tip)')] }),
      [{ op: 'unset', at: ['defs', 'd', 'r'], key: 'exposes' }],
      ['repr.patch.dangling'],
    ),
    no(
      'renaming an exposed name’s key a ref reaches is refused',
      tree({ extra: [at('/h/u/(exposed tip)')] }),
      [{ op: 'set', at: ['defs', 'd', 'r'], key: 'exposes', value: { top: at('./g/b') } }],
      ['repr.patch.dangling'],
    ),
    no(
      'removing an exposed name an override reaches is refused as dangling',
      tree({ uSet: set(op('set', { at: './(exposed tip)', key: 'label', value: 'x' })) }),
      [{ op: 'unset', at: ['defs', 'd', 'r'], key: 'exposes' }],
      ['repr.patch.dangling'],
    ),
    no(
      'renaming an exposed name’s key an override reaches is refused as dangling',
      tree({ uSet: set(op('set', { at: './(exposed tip)', key: 'label', value: 'x' })) }),
      [{ op: 'set', at: ['defs', 'd', 'r'], key: 'exposes', value: { top: at('./g/b') } }],
      ['repr.patch.dangling'],
    ),
    no(
      'removing an exposed node dangles the map’s ref and the ref through the name',
      tree({ extra: [at('/h/u/(exposed tip)')] }),
      [{ op: 'remove', at: ['defs', 'd', 'r', 'g', 'b'] }],
      ['repr.patch.dangling'],
    ),
    ok(
      'removing an exposed name no ref reaches is accepted',
      tree(),
      [{ op: 'unset', at: ['defs', 'd', 'r'], key: 'exposes' }],
      doc(
        [def('d', group('r', {}, leaf('a'), group('g', undefined, leaf('b'), leaf('c')))), E()],
        group('h', {}, use('u', '/defs/d')),
      ),
    ),
  );

  // a def resolver's addresses count as naming
  const lib: DefResolver = (a) =>
    a.join('/') === 'lib/t' ? { def: def('t', group('r', undefined, leaf('a'))), hash: 'lib-t' } : undefined;
  const withLib: ApplyOptions = { ...lang, validate: { resolve: lib } };
  const libTree = (...more: Node[]) => doc([], group('h', {}, use('u', '/lib/t')), ...more);
  cases.push(
    ok(
      'a use naming a def the resolver answers is written with no dangling ref',
      doc([], group('h', {})),
      [{ op: 'insert', parent: ['h'], place: { last: true }, node: use('u', '/lib/t') }],
      libTree(),
      withLib,
    ),
    ok(
      'a ref through a use of a resolver’s def names its instance',
      libTree(),
      [setTarget('/h/u/a')],
      doc([], group('h', { target: at('/h/u/a') }, use('u', '/lib/t'))),
      withLib,
    ),
    no(
      'a tree node appearing at an address the resolver answers is a rebind',
      libTree(),
      [
        {
          op: 'insert',
          parent: [],
          place: { last: true },
          node: group('lib', undefined, def('t', group('r', undefined, leaf('a')))),
        },
      ],
      ['repr.patch.rebound'],
      withLib,
    ),
  );

  // re-validation of the uses an edit of a def reaches, transitively
  const hole = (name: string): Node => ({ kind: 'arg', args: [name] });
  cases.push(
    no(
      'a def made to require a parameter: its uses, a nested one’s outer use too, are re-validated',
      doc([def('d', group('r')), E()], group('h', {}, use('v', '/defs/e'))),
      [{ op: 'set', at: ['defs', 'd'], key: 'params', value: { p: { type: 'string', required: true } } }],
      ['repr.schema.def.arg_missing'],
    ),
    no(
      'a def’s body root of another kind: an untouched use’s parent rule',
      doc([def('d', group('r'))], use('u', '/defs/d')),
      [{ op: 'replace', at: ['defs', 'd', 'r'], node: leaf('r') }],
      ['repr.schema.parent.invalid'],
    ),
    no(
      'a parameter a body’s hole names removed: the body’s holes are checked again',
      doc([def('d', group('r', { label: hole('p') }), { params: { p: { type: 'string', default: 'x' } } })]),
      [{ op: 'set', at: ['defs', 'd'], key: 'params', value: { q: { type: 'string', default: 'x' } } }],
      ['repr.schema.def.hole_unknown'],
    ),
  );

  // relative refs in an override's values: from the node the op writes, inside the instance
  cases.push(
    ok(
      'a relative ref in an override’s value names through the use, from the node the op writes',
      tree(),
      [
        {
          op: 'set',
          at: ['h', 'u'],
          key: 'set',
          value: set(
            op('set', { at: './a', key: 'label', value: 'x' }),
            op('insert', { parent: '.', last: true, node: group('z', { target: at('../g') }) }),
          ),
        },
      ],
      tree({
        uSet: set(
          op('set', { at: './a', key: 'label', value: 'x' }),
          op('insert', { parent: '.', last: true, node: group('z', { target: at('../g') }) }),
        ),
      }),
    ),
    no(
      'a relative ref in an override’s value leaving the instance is repr.schema.def.outward',
      tree(),
      [
        {
          op: 'set',
          at: ['h', 'u'],
          key: 'set',
          value: set(op('insert', { parent: '.', last: true, node: group('z', { target: at('../../u') }) })),
        },
      ],
      ['repr.schema.def.outward'],
    ),
    no(
      'a relative ref in a nested use’s override value leaving its instance is outward, inside a body too',
      tree(),
      [
        {
          op: 'set',
          at: ['defs', 'e', 's', 'x'],
          key: 'set',
          value: set(op('set', { at: './g', key: 'target', value: at('../..') })),
        },
      ],
      ['repr.schema.def.outward'],
    ),
  );
  // the same through a language with a record kind, in both spellings of its records
  cases.push(...recordKindCases());
  return cases;
}
