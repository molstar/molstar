/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The instance skeleton's bounds and its overrides (_spec/schema.md "Definitions"; _spec/definitions.md "The
// surface"): instances shared and their nodes counted against `maxNodes`, exposed names judged on a nested use's
// surface, a set's inserted uses (their own surface, their cycles), the names a replace keeps, a resolver asked once
// an address, a set's values read in its body, an unresolved use in a union slot, cycles said once.

import { describe, expect, it } from 'vitest';
import { address, type Issue, type Node, selectAddress } from '../../tree/index.js';
import { checkLanguage, exposedResolver, type Language, validate } from '../index.js';
import { throughUses } from '../uses.js';
import { doc, hole, Lab, n, set, use } from './defs-fixtures.js';

const at = (issues: readonly Issue[]) => issues.map((i) => `${i.code} ${(i.path ?? []).join('.')}`);
const codes = (issues: readonly Issue[]) => issues.map((i) => i.code);
const op = (kind: string, params: Record<string, unknown>) => n(kind, undefined, params as never);

/** g: b { exposes tip → ./c/d } → c → d, f; e. */
const g = n(
  'def',
  'g',
  undefined,
  n(
    'group',
    'b',
    { exposes: { tip: address('./c/d') } },
    n('group', 'c', undefined, n('leaf', 'd', { radius: 1 }), n('leaf', 'f', { radius: 1 })),
    n('group', 'e'),
  ),
);

/** `levels` defs, each body a group holding two uses of the next, the last a group; one use of d0. */
function doubling(levels: number): Node {
  const defs: Node[] = [];
  for (let i = 0; i < levels; i++)
    defs.push(
      n(
        'def',
        `d${i}`,
        undefined,
        i === levels - 1
          ? n('group', 'r', { exposes: { tip: address('./x') } }, n('group', 'x'))
          : n(
              'group',
              'r',
              { exposes: { tip: address('./a/(exposed tip)') } },
              use('a', `d${i + 1}`),
              use('b', `d${i + 1}`),
            ),
      ),
    );
  return doc(defs, use('u', 'd0'));
}

describe('repr/schema: instances shared and bounded', () => {
  // doubling(L) places 3 * 2^(L-1) - 1 nodes a use of d0: a def's two uses of the next and its body root
  const placedOf = (levels: number) => 3 * 2 ** (levels - 1) - 1;

  it('place a def by reference: a doubling of 20 levels (3 * 2^19 - 1 placed nodes) validates and selects', () => {
    const tree = doubling(20);
    expect(validate(Lab, tree)).toEqual([]);
    const sel = selectAddress(tree, '/u/(exposed tip)', { limit: 10, resolvers: { exposed: exposedResolver(Lab) } });
    expect(sel.issues).toEqual([]);
    expect((sel.result?.value as { path: string[] }[])[0].path.length).toBe(20);
    expect(throughUses(Lab, tree, ['u', 'a', 'a'])).toMatchObject({ kind: 'instance', path: ['a', 'a'] });
  });

  it('count the placed nodes, never materialized: a doubling of 30 levels (2^30) is past the default 10^7', () => {
    const over = validate(Lab, doubling(30));
    expect(codes(over)).toContain('repr.schema.def.nodes');
    expect(over.find((i) => i.code === 'repr.schema.def.nodes')?.severity).toBe('error');
    const sel = selectAddress(doubling(30), '/u/(exposed tip)', {
      limit: 10,
      resolvers: { exposed: exposedResolver(Lab) },
    });
    expect(sel.issues.length).toBeGreaterThan(0);
  });

  it('count a shared instance at every place, against maxNodes exactly', () => {
    const bound = (maxNodes: number) => ({ ...Lab, definitions: { ...Lab.definitions!, maxNodes } }) as Language;
    expect(checkLanguage(bound(1))).toEqual([]);
    // 383 placed by 24 distinct nodes: at the bound clean, one under it refused
    expect(placedOf(8)).toBe(383);
    expect(validate(bound(383), doubling(8))).toEqual([]);
    expect(codes(validate(bound(382), doubling(8)))).toContain('repr.schema.def.nodes');
  });

  it('count the nodes in slots, id-less nodes, arguments and a set’s inserts', () => {
    const bound = (maxNodes: number) => ({ ...Lab, definitions: { ...Lab.definitions!, maxNodes } }) as Language;
    const nodes = (t: Node, maxNodes: number) => codes(validate(bound(maxNodes), t)).includes('repr.schema.def.nodes');
    const leaf = () => n('leaf', undefined, { radius: 1 });
    const pair = () => n('group', undefined, undefined, n('group'));
    // r, its slot's two groups, c and its three id-less leaves: 7
    const k = n(
      'def',
      'k',
      undefined,
      n('group', 'r', { look: pair() }, n('group', 'c', undefined, leaf(), leaf(), leaf())),
    );
    const plain = doc([k], use('u', 'k'));
    expect(nodes(plain, 7)).toBe(false); // the id-less nodes are id.missing here, placed all the same
    expect(nodes(plain, 6)).toBe(true);
    // an insert places its node at the use: 8
    const inserted = doc(
      [k],
      use('u', 'k', { set: set(op('insert', { parent: '.', last: true, node: n('group', 'z') })) }),
    );
    expect(nodes(inserted, 8)).toBe(false);
    expect(nodes(inserted, 7)).toBe(true);
    // an argument's nodes: 9
    const args = doc([k], use('u', 'k', { with: { x: pair() } }));
    expect(nodes(args, 9)).toBe(false);
    expect(nodes(args, 8)).toBe(true);
  });

  it('bound every def, used or not: one placing past maxNodes is refused at the def', () => {
    const bound = (maxNodes: number) => ({ ...Lab, definitions: { ...Lab.definitions!, maxNodes } }) as Language;
    // r and its list's ten items: 11 placed
    const d = n('def', 'd', undefined, n('group', 'r', { any: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10] }));
    const unused = doc([d], n('group', 'host'));
    expect(at(validate(bound(11), unused))).toEqual([]);
    expect(at(validate(bound(10), unused))).toEqual(['repr.schema.def.nodes children.0.children.0']);
    // a use of it says so too, at its `def`
    const used = doc([d], n('group', 'host', undefined, use('u', 'd')));
    expect(at(validate(bound(10), used))).toEqual([
      'repr.schema.def.nodes children.0.children.0',
      'repr.schema.def.nodes children.1.children.0.params.def',
    ]);
  });
});

describe('repr/schema: exposed names on a nested use’s surface', () => {
  const h2 = (deep: string) =>
    n('def', 'h2', undefined, n('group', 'r', { exposes: { deep: address(deep) } }, use('x', 'g')));

  it('reach a nested use’s root children and its exposed names, never past them', () => {
    expect(at(validate(Lab, doc([g, h2('./x/c')])))).toEqual([]);
    expect(at(validate(Lab, doc([g, h2('./x/(exposed tip)')])))).toEqual([]);
    const off = doc(
      [g, h2('./x/c/f')],
      use('u', 'h2', { set: set(op('set', { at: './(exposed deep)', key: 'radius', value: 2 })) }),
    );
    expect(at(validate(Lab, off))).toEqual([
      'repr.schema.def.surface children.0.children.1.children.0.params.exposes.deep',
      'repr.schema.def.surface children.1.params.set.children.0.params.at',
    ]);
    expect(throughUses(Lab, off, ['u', 'x', 'c', 'f']).kind).toBe('surface');
    // a chain's own names judged on the inner def's surface too
    const chain = n('def', 'k', undefined, use('r', 'g', { exposes: { deep: address('./c/f') } }));
    expect(at(validate(Lab, doc([g, chain])))).toEqual([
      'repr.schema.def.surface children.0.children.1.children.0.params.exposes.deep',
    ]);
  });

  it('report an address the skeleton cannot read', () => {
    const d = n(
      'def',
      'h3',
      undefined,
      n('group', 'r', { exposes: { a: address('./(group :id c)'), c: address('./c/(exposed q)') } }, n('group', 'c')),
    );
    expect(at(validate(Lab, doc([d])))).toEqual([
      'repr.schema.def.surface children.0.children.0.children.0.params.exposes.a',
      'repr.schema.def.surface children.0.children.0.children.0.params.exposes.c',
    ]);
  });
});

describe('repr/schema: what a set inserts and replaces', () => {
  const setOn = (...ops: Node[]) => at(validate(Lab, doc([g], use('u', 'g', { set: set(...ops) }))));
  const S = (i: number) => `repr.schema.def.surface children.1.params.set.children.${i}.params.at`;

  it("an inserted use: its root on the surface, its own instance's nodes on its own surface only", () => {
    const z = op('insert', { parent: '.', last: true, node: use('z', 'g') });
    expect(setOn(z, op('set', { at: './z/c', key: 'color', value: 'red' }))).toEqual([]);
    expect(setOn(z, op('set', { at: './z/(exposed tip)', key: 'radius', value: 2 }))).toEqual([]);
    expect(setOn(z, op('set', { at: './z/c/f', key: 'radius', value: 2 }))).toEqual([S(1)]);
  });

  it('an inserted use reaching its own def is a cycle, said at the op', () => {
    const a = n(
      'def',
      'a',
      undefined,
      n(
        'group',
        'r',
        undefined,
        use('x', 'g', { set: set(op('insert', { parent: '.', last: true, node: use('z', 'a') })) }),
      ),
    );
    // at the inserted use's own def, and at the op
    expect(at(validate(Lab, doc([g, a])))).toEqual([
      'repr.schema.def.cycle children.0.children.1.children.0.children.0.params.set.children.0.params.node.params.def',
      'repr.schema.def.cycle children.0.children.1.children.0.children.0.params.set.children.0.params.node',
    ]);
    expect(codes(validate(Lab, doc([g, a], use('u', 'a'))))).toContain('repr.schema.def.cycle');
  });

  it('a replace keeps the names below it as refs do: at the same ids in the new content', () => {
    const keep = op('replace', { at: './c', node: n('group', 'c', undefined, n('leaf', 'd', { radius: 3 })) });
    const tree = doc([g], use('u', 'g', { set: set(keep) }));
    const sel = selectAddress(tree, '/u/(exposed tip)', { limit: 10, resolvers: { exposed: exposedResolver(Lab) } });
    expect(sel.result?.value).toEqual([{ at: ['u'], name: 'tip', path: ['c', 'd'] }]);
    const lose = op('replace', { at: './c', node: n('group', 'c') });
    const gone = doc([g], use('u', 'g', { set: set(lose) }));
    const none = selectAddress(gone, '/u/(exposed tip)', { limit: 10, resolvers: { exposed: exposedResolver(Lab) } });
    expect(none.result?.value).toEqual([]);
  });

  it('a chain’s inserts are on the surface, as a nested use’s are: the content of the instance root', () => {
    // k3's body root is a use of g whose set inserts z (holding w) under c, off g's surface but its own insert
    const k3 = n(
      'def',
      'k3',
      undefined,
      use('r', 'g', {
        set: set(op('insert', { parent: './c', last: true, node: n('group', 'z', undefined, n('group', 'w')) })),
      }),
    );
    const on = (at: string) =>
      codes(validate(Lab, doc([g, k3], use('u', 'k3', { set: set(op('set', { at, key: 'color', value: 'red' })) }))));
    expect(on('./c/z')).toEqual([]);
    expect(on('./c/z/w')).toEqual([]);
    // what g's body holds below c stays off it
    expect(on('./c/f')).toEqual(['repr.schema.def.surface']);
    // a chain of a chain: the inner chain's inserts too
    const k4 = n('def', 'k4', undefined, use('r', 'k3'));
    const on4 = codes(
      validate(
        Lab,
        doc([g, k3, k4], use('u', 'k4', { set: set(op('set', { at: './c/z/w', key: 'color', value: 'red' })) })),
      ),
    );
    expect(on4).toEqual([]);
    expect(throughUses(Lab, doc([g, k3], use('u', 'k3')), ['u', 'c', 'z'])).toMatchObject({ kind: 'instance' });
  });
});

describe('repr/schema: a set’s values read in its body', () => {
  it('holes by the enclosing def, none outside a body; relative refs kept inside the instance, inside a body too', () => {
    const v = (value: unknown, params: Record<string, unknown> = {}) =>
      at(
        validate(
          Lab,
          doc([
            g,
            n(
              'def',
              'o',
              { params: params as never },
              n('group', 'r', undefined, use('x', 'g', { set: set(op('set', { at: './c', key: 'any', value })) })),
            ),
          ]),
        ),
      );
    const P = 'children.0.children.1.children.0.children.0.params.set.children.0.params.value';
    expect(v(hole('s'), { s: { type: 'number' } })).toEqual([]);
    expect(v(hole('nope'))).toEqual([`repr.schema.def.hole_unknown ${P}.args.0`]);
    // a relative ref in a set value stays inside the instance, inside a body too: `..` is the instance's root
    expect(v(address('..'))).toEqual([]);
    expect(v(address('../..'))).toEqual([`repr.schema.def.outward ${P}`]);
    expect(v(address('../../..'))).toEqual([`repr.schema.def.outward ${P}`]);
    expect(
      at(validate(Lab, doc([g], use('u', 'g', { set: set(op('set', { at: './c', key: 'any', value: hole('s') })) })))),
    ).toEqual(['repr.schema.def.hole_outside children.1.params.set.children.0.params.value']);
    // an embedded node is read at its place: relative refs from it
    const ins = op('insert', { parent: './c', last: true, node: n('group', 'z', { target: address('../d') }) });
    expect(at(validate(Lab, doc([g], use('u', 'g', { set: set(ins) }))))).toEqual([]);
  });

  it('the ops by the override language', () => {
    expect(at(validate(Lab, doc([g], use('u', 'g', { set: set(op('set', { at: './c', value: 1 })) }))))).toEqual([
      'repr.schema.param.missing children.1.params.set.children.0.params.key',
    ]);
    expect(at(validate(Lab, doc([g], use('u', 'g', { set: set(op('nope', {})) }))))).toEqual([
      'repr.schema.kind.unknown children.1.params.set.children.0.kind',
    ]);
  });
});

describe('repr/schema: uses in odd places', () => {
  it('an unresolved use in a union slot is a warning, not a kind', () => {
    const U = {
      ...Lab,
      kinds: {
        ...Lab.kinds,
        group: {
          ...Lab.kinds.group,
          params: {
            ...Lab.kinds.group.params,
            either: {
              type: 'union',
              of: [{ type: 'node', language: 'lab', kinds: ['group'] }, { type: 'string' }],
              doc: '',
            },
          },
        },
      },
    } as Language;
    expect(validate(U, doc([], n('group', 'h', { either: use(undefined, '/lib/x') })))).toMatchObject([
      { code: 'repr.schema.def.unresolved', severity: 'warning' },
    ]);
  });

  it('a resolver is asked once an address, and its fresh objects read as one def', () => {
    let calls = 0;
    const resolve = (a: readonly string[]) => {
      calls++;
      const name = a[a.length - 1];
      const next = name === 'p' ? 'q' : 'p';
      return { def: n('def', name, undefined, use('r', `/lib/${next}`)), hash: name };
    };
    const issues = validate(Lab, doc([], use('u', '/lib/p'), use('v', '/lib/q')), { resolve });
    expect(codes(issues)).toEqual(['repr.schema.def.cycle', 'repr.schema.def.cycle']);
    expect(calls).toBe(2);
  });

  it('a def that only reaches a cycle is said once, outside every body', () => {
    const a = n('def', 'a', undefined, use('r', 'b'));
    const b = n('def', 'b', undefined, use('r', 'a'));
    const t = n('def', 't', undefined, n('group', 'r', undefined, use('x', 'a')));
    const t2 = n('def', 't2', undefined, n('group', 'r', undefined, use('x', 't')));
    const issues = validate(Lab, doc([a, b, t, t2], use('u', 't2')));
    // the cycle's own uses, a use of a def on it, then once outside every body: never t2's use of t, on the way
    expect(issues.map((i) => `${i.message} ${(i.path ?? []).join('.')}`)).toEqual([
      'Its definition uses itself children.0.children.0.children.0.params.def',
      'Its definition uses itself children.0.children.1.children.0.params.def',
      'Its definition uses itself children.0.children.2.children.0.children.0.params.def',
      'Its definition reaches a cycle of definitions children.1.params.def',
    ]);
  });

  it('the exposed step passes over a match with no use, and says a slot use’s relative def has no holder', () => {
    const tree = doc(
      [g],
      n('group', 'h'),
      n('group', 'k2', { look: use(undefined, '/defs/g') }),
      n('group', 'k', { look: use(undefined, '../defs/g') }),
    );
    const sel = selectAddress(tree, '/(group)/(exposed tip)', {
      limit: 10,
      resolvers: { exposed: exposedResolver(Lab) },
    });
    expect(codes(sel.issues)).toEqual(['repr.tree.address.relative']);
    const two = selectAddress(
      doc([g], n('group', 'h'), n('group', 'k2', { look: use(undefined, '/defs/g') })),
      '/(group)/(exposed tip)',
      {
        limit: 10,
        resolvers: { exposed: exposedResolver(Lab) },
      },
    );
    expect(two.issues).toEqual([]);
    expect(two.result?.value).toEqual([{ at: ['k2'], name: 'tip', path: ['c', 'd'] }]);
    const k = selectAddress(tree, '/k/(exposed tip)', { limit: 10, resolvers: { exposed: exposedResolver(Lab) } });
    expect(codes(k.issues)).toEqual(['repr.tree.address.relative']);
  });

  it('a def kind taking no id is refused', () => {
    const L = { ...Lab, kinds: { ...Lab.kinds, def: { ...Lab.kinds.def, ids: 'forbidden' } } } as Language;
    expect(codes(checkLanguage(L))).toEqual(['repr.schema.language.definitions']);
  });
});
