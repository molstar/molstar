/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The surface of an instance (_spec/definitions.md "The surface"): a use's `set` judged on it (the root's children,
// the names its def exposes, what an earlier op inserted, a nested use's surface), `exposes` on the body root and a
// chain inheriting it, the exposed step's resolver, refs through a use in the written tree, the uses a def's edit
// reaches, and normalization of what a def and a use hold.

import { describe, expect, it } from 'vitest';
import { type Address, address, type Issue, isAddressAtom, type Node, selectAddress } from '../../tree/index.js';
import { exposedResolver, normalize, validate } from '../index.js';
import { throughUses, transitiveUses } from '../uses.js';
import { doc, Lab, n, set, use } from './defs-fixtures.js';

const at = (issues: readonly Issue[]) => issues.map((i) => `${i.code} ${(i.path ?? []).join('.')}`);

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
/** h: r → x, a use of g. */
const h = n('def', 'h', undefined, n('group', 'r', undefined, use('x', 'g')));
/** k: a chain on g, exposing deep → ./e; k2 exposing tip again → ./e (the outer's wins). */
const k = n('def', 'k', undefined, use('r', 'g', { exposes: { deep: address('./e') } }));
const k2 = n('def', 'k2', undefined, use('r', 'g', { exposes: { tip: address('./e') } }));
const defs = [g, h, k, k2];

const op = (kind: string, params: Record<string, unknown>) => n(kind, undefined, params as never);
const setOn = (def: string, ...ops: Node[]) => at(validate(Lab, doc(defs, use('u', def, { set: set(...ops) }))));
const S = (i: number, key = 'at') => `repr.schema.def.surface children.1.params.set.children.${i}.params.${key}`;
/** A malformed override address: the patch work's code, at validation as at apply. */
const O = (i: number, key = 'at') => `repr.patch.op children.1.params.set.children.${i}.params.${key}`;

describe('repr/schema: a use’s set on the surface', () => {
  it("takes the root, its children and the def's exposed names", () => {
    expect(setOn('g', op('set', { at: '.', key: 'color', value: 'red' }))).toEqual([]);
    expect(setOn('g', op('set', { at: './c', key: 'color', value: 'red' }))).toEqual([]);
    expect(setOn('g', op('remove', { at: './e' }))).toEqual([]);
    expect(setOn('g', op('set', { at: './c/d', key: 'radius', value: 2 }))).toEqual([]);
    expect(setOn('g', op('set', { at: './(exposed tip)', key: 'radius', value: 2 }))).toEqual([]);
    expect(setOn('g', op('insert', { parent: '.', last: true, node: n('group', 'z') }))).toEqual([]);
  });

  it('refuses a node off the surface, any op but set, unset and remark at the root, and wrong addresses', () => {
    expect(setOn('g', op('set', { at: './c/f', key: 'radius', value: 2 }))).toEqual([S(0)]);
    expect(setOn('g', op('move', { at: './c/f', parent: '.', last: true }))).toEqual([S(0)]);
    expect(setOn('g', op('insert', { parent: './c/f', last: true, node: n('leaf', 'z', { radius: 1 }) }))).toEqual([
      S(0, 'parent'),
    ]);
    expect(setOn('g', op('remove', { at: '.' }))).toEqual([S(0)]);
    expect(setOn('g', op('replace', { at: '.', node: n('group', 'u') }))).toEqual([S(0)]);
    expect(setOn('g', op('set', { at: '/defs/g/b/c', key: 'color', value: 'red' }))).toEqual([O(0)]);
    expect(setOn('g', op('set', { at: '../x', key: 'color', value: 'red' }))).toEqual([O(0)]);
    expect(setOn('g', op('set', { at: './(exposed nope)', key: 'radius', value: 2 }))).toEqual([S(0)]);
    expect(setOn('g', op('set', { at: './c/(exposed tip)', key: 'radius', value: 2 }))).toEqual([S(0)]);
    expect(setOn('g', op('set', { at: './(group :id c)', key: 'radius', value: 2 }))).toEqual([O(0)]);
    expect(setOn('g', op('insert', { parent: '..', last: true, node: n('group', 'z') }))).toEqual([O(0, 'parent')]);
    // the form needs no instance: an unresolved use's malformed addresses are said too
    const unresolved = (o: Node) => at(validate(Lab, doc(defs, use('u', 'nope', { set: set(o) }))));
    const W = 'repr.schema.def.unresolved children.1.params.def';
    expect(unresolved(op('set', { at: '/x', key: 'color', value: 'red' }))).toEqual([O(0), W]);
    expect(unresolved(op('set', { at: './a/(exposed tip)/b', key: 'color', value: 'red' }))).toEqual([O(0), W]);
    expect(unresolved(op('insert', { parent: '../x', last: true, node: n('group', 'z') }))).toEqual([
      O(0, 'parent'),
      W,
    ]);
    expect(unresolved(op('set', { at: './a/(exposed tip)', key: 'color', value: 'red' }))).toEqual([W]);
    // well formed, off the surface: an unknown exposed name, an exposed step after a node that is no use
    // a node that is not there is no surface issue: expansion skips the op
    expect(setOn('g', op('set', { at: './zz', key: 'color', value: 'red' }))).toEqual([]);
  });

  it('takes a node an earlier op inserted, and follows the earlier ops’ moves and renames', () => {
    const zz = n('group', 'z', undefined, n('group', 'w'));
    expect(
      setOn(
        'g',
        op('insert', { parent: './c', last: true, node: zz }),
        op('set', { at: './c/z/w', key: 'color', value: 'red' }),
      ),
    ).toEqual([]);
    expect(
      setOn(
        'g',
        op('move', { at: './c/d', parent: './c', last: true, rename: 'd2' }),
        op('set', { at: './c/d2', key: 'radius', value: 2 }),
        op('set', { at: './(exposed tip)', key: 'radius', value: 3 }),
      ),
    ).toEqual([]);
    // the exposed node removed: its name names nothing, so the op is no surface issue
    expect(
      setOn('g', op('remove', { at: './c/d' }), op('set', { at: './(exposed tip)', key: 'radius', value: 3 })),
    ).toEqual([]);
  });

  it("reaches a nested use's surface: its exposed names and its root's children", () => {
    expect(setOn('h', op('set', { at: './x/(exposed tip)', key: 'radius', value: 2 }))).toEqual([]);
    expect(setOn('h', op('set', { at: './x/c', key: 'color', value: 'red' }))).toEqual([]);
    expect(setOn('h', op('set', { at: './x/c/d', key: 'radius', value: 2 }))).toEqual([]);
    expect(setOn('h', op('set', { at: './x/c/f', key: 'radius', value: 2 }))).toEqual([S(0)]);
  });

  it("of a chain: the inner def's names inherited, the outer's own added and winning", () => {
    expect(setOn('k', op('set', { at: './(exposed tip)', key: 'radius', value: 2 }))).toEqual([]);
    expect(setOn('k', op('set', { at: './(exposed deep)', key: 'radius', value: 2 }))).toEqual([]);
    expect(setOn('k', op('set', { at: './c/f', key: 'radius', value: 2 }))).toEqual([S(0)]);
    const tree = doc(defs, use('u', 'k2'));
    const sel = selectAddress(tree, '/u/(exposed tip)', { limit: 10, resolvers: { exposed: exposedResolver(Lab) } });
    expect(sel.result?.value).toEqual([{ at: ['u'], name: 'tip', path: ['e'] }]);
  });
});

describe('repr/schema: exposes', () => {
  const v = (exposes: unknown) =>
    at(validate(Lab, doc([n('def', 'g', undefined, n('group', 'b', { exposes: exposes as never }, n('group', 'c')))])));
  it('is a record of relative addresses from the body root, read by its role', () => {
    expect(v({ a: address('./c'), b: './c' })).toEqual([]);
    expect(v([1])).toEqual(['repr.schema.param.type children.0.children.0.children.0.params.exposes']);
    expect(v({ a: '/c', b: 'c' })).toEqual([
      'repr.schema.ref.address children.0.children.0.children.0.params.exposes.a',
      'repr.schema.ref.address children.0.children.0.children.0.params.exposes.b',
    ]);
    expect(v({ a: '../x' })).toEqual(['repr.schema.def.outward children.0.children.0.children.0.params.exposes.a']);
    // anywhere else it is a param the kind lacks
    expect(at(validate(Lab, doc([], n('group', 'h', { exposes: {} }))))).toEqual([
      'repr.schema.param.unknown children.1.params.exposes',
    ]);
  });

  it('is normalized: its address strings become atoms; a set slot normalizes what it embeds', () => {
    const tree = doc(
      [n('def', 'g', undefined, n('group', 'b', { exposes: { a: './c' } }, n('group', 'c')))],
      use('u', 'g', {
        set: set(op('insert', { parent: '.', last: true, node: n('group', 'z', { target: '/defs' }) })),
      }),
    );
    const out = normalize(Lab, tree);
    const exposes = out.children![0].children![0].children![0].params!.exposes as Record<string, unknown>;
    expect(isAddressAtom(exposes.a)).toBe(true);
    const inserted = (out.children![1].params!.set as Node).children![0].params!.node as Node;
    expect(isAddressAtom(inserted.params!.target)).toBe(true);
    expect(validate(Lab, out)).toEqual([]);
  });
});

describe('repr/schema: the exposed step', () => {
  const resolvers = { exposed: exposedResolver(Lab) };
  const sel = (tree: Node, a: string) => selectAddress(tree, a, { limit: 10, resolvers });

  it('names the node a use exposes, on a use or a node holding one use in a slot', () => {
    expect(sel(doc(defs, use('u', 'g')), '/u/(exposed tip)').result).toEqual({
      kind: 'other',
      type: 'exposed',
      value: [{ at: ['u'], name: 'tip', path: ['c', 'd'] }],
    });
    // the use's set renamed it: the name follows
    const renamed = use('u', 'g', { set: set(op('move', { at: './c/d', parent: '.', first: true, rename: 'q' })) });
    expect(sel(doc(defs, renamed), '/u/(exposed tip)').result?.value).toEqual([
      { at: ['u'], name: 'tip', path: ['q'] },
    ]);
    const host = n('group', 'host', { look: use(undefined, 'g') });
    expect(sel(doc(defs, host), '/host/(exposed tip)').result?.value).toEqual([
      { at: ['host'], name: 'tip', path: ['c', 'd'] },
    ]);
  });

  it('ends an address; a name not exposed, or a node with no use, is refused; an unresolved use warns', () => {
    const tree = doc(defs, use('u', 'g'), n('group', 'h'), use('w', 'nope'));
    expect(sel(tree, '/u/(exposed tip)/x').issues.map((i) => i.code)).toEqual(['repr.tree.address.resolver']);
    expect(sel(tree, '/u/(exposed tip)/(exposed tip)').issues.map((i) => i.code)).toEqual([
      'repr.tree.address.resolver',
    ]);
    expect(sel(tree, '/u/(exposed nope)').issues.map((i) => i.code)).toEqual(['repr.schema.def.surface']);
    expect(sel(tree, '/h/(exposed tip)').issues.map((i) => i.code)).toEqual(['repr.schema.def.surface']);
    const w = sel(tree, '/w/(exposed tip)');
    expect(w.issues.map((i) => [i.code, i.severity])).toEqual([['repr.schema.def.unresolved', 'warning']]);
    expect(w.result?.value).toEqual([]);
  });
});

describe('repr/schema: refs through a use, in the written tree', () => {
  const tree = doc(
    defs,
    use('u', 'g', { set: set(op('insert', { parent: './c', last: true, node: n('group', 'z') })) }),
  );
  it('resolve by the def’s skeleton, on the surface only', () => {
    const t = (a: string) => {
      const r = throughUses(Lab, tree, a.split('/').filter(Boolean));
      return r.kind === 'instance' ? `instance ${r.use.join('/')} ${r.path.join('/')}` : r.kind;
    };
    expect(t('/defs/g/b/c')).toBe('written');
    expect(t('/u')).toBe('written');
    expect(t('/u/c')).toBe('instance u c');
    expect(t('/u/c/d')).toBe('instance u c/d');
    expect(t('/u/c/z')).toBe('instance u c/z');
    expect(t('/u/c/f')).toBe('surface');
    expect(t('/u/nope')).toBe('none');
    expect(t('/nope')).toBe('none');
  });
});

describe('repr/schema: the uses a def’s edit reaches', () => {
  const tree = doc(
    defs,
    use('u1', 'g'),
    use('u2', 'h'),
    n('group', 'host', { look: use(undefined, 'k') }),
    use('u4', 'k2'),
  );
  /** The direct referrers by a walk: a use's address, a slot-held one by its holder's. */
  const referrers = (def: Address): Address[] => {
    const out: Address[] = [];
    const go = (node: Node, a: string[]) => {
      const uses =
        node.kind === 'use'
          ? [node]
          : Object.values(node.params ?? {}).filter((v): v is Node => (v as Node)?.kind === 'use');
      for (const u of uses) if ((u.params!.def as { text: string }).text === `/${def.join('/')}`) out.push(a);
      for (const c of node.children ?? []) if (c.id !== undefined) go(c, [...a, c.id]);
    };
    go(tree, []);
    return out;
  };

  it('go through the defs whose bodies hold a use, each once', () => {
    const reached = transitiveUses(Lab, tree, ['defs', 'g'], referrers).map((a) => a.join('/'));
    expect(new Set(reached)).toEqual(new Set(['defs/h/r/x', 'defs/k/r', 'defs/k2/r', 'u1', 'u2', 'host', 'u4']));
    expect(reached.length).toBe(7);
    expect(transitiveUses(Lab, tree, ['defs', 'h'], referrers).map((a) => a.join('/'))).toEqual(['u2']);
  });

  it('stop at the nesting bound', () => {
    const Tight = { ...Lab, definitions: { ...Lab.definitions!, maxNesting: 1 } };
    expect(
      transitiveUses(Tight, tree, ['defs', 'g'], referrers)
        .map((a) => a.join('/'))
        .sort(),
    ).toEqual(['defs/h/r/x', 'defs/k/r', 'defs/k2/r', 'u1'].sort());
  });
});
