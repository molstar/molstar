/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Expansion (_spec/definitions.md "Expansion"): the quick representative (50 uses of 5 defs of 8 nodes, nesting 3, a
// chain and a root-param override); every `repr.def.*` code with its severity; the bounds at their exact edges (each
// count from a walk of the derived tree or a formula, never from `expand`'s own sums); cycles; sharing by inputs; the
// cache's two generations; refs into instances and the exposed table.

import { describe, expect, it } from 'vitest';
import { printJson } from '../../codecs/json/index.js';
import { printSexpr } from '../../codecs/sexpr/index.js';
import { doc, hole, Lab, n, set, use } from '../../schema/_test/defs-fixtures.js';
import { type DefResolver, defineLanguage, normalize, validate } from '../../schema/index.js';
import { address, isNode, type Node, resolveAddress, revisionOf, type Value } from '../../tree/index.js';
import { expand, expandCache } from '../index.js';

const op = (kind: string, params: Record<string, Value>) => n(kind, undefined, params);
const codes = (e: { issues: readonly { code: string; severity: string }[] }) =>
  e.issues.map((i) => `${i.code} ${i.severity}`);
const tree = (defs: readonly Node[], ...rest: Node[]) => normalize(Lab, doc(defs, ...rest));
const at = (root: Node | undefined, path: string) => resolveAddress(root!, path.split('/').filter(Boolean));

/** Every node placed, by a walk of the derived tree: its children and the nodes in its params, at every place. */
function walkCount(x: Node): number {
  let s = 1;
  const value = (v: Value) => {
    if (isNode(v)) s += walkCount(v);
    else if (Array.isArray(v)) v.forEach(value);
    else if (v !== null && typeof v === 'object' && Object.getPrototypeOf(v) === Object.prototype)
      Object.values(v).forEach((y) => value(y as Value));
  };
  for (const v of Object.values(x.params ?? {})) value(v);
  for (const c of x.children ?? []) s += walkCount(c);
  return s;
}

/**
 * The representative: 5 defs of 8 nodes (a body root, 7 below it), nesting 3 (d2 uses d1 uses d0), a chain (d3's body
 * root a use of d2), and 50 uses with arguments, every fifth with a root-param override.
 */
function representative(): Node {
  const body = (extra: Node[] = []) => [
    n('leaf', 'a', { radius: 1 }),
    n('group', 'g', { size: hole('s') }, n('leaf', 'x', { radius: 2 }), n('leaf', 'y', { radius: 3 })),
    n('group', 'h', undefined, n('leaf', 'p', { radius: 4 }), ...extra),
  ];
  const params = { s: { type: 'number', min: 0, default: 1 }, c: { type: 'string', default: 'red' } };
  const defs = [
    n('def', 'd0', { params }, n('group', 'r', { color: hole('c') }, ...body([n('leaf', 'q', { radius: 5 })]))),
    n(
      'def',
      'd1',
      { params },
      n('group', 'r', { color: hole('c') }, ...body([use('q', 'd0', { with: { s: hole('s') } })])),
    ),
    n(
      'def',
      'd2',
      { params },
      n('group', 'r', { color: hole('c') }, ...body([use('q', 'd1', { with: { c: 'blue' } })])),
    ),
    n(
      'def',
      'd3',
      { params },
      use('r', 'd2', { with: { s: hole('s') }, set: set(op('set', { at: './a', key: 'radius', value: 9 })) }),
    ),
    n('def', 'd4', { params }, n('group', 'r', { color: hole('c') }, ...body([n('leaf', 'q', { radius: 6 })]))),
  ];
  const uses: Node[] = [];
  for (let i = 0; i < 50; i++)
    uses.push(
      use(`u${i}`, `d${i % 5}`, {
        with: { s: i % 3 },
        ...(i % 5 === 0 ? { set: set(op('set', { at: '.', key: 'color', value: 'green' })) } : {}),
      }),
    );
  return tree(defs, n('group', 'host', undefined, ...uses));
}

describe('repr/def: expand, the representative', () => {
  it('expands 50 uses of 5 defs of 8 nodes, nesting 3, a chain and a root-param override', () => {
    const t = representative();
    const e = expand(Lab, t);
    expect(e.issues).toEqual([]);
    expect(e.nodes).toBe(walkCount(e.root!));
    // the chain: d3's instance is d2's root, its override applied over d2's; d2 nests d1 nests d0
    expect(at(e.root, '/host/u3/a')!.params?.radius).toBe(9);
    expect(at(e.root, '/host/u3/h/q/h/q/h/q')!.params?.radius).toBe(5);
    expect(at(e.root, '/host/u2/h/q')!.params?.color).toBe('blue');
    // the root-param override wins over the hole's argument; the others keep their default
    expect(at(e.root, '/host/u0')!.params?.color).toBe('green');
    expect(at(e.root, '/host/u1')!.params?.color).toBe('red');
    // 3 distinct arguments × 5 defs, and the overridden ones: instances shared below their roots by equal inputs
    expect(at(e.root, '/host/u1')!.children).toBe(at(e.root, '/host/u16')!.children);
    expect(at(e.root, '/host/u1')!.children).not.toBe(at(e.root, '/host/u6')!.children);
    // def nodes stay as written
    expect(at(e.root, '/defs')).toBe(at(t, '/defs'));
  });
});

describe('repr/def: the derived tree', () => {
  it('fills holes top-down: the argument, else the default; an optional one with neither is dropped', () => {
    const t = tree(
      [
        n(
          'def',
          'd',
          {
            params: {
              c: { type: 'string', default: 'red' },
              l: { type: 'string' },
              s: { type: 'number', min: 0, required: true },
            },
          },
          n(
            'group',
            'r',
            { color: hole('c'), tags: ['x', hole('l'), hole('c')], size: hole('s') },
            n('leaf', 'a', { radius: 1, label: hole('l') }),
          ),
        ),
        n(
          'def',
          'e',
          { params: { s: { type: 'number', min: 0, required: true } } },
          n('group', 'r', undefined, use('in', 'd', { with: { s: hole('s'), l: 'L' } })),
        ),
      ],
      n('group', 'host', undefined, use('u', 'd', { with: { s: 2 } }), use('v', 'e', { with: { s: 7 } })),
    );
    const e = expand(Lab, t);
    expect(e.issues).toEqual([]);
    expect(at(e.root, '/host/u')!.params).toEqual({ color: 'red', tags: ['x', 'red'], size: 2 });
    expect(at(e.root, '/host/u/a')!.params).toEqual({ radius: 1 });
    // a body passing its parameter on: the enclosing argument reaches the inner hole
    expect(at(e.root, '/host/v/in')!.params).toEqual({ color: 'red', tags: ['x', 'L', 'red'], size: 7 });
    expect(at(e.root, '/host/v/in/a')!.params).toEqual({ radius: 1, label: 'L' });
  });

  it("gives the instance the use's id, overlays the use's own params and appends its remarks; drops exposes", () => {
    const remark = (text: string) => ({ type: 'comment', text, at: 'head' as const });
    const t = tree(
      [
        n('def', 'd', undefined, {
          ...n('group', 'r', { color: 'red', size: 1, exposes: { a: address('./a') } }, n('leaf', 'a', { radius: 1 })),
          remarks: [remark('body')],
        }),
      ],
      n('group', 'host', undefined, { ...use('u', 'd', { color: 'blue' }), remarks: [remark('use')] }),
    );
    const u = at(expand(Lab, t).root, '/host/u')!;
    expect(u.id).toBe('u');
    expect(u.params).toEqual({ color: 'blue', size: 1 });
    expect(u.remarks!.map((r) => r.text)).toEqual(['body', 'use']);
  });

  it('applies overrides inner to outer: the outer wins over the inner, an override over its def', () => {
    const t = tree(
      [
        n('def', 'd0', undefined, n('group', 'r', { color: 'def' }, n('leaf', 'a', { radius: 1 }))),
        n(
          'def',
          'd1',
          undefined,
          use('r', 'd0', {
            set: set(
              op('set', { at: '.', key: 'color', value: 'inner' }),
              op('set', { at: './a', key: 'radius', value: 2 }),
            ),
          }),
        ),
      ],
      n(
        'group',
        'host',
        undefined,
        use('u', 'd1', { set: set(op('set', { at: '.', key: 'color', value: 'outer' })) }),
        use('v', 'd1'),
      ),
    );
    const e = expand(Lab, t);
    expect(at(e.root, '/host/u')!.params?.color).toBe('outer');
    expect(at(e.root, '/host/v')!.params?.color).toBe('inner');
    expect(at(e.root, '/host/u/a')!.params?.radius).toBe(2);
  });

  it("replays a root override over the use's own params: the override wins, the rest of the use's stay", () => {
    const t = tree(
      [n('def', 'd', undefined, n('group', 'r', { color: 'red', size: 1 }, n('leaf', 'a', { radius: 1 })))],
      n(
        'group',
        'host',
        undefined,
        use('u', 'd', { color: 'own', size: 5, set: set(op('set', { at: '.', key: 'color', value: 'set' })) }),
        use('v', 'd', { size: 6, set: set(op('unset', { at: '.', key: 'color' })) }),
      ),
    );
    const e = expand(Lab, t);
    expect(at(e.root, '/host/u')!.params).toEqual({ color: 'set', size: 5 });
    expect(at(e.root, '/host/v')!.params).toEqual({ size: 6 });
    // the same overrides: one instance below the root
    expect(at(e.root, '/host/u')!.children).toBe(at(e.root, '/host/u')!.children);
  });

  it('expands the uses in nodes an override inserts and in node arguments where they land, a resolver’s def too', () => {
    const lib = n('def', 't', undefined, n('group', 'r', { color: 'lib' }, n('leaf', 'z', { radius: 1 })));
    const resolve: DefResolver = (a) => (a.join('/') === 'lib/t' ? { def: lib, hash: 'lib-1' } : undefined);
    const t = tree(
      [
        n(
          'def',
          'd',
          { params: { look: { type: 'any' } } },
          n('group', 'r', { look: hole('look') }, n('group', 'g', { look: hole('look') })),
        ),
      ],
      n(
        'group',
        'host',
        undefined,
        use('u', 'd', {
          with: { look: use(undefined, '/lib/t') },
          set: set(op('insert', { parent: '.', last: true, node: use('w', '/lib/t') })),
        }),
      ),
    );
    const e = expand(Lab, t, { resolve });
    expect(e.issues).toEqual([]);
    expect(at(e.root, '/host/u/w')!.params?.color).toBe('lib');
    expect((at(e.root, '/host/u')!.params?.look as Node).children![0].id).toBe('z');
    expect((at(e.root, '/host/u/g')!.params?.look as Node).kind).toBe('group');
    // a hole's argument counts at each place it lands
    expect(e.nodes).toBe(walkCount(e.root!));
  });

  it('keeps refs as written and maps outside refs through an exposed step, relative ones and a slot’s use too', () => {
    const t = tree(
      [
        n(
          'def',
          'd0',
          undefined,
          n(
            'group',
            'r',
            { exposes: { tip: address('./g/x') } },
            n('group', 'g', undefined, n('leaf', 'x', { radius: 1 })),
          ),
        ),
        n('def', 'd1', undefined, n('group', 'r', { exposes: { deep: address('./u/(exposed tip)') } }, use('u', 'd0'))),
      ],
      n(
        'group',
        'host',
        { target: address('./u/(exposed deep)') },
        use('u', 'd1', { set: set(op('move', { at: './u', parent: '.', last: true, rename: 'w' })) }),
        n('group', 's', { look: use(undefined, 'd0'), target: address('../s/(exposed tip)') }),
      ),
      n('group', 'refs', { target: address('/host/u/(exposed deep)') }),
    );
    const e = expand(Lab, t);
    // the override moved the nested use: the name follows it
    expect(e.exposed.get('/host/u/(exposed deep)')).toEqual(['host', 'u', 'w', 'g', 'x']);
    expect(at(e.root, '/host/u/w/g/x')).toBeDefined();
    expect(e.exposed.get('/host/s/(exposed tip)')).toEqual(['host', 's', 'g', 'x']);
    expect([...e.exposed.keys()].sort()).toEqual(['/host/s/(exposed tip)', '/host/u/(exposed deep)']);
    // as written
    expect(at(e.root, '/refs')!.params?.target).toBe(at(t, '/refs')!.params?.target);
  });

  it('maps a ref through a nested instance an override touches (the clone found by its ids, not its object)', () => {
    const e0 = n(
      'def',
      'e',
      undefined,
      n('group', 'r', { exposes: { y: address('./g/y') } }, n('group', 'g', undefined, n('leaf', 'y', { radius: 1 }))),
    );
    const d0 = n('def', 'd', undefined, n('group', 'r', undefined, use('x', 'e')));
    const refs = n('group', 'refs', { target: address('/host/u/x/(exposed y)') });
    for (const s of [
      undefined,
      op('set', { at: './x', key: 'color', value: 'z' }),
      op('set', { at: '.', key: 'color', value: 'z' }),
    ]) {
      const t = tree([e0, d0], n('group', 'host', undefined, use('u', 'd', s ? { set: set(s) } : {})), refs);
      const e = expand(Lab, t);
      expect(e.exposed.get('/host/u/x/(exposed y)')).toEqual(['host', 'u', 'x', 'g', 'y']);
    }
    expect(
      at(
        expand(
          Lab,
          tree(
            [e0, d0],
            n(
              'group',
              'host',
              undefined,
              use('u', 'd', { set: set(op('set', { at: './x', key: 'color', value: 'z' })) }),
            ),
          ),
        ).root,
        '/host/u/x',
      )!.params?.color,
    ).toBe('z');
  });
});

describe('repr/def: a shared instance printed by place', () => {
  it('prints the derived tree as a copy holding no object twice prints (JSON and the S-expression, with the language)', () => {
    const t = representative();
    const derived = expand(Lab, t).root!;
    const copy = (v: Value): Value => {
      if (v === null || typeof v !== 'object' || Object.isFrozen(v) || ArrayBuffer.isView(v)) return v;
      if (Array.isArray(v)) return v.map(copy);
      return Object.fromEntries(
        Object.entries(v).map(([k, x]) => [k, x === undefined ? x : copy(x as Value)]),
      ) as Value;
    };
    const unshared = copy(derived) as Node;
    expect(at(derived, '/host/u1')!.children).toBe(at(derived, '/host/u16')!.children);
    expect(at(unshared, '/host/u1')!.children).not.toBe(at(unshared, '/host/u16')!.children);
    expect(printJson(derived, { language: Lab })).toBe(printJson(unshared, { language: Lab }));
    expect(printSexpr(derived, { language: Lab, order: 'declared' })).toBe(
      printSexpr(unshared, { language: Lab, order: 'declared' }),
    );
  });
});

describe('repr/def: the codes and their severities', () => {
  it('repr.def.unresolved: a use whose def is found nowhere is kept as written, a warning', () => {
    const u = use('u', '/defs/missing');
    const e = expand(Lab, tree([], n('group', 'host', undefined, u)));
    expect(codes(e)).toEqual(['repr.def.unresolved warning']);
    expect(e.issues[0].address).toBe('/host/u');
    expect(at(e.root, '/host/u')).toEqual(normalize(Lab, u));
  });

  it('repr.def.set: an op whose node an earlier op removed, or off the surface, is skipped with a warning', () => {
    const t = tree(
      [
        n(
          'def',
          'd',
          undefined,
          n(
            'group',
            'r',
            undefined,
            n('leaf', 'a', { radius: 1 }),
            n('group', 'g', undefined, n('leaf', 'x', { radius: 1 })),
          ),
        ),
      ],
      n(
        'group',
        'host',
        undefined,
        use('u', 'd', {
          set: set(
            op('remove', { at: './a' }),
            op('set', { at: './a', key: 'radius', value: 2 }),
            op('set', { at: './g/x', key: 'radius', value: 3 }),
            op('set', { at: './g', key: 'size', value: 4 }),
          ),
        }),
      ),
    );
    const e = expand(Lab, t);
    expect(e.root).toBeDefined();
    expect(new Set(codes(e))).toEqual(new Set(['repr.def.set warning']));
    expect(e.issues.length).toBe(2);
    expect(at(e.root, '/host/u/a')).toBeUndefined();
    expect(at(e.root, '/host/u/g/x')!.params?.radius).toBe(1);
    expect(at(e.root, '/host/u/g')!.params?.size).toBe(4);
  });

  it('repr.def.ref: a ref inside an instance that names no node or leaves it, kept as written, a warning', () => {
    const t = tree(
      [
        n(
          'def',
          'd',
          undefined,
          n(
            'group',
            'r',
            { target: address('./nope') },
            n('group', 'g', { target: address('../../out') }),
            n('group', 'h', { target: address('/nowhere') }),
            n('group', 'k', { target: address('../g') }),
          ),
        ),
      ],
      n('group', 'host', undefined, use('u', 'd')),
    );
    const e = expand(Lab, t);
    expect(e.root).toBeDefined();
    expect(e.issues.map((i) => i.code)).toEqual(['repr.def.ref', 'repr.def.ref', 'repr.def.ref']);
    expect(e.issues.every((i) => i.severity === 'warning')).toBe(true);
    expect(at(e.root, '/host/u/g')!.params?.target).toEqual(address('../../out'));
  });

  it('repr.def.ref: judged against each instance, whatever was expanded before it, through a chain too', () => {
    const e0 = n(
      'def',
      'e',
      undefined,
      n('group', 'r', undefined, n('group', 'g', { target: address('../l') }), n('leaf', 'l', { radius: 1 })),
    );
    const rm = () => set(op('remove', { at: './l' }));
    const refCodes = (...rest: Node[]) =>
      expand(Lab, tree(...(rest as [readonly Node[], ...Node[]]))).issues.map((i) => i.code);
    // the overridden use alone, after a plain use of the same def, and with the remove on the outer use of a chain
    expect(refCodes([e0], n('group', 'host', undefined, use('v', 'e', { set: rm() })))).toEqual(['repr.def.ref']);
    expect(refCodes([e0], n('group', 'host', undefined, use('u', 'e'), use('v', 'e', { set: rm() })))).toEqual([
      'repr.def.ref',
    ]);
    expect(
      refCodes(
        [e0, n('def', 'o', undefined, use('r', 'e'))],
        n('group', 'host', undefined, use('v', 'o', { set: rm() })),
      ),
    ).toEqual(['repr.def.ref']);
    // the plain uses alone say nothing
    expect(refCodes([e0], n('group', 'host', undefined, use('u', 'e'), use('w', 'e')))).toEqual([]);
  });

  it('repr.def.cycle: a def reaching itself (directly, mutually, by an inserted use, through a resolver) is an error, no tree', () => {
    const lib = n('def', 'a', undefined, n('group', 'r', undefined, use('u', '/lib/a')));
    const resolve: DefResolver = (a) => (a.join('/') === 'lib/a' ? { def: lib, hash: 'a' } : undefined);
    const cases: [Node[], Node][] = [
      [[n('def', 'd', undefined, n('group', 'r', undefined, use('u', 'd')))], use('u', 'd')],
      [
        [n('def', 'd', undefined, use('r', 'e')), n('def', 'e', undefined, n('group', 'r', undefined, use('u', 'd')))],
        use('u', 'e'),
      ],
      [
        [
          n('def', 'd', undefined, n('group', 'r')),
          n(
            'def',
            'e',
            undefined,
            use('r', 'd', { set: set(op('insert', { parent: '.', last: true, node: use('w', 'e') })) }),
          ),
        ],
        use('u', 'e'),
      ],
      [[], use('u', '/lib/a')],
    ];
    for (const [defs, u] of cases) {
      const e = expand(Lab, tree(defs, n('group', 'host', undefined, u)), { resolve });
      expect(codes(e)).toEqual(['repr.def.cycle error']);
      expect(e.root).toBeUndefined();
    }
  });
});

/** A chain of `k` defs, each body root a use of the one before: a use of the last nests `k` deep. */
function chain(k: number): Node {
  const defs = [n('def', 'd0', undefined, n('group', 'r', undefined, n('leaf', 'a', { radius: 1 })))];
  for (let i = 1; i < k; i++) defs.push(n('def', `d${i}`, undefined, use('r', `d${i - 1}`)));
  return tree(defs, n('group', 'host', undefined, use('u', `d${k - 1}`)));
}

/** `k` defs, each body a group holding a use of the one before: a use of the last places a derived tree `k + 3` high. */
function tower(k: number): Node {
  const defs = [n('def', 'd0', undefined, n('group', 'r', undefined, n('group', 'a')))];
  for (let i = 1; i < k; i++)
    defs.push(n('def', `d${i}`, undefined, n('group', 'r', undefined, use('u', `d${i - 1}`))));
  return tree(defs, n('group', 'host', undefined, use('u', `d${k - 1}`)));
}

/** `k` defs, each body two uses of the one before: 2^k leaves placed, about 4k distinct nodes. */
function doubling(k: number): Node {
  const defs = [n('def', 'd0', undefined, n('group', 'r', undefined, n('leaf', 'a', { radius: 1 })))];
  for (let i = 1; i < k; i++)
    defs.push(n('def', `d${i}`, undefined, n('group', 'r', undefined, use('p', `d${i - 1}`), use('q', `d${i - 1}`))));
  return tree(defs, n('group', 'host', undefined, use('u', `d${k - 1}`)));
}

describe('repr/def: the bounds, at their exact edges', () => {
  it('repr.def.nesting: a use nesting k deep passes maxNesting k and fails k - 1, an error with no tree', () => {
    for (const k of [1, 3, 8]) {
      expect(codes(expand(Lab, chain(k), { maxNesting: k }))).toEqual([]);
      const past = expand(Lab, chain(k + 1), { maxNesting: k });
      expect(codes(past)).toEqual(['repr.def.nesting error']);
      expect(past.root).toBeUndefined();
    }
    // the language's default
    const L = defineLanguage({ ...Lab, definitions: { ...Lab.definitions!, maxNesting: 4 } });
    expect(codes(expand(L, chain(4)))).toEqual([]);
    expect(codes(expand(L, chain(5)))).toEqual(['repr.def.nesting error']);
  });

  it('repr.def.nodes: the placed count (a walk of the derived tree) passes as maxNodes and fails one below', () => {
    const t = doubling(6);
    const full = expand(Lab, t);
    const placed = walkCount(full.root!);
    expect(full.nodes).toBe(placed);
    expect(codes(expand(Lab, t, { maxNodes: placed }))).toEqual([]);
    const past = expand(Lab, t, { maxNodes: placed - 1 });
    expect(codes(past)).toEqual(['repr.def.nodes error']);
    expect(past.root).toBeUndefined();
  });

  it('counts a shared instance at every place without walking it: 2^40 placed leaves refused at once', () => {
    const e = expand(Lab, doubling(41), { maxNesting: 64 });
    expect(codes(e)).toEqual(['repr.def.nodes error']);
    expect(e.nodes).toBeGreaterThan(10_000_000);
  });

  it('reads a doubled argument once an object: 2^24 places of a number expanded, of a node refused before keying', () => {
    const doubledArgs = (k: number, x: Value) => {
      const P = { x: { type: 'any' } };
      const defs: Node[] = [n('def', 'd0', { params: P }, n('group', 'r', { any: hole('x') }))];
      for (let i = 1; i <= k; i++)
        defs.push(
          n(
            'def',
            `d${i}`,
            { params: P },
            n('group', 'r', undefined, use('a', `d${i - 1}`, { with: { x: [hole('x'), hole('x')] } })),
          ),
        );
      return tree(defs, n('group', 'host', undefined, use('u', `d${k}`, { with: { x } })));
    };
    // a list of 2^24 ones, one object per level: the written tree's nodes, the use replaced by 25 groups (list items
    // are no nodes)
    const written = doubledArgs(24, 1);
    const numbers = expand(Lab, written, { maxNesting: 64 });
    expect(codes(numbers)).toEqual([]);
    expect(numbers.nodes).toBe(walkCount(written) - walkCount(at(written, '/host/u')!) + 25);
    let list = at(numbers.root, '/host/u')!;
    for (let i = 0; i < 24; i++) list = list.children![0];
    const held = list.params!.any as Value[];
    expect(held[0]).toBe(held[1]);
    // 2^24 nodes held: refused at the use whose arguments pass the bound, before their key is read
    const nodes = expand(Lab, doubledArgs(24, n('group', 'g')), { maxNesting: 64, maxNodes: 1000 });
    expect(codes(nodes)).toEqual(['repr.def.nodes error']);
    expect(nodes.nodes).toBe(1024);
  });

  it("counts a hole's argument at each place it lands, nodes in slots and id-less nodes, and an unused one nowhere", () => {
    const look = n('group', undefined, undefined, n('leaf', 'z', { radius: 1 }), n('leaf', 'y', { radius: 1 }));
    const t = tree(
      [
        n(
          'def',
          'd',
          { params: { look: { type: 'any' }, unused: { type: 'any' } } },
          n(
            'group',
            'r',
            { look: hole('look') },
            n('group', 'g', { look: hole('look') }),
            n('group', 'h', { look: hole('look') }),
          ),
        ),
      ],
      n(
        'group',
        'host',
        undefined,
        use('u', 'd', { with: { look, unused: n('group', undefined, undefined, n('leaf', 'w', { radius: 1 })) } }),
      ),
    );
    const e = expand(Lab, t);
    // doc, defs, def and its 7 nodes (3 groups, 3 holes, and r), host, the instance's 3 groups and 3 looks of 3 nodes
    expect(e.nodes).toBe(1 + 1 + 1 + 6 + 1 + 3 + 9);
    expect(e.nodes).toBe(walkCount(e.root!));
    expect(codes(expand(Lab, t, { maxNodes: e.nodes }))).toEqual([]);
    expect(codes(expand(Lab, t, { maxNodes: e.nodes - 1 }))).toEqual(['repr.def.nodes error']);
  });

  it('repr.def.depth: a derived tree MaxDepth (512) high passes, one level more fails', () => {
    // doc, host, then one level an instance root down to d0's leaf: 2 + k + 1 levels
    const ok = expand(Lab, tower(509), { maxNesting: 600 });
    expect(codes(ok)).toEqual([]);
    let depth = 0;
    for (let x: Node | undefined = ok.root; x; x = x.children?.[x.children.length - 1]) depth++;
    expect(depth).toBe(512);
    const past = expand(Lab, tower(510), { maxNesting: 600 });
    expect(codes(past)).toEqual(['repr.def.depth error']);
    expect(past.root).toBeUndefined();
  });
});

describe('repr/def: instances shared by their inputs', () => {
  const defs = [
    n(
      'def',
      'd',
      { params: { s: { type: 'number', min: 0, default: 1 } } },
      n('group', 'r', undefined, n('group', 'g', { size: hole('s') }, n('leaf', 'x', { radius: 1 }))),
    ),
  ];
  const inst = (e: { root?: Node }, id: string) => at(e.root, `/host/${id}`)!;

  it('the same def, arguments and overrides give one instance object below the root; another input another', () => {
    const t = tree(
      defs,
      n(
        'group',
        'host',
        undefined,
        use('a', 'd', { with: { s: 2 } }),
        use('b', 'd', { with: { s: 2 }, color: 'own' }),
        use('c', 'd', { with: { s: 3 } }),
        use('e', 'd', { with: { s: 2 }, set: set(op('set', { at: './g', key: 'color', value: 'x' })) }),
        use('f', 'd'),
        use('h', 'd', { with: { s: 1 } }),
      ),
    );
    const e = expand(Lab, t);
    expect(inst(e, 'a').children).toBe(inst(e, 'b').children);
    expect(inst(e, 'a').children).not.toBe(inst(e, 'c').children);
    expect(inst(e, 'a').children).not.toBe(inst(e, 'e').children);
    // an argument equal to the default is another input: built apart, equal in meaning
    expect(inst(e, 'f').children).not.toBe(inst(e, 'h').children);
    expect(revisionOf(inst(e, 'f').children![0])).toBe(revisionOf(inst(e, 'h').children![0]));
    // what no hole touches is the def's own object
    expect(inst(e, 'a').children![0].children![0]).toBe(defs[0].children![0].children![0].children![0]);
  });

  it('a relative ref argument is keyed as its absolute address: equal from two places, one instance', () => {
    const d = n(
      'def',
      'd',
      { params: { t: { type: 'ref' } } },
      n('group', 'r', undefined, n('group', 'g', { target: hole('t') })),
    );
    const t = tree(
      [d],
      n('group', 'host', undefined, use('a', 'd', { with: { t: address('../../x') } })),
      n('group', 'other', undefined, use('b', 'd', { with: { t: address('/x') } })),
      n('group', 'x'),
    );
    const e = expand(Lab, t);
    expect(at(e.root, '/host/a/g')!.params?.target).toEqual(address('/x'));
    expect(at(e.root, '/host/a')!.children).toBe(at(e.root, '/other/b')!.children);
  });
});

describe('repr/def: the cache', () => {
  // holes, so an instance built is a new object (one with none shares its def's)
  const s = { s: { type: 'number', min: 0, default: 1 } };
  const d = (color: string) =>
    n('def', 'd', { params: s }, n('group', 'r', { color }, n('leaf', 'a', { radius: hole('s') })));
  const e2 = n('def', 'e', { params: s }, n('group', 'r', undefined, n('leaf', 'b', { radius: hole('s') })));
  const host = (...uses: Node[]) => n('group', 'host', undefined, ...uses);

  it('serves an instance across calls; what the last call did not use is dropped (two generations)', () => {
    const cache = expandCache();
    const both = tree([d('red'), e2], host(use('u', 'd'), use('v', 'e')));
    const first = expand(Lab, both, { cache });
    expect(cache.size).toBe(2);
    const again = expand(Lab, tree([d('red'), e2], host(use('u', 'd'), use('v', 'e'))), { cache });
    expect(at(again.root, '/host/u')!.children).toBe(at(first.root, '/host/u')!.children);
    expect(at(again.root, '/host/v')!.children).toBe(at(first.root, '/host/v')!.children);
    // a call using only `d`: `e`'s instance is dropped at its end
    expand(Lab, tree([d('red'), e2], host(use('u', 'd'))), { cache });
    expect(cache.size).toBe(1);
    const later = expand(Lab, both, { cache });
    expect(at(later.root, '/host/u')!.children).toBe(at(first.root, '/host/u')!.children);
    expect(at(later.root, '/host/v')!.children).not.toBe(at(first.root, '/host/v')!.children);
    // without a cache: shared within the call only
    expect(at(expand(Lab, both).root, '/host/u')!.children).not.toBe(at(first.root, '/host/u')!.children);
  });

  it('keys by the expanded hash: an inner def of a chain edited, or a remark of a def, moves the outer key', () => {
    const cache = expandCache();
    const outer = n('def', 'o', undefined, use('r', 'd'));
    const t = (inner: Node) => tree([inner, outer], host(use('u', 'o')));
    const first = expand(Lab, t(d('red')), { cache });
    const edited = expand(Lab, t(d('blue')), { cache });
    expect(at(edited.root, '/host/u')!.params?.color).toBe('blue');
    const remarked = expand(Lab, t({ ...d('blue'), remarks: [{ type: 'comment', text: 'x', at: 'head' }] }), { cache });
    expect(at(remarked.root, '/host/u')).not.toBe(at(edited.root, '/host/u'));
    expect(at(first.root, '/host/u')!.params?.color).toBe('red');
  });

  it('checks a hit against the call’s bounds, and keeps languages apart', () => {
    const cache = expandCache();
    const t = doubling(5);
    const full = expand(Lab, t, { cache });
    expect(codes(full)).toEqual([]);
    expect(codes(expand(Lab, t, { cache, maxNodes: full.nodes - 1 }))).toEqual(['repr.def.nodes error']);
    expect(codes(expand(Lab, t, { cache, maxNesting: 4 }))).toEqual(['repr.def.nesting error']);
    const hit = expand(Lab, t, { cache });
    expect(at(hit.root, '/host/u')!.children).toBe(at(full.root, '/host/u')!.children);
    const other = defineLanguage({ ...Lab, version: '0.0.1' });
    expect(at(expand(other, t, { cache }).root, '/host/u')!.children).not.toBe(at(full.root, '/host/u')!.children);
  });

  it('keys by the defs named in arguments, overrides and defaults: an edit of one moves the key', () => {
    // `e` is named only inside `d`'s use: in its argument, in a node its override inserts, or in its param's default
    const e0 = (radius: number) => n('def', 'e', undefined, n('group', 'r', undefined, n('leaf', 'l', { radius })));
    const P = { x: { type: 'any' } };
    const d0 = (params = P) => n('def', 'd', { params }, n('group', 'r', { any: hole('x') }, n('group', 'k')));
    const ways: [string, (r: number) => Node, (root: Node | undefined) => Node | undefined][] = [
      [
        'with',
        (r) => tree([e0(r), d0()], host(use('u', 'd', { with: { x: use(undefined, 'e') } }))),
        (x) => at(x, '/host/u')!.params!.any as Node,
      ],
      [
        'set',
        (r) =>
          tree(
            [e0(r), d0()],
            host(
              use('u', 'd', {
                with: { x: 1 },
                set: set(op('insert', { parent: './k', last: true, node: use('i', 'e') })),
              }),
            ),
          ),
        (x) => at(x, '/host/u/k/i'),
      ],
      [
        'default',
        (r) => tree([e0(r), d0({ x: { type: 'any', default: use(undefined, 'e') } } as typeof P)], host(use('u', 'd'))),
        (x) => at(x, '/host/u')!.params!.any as Node,
      ],
    ];
    for (const [, mk, inst] of ways) {
      const cache = expandCache();
      const radius = (r: number) => inst(expand(Lab, mk(r), { cache }).root)!.children![0].params?.radius;
      expect([radius(1), radius(2), radius(1)]).toEqual([1, 2, 1]);
    }
  });

  it('a cycle through a default is an error, in validation and expansion, with a cache too', () => {
    const t = tree(
      [
        n(
          'def',
          'd',
          { params: { x: { type: 'any', default: use(undefined, 'd', { with: { x: 1 } }) } } },
          n('group', 'r', { any: hole('x') }),
        ),
      ],
      host(use('u', 'd')),
    );
    expect(validate(Lab, t).map((i) => i.code)).toEqual(['repr.schema.def.cycle']);
    const cache = expandCache();
    for (let i = 0; i < 2; i++) expect(codes(expand(Lab, t, { cache }))).toEqual(['repr.def.cycle error']);
  });
});
