/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Expansion reads a value once an object (_spec/definitions.md "Expansion", Bounded: Read once an object): a value held
// at many places (a doubling, 2^k places of k + 1 objects) is keyed, made absolute, sized by the skeleton and placed
// once an object. Each case is small enough to finish quickly read at every place, and tells the two apart by what it
// returns (the uses listed, the objects shared) or by the calls it makes.

import { describe, expect, it, vi } from 'vitest';
import { doc, hole, Lab, n, use } from '../../schema/_test/defs-fixtures.js';
import { normalize } from '../../schema/index.js';
import { Skeletons } from '../../schema/skeleton.js';
import { address, type Node, resolveAddress, type Value } from '../../tree/index.js';
import { expand } from '../index.js';
import { absoluteArgs, usesIn } from '../values.js';

const codes = (e: { issues: readonly { code: string }[] }) => e.issues.map((i) => i.code);
const at = (root: Node | undefined, path: string) => resolveAddress(root!, path.split('/').filter(Boolean));

/** A value doubled `k` times, one object a level: 2^k places of `x`. */
function doubled(k: number, x: Value): Value {
  let v = x;
  for (let i = 0; i < k; i++) v = [v, v];
  return v;
}

/** Down a doubling, checking each level's two halves are one object. */
function shared(v: Value, k: number, halves: (x: Value) => [Value, Value]): Value {
  for (let i = 0; i < k; i++) {
    const [l, r] = halves(v);
    expect(l).toBe(r);
    v = l;
  }
  return v;
}

const e0 = n('def', 'e', undefined, n('group', 'r'));
const d0 = n('def', 'd', { params: { x: { type: 'any' } } }, n('group', 'r', { any: hole('x') }));

describe('repr/def: a value read once an object', () => {
  it('lists the uses a value holds once each, in the order first written', () => {
    const [u, v] = [use(undefined, 'e'), use(undefined, 'f')];
    expect(usesIn(Lab.definitions!, doubled(20, u))).toEqual([u]);
    expect(usesIn(Lab.definitions!, [u, [v, u], doubled(3, [v, u])])).toEqual([u, v]);
  });

  it('keys a use whose argument holds a use 2^18 times (written text, through holes), never throwing', () => {
    const k = 18;
    const P = { x: { type: 'any' } };
    const defs = [
      e0,
      n('def', 'f', { params: { y: { type: 'any' } } }, n('group', 'r')),
      n('def', 'd0', { params: P }, n('group', 'r', undefined, use('a', 'f', { with: { y: hole('x') } }))),
    ];
    for (let i = 1; i <= k; i++)
      defs.push(
        n(
          'def',
          `d${i}`,
          { params: P },
          n('group', 'r', undefined, use('a', `d${i - 1}`, { with: { x: [hole('x'), hole('x')] } })),
        ),
      );
    const t = normalize(
      Lab,
      doc(defs, n('group', 'host', undefined, use('u', `d${k}`, { with: { x: use(undefined, 'e') } }))),
    );
    expect(codes(expand(Lab, t, { maxNesting: 64 }))).toEqual([]);
  });

  it("sizes a use's argument holding a use 2^12 times once an object in the skeleton", () => {
    const place = vi.spyOn(Skeletons.prototype, 'place');
    const t = normalize(
      Lab,
      doc([e0, d0], n('group', 'host', undefined, use('u', 'd', { with: { x: doubled(12, use(undefined, 'e')) } }))),
    );
    const e = expand(Lab, t);
    expect(codes(e)).toEqual([]);
    expect(place.mock.calls.length).toBeLessThan(20);
    place.mockRestore();
  });

  it("builds a node with no use in a use's argument, held 2^12 times, once an object in the skeleton", () => {
    const build = vi.spyOn(Skeletons.prototype, 'build');
    let x: Node = n('group', 'g');
    for (let i = 0; i < 12; i++) x = n('group', undefined, { look: x, any: x });
    const e = expand(Lab, normalize(Lab, doc([d0], n('group', 'host', undefined, use('u', 'd', { with: { x } })))));
    expect(codes(e)).toEqual([]);
    expect(build.mock.calls.length).toBeLessThan(50);
    build.mockRestore();
  });

  it("makes a use's relative ref arguments absolute once an object: the doubling's halves stay one object", () => {
    const out = absoluteArgs({ x: doubled(16, address('../a')) }, ['host', 'u']);
    // the lists above the atoms shared; the atoms resolved
    expect(shared(out.x, 15, (v) => v as [Value, Value])).toEqual([address('/host/a'), address('/host/a')]);
  });

  it('places a node held 2^12 times in slots, or as a child with no address, once an object: its placings one object', () => {
    // a node in slots: each level a group holding the level below in two slots, a use in a slot at the bottom
    let slot: Node = n('group', undefined, { look: use(undefined, 'e') });
    for (let i = 0; i < 12; i++) slot = n('group', undefined, { look: slot, any: slot });
    // children with no address: each level a group of two, the bottom one holding a use
    let child: Node = n('group', undefined, undefined, use('v', 'e'));
    for (let i = 0; i < 12; i++) child = { kind: 'group', children: [child, child] };
    const t = normalize(Lab, doc([e0], n('group', 'host', { look: slot }, child)));
    const e = expand(Lab, t);
    expect(codes(e)).toEqual([]);
    const host = at(e.root, '/host')!;
    const bottom = shared(host.params!.look, 12, (v) => [(v as Node).params!.look, (v as Node).params!.any]) as Node;
    expect((bottom.params!.look as Node).kind).toBe('group');
    shared(host.children![0], 12, (v) => (v as Node).children as unknown as [Value, Value]);
  });
});

describe("repr/def: an override's values counted before they are read", () => {
  it('refuses at once a set whose value doubles 40 times (the patch work reads a value at every place)', () => {
    const e1 = n('def', 'e', undefined, n('group', 'r', undefined, n('group', 'g')));
    const op = n('set', undefined, { at: './g', key: 'any', value: doubled(40, 1) });
    const e = expand(
      Lab,
      normalize(
        Lab,
        doc([e1], n('group', 'host', undefined, use('u', 'e', { set: { kind: 'patch', children: [op] } }))),
      ),
    );
    expect(codes(e)).toEqual(['repr.def.nodes']);
  });
});

describe('repr/def: a def counted before its revision is read', () => {
  it('refuses a def whose body doubles past the bound without hashing it (its revision reads every place)', () => {
    // the doubling's bottom list counts its reads: by object it is read a few times, by place 2^16
    let reads = 0;
    const bottom = new Proxy([1], {
      get: (t, p, r) => {
        if (p === '0') reads++;
        return Reflect.get(t, p, r);
      },
    });
    const d = n('def', 'd', undefined, n('group', 'r', { any: doubled(16, bottom as Value) }));
    const t = doc([d], n('group', 'host', undefined, use('u', 'd')));
    reads = 0;
    const e = expand(Lab, t, { maxNodes: 1000 });
    expect(reads).toBeLessThan(10);
    expect(codes(e)).toEqual(['repr.def.nodes']);
    expect(e.issues[0].message).toMatch(/^A definition as written places more than 1000 values/);
  });

  it('refuses at once a def whose body doubles 40 times', () => {
    const d = n('def', 'd', undefined, n('group', 'r', { any: doubled(40, 1) }));
    const e = expand(Lab, doc([d], n('group', 'host', undefined, use('u', 'd'))));
    expect(codes(e)).toEqual(['repr.def.nodes']);
  });
});

describe('repr/def: where an issue is said', () => {
  it('at the nearest addressed node: a use in a slot at its holder, one under an id-less node at its ancestor', () => {
    const t = normalize(
      Lab,
      doc(
        [e0],
        n(
          'group',
          'host',
          { look: use(undefined, '/defs/a') },
          n('group', 'k', { look: use(undefined, '/defs/b') }),
          n('group', undefined, undefined, use('v', '/defs/c')),
        ),
      ),
    );
    const e = expand(Lab, t);
    expect(codes(e)).toEqual(['repr.def.unresolved']);
    expect(e.issues[0].places?.map((p) => p.address)).toEqual(['/host', '/host/k', '/host']);
  });
});
