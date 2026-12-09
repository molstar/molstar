/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Record kinds through the placed-value bounds and expansion (_spec/schema.md "Definitions", Record kinds;
// _spec/definitions.md "Expansion"): a record-kind node at a def's parameters, a use's arguments or a body root's
// exposed names counts as the record it is read as, so validation and expansion meet `maxNodes` alike in both
// spellings.

import { describe, expect, it } from 'vitest';
import { doc, fields, hole, n, RecLab, spellNodes, use } from '../../schema/_test/defs-fixtures.js';
import { defineLanguage, type Language, normalize, validate } from '../../schema/index.js';
import { address, type Node, resolveAddress, revisionOf, type Value } from '../../tree/index.js';
import { expand, expandCache } from '../index.js';

const codes = (e: { issues: readonly { code: string; severity: string }[] }) =>
  e.issues.map((i) => `${i.code} ${i.severity}`);
const tree = (defs: readonly Node[], ...rest: Node[]) => normalize(RecLab, doc(defs, ...rest));
const bound = (maxNodes: number): Language =>
  defineLanguage({ ...RecLab, definitions: { ...RecLab.definitions, maxNodes } });

/** The least bound at which `ok` holds, by bisection over 1..hi (`ok` monotone). */
function edge(ok: (maxNodes: number) => boolean, hi = 4096): number {
  let lo = 1;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (ok(mid)) hi = mid;
    else lo = mid + 1;
  }
  return lo;
}

/** d: parameters x, y; r exposing c, with a list of ten; e: a body holding a use of d with arguments. */
const d = n(
  'def',
  'd',
  { params: { x: { type: 'any' }, y: { type: 'any', default: 1 } } },
  n(
    'group',
    'r',
    { any: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], exposes: { me: address('./c'), it: address('./c') } },
    n('group', 'c', { any: hole('x') }),
  ),
);
const e = n(
  'def',
  'e',
  { params: { z: { type: 'any' } } },
  n('group', 'r', undefined, use('q', 'd', { with: { x: n('group', undefined, { tags: ['a', 'b'] }), y: [1, 2] } })),
);
const host = n(
  'group',
  'host',
  undefined,
  use('u', 'e', { with: { z: { a: 1, b: 2 } } }),
  use('v', 'd', { with: { x: n('group', undefined, { tags: ['c'] }), y: { a: [1, 2], b: 3 } } }),
);
const written = tree([d, e], host);
const nodes = spellNodes(written);

describe('repr/def: a record-kind node counts as the record it is read as', () => {
  it('spells the three keys as nodes of the record kind, valid as the records are', () => {
    expect(validate(RecLab, written)).toEqual([]);
    expect(validate(RecLab, nodes)).toEqual([]);
    const dn = nodes.children![0].children![0];
    expect(dn.params!.params).toMatchObject({ kind: 'fields' });
    expect(dn.children![0].params!.exposes).toMatchObject({ kind: 'fields' });
    expect(nodes.children![1].children![0].params!.with).toMatchObject({ kind: 'fields' });
  });

  it('places a derived tree alike in both spellings, at the same edge', () => {
    const a = expand(RecLab, written);
    const b = expand(RecLab, nodes);
    expect(codes(a)).toEqual([]);
    expect(codes(b)).toEqual([]);
    expect(b.nodes).toBe(a.nodes);
    for (const t of [written, nodes]) {
      expect(codes(expand(RecLab, t, { maxNodes: a.nodes }))).toEqual([]);
      expect(codes(expand(RecLab, t, { maxNodes: a.nodes - 1 }))).toEqual(['repr.def.nodes error']);
    }
  });

  it("validation bounds a use's arguments and a def at the same edges in both spellings", () => {
    const clean = (t: Node) => (k: number) => !validate(bound(k), t).some((i) => i.code === 'repr.schema.def.nodes');
    const k = edge(clean(written));
    expect(k).toBeGreaterThan(1);
    expect(edge(clean(nodes))).toBe(k);
    // one use alone: its instance and its arguments, once, at the use
    const one = (w: Node | Record<string, Value>) => tree([d], n('group', 'h', undefined, use('u', 'd', { with: w })));
    const args = { x: n('group', undefined, { tags: ['a', 'b', 'c'] }), y: { a: 1, b: 2, c: 3 } };
    const asRecord = edge(clean(one(args)));
    expect(edge(clean(one(fields(args))))).toBe(asRecord);
    expect(edge(clean(spellNodes(one(args))))).toBe(asRecord);
  });

  it("expansion bounds a def's parameters and its body at the edges validation's def bound meets", () => {
    const params = { x: { type: 'any' }, y: { type: 'list', of: { type: 'number' }, default: [1, 2, 3] } };
    const def = n('def', 'p', { params }, n('group', 'r', { exposes: { me: address('.') } }, n('group', 'c')));
    const t = tree([def], n('group', 'h', undefined, use('u', 'p', { with: { x: 1 } })));
    const say = (prefix: string) => (x: Node) => (k: number) =>
      !expand(RecLab, x, { maxNodes: k }).issues.some((i) => i.message.startsWith(prefix));
    const parameters = say("A definition's parameters place");
    const body = say("A definition's body places");
    const p = edge(parameters(t));
    expect(edge(parameters(spellNodes(t)))).toBe(p);
    const b = edge(body(t));
    expect(edge(body(spellNodes(t)))).toBe(b);
    // validation's def bound is the body's (the instance), in both spellings
    const v = (x: Node) => (k: number) =>
      !validate(bound(k), x).some((i) => i.code === 'repr.schema.def.nodes' && i.path?.length === 4);
    expect(edge(v(t))).toBe(b);
    expect(edge(v(spellNodes(t)))).toBe(b);
  });
});

describe('repr/def: expansion reads a record-kind node as the record of its params', () => {
  const at = (root: Node | undefined, path: string) => resolveAddress(root!, path.split('/').filter(Boolean));
  const g = n(
    'def',
    'g',
    { params: { s: { type: 'number', min: 0, default: 1 }, t: { type: 'ref' } } },
    n(
      'group',
      'b',
      { size: hole('s'), target: hole('t'), exposes: fields({ tip: address('./c/d') }) },
      n('group', 'c', { size: hole('s') }, n('leaf', 'd', { radius: 1 })),
    ),
  );

  it('fills holes from either spelling of the arguments; uses of either share one instance', () => {
    const t = tree(
      [g],
      n('group', 'host', undefined, use('u', 'g', { with: { s: 2 } }), use('v', 'g', { with: fields({ s: 2 }) })),
    );
    const cache = expandCache();
    const e = expand(RecLab, t, { cache });
    expect(codes(e)).toEqual([]);
    expect(at(e.root, '/host/u')!.params?.size).toBe(2);
    expect(at(e.root, '/host/v')!.params?.size).toBe(2);
    expect(at(e.root, '/host/v')!.children).toBe(at(e.root, '/host/u')!.children);
    expect(cache.size).toBe(1);
    // the node's remarks are outside the key; other arguments key apart
    const remarked = { ...fields({ s: 2 }), remarks: [{ text: 'mine' }] } as Node;
    const r = expand(
      RecLab,
      tree([g], n('group', 'host', undefined, use('u', 'g', { with: { s: 2 } }), use('v', 'g', { with: remarked }))),
    );
    expect(at(r.root, '/host/v')!.children).toBe(at(r.root, '/host/u')!.children);
    const other = expand(
      RecLab,
      tree(
        [g],
        n('group', 'host', undefined, use('u', 'g', { with: { s: 2 } }), use('v', 'g', { with: fields({ s: 3 }) })),
      ),
    );
    expect(at(other.root, '/host/v')!.children).not.toBe(at(other.root, '/host/u')!.children);
  });

  it('keys a def written in the two spellings apart (its revision), and drops a record-kind exposes', () => {
    const g2 = spellNodes(doc([g])).children![0].children![0];
    expect(g2.params!.params).toMatchObject({ kind: 'fields' });
    const h = { ...g2, id: 'h' };
    const cache = expandCache();
    const t = tree(
      [g, h],
      n('group', 'host', undefined, use('u', 'g', { with: { s: 2 } }), use('v', 'h', { with: { s: 2 } })),
    );
    const e = expand(RecLab, t, { cache });
    expect(codes(e)).toEqual([]);
    expect(cache.size).toBe(2);
    expect(at(e.root, '/host/v')!.children).not.toBe(at(e.root, '/host/u')!.children);
    // the same values: equal but for the use's id
    expect(revisionOf({ ...at(e.root, '/host/v')!, id: 'u' })).toBe(revisionOf(at(e.root, '/host/u')!));
    // the instance drops the body root's exposed names, a node of the record kind as a record
    expect(at(e.root, '/host/u')!.params?.exposes).toBeUndefined();
  });

  it('resolves a relative ref argument in a record-kind node against its use, keyed by its absolute address', () => {
    const t = tree(
      [g],
      n('group', 'x'),
      n(
        'group',
        'host',
        undefined,
        use('u', 'g', { with: fields({ t: address('../../x') }) }),
        use('v', 'g', { with: { t: address('/x') } }),
      ),
    );
    const e = expand(RecLab, t);
    expect(codes(e)).toEqual([]);
    expect(at(e.root, '/host/u')!.params?.target).toEqual(address('/x'));
    expect(at(e.root, '/host/v')!.children).toBe(at(e.root, '/host/u')!.children);
  });

  it('maps an outside ref through an exposed name a record-kind node declares', () => {
    const t = tree(
      [g],
      n('group', 'host', undefined, use('u', 'g'), n('group', 'p', { target: address('/host/u/(exposed tip)') })),
    );
    const e = expand(RecLab, t);
    expect(codes(e)).toEqual([]);
    expect(e.exposed.get('/host/u/(exposed tip)')).toEqual(['host', 'u', 'c', 'd']);
  });

  it('maps a relative ref argument through an exposed name in either spelling of the arguments, from its use', () => {
    for (const w of [{ t: address('../u/(exposed tip)') }, fields({ t: address('../u/(exposed tip)') })]) {
      const e = expand(RecLab, tree([g], n('group', 'host', undefined, use('u', 'g'), use('v', 'g', { with: w }))));
      // the ref lands in v's instance, through an exposed step: said, and kept as written
      expect(codes(e)).toEqual(['repr.def.ref warning']);
      expect(e.exposed.get('/host/u/(exposed tip)')).toEqual(['host', 'u', 'c', 'd']);
    }
  });

  it("bounds a use's arguments at the same edge in both spellings", () => {
    const x = [1, 2, 3, 4, 5, 6, 7, 8];
    const say = (w: Value) => (k: number) =>
      !expand(RecLab, tree([g], n('group', 'host', undefined, use('u', 'g', { with: w }))), {
        maxNodes: k,
      }).issues.some((i) => i.message.startsWith("A use's arguments place"));
    const k = edge(say({ s: 2, z: x }));
    expect(k).toBe(8);
    expect(edge(say(fields({ s: 2, z: x })))).toBe(k);
  });
});
