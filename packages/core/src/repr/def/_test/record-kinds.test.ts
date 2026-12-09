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
import { address, type Node, type Value } from '../../tree/index.js';
import { expand } from '../index.js';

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
