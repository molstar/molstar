/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Remarks kept (_spec/README.md "The tree", patches.md "Patches"): every path that rebuilds a node keeps them. A seeded
// tree with remarks at every anchor on every node, on a slot's node and on a data form, goes through each codec,
// `normalize`, `applyPatch` of each op kind (with and without a language), `diff` and apply, and `merge3`; each result
// is compared by both hashes with the same edit made by hand (object spreads, which keep every field).

import { describe, expect, it } from 'vitest';
import { createBuilder } from '../../builder/index.js';
import { JsonCodec } from '../../codecs/json/index.js';
import { MsgPackCodec } from '../../codecs/msgpack/index.js';
import { parseSexpr, printSexpr } from '../../codecs/sexpr/index.js';
import { applyPatch, diff, merge3, type Op, patchLanguage } from '../../patch.js';
import { Mini } from '../../schema/_test/fixtures.js';
import { normalize } from '../../schema/index.js';
import { type Address, hashRemarks, type Node, type Remark, resolveAddress, revisionOf } from '../../tree/index.js';
import { PatchConformanceLanguage as PC } from '../conformance.js';

const languages = (id: string) => (id === 'pc.patch' ? patchLanguage(PC) : undefined);
const lang = { language: PC, validate: { languages } };

function rng(seed: number) {
  let s = seed >>> 0;
  return () => {
    s = (s + 0x6d2b79f5) >>> 0;
    let t = s;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** Remarks at every anchor, the texts seeded. */
function everywhere(r: () => number, tag: string): Remark[] {
  const t = () => `${tag}${Math.floor(r() * 100)}`;
  return [
    { type: 'comment', text: t(), at: 'head' },
    { type: 'comment', text: t(), at: { key: 'label' } },
    { type: 'comment', text: `${t()}\n${t()}`, at: { key: 'c', where: 'custom' } },
    { type: 'comment', text: t(), at: { arg: 0 } },
    { type: 'ext:layout', data: { fold: r() < 0.5, n: Math.floor(r() * 9) }, at: 'tail' },
  ];
}

/** A doc of boxes and leaves in the conformance language, remarks on every node, a slot's node and a data form. */
function remarked(r: () => number): Node {
  const extra = () => ({
    n: { kind: 'note', remarks: everywhere(r, 's') },
    f: { kind: 'q', args: [{ kind: 'near', args: [1], remarks: everywhere(r, 'f') }, 2] },
  });
  const leaf = (id: string): Node => ({ kind: 'leaf', id, params: { label: id }, remarks: everywhere(r, id) });
  const box = (id: string, kids: string[]): Node => ({
    kind: 'box',
    id,
    params: { label: id, extra: extra() },
    custom: { c: 1 },
    children: kids.map(leaf),
    remarks: everywhere(r, id),
  });
  return {
    kind: 'doc',
    params: { title: 'T' },
    children: [box('a', ['x', 'y']), box('b', ['z']), box('c', [])],
    remarks: everywhere(r, 'doc'),
  };
}

/** `root` with the node at `at` changed by `f` (removed when it gives undefined), every other field spread. */
function update(root: Node, at: Address, f: (n: Node) => Node | undefined): Node {
  if (!at.length) return f(root)!;
  const [id, ...rest] = at;
  const children: Node[] = [];
  for (const c of root.children ?? []) {
    if (c.id !== id) children.push(c);
    else {
      const next = update(c, rest, f);
      if (next) children.push(next);
    }
  }
  return { ...root, children };
}

describe('repr/patch: remarks kept by every path that rebuilds a node (seeded)', () => {
  it('each codec keeps them: JSON, MessagePack, and the S-expression read with remarks, in both dialects', () => {
    const dataForms = new Set(['q', 'near']);
    const r = rng(7);
    for (let i = 0; i < 20; i++) {
      const t = remarked(r);
      const json = JsonCodec.decode(JsonCodec.encode(t));
      const msgpack = MsgPackCodec.decode(MsgPackCodec.encode(t));
      const strings = parseSexpr(printSexpr(t), { dataForms, remarks: true });
      const typed = parseSexpr(printSexpr(t, { atoms: 'typed' }), { dataForms, remarks: true, atoms: 'typed' });
      for (const d of [json, msgpack, strings, typed]) {
        expect(d.issues).toEqual([]);
        expect(revisionOf(normalize(PC, d.node!, { languages }))).toBe(revisionOf(t));
      }
    }
  });

  it('normalize keeps them', () => {
    const r = rng(5);
    for (let i = 0; i < 20; i++) {
      const t = remarked(r);
      expect(revisionOf(normalize(PC, t, { languages }))).toBe(revisionOf(t));
    }
  });

  for (const options of [{}, lang]) {
    const w = 'language' in options ? 'with a language' : 'without a language';
    it(`applyPatch of each op kind keeps them, as the same edit by hand, ${w}`, () => {
      const r = rng(9);
      for (let i = 0; i < 20; i++) {
        const t = remarked(r);
        const fresh = everywhere(r, 'new');
        const x = resolveAddress(t, ['a', 'x'])!;
        const cases: [Op, Node][] = [
          [
            { op: 'set', at: ['a'], key: 'label', value: 'A2' },
            update(t, ['a'], (n) => ({ ...n, params: { ...n.params, label: 'A2' } })),
          ],
          [
            { op: 'set', at: [], key: 'title', value: 'U' },
            { ...t, params: { title: 'U' } },
          ],
          [
            { op: 'unset', at: ['a', 'x'], key: 'label' },
            update(t, ['a', 'x'], (n) => {
              const { params: _, ...rest } = n;
              return rest;
            }),
          ],
          [
            { op: 'set', at: ['a'], key: 'c', value: 2, where: 'custom' },
            update(t, ['a'], (n) => ({ ...n, custom: { c: 2 } })),
          ],
          [
            { op: 'insert', parent: ['c'], place: { last: true }, node: { kind: 'leaf', id: 'w', remarks: fresh } },
            update(t, ['c'], (n) => ({ ...n, children: [{ kind: 'leaf', id: 'w', remarks: fresh }] })),
          ],
          [{ op: 'remove', at: ['a', 'y'] }, update(t, ['a', 'y'], () => undefined)],
          [
            { op: 'move', at: ['a', 'x'], parent: ['b'], place: { after: null }, rename: 'x2' },
            update(
              update(t, ['a', 'x'], () => undefined),
              ['b'],
              (n) => ({
                ...n,
                children: [{ ...x, id: 'x2' }, ...n.children!],
              }),
            ),
          ],
          [
            { op: 'move', at: ['a', 'y'], parent: ['a'], place: { after: null } },
            update(t, ['a'], (n) => ({ ...n, children: [n.children![1], n.children![0]] })),
          ],
          [
            { op: 'replace', at: ['b'], node: { kind: 'box', id: 'b', remarks: fresh } },
            update(t, ['b'], () => ({ kind: 'box', id: 'b', remarks: fresh })),
          ],
          [{ op: 'remark', at: ['b', 'z'], remarks: fresh }, update(t, ['b', 'z'], (n) => ({ ...n, remarks: fresh }))],
          [
            { op: 'remark', at: ['a'], path: ['params', 'extra', 'f', 'args', 0], remarks: fresh },
            update(t, ['a'], (n) => {
              const extra = n.params!.extra as { n: Node; f: Node };
              const f = { ...extra.f, args: [{ ...(extra.f.args![0] as Node), remarks: fresh }, 2] };
              return { ...n, params: { ...n.params, extra: { ...extra, f } } };
            }),
          ],
        ];
        for (const [op, expected] of cases) {
          const res = applyPatch(t, { ops: [op] }, options);
          expect(res.ok, `${op.op} ${i}`).toBe(true);
          if (!res.ok) continue;
          expect(res.revision, `${op.op} ${i}`).toBe(revisionOf(expected));
          const back = applyPatch(res.root, res.inverse!, { ...options, ...res.inverseNeeds });
          expect(back.ok && back.revision, `${op.op} ${i}, inverse`).toBe(revisionOf(t));
        }
      }
    });
  }

  it('diff and apply, and merge3, keep them', () => {
    const r = rng(13);
    for (let i = 0; i < 20; i++) {
      const b = remarked(r);
      const x = update(b, ['a'], (n) => ({ ...n, params: { ...n.params, label: 'X' } }));
      const y = update(
        update(b, ['b', 'z'], () => undefined),
        ['c'],
        (n) => ({ ...n, remarks: everywhere(r, 'y') }),
      );
      const p = diff(b, y);
      const res = applyPatch(b, p, { maxOps: Number.POSITIVE_INFINITY });
      expect(res.ok && res.revision).toBe(revisionOf(y));
      const m = merge3(b, x, y, lang);
      const want = update(
        update(x, ['b', 'z'], () => undefined),
        ['c'],
        () => resolveAddress(y, ['c']),
      );
      expect(m.ok && revisionOf(m.root)).toBe(revisionOf(want));
    }
  });

  it('the builder keeps a form it is given with its remarks', () => {
    const mini = createBuilder(Mini);
    const remarks = everywhere(rng(3), 'f');
    const color = { ...mini.forms.field(['id']), remarks };
    const node = mini.root({ version: '0' }, (s) =>
      s.data('data', {}, (d) => d.ranges('r', { target: '/data/p53', rows: { start: [0], end: [1] }, color })),
    );
    const built = node.children![0].children![0].params!.color as Node;
    expect(built.remarks).toEqual(remarks);
    expect(hashRemarks(node)).not.toBe('');
  });
});
