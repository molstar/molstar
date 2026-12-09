/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patches' conformance cases of remarks (_spec/patches.md "Patches", The conformance suite), part of `PatchCases`:
// the `remark` op on a node and on a node inside its values, its no-op, its refusals and `Changes.remarks`; every other
// op keeping a node's remarks with their anchors; a `set` writing the remarks inside its value. Written with the
// suite's helpers.

import { type Address, address, type Node, type Remark } from '../tree/index.js';
import type { PatchCase } from './conformance.js';
import type { CaseKit } from './conformance-atoms.js';

const comment = (text: string, at: Remark['at'] = 'head'): Remark => ({ type: 'comment', text, at });

/** The remark cases, with and without a language; each case's inverse gives its root back by revision. */
export function remarkCases({ lang, leaf, box, doc, no }: CaseKit): PatchCase[] {
  const all: Remark[] = [
    comment('above'),
    comment('before the label', { key: 'label' }),
    { type: 'editor', data: { fold: true, see: address('/a') }, at: 'tail' },
  ];
  const r = (n: Node, remarks: Remark[] | undefined): Node => (remarks ? { ...n, remarks } : n);
  const form = (remarks?: Remark[]): Node => ({ kind: 'q', args: [r({ kind: 'near', args: [1] }, remarks), 2] });
  /** A tree with remarks at the root, on box a, on its leaf x, in a's `extra` (a node) and in a data form there. */
  const tree = (o: { root?: Remark[]; a?: Remark[]; x?: Remark[]; slot?: Remark[]; arg?: Remark[] } = {}) =>
    r(
      doc(
        { title: 'T' },
        r(box('a', { label: 'A', extra: { n: r({ kind: 'note' }, o.slot), f: form(o.arg) } }, r(leaf('x'), o.x)), o.a),
        box('b', undefined),
      ),
      o.root,
    );
  const none = { made: [], params: [], children: [], removed: [], moved: [] };
  const cases: PatchCase[] = [];
  for (const options of [undefined, lang]) {
    const w = options ? 'with a language' : 'without a language';
    const o = options ? { options } : {};
    // a remark-only patch: its changes, and the one class of each node in them, `remark`
    const remarked = (
      name: string,
      ops: PatchCase['patch']['ops'],
      from: Node,
      to: Node,
      changes?: object,
      remarkedAt?: Address,
    ) =>
      cases.push({
        name: `${name}, ${w}`,
        root: from,
        patch: { ops },
        ...o,
        expect: {
          ok: true,
          root: to,
          ...(changes ? { changes: { ...none, ...changes } } : {}),
          ...(remarkedAt ? { classes: [{ class: 'remark', at: remarkedAt }] } : {}),
        },
      });
    remarked(
      "remark sets the root's remarks",
      [{ op: 'remark', at: [], remarks: all }],
      tree(),
      tree({ root: all }),
      {
        remarks: [{ at: [] }],
      },
      [],
    );
    remarked(
      "remark sets a node's remarks whole",
      [{ op: 'remark', at: ['a', 'x'], remarks: all }],
      tree({ x: [comment('old')] }),
      tree({ x: all }),
      {
        remarks: [{ at: ['a', 'x'] }],
      },
      ['a', 'x'],
    );
    remarked(
      'remark with an empty list takes them all',
      [{ op: 'remark', at: ['a'], remarks: [] }],
      tree({ a: all }),
      tree(),
      {
        remarks: [{ at: ['a'] }],
      },
      ['a'],
    );
    remarked(
      "remark with a path sets a slot node's remarks",
      [{ op: 'remark', at: ['a'], path: ['params', 'extra', 'n'], remarks: all }],
      tree(),
      tree({ slot: all }),
      { remarks: [{ at: ['a'], path: ['params', 'extra', 'n'] }] },
      ['a'],
    );
    remarked(
      "remark with a path sets a data form's remarks in args",
      [{ op: 'remark', at: ['a'], path: ['params', 'extra', 'f', 'args', 0], remarks: all }],
      tree(),
      tree({ arg: all }),
      { remarks: [{ at: ['a'], path: ['params', 'extra', 'f', 'args', 0] }] },
      ['a'],
    );
    remarked(
      'remark of an equal list is a no-op',
      [{ op: 'remark', at: ['a'], remarks: [...all] }],
      tree({ a: all }),
      tree({ a: all }),
    );
    remarked(
      "a set keeps the node's remarks, and an unset",
      [
        { op: 'set', at: ['a'], key: 'label', value: 'A2' },
        { op: 'unset', at: ['a'], key: 'label' },
        { op: 'set', at: ['a'], key: 'label', value: 'A3' },
      ],
      tree({ root: all, a: all }),
      (() => {
        const t = tree({ root: all, a: all });
        return {
          ...t,
          children: [{ ...t.children![0], params: { ...t.children![0].params, label: 'A3' } }, t.children![1]],
        };
      })(),
    );
    remarked(
      'a move and a rename keep the remarks, anchors as written',
      [{ op: 'move', at: ['a', 'x'], parent: ['b'], place: { last: true }, rename: 'y' }],
      tree({ x: all }),
      (() => {
        const t = tree();
        const a = { ...t.children![0] };
        delete (a as { children?: Node[] }).children;
        return { ...t, children: [a, box('b', undefined, { ...leaf('y'), remarks: all })] };
      })(),
    );
    remarked(
      'a set writes the remarks inside the value it sets',
      [{ op: 'set', at: ['a'], key: 'extra', value: { n: { kind: 'note', remarks: all }, f: form() } }],
      tree(),
      tree({ slot: all }),
      { remarks: [{ at: ['a'], path: ['params', 'extra'] }] },
      ['a'],
    );
    remarked(
      "a replace writes the new node's remarks",
      [{ op: 'replace', at: ['b'], node: { ...box('b', undefined), remarks: all } }],
      tree(),
      (() => {
        const t = tree();
        return { ...t, children: [t.children![0], { ...box('b', undefined), remarks: all }] };
      })(),
    );
    remarked(
      'remarks stay through a remove and an insert of another node',
      [
        { op: 'remove', at: ['b'] },
        { op: 'insert', parent: [], place: { last: true }, node: { ...box('c', undefined), remarks: all } },
      ],
      tree({ root: all, a: all }),
      (() => {
        const t = tree({ root: all, a: all });
        return { ...t, children: [t.children![0], { ...box('c', undefined), remarks: all }] };
      })(),
    );
    cases.push(
      no(
        `remark at no node is refused, ${w}`,
        { ops: [{ op: 'remark', at: ['z'], remarks: all }] },
        ['repr.patch.target'],
        options,
        tree(),
      ),
      no(
        `remark of a malformed list is refused, ${w}`,
        { ops: [{ op: 'remark', at: ['a'], remarks: [{ type: 'Bad', at: 'head' }] }] },
        ['repr.patch.op'],
        options,
        tree(),
      ),
      no(
        `remark with a path to no node is refused, ${w}`,
        { ops: [{ op: 'remark', at: ['a'], path: ['params', 'label'], remarks: all }] },
        ['repr.patch.target'],
        options,
        tree(),
      ),
      no(
        `remark with a malformed path is refused, ${w}`,
        { ops: [{ op: 'remark', at: ['a'], path: ['children', 0], remarks: all }] },
        ['repr.patch.op'],
        options,
        tree(),
      ),
    );
  }
  return cases;
}
