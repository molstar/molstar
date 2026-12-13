/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patches' conformance cases of change classes (_spec/patches.md "Patches", Change classes), part of `PatchCases`:
// each class, a reorder under a kind its language declares ordered, and the op sequences whose net change must land
// in one class: a move out and back, a reorder then a remove, a rename then a rewrite of a ref to it, a set then a
// rewrite, a parent moved and its child renamed in it, a remark beside a set.

import type { Language } from '../schema/language.js';
import type { CaseKit } from './conformance-atoms.js';
import type { PatchCase } from './conformance.js';
import type { Op } from './patch.js';

export function classCases({ lang, leaf, box, doc }: CaseKit): PatchCase[] {
  const root = () =>
    doc(
      { title: 'T' },
      box('a', { label: 'A' }, leaf('x'), leaf('y')),
      box('b', { link: '/a/x', extra: { kind: 'note' } }),
    );
  const pc = lang.language!;
  const orderedBoxes: Language = { ...pc, kinds: { ...pc.kinds, box: { ...pc.kinds.box, ordered: true } } };
  const ordered = { ...lang, language: orderedBoxes };
  const classed = (
    name: string,
    ops: Op[],
    classes: PatchCase['expect']['classes'],
    options = lang,
    changes?: PatchCase['expect']['changes'],
  ): PatchCase => ({
    name: `classes: ${name}`,
    root: root(),
    patch: { ops },
    options,
    expect: { ok: true, classes, ...(changes ? { changes } : {}) },
  });
  const toFront = { op: 'move', at: ['a', 'y'], parent: ['a'], place: { after: null } } as const;
  return [
    classed(
      'a set is a value change',
      [{ op: 'set', at: ['a'], key: 'label', value: 'A2' }],
      [{ class: 'value', at: ['a'], keys: ['label'], where: 'params' }],
    ),
    classed(
      'an insert and a remove are structural, the removed node at its old address',
      [
        { op: 'insert', parent: ['a'], place: { last: true }, node: leaf('n') },
        { op: 'remove', at: ['a', 'y'] },
      ],
      [
        { class: 'structural', at: ['a', 'n'] },
        { class: 'structural', at: ['a', 'y'], removed: true },
      ],
    ),
    classed(
      'a rename within its parent, and the ref to it rewritten: rename and relink',
      [{ op: 'move', at: ['a', 'x'], parent: ['a'], place: { after: null }, rename: 'w' }],
      [
        { class: 'relink', at: ['b'], keys: ['link'], where: 'params' },
        { class: 'rename', at: ['a', 'w'], was: ['a', 'x'] },
      ],
      lang,
      {
        made: [],
        params: [{ at: ['b'], keys: ['link'], where: 'params', rewritten: ['link'] }],
        children: [['a']],
        removed: [],
        moved: [{ from: ['a', 'x'], to: ['a', 'w'] }],
      },
    ),
    classed(
      'a ref set, then its target renamed: the key an op wrote is a value change, never a relink',
      [
        { op: 'set', at: ['b'], key: 'link', value: '/a/y' },
        { op: 'move', at: ['a', 'y'], parent: ['a'], place: { last: true }, rename: 'v' },
      ],
      [
        { class: 'value', at: ['b'], keys: ['link'], where: 'params' },
        { class: 'rename', at: ['a', 'v'], was: ['a', 'y'] },
      ],
    ),
    classed(
      'a move to another parent is a reparent',
      [{ op: 'move', at: ['a', 'y'], parent: ['b'], place: { last: true } }],
      [{ class: 'reparent', at: ['b', 'y'], was: ['a', 'y'] }],
    ),
    classed(
      'a parent moved and its child renamed in it: the parent a reparent, the child a rename',
      [
        { op: 'move', at: ['a'], parent: ['b'], place: { last: true } },
        { op: 'move', at: ['b', 'a', 'y'], parent: ['b', 'a'], place: { last: true }, rename: 'y2' },
      ],
      [
        { class: 'relink', at: ['b'], keys: ['link'], where: 'params' },
        { class: 'reparent', at: ['b', 'a'], was: ['a'] },
        { class: 'rename', at: ['b', 'a', 'y2'], was: ['a', 'y'] },
      ],
    ),
    classed('a reorder is an order change', [toFront], [{ class: 'order', at: ['a'] }]),
    classed(
      'a reorder under a kind its language declares ordered is structural',
      [toFront],
      [{ class: 'structural', at: ['a'] }],
      ordered,
    ),
    classed(
      'a move out and back to another place: an order change, no move',
      [
        { op: 'move', at: ['a', 'x'], parent: ['b'], place: { last: true } },
        { op: 'move', at: ['b', 'x'], parent: ['a'], place: { last: true } },
      ],
      [{ class: 'order', at: ['a'] }],
    ),
    classed(
      'a reorder then a remove of the node moved: the remove alone',
      [toFront, { op: 'remove', at: ['a', 'y'] }],
      [{ class: 'structural', at: ['a', 'y'], removed: true }],
    ),
    classed(
      "a remark beside a set: a value and a remark; a node's own list and a value's inside it, one remark",
      [
        { op: 'set', at: ['a'], key: 'label', value: 'A2' },
        { op: 'remark', at: ['a'], remarks: [{ type: 'comment', text: 'hi', at: 'head' }] },
        { op: 'remark', at: ['b'], remarks: [{ type: 'comment', text: 'b', at: 'head' }] },
        { op: 'remark', at: ['b'], path: ['params', 'extra'], remarks: [{ type: 'comment', text: 'n', at: 'head' }] },
      ],
      [
        { class: 'value', at: ['a'], keys: ['label'], where: 'params' },
        { class: 'remark', at: ['a'] },
        { class: 'remark', at: ['b'] },
      ],
    ),
  ];
}
