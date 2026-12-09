/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patches' conformance cases of child places (_spec/patches.md "Patches", The index place and `child`), part of
// `PatchCases`: insert, remove and move by index under a parent of children with no id only, of mixed children and of
// children with ids only, each with its inverse; sequences of several index ops under one parent; a ref in a sibling
// with no id followed through a later move; a remark then an insert; the net `Changes` (`madeChildren`,
// `removedChildren`, `reordered` by lineage) and the refusals by code. Written with the suite's helpers.

import { address, type Node, type Remark, type Value } from '../tree/index.js';
import type { Changes } from './patch.js';
import type { PatchCase } from './conformance.js';
import type { CaseKit } from './conformance-atoms.js';

/** An item of a bag: no id unless given, its custom `n` telling it apart. */
const item = (n: number, id?: string, see?: Value): Node => ({
  kind: 'item',
  ...(id !== undefined ? { id } : {}),
  custom: { n, ...(see !== undefined ? { see } : {}) },
});
const bag = (id: string, ...children: Node[]): Node => ({ kind: 'bag', id, ...(children.length ? { children } : {}) });

/** `Changes` in its fields' order, the empty ones given. */
const changes = (c: Partial<Changes>): Changes => ({
  made: c.made ?? [],
  params: c.params ?? [],
  children: c.children ?? [],
  removed: c.removed ?? [],
  moved: c.moved ?? [],
  ...(c.reordered ? { reordered: c.reordered } : {}),
  ...(c.remarks ? { remarks: c.remarks } : {}),
  ...(c.madeChildren ? { madeChildren: c.madeChildren } : {}),
  ...(c.removedChildren ? { removedChildren: c.removedChildren } : {}),
});

/** The child place cases, with and without a language; each case's inverse gives its root back by revision. */
export function placeCases({ lang, leaf, box, doc, no }: CaseKit): PatchCase[] {
  const A = (...kids: Node[]) => box('a', { label: 'A' }, ...(kids.length ? kids : [leaf('x'), leaf('y')]));
  const g = (...kids: Node[]) => bag('g', ...(kids.length ? kids : [item(0), item(1), item(2)]));
  const tree = (...bags: Node[]) => doc({ title: 'T' }, A(), ...(bags.length ? bags : [g()]));
  const mixed = (...kids: Node[]) => bag('m', ...(kids.length ? kids : [item(0), item(5, 'k'), item(2)]));
  const G = ['g'];
  const reorderedG = [{ at: G, kind: 'bag' }];
  const cases: PatchCase[] = [];
  const put = (
    name: string,
    root: Node,
    ops: PatchCase['patch']['ops'],
    to: Node,
    c?: Partial<Changes>,
    options?: PatchCase['options'],
  ) =>
    cases.push({
      name,
      root,
      patch: { ops },
      ...(options ? { options } : {}),
      expect: { ok: true, root: to, ...(c ? { changes: changes(c) } : {}) },
    });

  for (const options of [undefined, lang]) {
    const w = options ? 'with a language' : 'without a language';
    // each op by index under a parent of children with no id only
    for (const index of [0, 1, 3]) {
      const kids = [item(0), item(1), item(2)];
      kids.splice(index, 0, item(9));
      put(
        `an insert at index ${index} among children with no id, ${w}`,
        tree(),
        [{ op: 'insert', parent: G, place: { index }, node: item(9) }],
        tree(g(...kids)),
        { children: [G], madeChildren: [{ at: G, index }] },
        options,
      );
    }
    put(
      `a remove of a child with no id, ${w}`,
      tree(),
      [{ op: 'remove', at: G, child: 1 }],
      tree(g(item(0), item(2))),
      { children: [G], removedChildren: [{ at: G, index: 1 }] },
      options,
    );
    put(
      `a move of a child with no id within its parent: a reorder, ${w}`,
      tree(),
      [{ op: 'move', at: G, child: 0, parent: G, place: { index: 2 } }],
      tree(g(item(1), item(2), item(0))),
      { children: [G], reordered: reorderedG },
      options,
    );
    put(
      `a move of a child with no id to another parent: removed there, made here, ${w}`,
      tree(g(), bag('h', item(7))),
      [{ op: 'move', at: G, child: 0, parent: ['h'], place: { index: 1 } }],
      tree(g(item(1), item(2)), bag('h', item(7), item(0))),
      { children: [G, ['h']], madeChildren: [{ at: ['h'], index: 1 }], removedChildren: [{ at: G, index: 0 }] },
      options,
    );
    // under a parent of mixed children: a child with an id by index is that node's op
    put(
      `a remove by index of a child with an id among children with none, ${w}`,
      tree(mixed()),
      [{ op: 'remove', at: ['m'], child: 1 }],
      tree(mixed(item(0), item(2))),
      { children: [['m']], removed: [['m', 'k']] },
      options,
    );
    put(
      `an insert by index of a node with an id among children with none, then a set on it, ${w}`,
      tree(mixed()),
      [
        { op: 'insert', parent: ['m'], place: { index: 0 }, node: item(4, 'n') },
        { op: 'set', at: ['m', 'k'], key: 'n', value: 6, where: 'custom' },
      ],
      tree(mixed(item(4, 'n'), item(0), item(6, 'k'), item(2))),
      { made: [['m', 'n']], params: [{ at: ['m', 'k'], keys: ['n'], where: 'custom' }], children: [['m']] },
      options,
    );
    put(
      `a move by index of a child with an id among children with none, ${w}`,
      tree(mixed()),
      [{ op: 'move', at: ['m'], child: 1, parent: ['m'], place: { index: 0 } }],
      tree(mixed(item(5, 'k'), item(0), item(2))),
      { children: [['m']], reordered: [{ at: ['m'], kind: 'bag' }] },
      options,
    );
    // sequences of several index ops under one parent, each read against the list the earlier ones left
    put(
      `a sequence of index ops under one parent, ${w}`,
      tree(),
      [
        { op: 'insert', parent: G, place: { index: 0 }, node: item(8) },
        { op: 'insert', parent: G, place: { index: 2 }, node: item(9) },
        { op: 'remove', at: G, child: 3 },
        { op: 'move', at: G, child: 0, parent: G, place: { index: 3 } },
        { op: 'remove', at: G, child: 0 },
      ],
      tree(g(item(9), item(2), item(8))),
      {
        children: [G],
        madeChildren: [
          { at: G, index: 0 },
          { at: G, index: 2 },
        ],
        removedChildren: [
          { at: G, index: 0 },
          { at: G, index: 1 },
        ],
      },
      options,
    );
    put(
      `an insert then a remove of one child with no id: in neither, ${w}`,
      tree(),
      [
        { op: 'insert', parent: G, place: { index: 1 }, node: item(9) },
        { op: 'set', at: [], key: 'title', value: 'U' },
        { op: 'remove', at: G, child: 1 },
      ],
      doc({ title: 'U' }, A(), g()),
      { params: [{ at: [], keys: ['title'], where: 'params' }] },
      options,
    );
    // under a parent of children with ids only, both forms are read
    put(
      `index ops under a parent of children with ids only, ${w}`,
      tree(),
      [
        { op: 'insert', parent: ['a'], place: { index: 1 }, node: leaf('w') },
        { op: 'remove', at: ['a'], child: 0 },
        { op: 'move', at: ['a', 'y'], parent: ['a'], place: { after: null } },
      ],
      doc({ title: 'T' }, A(leaf('y'), leaf('w')), g()),
      { made: [['a', 'w']], children: [['a']], removed: [['a', 'x']] },
      options,
    );
  }

  // refs: one held by a child with no id follows a later move; one naming a node moved by `child` follows it
  const see = (to: string) => doc({ title: 'T' }, A(), g(item(0), item(1, undefined, address(to))));
  put(
    'a ref in a child with no id followed through a later move in the same patch',
    see('/a/x'),
    [
      { op: 'insert', parent: G, place: { index: 0 }, node: item(9) },
      { op: 'move', at: ['a', 'x'], parent: ['a'], place: { last: true }, rename: 'x2' },
    ],
    doc(
      { title: 'T' },
      box('a', { label: 'A' }, leaf('y'), leaf('x2')),
      g(item(9), item(0), item(1, undefined, address('/a/x2'))),
    ),
    {
      params: [{ at: G, keys: [], where: 'params' }],
      children: [['a'], G],
      moved: [{ from: ['a', 'x'], to: ['a', 'x2'] }],
      reordered: [{ at: ['a'], kind: 'box' }],
      madeChildren: [{ at: G, index: 0 }],
    },
  );
  put(
    'a node with an id moved by child: refs follow it',
    doc({ title: 'T' }, A(), box('b', { link: '/a/y' })),
    [{ op: 'move', at: ['a'], child: 1, parent: ['b'], place: { index: 0 } }],
    doc({ title: 'T' }, A(leaf('x')), box('b', { link: '/b/y' }, leaf('y'))),
    {
      params: [{ at: ['b'], keys: ['link'], where: 'params', rewritten: ['link'] }],
      children: [['a'], ['b']],
      moved: [{ from: ['a', 'y'], to: ['b', 'y'] }],
    },
    lang,
  );
  // one node object at two indices: each index its own child by lineage, its ref followed through a rename
  const twin = item(5, undefined, address('/a/x'));
  for (const options of [undefined, lang])
    put(
      `one node object at two indices: remove one, remark and move the other, a rename its ref names${options ? ', with a language' : ''}`,
      doc({ title: 'T' }, A(), g(twin, item(1), twin)),
      [
        { op: 'remove', at: G, child: 0 },
        { op: 'remark', at: G, path: ['children', 1], remarks: [{ type: 'comment', text: 't', at: 'head' }] },
        { op: 'move', at: G, child: 1, parent: G, place: { index: 0 } },
        { op: 'move', at: ['a', 'x'], parent: ['a'], place: { last: true }, rename: 'x2' },
      ],
      doc(
        { title: 'T' },
        box('a', { label: 'A' }, leaf('y'), leaf('x2')),
        g({ ...item(5, undefined, address('/a/x2')), remarks: [{ type: 'comment', text: 't', at: 'head' }] }, item(1)),
      ),
      {
        params: [{ at: G, keys: [], where: 'params' }],
        children: [['a'], G],
        moved: [{ from: ['a', 'x'], to: ['a', 'x2'] }],
        reordered: [
          { at: ['a'], kind: 'box' },
          { at: G, kind: 'bag' },
        ],
        remarks: [{ at: G, path: ['children', 0] }],
        removedChildren: [{ at: G, index: 0 }],
      },
      options,
    );

  // a remark on a child with no id, then an insert before it: its path in the new root
  const note: Remark = { type: 'comment', text: 'n', at: 'head' };
  put(
    'a remark on a child with no id, then an insert before it',
    tree(),
    [
      { op: 'remark', at: G, path: ['children', 1], remarks: [note] },
      { op: 'insert', parent: G, place: { index: 0 }, node: item(9) },
    ],
    tree(g(item(9), item(0), { ...item(1), remarks: [note] }, item(2))),
    { children: [G], remarks: [{ at: G, path: ['children', 2] }], madeChildren: [{ at: G, index: 0 }] },
  );
  put(
    'a child with no id moved into a parent of children with ids, at an index between them',
    tree(),
    [{ op: 'move', at: G, child: 2, parent: ['a'], place: { index: 1 } }],
    doc({ title: 'T' }, A(leaf('x'), item(2), leaf('y')), g(item(0), item(1))),
    {
      children: [['a'], G],
      madeChildren: [{ at: ['a'], index: 1 }],
      removedChildren: [{ at: G, index: 2 }],
    },
  );

  // no empty list left behind: a parent whose last child an op takes has no children, as an unset key goes
  const lone = (...kids: Node[]) => doc({ title: 'T' }, box('a', { label: 'A' }, ...kids), bag('h'));
  for (const [name, ops, to] of [
    ['a remove of the last child by address', [{ op: 'remove', at: ['a', 'x'] }], lone()],
    ['a remove of the last child by index', [{ op: 'remove', at: ['a'], child: 0 }], lone()],
    [
      'a move of the last child to another parent',
      [{ op: 'move', at: ['a', 'x'], parent: ['h'], place: { last: true } }],
      doc({ title: 'T' }, box('a', { label: 'A' }), bag('h', leaf('x'))),
    ],
    ['a remark list emptied', [{ op: 'remark', at: ['a', 'x'], remarks: [] }], lone(leaf('x'))],
  ] as const)
    cases.push({
      name: `${name} leaves no empty list`,
      root: name.startsWith('a remark')
        ? lone({ ...leaf('x'), remarks: [{ type: 'comment', text: 'n', at: 'head' }] })
        : lone(leaf('x')),
      patch: { ops: ops as unknown as PatchCase['patch']['ops'] },
      expect: { ok: true, root: to, emptyLists: true },
    });

  put(
    'an operator node inserted by index: a data form child',
    tree(),
    [{ op: 'insert', parent: G, place: { index: 1 }, node: { kind: '+', args: [1, 2] } }],
    tree(g(item(0), { kind: '+', args: [1, 2] }, item(1), item(2))),
    { children: [G], madeChildren: [{ at: G, index: 1 }] },
  );

  // the refusals: one form per parent, the index's and the child's ranges and shapes
  const t = tree(g(), mixed());
  cases.push(
    no(
      'an index past the children',
      { ops: [{ op: 'insert', parent: G, place: { index: 4 }, node: item(9) }] },
      ['repr.patch.place'],
      undefined,
      t,
    ),
    no(
      'an index past the children, the moved node not counted',
      { ops: [{ op: 'move', at: G, child: 0, parent: G, place: { index: 3 } }] },
      ['repr.patch.place'],
      undefined,
      t,
    ),
    no('a child past the children', { ops: [{ op: 'remove', at: G, child: 3 }] }, ['repr.patch.target'], undefined, t),
    no('a child that is no index', { ops: [{ op: 'remove', at: G, child: -1 }] }, ['repr.patch.op'], undefined, t),
    no(
      'an index beside another place',
      { ops: [{ op: 'insert', parent: G, place: { index: 0, after: null } as never, node: item(9) }] },
      ['repr.patch.op'],
      undefined,
      t,
    ),
    no(
      'an index that is no integer',
      { ops: [{ op: 'insert', parent: G, place: { index: 0.5 }, node: item(9) }] },
      ['repr.patch.op'],
      undefined,
      t,
    ),
    no(
      'a remove by address under a parent with a child with no id',
      { ops: [{ op: 'remove', at: ['m', 'k'] }] },
      ['repr.patch.unaddressable'],
      undefined,
      t,
    ),
    no(
      'a move to a place after a sibling under a parent with a child with no id',
      { ops: [{ op: 'move', at: ['a', 'x'], parent: ['m'], place: { after: 'k' } }] },
      ['repr.patch.unaddressable'],
      undefined,
      t,
    ),
    no(
      'a place by id read after an earlier op put a child with no id there',
      {
        ops: [
          { op: 'insert', parent: ['a'], place: { index: 0 }, node: item(9) },
          { op: 'insert', parent: ['a'], place: { last: true }, node: leaf('q') },
        ],
      },
      ['repr.patch.unaddressable'],
      undefined,
      t,
    ),
    no(
      'a rename of a child with no id',
      { ops: [{ op: 'move', at: G, child: 0, parent: G, place: { index: 1 }, rename: 'r' }] },
      ['repr.patch.id'],
      undefined,
      t,
    ),
    no(
      'a move of a child with no id after a sibling, to a parent of children with ids only',
      { ops: [{ op: 'move', at: G, child: 0, parent: ['a'], place: { after: 'x' } }] },
      ['repr.patch.id'],
      undefined,
      t,
    ),
    no(
      'a move of a child with no id to the last place, to a parent of children with ids only',
      { ops: [{ op: 'move', at: G, child: 0, parent: ['a'], place: { last: true } }] },
      ['repr.patch.id'],
      undefined,
      t,
    ),
    no(
      'an insert by index of an id a sibling has',
      { ops: [{ op: 'insert', parent: ['m'], place: { index: 0 }, node: item(1, 'k') }] },
      ['repr.patch.id'],
      undefined,
      t,
    ),
    no(
      'an operator node with an id inserted by index',
      { ops: [{ op: 'insert', parent: G, place: { index: 0 }, node: { kind: '+', id: 'q', args: [1, 2] } }] },
      ['repr.patch.op'],
      undefined,
      t,
    ),
    no(
      'an operator node with children inserted by index',
      { ops: [{ op: 'insert', parent: G, place: { index: 0 }, node: { kind: '+', children: [item(1)] } }] },
      ['repr.patch.op'],
      undefined,
      t,
    ),
    no(
      'an operator node inserted after a sibling',
      { ops: [{ op: 'insert', parent: ['a'], place: { after: 'x' }, node: { kind: '+', args: [1, 2] } }] },
      ['repr.patch.op'],
      undefined,
      t,
    ),
    no(
      'a move by child of a node under itself',
      { ops: [{ op: 'move', at: [], child: 0, parent: ['a', 'x'], place: { index: 0 } }] },
      ['repr.patch.cycle'],
      undefined,
      t,
    ),
  );
  return cases;
}
