/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Change classes of children without ids (_spec/patches.md "Patches", Change classes): one made or removed is
// `structural` at its parent with `child` its index (the new root's, the old root's with `removed`); one with an id by
// index is classed by its address as any; one moved to another parent is a removed and a made entry; a reorder by index
// is `order` (`structural` under an ordered kind). Totality kept: every entry of `Changes` lands in a class.

import { describe, expect, it } from 'vitest';
import { applyPatch, type Changes, type ClassedChange, classifyChanges, type Op } from '../../patch.js';
import { defineLanguage } from '../../schema/check.js';
import { type Address, type Node, printAddress } from '../../tree/index.js';

const item = (n: number, id?: string): Node => ({ kind: 'item', ...(id ? { id } : {}), custom: { n } });
const tree = (): Node => ({
  kind: 'doc',
  children: [
    { kind: 'bag', id: 'g', children: [item(0), item(1, 'k'), item(2)] },
    { kind: 'list', id: 'h', children: [item(3), item(4)] },
  ],
});
const Ordered = defineLanguage({
  id: 'places-classes',
  version: '1.0.0',
  root: 'doc',
  doc: 'Bags, and lists whose order is meaning.',
  kinds: {
    doc: { doc: 'The root.', parents: [] },
    bag: { doc: 'A bag.', parents: ['doc'], ids: 'required' },
    list: { doc: 'A list.', parents: ['doc'], ids: 'required', ordered: true },
    item: { doc: 'An item.', parents: ['bag', 'list'] },
  },
});

function classes(ops: Op[], language = false): { changes: Changes; classes: readonly ClassedChange[] } {
  const r = applyPatch(tree(), { ops });
  if (!r.ok) throw new Error(r.issues.map((i) => i.code).join());
  return { changes: r.changes, classes: classifyChanges(r.changes, language ? { language: Ordered } : {}) };
}

/** Every entry of `Changes` in a class: what totality asks (a parent in `children` alone for its children's sake aside). */
function total(c: Changes, out: readonly ClassedChange[]) {
  const has = (f: (x: ClassedChange) => boolean) => out.some(f);
  const same = (a: Address, b: Address) => printAddress(a) === printAddress(b);
  for (const at of c.made) expect(has((x) => x.class === 'structural' && same(x.at, at) && !x.removed)).toBe(true);
  for (const at of c.removed)
    expect(has((x) => x.removed === true && same(x.at, at) && x.child === undefined)).toBe(true);
  for (const p of c.madeChildren ?? [])
    expect(has((x) => x.class === 'structural' && same(x.at, p.at) && x.child === p.index && !x.removed)).toBe(true);
  for (const p of c.removedChildren ?? [])
    expect(has((x) => x.class === 'structural' && same(x.at, p.at) && x.child === p.index && x.removed)).toBe(true);
  for (const r of c.reordered ?? [])
    expect(has((x) => (x.class === 'order' || x.class === 'structural') && same(x.at, r.at))).toBe(true);
  for (const m of c.moved)
    expect(has((x) => (x.class === 'rename' || x.class === 'reparent') && same(x.at, m.to))).toBe(true);
}

describe('repr/patch: classes of children without ids', () => {
  it('one made is structural at its parent, child its index in the new root', () => {
    const r = classes([{ op: 'insert', parent: ['g'], place: { index: 3 }, node: item(9) }]);
    expect(r.classes).toEqual([{ class: 'structural', at: ['g'], child: 3 }]);
    total(r.changes, r.classes);
  });

  it('one removed is structural at its parent, removed, child its index in the old root', () => {
    const r = classes([
      { op: 'insert', parent: ['g'], place: { index: 0 }, node: item(9) },
      { op: 'remove', at: ['g'], child: 3 },
    ]);
    expect(r.classes).toEqual([
      { class: 'structural', at: ['g'], child: 0 },
      { class: 'structural', at: ['g'], removed: true, child: 2 },
    ]);
    total(r.changes, r.classes);
  });

  it('one with an id made or removed by index is classed by its address, as any', () => {
    const r = classes([
      { op: 'remove', at: ['g'], child: 1 },
      { op: 'insert', parent: ['g'], place: { index: 0 }, node: item(8, 'n') },
    ]);
    expect(r.classes).toEqual([
      { class: 'structural', at: ['g', 'n'] },
      { class: 'structural', at: ['g', 'k'], removed: true },
    ]);
    total(r.changes, r.classes);
  });

  it('one moved to another parent is a removed and a made entry, each with child', () => {
    const r = classes([{ op: 'move', at: ['g'], child: 2, parent: ['h'], place: { index: 1 } }]);
    expect(r.classes).toEqual([
      { class: 'structural', at: ['h'], child: 1 },
      { class: 'structural', at: ['g'], removed: true, child: 2 },
    ]);
    total(r.changes, r.classes);
  });

  it('a reorder by index is order, structural under an ordered kind', () => {
    const bag = classes([{ op: 'move', at: ['g'], child: 0, parent: ['g'], place: { index: 2 } }], true);
    expect(bag.classes).toEqual([{ class: 'order', at: ['g'] }]);
    total(bag.changes, bag.classes);
    const list = classes([{ op: 'move', at: ['h'], child: 1, parent: ['h'], place: { index: 0 } }], true);
    expect(list.classes).toEqual([{ class: 'structural', at: ['h'] }]);
    total(list.changes, list.classes);
  });
});
