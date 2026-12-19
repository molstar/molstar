/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { state } from '../../../state.js';
import { cascadeShown } from '../tree.js';

// A cascading eye (tree §2): a parent reads hidden when it or any descendant is hidden; a press shows all when any is
// hidden, else hides all, as one change for the app.

interface N {
  readonly id: string;
  readonly kids?: readonly N[];
}

const tree: readonly N[] = [
  {
    id: 'a',
    kids: [{ id: 'a1', kids: [{ id: 'a1x' }, { id: 'a1y' }] }, { id: 'a2' }],
  },
  { id: 'b', kids: [] },
  { id: 'c' },
];
const ids = (ns: readonly N[]): string[] => ns.flatMap((n) => [n.id, ...ids(n.kids ?? [])]);

function cascade(hidden: string[] = [], roots: readonly N[] = tree) {
  const shown = state<ReadonlySet<string>>(new Set(ids(roots).filter((k) => !hidden.includes(k))));
  const c = cascadeShown(
    roots,
    shown,
    (n) => n.id,
    (n) => n.kids,
  );
  /** The app's one call: show or hide the keys a press asks for. */
  let calls = 0;
  const press = (n: N) => {
    const { keys, show } = c.press(n);
    calls++;
    const next = new Set(shown.value);
    for (const k of keys) show ? next.add(k) : next.delete(k);
    shown.set(next);
  };
  return { shown, c, press, calls: () => calls };
}

const find = (id: string, ns: readonly N[] = tree): N =>
  ns.find((n) => n.id === id) ??
  find(
    id,
    ns.flatMap((n) => n.kids ?? []),
  );

describe('cascadeShown', () => {
  it('reads a parent hidden when a deep descendant is hidden, and its ancestors with it', () => {
    const { c } = cascade(['a1y']);
    expect(c.isShown(find('a')).value).toBe(false);
    expect(c.isShown(find('a1')).value).toBe(false);
    expect(c.isShown(find('a1x')).value).toBe(true);
    expect(c.isShown(find('a2')).value).toBe(true);
    expect([...c.shown.value].sort()).toEqual(['a1x', 'a2', 'b', 'c']);
  });

  it('a press on a parent with one hidden shows all under it, in one call; again, hides all', () => {
    const { c, press, shown, calls } = cascade(['a1y']);
    expect(c.press(find('a'))).toEqual({ keys: ['a', 'a1', 'a1x', 'a1y', 'a2'], show: true });
    press(find('a'));
    expect(calls()).toBe(1);
    expect(c.isShown(find('a')).value).toBe(true);
    expect(c.press(find('a')).show).toBe(false);
    press(find('a'));
    for (const k of ['a', 'a1', 'a1x', 'a1y', 'a2']) expect(shown.value.has(k)).toBe(false);
    expect(shown.value.has('b')).toBe(true);
    expect(c.isShown(find('a1')).value).toBe(false);
  });

  it('a leaf reads and presses its own key only', () => {
    const { c, press } = cascade(['c']);
    expect(c.isShown(find('c')).value).toBe(false);
    expect(c.press(find('c'))).toEqual({ keys: ['c'], show: true });
    press(find('c'));
    expect(c.isShown(find('c')).value).toBe(true);
    expect(c.press(find('c'))).toEqual({ keys: ['c'], show: false });
  });

  it('an empty parent reads its own key, as a leaf', () => {
    const { c, press } = cascade();
    expect(c.isShown(find('b')).value).toBe(true);
    expect(c.press(find('b'))).toEqual({ keys: ['b'], show: false });
    press(find('b'));
    expect(c.isShown(find('b')).value).toBe(false);
  });

  it('a parent hidden itself reads hidden though its children are shown', () => {
    const { c } = cascade(['a1']);
    expect(c.isShown(find('a1')).value).toBe(false);
    expect(c.isShown(find('a')).value).toBe(false);
    expect(c.isShown(find('a1x')).value).toBe(true);
  });

  it('follows the rows as a state, and walks a very deep tree with no recursion', () => {
    const depth = 20000;
    let deep: N = { id: `n${depth - 1}` };
    for (let i = depth - 2; i >= 0; i--) deep = { id: `n${i}`, kids: [deep] };
    const roots = state<readonly N[]>([deep]);
    const all = new Set(Array.from({ length: depth }, (_, i) => `n${i}`));
    all.delete(`n${depth - 1}`);
    const shown = state<ReadonlySet<string>>(all);
    const c = cascadeShown(
      roots,
      shown,
      (n) => n.id,
      (n) => n.kids,
    );
    expect(c.isShown(deep).value).toBe(false);
    const p = c.press(deep);
    expect(p.keys).toHaveLength(depth);
    expect(p.show).toBe(true);
    roots.set([{ id: 'n0' }]);
    expect(c.isShown(deep).value).toBe(true);
  });

  it('asks a row for its children once a walk', () => {
    const asked = new Map<string, number>();
    const shown = state<ReadonlySet<string>>(new Set(ids(tree)));
    const c = cascadeShown(
      tree,
      shown,
      (n) => n.id,
      (n) => {
        asked.set(n.id, (asked.get(n.id) ?? 0) + 1);
        return n.kids;
      },
    );
    expect(c.shown.value.size).toBe(ids(tree).length);
    expect([...asked.values()].every((n) => n === 1)).toBe(true);
    expect(asked.size).toBe(ids(tree).length);
  });

  it('a key in two places: a parent reads hidden when its own copy has a hidden descendant', () => {
    const x1: N = { id: 'x', kids: [{ id: 'y' }] };
    const x2: N = { id: 'x', kids: [{ id: 'z' }] };
    const roots: N[] = [
      { id: 'p1', kids: [x1] },
      { id: 'p2', kids: [x2] },
    ];
    const shown = state<ReadonlySet<string>>(new Set(['p1', 'p2', 'x', 'y']));
    const c = cascadeShown(
      roots,
      shown,
      (n) => n.id,
      (n) => n.kids,
    );
    expect(c.isShown(roots[0]).value).toBe(true);
    expect(c.isShown(roots[1]).value).toBe(false);
    // the key reads shown only where every copy does
    expect(c.isShown(x1).value).toBe(false);
  });

  it('a cycle in the children ends: a row under itself is not walked again', () => {
    const a: { id: string; kids: unknown[] } = { id: 'a', kids: [] };
    const b = { id: 'b', kids: [a] };
    a.kids.push(b);
    let calls = 0;
    const childrenOf = (n: N) => {
      if (++calls > 1000) throw new Error('the walk loops');
      return n.kids;
    };
    const shown = state<ReadonlySet<string>>(new Set(['a', 'b']));
    const c = cascadeShown([a as N], shown, (n) => n.id, childrenOf);
    expect(c.isShown(a as N).value).toBe(true);
    calls = 0;
    expect(c.press(a as N)).toEqual({ keys: ['a', 'b'], show: false });
  });
});
