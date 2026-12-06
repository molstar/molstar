/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';

/** What a press on a row's eye asks the app (tree §2): show or hide these keys, in one call. */
export interface CascadePress {
  /** The row's key and every descendant's, the row first, in tree order. */
  readonly keys: readonly string[];
  /** Show them all (one of them was hidden), else hide them all. */
  readonly show: boolean;
}

/** A tree's eyes as a cascade (tree §2, `cascadeShown`). */
export interface CascadeShown<R> {
  /** The keys whose row reads shown: the row and every descendant shown. */
  readonly shown: ReadonlyState<ReadonlySet<string>>;
  /** Whether a row reads shown, as a state (an eye's pressed state). */
  isShown(row: R): ReadonlyState<boolean>;
  /** What a press on the row's eye asks: show all when any of the row and its descendants is hidden, else hide all. */
  press(row: R): CascadePress;
}

/**
 * A cascading eye (tree §2): a parent's eye reads "hidden" when it or any descendant is hidden, and its press shows
 * all of them when any is hidden, else hides all, as one change the app applies (`press`, one call to the app's own
 * show or hide of many). `rows` are the roots; `shown` the app's shown keys; `childrenOf` a row's children (none, or an
 * empty list: a leaf, or a parent with nothing under it, reads its own key). The walks are iterative (a deep tree takes
 * no stack), end on a cycle and take a key in two places once; what reads shown is worked out once a change of `rows`
 * or `shown`, for every row. A change of what `childrenOf` returns is not followed: the app gives new `rows` for it.
 */
export function cascadeShown<R>(
  rows: ReadonlyState<readonly R[]> | readonly R[],
  shown: ReadonlyState<ReadonlySet<string>>,
  keyOf: (row: R) => string,
  childrenOf: (row: R) => readonly R[] | undefined,
): CascadeShown<R> {
  const roots = Array.isArray(rows)
    ? derive(shown, (s) => allShown(rows as readonly R[], s, keyOf, childrenOf))
    : derive([rows as ReadonlyState<readonly R[]>, shown], (rs, s) => allShown(rs, s, keyOf, childrenOf));
  return {
    shown: roots,
    isShown: (row) => {
      const key = keyOf(row);
      return derive(roots, (s) => s.has(key));
    },
    press: (row) => {
      const keys = subtreeKeys(row, keyOf, childrenOf);
      const s = shown.value;
      let show = false;
      for (const k of keys) {
        if (!s.has(k)) {
          show = true;
          break;
        }
      }
      return { keys, show };
    },
  };
}

/**
 * The row and its descendants' keys, the row first, in tree order, each once (a key in two places, a cycle: an explicit
 * stack, no recursion, a key seen is not walked again).
 */
function subtreeKeys<R>(row: R, keyOf: (row: R) => string, childrenOf: (row: R) => readonly R[] | undefined): string[] {
  const keys: string[] = [];
  const seen = new Set<string>();
  const stack: R[] = [row];
  while (stack.length) {
    const r = stack.pop()!;
    const key = keyOf(r);
    if (seen.has(key)) continue;
    seen.add(key);
    keys.push(key);
    const kids = childrenOf(r);
    if (kids) for (let i = kids.length - 1; i >= 0; i--) stack.push(kids[i]);
  }
  return keys;
}

/** A row being walked: its children, the next one to visit, and whether it and all under it read shown so far. */
interface Visit<R> {
  readonly key: string;
  readonly kids: readonly R[];
  next: number;
  all: boolean;
}

const NoKids: readonly never[] = [];

/**
 * The keys of the rows that read shown (each and every descendant in `shown`), by one post-order walk over the roots
 * (an explicit stack; each row's children asked for once). A row decides from its own copy's children, so a key in two
 * places reads shown only where every copy does; a child already on the path (a cycle) is not walked again.
 */
function allShown<R>(
  roots: readonly R[],
  shown: ReadonlySet<string>,
  keyOf: (row: R) => string,
  childrenOf: (row: R) => readonly R[] | undefined,
): ReadonlySet<string> {
  const out = new Set<string>();
  const notAll = new Set<string>();
  const path = new Set<string>();
  const stack: Visit<R>[] = [];
  const enter = (r: R) => {
    const key = keyOf(r);
    if (path.has(key)) return;
    path.add(key);
    stack.push({ key, kids: childrenOf(r) ?? NoKids, next: 0, all: shown.has(key) });
  };
  for (const root of roots) {
    enter(root);
    while (stack.length) {
      const v = stack[stack.length - 1];
      if (v.next < v.kids.length) {
        enter(v.kids[v.next++]);
        continue;
      }
      stack.pop();
      path.delete(v.key);
      if (v.all) out.add(v.key);
      else notAll.add(v.key);
      if (!v.all && stack.length) stack[stack.length - 1].all = false;
    }
  }
  for (const key of notAll) out.delete(key);
  return out;
}
