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
 * no stack) and the shown rows are read once a change of `rows` or `shown`, for every row.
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

/** The row and its descendants' keys, the row first, in tree order (an explicit stack: no recursion). */
function subtreeKeys<R>(row: R, keyOf: (row: R) => string, childrenOf: (row: R) => readonly R[] | undefined): string[] {
  const keys: string[] = [];
  const stack: R[] = [row];
  while (stack.length) {
    const r = stack.pop()!;
    keys.push(keyOf(r));
    const kids = childrenOf(r);
    if (kids) for (let i = kids.length - 1; i >= 0; i--) stack.push(kids[i]);
  }
  return keys;
}

/**
 * The keys of the rows that read shown (each and every descendant in `shown`), by one post-order walk over the roots
 * (an explicit stack: a row is decided after its children).
 */
function allShown<R>(
  roots: readonly R[],
  shown: ReadonlySet<string>,
  keyOf: (row: R) => string,
  childrenOf: (row: R) => readonly R[] | undefined,
): ReadonlySet<string> {
  const out = new Set<string>();
  // A row is pushed once to visit its children, then decided once they are (`done`).
  const stack: R[] = [];
  const done: boolean[] = [];
  for (let i = roots.length - 1; i >= 0; i--) {
    stack.push(roots[i]);
    done.push(false);
  }
  while (stack.length) {
    const r = stack[stack.length - 1];
    const kids = childrenOf(r);
    if (!done[done.length - 1]) {
      done[done.length - 1] = true;
      if (kids) for (let i = kids.length - 1; i >= 0; i--) stack.push(kids[i]), done.push(false);
      continue;
    }
    stack.pop();
    done.pop();
    const key = keyOf(r);
    if (!shown.has(key)) continue;
    let all = true;
    if (kids) {
      for (const k of kids) {
        if (!out.has(keyOf(k))) {
          all = false;
          break;
        }
      }
    }
    if (all) out.add(key);
  }
  return out;
}
