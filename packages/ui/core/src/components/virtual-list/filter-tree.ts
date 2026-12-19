/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** A node a filter kept (`filterTree`): its kept children, and its counts. */
export interface FilteredNode<N> {
  readonly node: N;
  /** Its children kept, in order. */
  readonly kids: readonly FilteredNode<N>[];
  /** It matches itself (else it is kept for a match under it, or above it with `keepDescendants`). */
  readonly matched: boolean;
  /** How many of its descendants are kept, and how many it has: a group reads "3 of 12". */
  readonly kept: number;
  readonly total: number;
}

export interface FilterTreeOptions {
  /** A match keeps everything under it too (default: only its matching descendants and their ancestors). */
  readonly keepDescendants?: boolean;
}

/** A node being walked: its children, the next one to visit, what its kept children are and its counts so far. */
interface Visit<N> {
  readonly node: N;
  readonly kids: readonly N[];
  readonly matched: boolean;
  /** Kept whatever matches under it: a match above it, with `keepDescendants`. */
  readonly forced: boolean;
  next: number;
  readonly out: FilteredNode<N>[];
  kept: number;
  total: number;
}

const NoKids: readonly never[] = [];

/**
 * A tree filtered (list §1): a node is kept when it matches, when something under it is kept (its ancestors kept with
 * it, so the tree keeps its places), and with `keepDescendants` when it is under a match. Every kept node says how many
 * of its descendants are kept and how many it has (`kept`, `total`). Pure; the walk is iterative (a deep tree takes no
 * stack) and a node already on its path (a cycle) is not walked again. Its result is roots for `flattenTree`
 * (`(f) => f.kids`).
 */
export function filterTree<N>(
  roots: readonly N[],
  kidsOf: (node: N) => readonly N[] | undefined,
  match: (node: N) => boolean,
  options?: FilterTreeOptions,
): FilteredNode<N>[] {
  const all = !!options?.keepDescendants;
  const out: FilteredNode<N>[] = [];
  const path = new Set<N>();
  const stack: Visit<N>[] = [];
  const enter = (node: N, forced: boolean) => {
    path.add(node);
    const matched = match(node);
    stack.push({
      node,
      kids: kidsOf(node) ?? NoKids,
      matched,
      forced,
      next: 0,
      out: [],
      kept: 0,
      total: 0,
    });
  };
  for (const root of roots) {
    if (path.has(root)) continue;
    enter(root, false);
    while (stack.length) {
      const v = stack[stack.length - 1];
      if (v.next < v.kids.length) {
        const kid = v.kids[v.next++];
        if (!path.has(kid)) enter(kid, v.forced || (all && v.matched));
        continue;
      }
      stack.pop();
      path.delete(v.node);
      const keep = v.matched || v.forced || v.out.length > 0;
      const parent = stack[stack.length - 1];
      const target = parent ? parent.out : out;
      if (parent) parent.total += 1 + v.total;
      if (!keep) continue;
      target.push({ node: v.node, kids: v.out, matched: v.matched, kept: v.kept, total: v.total });
      if (parent) parent.kept += 1 + v.kept;
    }
  }
  return out;
}
