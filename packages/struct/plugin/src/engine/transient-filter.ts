/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Transient cells' filter (plugin › Engine › Transient cells): cells carrying given tags, read by the document's
// readers through the hook (`transient-cells.ts`). In the chunk that draws them, never in a composition that does not.

import { StateTree } from '@molstar/core/state';
import type { TransientCells } from './transient-cells.js';

/** A filter of cells carrying one of `tags`. */
export function transientFilter(tags: readonly string[], restored?: () => void): TransientCells {
  const set = new Set(tags);
  /** A tree without its transient subtrees, by the frozen tree it came from (read twice per checkpoint). */
  const stripped = new WeakMap<StateTree, StateTree>();
  const isTransient = (t: { tags?: readonly string[] }) => !!t.tags?.some((tag) => set.has(tag));
  const withoutTransient = (given: StateTree): StateTree => {
    // the state keeps a transient tree it freezes on read
    const tree = (given as StateTree & { asImmutable?(): StateTree }).asImmutable?.() ?? given;
    const had = stripped.get(tree);
    if (had) return had;
    const roots: string[] = [];
    StateTree.doPreOrder(tree, tree.root, roots, (t) => {
      if (!isTransient(t)) return;
      roots.push(t.ref);
      // its subtree goes with it
      return false;
    });
    let out = tree;
    if (roots.length) {
      const t = tree.asTransient();
      for (const ref of roots) t.remove(ref);
      out = t.asImmutable();
    }
    stripped.set(tree, out);
    return out;
  };
  const withoutTransientSerialized = <T extends { ref: string; parent: string; tags?: string[] }>(
    transforms: readonly T[],
  ): T[] => {
    const gone = new Set(transforms.filter((t) => isTransient(t)).map((t) => t.ref));
    // what is under them, in any order
    for (let grew = gone.size > 0; grew; ) {
      grew = false;
      for (const t of transforms) {
        if (!gone.has(t.ref) && gone.has(t.parent)) {
          gone.add(t.ref);
          grew = true;
        }
      }
    }
    return gone.size ? transforms.filter((t) => !gone.has(t.ref)) : (transforms as T[]);
  };
  return {
    isTransient,
    restored,
    withoutTransient,
    sameDocument(a, b) {
      if (a === b) return true;
      const x = withoutTransient(a);
      const y = withoutTransient(b);
      if (x.transforms.size !== y.transforms.size) return false;
      let same = true;
      StateTree.doPreOrder(x, x.root, undefined, (t) => {
        if (!same) return false;
        if (!y.transforms.has(t.ref) || y.transforms.get(t.ref) !== t) same = false;
        // the children in the same order (a move is a change)
        else if (!sameOrder(x.children.get(t.ref), y.children.get(t.ref))) same = false;
        return same ? undefined : false;
      });
      return same;
    },
    withoutTransientSerialized,
    keepLive(transforms, live) {
      const all = StateTree.toJSON(live).transforms as unknown as (typeof transforms)[number][];
      const kept = all.filter((t) => isTransient(t));
      const own = new Set(kept.map((t) => t.ref));
      return [...withoutTransientSerialized(transforms).filter((t) => !own.has(t.ref)), ...kept];
    },
  };
}

function sameOrder(a: StateTree.ChildSet, b: StateTree.ChildSet) {
  if (a.size !== b.size) return false;
  const x = a.values();
  const y = b.values();
  for (let i = x.next(), j = y.next(); !i.done; i = x.next(), j = y.next()) if (i.value !== j.value) return false;
  return true;
}
