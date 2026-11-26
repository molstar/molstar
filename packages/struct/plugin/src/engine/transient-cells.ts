/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Transient cells (plugin › Engine › Transient cells): cells of the engine's data tree that are a drawing, not the
// document (the focus's surroundings, tagged by the engine's behavior that makes them). Never a scene node, never in a
// checkpoint, a session or a step; a run that only changed them changed nothing. Per engine state: each plugin its own.

import { type State, type StateTransform, StateTree } from '@molstar/core/state';

const tagsOf = new WeakMap<State, Set<string>>();
/** A tree without its transient subtrees, by the tree it came from (a checkpoint and a revision read it twice). */
const stripped = new WeakMap<StateTree, StateTree>();

/** Cells carrying one of `tags` are transient in `state`; the returned function forgets them. */
export function addTransientTags(state: State, tags: readonly string[]): () => void {
  let set = tagsOf.get(state);
  if (!set) tagsOf.set(state, (set = new Set()));
  const added = tags.filter((t) => !set!.has(t));
  for (const t of added) set.add(t);
  return () => {
    for (const t of added) set!.delete(t);
  };
}

/** Whether a cell is transient in `state` (a tag of its own). */
export function isTransient(state: State, t: Pick<StateTransform, 'tags'>): boolean {
  const set = tagsOf.get(state);
  if (!set?.size || !t.tags) return false;
  for (const tag of t.tags) if (set.has(tag)) return true;
  return false;
}

/** The transient cells' refs at the top of their subtrees (their descendants go with them). */
function transientRoots(state: State, tree: StateTree): string[] {
  const out: string[] = [];
  if (!tagsOf.get(state)?.size) return out;
  StateTree.doPreOrder(tree, tree.root, out, (t) => {
    if (!isTransient(state, t)) return;
    out.push(t.ref);
    // its subtree goes with it
    return false;
  });
  return out;
}

/** The tree as the document: its transient subtrees removed; the tree itself when it has none. */
export function withoutTransient(state: State, given: StateTree): StateTree {
  // the state keeps a transient tree it freezes on read: cached by the frozen one
  const tree = (given as StateTree & { asImmutable?(): StateTree }).asImmutable?.() ?? given;
  const had = stripped.get(tree);
  if (had) return had;
  const roots = transientRoots(state, tree);
  let out = tree;
  if (roots.length) {
    const t = tree.asTransient();
    for (const ref of roots) t.remove(ref);
    out = t.asImmutable();
  }
  stripped.set(tree, out);
  return out;
}

/** Whether two trees are one document: equal but for transient cells. */
export function sameDocument(state: State, a: StateTree, b: StateTree): boolean {
  if (a === b) return true;
  if (!tagsOf.get(state)?.size) return false;
  const x = withoutTransient(state, a);
  const y = withoutTransient(state, b).transforms;
  if (x.transforms.size !== y.size) return false;
  let same = true;
  StateTree.doPreOrder(x, x.root, undefined, (t) => {
    if (y.has(t.ref) && y.get(t.ref) === t) return;
    same = false;
    return false;
  });
  return same;
}

/** A serialized tree's transforms (a step's snapshot) without the transient ones and what is under them. */
export function withoutTransientSerialized<T extends { ref: string; parent: string; tags?: string[] }>(
  state: State,
  transforms: readonly T[],
): T[] {
  if (!tagsOf.get(state)?.size) return transforms as T[];
  const gone = new Set(transforms.filter((t) => isTransient(state, t)).map((t) => t.ref));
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
}
