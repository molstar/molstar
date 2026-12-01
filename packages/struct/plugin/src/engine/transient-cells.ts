/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Transient cells (plugin › Engine › Transient cells), the hook only: a state's filter, installed by the chunk that
// draws them (`transient-filter.ts`). A composition that never draws one carries this file alone.

import type { State, StateTransform, StateTree } from '@molstar/core/state';

/** What the document's readers ask of a state's transient cells. */
export interface TransientCells {
  isTransient(t: Pick<StateTransform, 'tags'>): boolean;
  /** The tree as the document: its transient subtrees removed; the tree itself when it has none. */
  withoutTransient(tree: StateTree): StateTree;
  /** Two trees one document: equal but for transient cells (children's order too). */
  sameDocument(a: StateTree, b: StateTree): boolean;
  /** A serialized tree's transforms without the transient ones and what is under them. */
  withoutTransientSerialized<T extends { ref: string; parent: string; tags?: string[] }>(transforms: readonly T[]): T[];
  /** A serialized tree about to replace `live`: its transient cells dropped, `live`'s kept (a step applied). */
  keepLive<T extends { ref: string; parent: string; tags?: string[] }>(transforms: readonly T[], live: StateTree): T[];
  /** The tree was replaced (a restore, a step): what draws them draws again. */
  restored?(): void;
}

/** A state's filters by owner (the focus's surroundings, a played animation's cells): the readers see them as one. */
const hooks = new WeakMap<State, Map<string, TransientCells>>();
const composed = new WeakMap<State, { readonly of: readonly TransientCells[]; readonly cells: TransientCells }>();

/** Installs (or with `undefined`, removes) a state's filter of `owner`; each owner's cells are the drawing's. */
export function setTransientCells(state: State, cells: TransientCells | undefined, owner = 'focus'): void {
  let owners = hooks.get(state);
  if (cells) {
    if (!owners) hooks.set(state, (owners = new Map()));
    owners.set(owner, cells);
  } else {
    owners?.delete(owner);
    if (owners && !owners.size) hooks.delete(state);
  }
}

/** The filters as one: transient is what any says; a tree is stripped by each in turn. */
function compose(all: readonly TransientCells[]): TransientCells {
  const withoutTransient = (tree: StateTree) => all.reduce((t, f) => f.withoutTransient(t), tree);
  return {
    isTransient: (t) => all.some((f) => f.isTransient(t)),
    withoutTransient,
    // each stripped of every owner's cells, then the same document
    sameDocument: (a, b) => a === b || all[0].sameDocument(withoutTransient(a), withoutTransient(b)),
    withoutTransientSerialized: (transforms) => all.reduce((t, f) => f.withoutTransientSerialized(t), [...transforms]),
    keepLive: (transforms, live) => all.reduce((t, f) => f.keepLive(t, live), [...transforms]),
    restored: () => {
      for (const f of all) f.restored?.();
    },
  };
}

/** A state's filter, when something draws transient cells in it. */
export function transientCells(state: State): TransientCells | undefined {
  const owners = hooks.get(state);
  if (!owners?.size) return undefined;
  const all = [...owners.values()];
  if (all.length === 1) return all[0];
  const had = composed.get(state);
  if (had && had.of.length === all.length && had.of.every((f, i) => f === all[i])) return had.cells;
  const cells = compose(all);
  composed.set(state, { of: all, cells });
  return cells;
}
