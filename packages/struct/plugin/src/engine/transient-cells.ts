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

const hooks = new WeakMap<State, TransientCells>();

/** Installs (or with `undefined`, removes) a state's filter. */
export function setTransientCells(state: State, cells: TransientCells | undefined): void {
  if (cells) hooks.set(state, cells);
  else hooks.delete(state);
}

/** A state's filter, when something draws transient cells in it. */
export function transientCells(state: State): TransientCells | undefined {
  return hooks.get(state);
}
