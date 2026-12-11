/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a patch changed (_spec/patches.md "Patches", `Changes`): the net difference from an old root to a new one, one
// entry a node whatever sequence of ops reached it. Declared here, beside the validation that reads it
// (`validateChanges`), and re-exported by `repr/patch`, so imports go `tree` ← `schema` ← `patch`.

import type { Address, TreePath } from '../tree/index.js';

/** Which of a node's records a key is in: its params (the default) or its custom data. */
export type Where = 'params' | 'custom';

export interface ParamChange {
  readonly at: Address;
  /**
   * The keys that changed; none when only a ref rewrite no key names changed: in the node's args, or in a node below it
   * with no address (an anonymous data form child), `at` its nearest addressed ancestor.
   */
  readonly keys: readonly string[];
  readonly where: Where;
  /**
   * The keys among `keys` changed only by ref rewriting (a move or a rename of what they name), never by an op: what a
   * holder re-keys and need not recompute. Absent when none.
   */
  readonly rewritten?: readonly string[];
  /**
   * The columns of these keys a `set-rows` wrote, each with the union of its rows: a key here changed by `set-rows`
   * alone (one set, unset or rewritten whole is in `keys` only). Absent when none.
   */
  readonly rows?: readonly ColumnRows[];
  /**
   * A ref rewrite no key names (in the node's args, or in a node below it with no address) changed too: what an entry
   * of no keys says when the node has no entry of its own. Absent when none.
   */
  readonly relinked?: true;
}

/** Rows of a column as a value: a range, or sorted unique rows. */
export type RowSet = { readonly from: number; readonly count: number } | { readonly rows: Int32Array };

/** What a `set-rows` wrote: a column by its key and its path inside the key's value, and the union of its rows. */
export interface ColumnRows {
  readonly key: string;
  /** Inside the key's value, to a column of a table or a record (`['x']`); absent, the value is the column. */
  readonly path?: readonly (string | number)[];
  readonly rows: RowSet;
}

export interface Changes {
  /** Inserted or replaced nodes, at their addresses in the new root; their subtrees are new as a whole. */
  readonly made: readonly Address[];
  /** Keys set or unset on nodes that are not made (ref rewrites included), in the new root. */
  readonly params: readonly ParamChange[];
  /** Parents whose child list changed (ids, order, or which node an id holds), in the new root; never a made node. */
  readonly children: readonly Address[];
  /** Nodes no longer in the tree, at their addresses in the old root (the top of each removed subtree). */
  readonly removed: readonly Address[];
  /** Nodes moved or renamed: `from` in the old root, `to` in the new; a reorder within a parent is not a move. */
  readonly moved: readonly { readonly from: Address; readonly to: Address }[];
  /**
   * Parents whose kept children's relative order changed (a child kept: under the same parent in both roots, renamed
   * or not), in the new root, with their kind (what a language's `ordered` reads); each is in `children` too. Absent
   * when none.
   */
  readonly reordered?: readonly Reordered[];
  /**
   * Nodes whose remark list changed (not made), in the new root: `at`, or a node inside one of its values at `path`
   * (`['params', 'q']`; for a `set` that changed only the remarks inside a value, that value's key). Absent when none:
   * nothing else in `Changes` moves for a remark-only patch.
   */
  readonly remarks?: readonly RemarkChange[];
  /**
   * Children with no id made (inserted, or moved in from another parent), at their parent's address and their index in
   * the new root; net (one inserted and removed in one patch is in neither). Absent when none.
   */
  readonly madeChildren?: readonly ChildPlace[];
  /**
   * Children with no id removed (or moved out to another parent), at their parent's address and their index in the
   * old root. Absent when none.
   */
  readonly removedChildren?: readonly ChildPlace[];
}

/** A child by place: its parent's address and its index among the parent's children. */
export interface ChildPlace {
  readonly at: Address;
  readonly index: number;
}

export interface Reordered {
  readonly at: Address;
  readonly kind: string;
}

export interface RemarkChange {
  readonly at: Address;
  readonly path?: TreePath;
}

/** No change at all. */
export const NoChanges: Changes = Object.freeze({
  made: Object.freeze([]),
  params: Object.freeze([]),
  children: Object.freeze([]),
  removed: Object.freeze([]),
  moved: Object.freeze([]),
});
