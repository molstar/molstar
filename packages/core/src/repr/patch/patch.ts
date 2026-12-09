/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A patch and its operations (_spec/patches.md "Patches"): revisions (immutable roots, named by their hash) are the
// truth, and a patch is the form a change travels in, derived by `diff` or written by an agent, the wire or a stored
// story step. Eight operations by addresses of ids; applied all or nothing, with the inverse of what was applied.

import type {
  Changes,
  ChildPlace,
  ColumnRows,
  InsertOp,
  Language,
  MoveOp,
  Op,
  Place,
  RemarkChange,
  RemarkOp,
  RemoveOp,
  Reordered,
  ReplaceOp,
  RowSet,
  SetOp,
  SetRowsOp,
  UnsetOp,
  ValidateOptions,
  Where,
} from '../schema/index.js';
import { defineIssues, type Issue, type Node } from '../tree/index.js';

// the ops' shapes are declared in `schema` (the instance skeleton reads them) and re-exported here
export type {
  Changes,
  ChildPlace,
  ColumnRows,
  InsertOp,
  MoveOp,
  Op,
  Place,
  RemarkChange,
  RemarkOp,
  RemoveOp,
  Reordered,
  ReplaceOp,
  RowSet,
  SetOp,
  SetRowsOp,
  UnsetOp,
  Where,
};

export interface Patch {
  readonly ops: readonly Op[];
  /** The revision it was made against: refused on any other, unless the root is already `result`. */
  readonly base?: string;
  /** The revision it gives, normalized, when the writer knows it: a mismatch after applying refuses. */
  readonly result?: string;
}

/** A language's own check of a change: what the change introduced, in proportion to `changes`. */
export type PatchValidator = (before: Node, after: Node, changes: Changes) => readonly Issue[];

export interface ApplyOptions {
  /**
   * With a language, a patch is normalized, its refs follow moves, and it is validated and checked for links. Without
   * one, its address atoms still follow moves (a string is a ref only in a slot a language types).
   */
  readonly language?: Language;
  /**
   * The slots' languages, the units hook and the def resolver, as validation and normalization take them (ref
   * following, link integrity and re-validation read the resolver too).
   */
  readonly validate?: ValidateOptions;
  readonly validators?: readonly PatchValidator[];
  /** At most this many ops (default 10,000); a patch from `diff` is applied with `Infinity`. */
  readonly maxOps?: number;
  /** Refuse a patch without a `base` (default false). */
  readonly requireBase?: boolean;
  /** A ref left dangling is a warning, not a refusal (default false). */
  readonly allowDangling?: boolean;
  /** A dangling ref that comes to name a node is allowed (default false). */
  readonly allowRebind?: boolean;
}

export type PatchResult =
  | {
      readonly ok: true;
      readonly changed: boolean;
      readonly root: Node;
      readonly revision: string;
      /** Absent when nothing changed. */
      readonly inverse?: Patch;
      /** What applying the inverse needs: the allowances this patch used, turned around. */
      readonly inverseNeeds?: { readonly allowDangling?: true; readonly allowRebind?: true };
      /** The net difference, ref rewrites included as `params` (or custom keys). */
      readonly changes: Changes;
      /**
       * Said when there was no language, of address atoms only: `rewritten` when a move rewrote one, else
       * `not-rewritten`. Neither says anything of string refs: in a tree not normalized (refs written as strings in
       * typed slots) a move leaves them as they were either way, naming the old addresses; only a language finds them.
       */
      readonly refs?: 'rewritten' | 'not-rewritten';
      /** Warnings and infos. */
      readonly issues: readonly Issue[];
    }
  | { readonly ok: false; readonly issues: readonly Issue[] };

/** The default bound on a written patch's ops. */
export const MaxOps = 10_000;

export const PatchIssues = defineIssues('repr.patch', {
  'repr.patch.stale': {
    severity: 'error',
    description: 'The patch was made against another revision than the root (its `base`)',
    hint: 'Make the patch again against the current revision, or rebase it on purpose',
  },
  'repr.patch.base': {
    severity: 'error',
    description: 'The patch has no `base`, and the caller requires one',
    hint: 'Give the revision the patch was made against',
  },
  'repr.patch.result': {
    severity: 'error',
    description: 'The patch gave another revision than its `result`',
    hint: 'Leave `result` out when the writer cannot normalize',
  },
  'repr.patch.target': {
    severity: 'error',
    description: 'An op names a node the tree does not have (its `at` or `parent`, or a `child` past the count)',
  },
  'repr.patch.id': {
    severity: 'error',
    description:
      'An inserted or renamed node has no id where it needs one, a malformed one or one a sibling has, a replacement has another id, or a node with no id is renamed',
    hint: 'An id is unique among its siblings; a replacement keeps the id of what it replaces',
  },
  'repr.patch.place': {
    severity: 'error',
    description: "A place names no sibling (its `after`), or an index past the parent's children",
  },
  'repr.patch.cycle': {
    severity: 'error',
    description: 'A move puts a node under itself',
  },
  'repr.patch.key': {
    severity: 'error',
    description: 'A `set` or `unset` names a reserved key (`kind`, `__proto__`, `$…`)',
  },
  'repr.patch.unaddressable': {
    severity: 'error',
    description: 'An insert, remove or move under a parent with a child that has no id names a place or a node by id',
    hint: 'Name the place by `index` and the node by its parent and `child`',
  },
  'repr.patch.op': {
    severity: 'error',
    description: 'Not an op: an unknown op, a field missing or malformed, or a remove or move of the root',
  },
  'repr.patch.limit': {
    severity: 'error',
    description: 'More ops than the caller allows (`maxOps`)',
  },
  'repr.patch.depth': {
    severity: 'error',
    description: 'An op would make the tree, or a value in it, deeper than MaxDepth levels',
  },
  'repr.patch.dangling': {
    severity: 'error',
    description:
      'A ref names no node after the patch, and named one before it or was written by it (a warning with `allowDangling`)',
    hint: 'Give the ref another target, or allow it to dangle',
  },
  'repr.patch.rebound': {
    severity: 'error',
    description: 'A ref the patch did not change named no node before it and names one after it',
    hint: 'Give the ref another target, or allow the rebinding',
  },
  'repr.patch.rows': {
    severity: 'error',
    description:
      'A `set-rows` names no column, gives values of another element type or of another length than its rows, or rows out of the column or not sorted and unique',
    hint: 'A length change, or another element type, is a `set` of the whole column',
  },
  'repr.patch.unvalidated': {
    severity: 'info',
    description: 'A merge was not validated: no language was given',
    hint: 'Give the language to merge with',
  },
});

export type PatchCode = keyof typeof PatchIssues.codes;
