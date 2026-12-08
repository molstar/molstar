/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/core/repr/patch: revisions, patches, diff and merge (_spec/patches.md "Patches", merge.md "Merge").
// Revisions (immutable roots, named by their hash) are the truth; a patch is derived (`diff`) or written, and applying
// one gives a new revision with its inverse and the net `Changes`; `merge3` merges two revisions from their base. The
// entry of `repr/patch/` (as `data/int.ts` is of `data/int/`), reached through the package's wildcard export; its
// conformance suite is `@molstar/core/repr/patch/conformance`.

export { applyPatch } from './patch/apply.js';
export {
  type ChangeClass,
  type ClassedChange,
  type ClassifyOptions,
  classifyChanges,
} from './patch/classes.js';
export { diff } from './patch/diff.js';
export { type Conflict, type ConflictKind, type MergeOptions, type MergeResult, merge3 } from './patch/merge.js';
export {
  AnyPatchLanguage,
  type ExposedLookup,
  overrideFromNode,
  type PatchLanguageOptions,
  patchFromNode,
  patchLanguage,
  patchToNode,
} from './patch/language.js';
export { applyOverride, type OverrideOptions } from './patch/override.js';
export {
  type ApplyOptions,
  type Changes,
  type ColumnRows,
  type InsertOp,
  type MoveOp,
  type Op,
  type Patch,
  PatchIssues,
  type PatchResult,
  type PatchValidator,
  type Place,
  type RemarkChange,
  type RemarkOp,
  type Reordered,
  type RemoveOp,
  type ReplaceOp,
  type RowSet,
  type SetOp,
  type SetRowsOp,
  type UnsetOp,
  type Where,
} from './patch/patch.js';
