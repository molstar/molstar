/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { ResolvedSection } from '@molstar/seq-core/view';

// The view's folded track groups (_spec/README.md "ViewModel", Groups): each section's folded groups by id, session
// state as a band's clade folds are (the clade folds' model, one model of folding), the groups' `collapsed` the opening
// set; one map replaced on each change, a section's set compared by identity (the history and the frame read it so).

/** Each section's folded groups (by group id), the sections the session set; absent: each group's `collapsed`. */
export type GroupFolds = ReadonlyMap<string, readonly string[]>;

export const NoGroupFolds: GroupFolds = new Map();

const NoIds: readonly string[] = [];

/** A group's id: its address's last segment. */
export const groupIdOf = (address: string): string => address.slice(address.lastIndexOf('/') + 1);

/** The groups a section opens folded (its groups' `collapsed`), by id; one array a resolved section. */
const Opening = new WeakMap<ResolvedSection, readonly string[]>();
export function openingFolds(section: ResolvedSection): readonly string[] {
  let out = Opening.get(section);
  if (out) return out;
  const ids = (section.trackGroups ?? []).filter((g) => g.collapsed).map((g) => groupIdOf(g.address));
  out = ids.length ? ids : NoIds;
  Opening.set(section, out);
  return out;
}

export class ViewGroupFolds {
  private readonly _folds = new State<GroupFolds>(NoGroupFolds);
  readonly folds: ReadonlyState<GroupFolds> = this._folds.asReadonly;

  /** A section's own set (the session's), undefined when it has none (its groups' `collapsed` show). */
  get(section: string): readonly string[] | undefined {
    return this._folds.value.get(section);
  }

  get value(): GroupFolds {
    return this._folds.value;
  }

  /** Sets a section's own set (undefined: back to its groups' `collapsed`); false when it already was. */
  set(section: string, ids: readonly string[] | undefined): boolean {
    const prev = this._folds.value.get(section);
    if (prev === ids) return false;
    const map = new Map(this._folds.value);
    if (ids) map.set(section, ids);
    else map.delete(section);
    this._folds.set(map.size ? map : NoGroupFolds);
    return true;
  }

  /** Replaces every section's set (a step of the history restored). */
  replace(map: GroupFolds): void {
    if (map === this._folds.value) return;
    this._folds.set(map.size ? map : NoGroupFolds);
  }
}

/** Two sets of folds the same: by identity a section (a toggle makes a new array). */
export function foldsEqual(a: GroupFolds | undefined, b: GroupFolds | undefined): boolean {
  const x = a ?? NoGroupFolds;
  const y = b ?? NoGroupFolds;
  if (x === y) return true;
  if (x.size !== y.size) return false;
  for (const [k, v] of x) if (y.get(k) !== v) return false;
  return true;
}

/** Each section folded to its line or opened by the reader (by address): the session's; absent, its `folded`. */
export type SectionFolds = ReadonlyMap<string, boolean>;

export const NoSectionFolds: SectionFolds = new Map();

/**
 * The sections the reader folded to their line or opened (_spec/README.md "ViewModel", Groups: a section's fold), as
 * the groups' folds: one map replaced on each change, kept by the history's steps; a patch that changes a section's
 * `folded` drops the session's (an edit of the opening state is meant to show).
 */
export class ViewSectionFolds {
  private readonly _folds = new State<SectionFolds>(NoSectionFolds);
  readonly folds: ReadonlyState<SectionFolds> = this._folds.asReadonly;
  /** Each section's `folded` when last resolved: a change is an edit of the opening state. */
  private _opening = new Map<string, boolean>();

  get value(): SectionFolds {
    return this._folds.value;
  }

  /** Whether a section is folded now: the session's, else its `folded`. */
  folded(section: ResolvedSection): boolean {
    return this._folds.value.get(section.address) ?? section.params.folded === true;
  }

  /** Sets a section's fold (undefined: back to its `folded`); false when it already was. */
  set(section: string, folded: boolean | undefined): boolean {
    if (this._folds.value.get(section) === folded) return false;
    const map = new Map(this._folds.value);
    if (folded === undefined) map.delete(section);
    else map.set(section, folded);
    this._folds.set(map.size ? map : NoSectionFolds);
    return true;
  }

  /** Replaces every section's fold (a step of the history restored). */
  replace(map: SectionFolds): void {
    if (map !== this._folds.value) this._folds.set(map.size ? map : NoSectionFolds);
  }

  /** A new resolved view: a section whose `folded` changed, or that is gone, drops the session's fold. */
  resolved(sections: readonly ResolvedSection[]): void {
    const opening = new Map<string, boolean>();
    for (const s of sections) opening.set(s.address, s.params.folded === true);
    let map: Map<string, boolean> | undefined;
    for (const k of this._folds.value.keys())
      if (!opening.has(k) || (this._opening.has(k) && this._opening.get(k) !== opening.get(k)))
        (map ??= new Map(this._folds.value)).delete(k);
    this._opening = opening;
    if (map) this._folds.set(map.size ? map : NoSectionFolds);
  }
}

/** Two sets of section folds the same, by value. */
export function sectionFoldsEqual(a: SectionFolds | undefined, b: SectionFolds | undefined): boolean {
  const x = a ?? NoSectionFolds;
  const y = b ?? NoSectionFolds;
  if (x === y) return true;
  if (x.size !== y.size) return false;
  for (const [k, v] of x) if (y.get(k) !== v) return false;
  return true;
}
