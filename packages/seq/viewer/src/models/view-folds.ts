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

const NoFolds: ReadonlyMap<string, never> = new Map<string, never>();

/**
 * Session folds by key (a section's address): one map replaced on each change, a value compared by identity (the history
 * and the frame read it so); absent, the spec's opening state.
 */
class Folds<T> {
  private readonly _folds = new State<ReadonlyMap<string, T>>(NoFolds);
  readonly folds: ReadonlyState<ReadonlyMap<string, T>> = this._folds.asReadonly;

  /** A key's own value (the session's), undefined when it has none (the spec's opening state shows). */
  get(key: string): T | undefined {
    return this._folds.value.get(key);
  }

  get value(): ReadonlyMap<string, T> {
    return this._folds.value;
  }

  /** Sets a key's value (undefined: back to the opening state); false when it already was. */
  set(key: string, value: T | undefined): boolean {
    const prev = this._folds.value.get(key);
    if (prev === value) return false;
    const map = new Map(this._folds.value);
    if (value !== undefined) map.set(key, value);
    else map.delete(key);
    this._folds.set(map.size ? map : NoFolds);
    return true;
  }

  /** Replaces every key's value (a step of the history restored). */
  replace(map: ReadonlyMap<string, T>): void {
    if (map === this._folds.value) return;
    this._folds.set(map.size ? map : NoFolds);
  }
}

/** Each section's folded track groups (by id), the session's sets. */
export class ViewGroupFolds extends Folds<readonly string[]> {}

/** Each section folded to its line or opened by the reader (by address): the session's; absent, its `folded`. */
export type SectionFolds = ReadonlyMap<string, boolean>;

/**
 * The sections the reader folded to their line or opened (_spec/README.md "ViewModel", Groups: a section's fold), as
 * the groups' folds; a new resolved view whose section's `folded` changed drops the session's (an edit of the opening
 * state is meant to show).
 */
export class ViewSectionFolds extends Folds<boolean> {
  /** Each section's `folded` when last resolved: a change is an edit of the opening state. */
  private _opening = new Map<string, boolean>();

  /** Whether a section is folded now: the session's, else its `folded`. */
  folded(section: ResolvedSection): boolean {
    return this.get(section.address) ?? section.params.folded === true;
  }

  /** A new resolved view: a section whose `folded` changed, or that is gone, drops the session's fold. */
  resolved(sections: readonly ResolvedSection[]): void {
    const was = this._opening;
    this._opening = new Map(sections.map((s) => [s.address, s.params.folded === true]));
    for (const k of [...this.value.keys()])
      if (!this._opening.has(k) || (was.has(k) && was.get(k) !== this._opening.get(k))) this.set(k, undefined);
  }
}

/** Two sets of folds the same: by identity a key (a toggle makes a new array). */
export function foldsEqual<T>(a: ReadonlyMap<string, T> | undefined, b: ReadonlyMap<string, T> | undefined): boolean {
  const x = a ?? NoFolds;
  const y = b ?? NoFolds;
  if (x === y) return true;
  if (x.size !== y.size) return false;
  for (const [k, v] of x) if (y.get(k) !== v) return false;
  return true;
}
