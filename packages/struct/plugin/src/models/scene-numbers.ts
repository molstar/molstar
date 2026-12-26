/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { State as EngineState } from '@molstar/core/state';
import { EngineObjectTypes } from './scene-kinds.js';
import type { Ref } from './scene-types.js';

// The structures' numbers (plugin › Scene › Numbers), the one place that gives them. A number is a structure's from when
// it is made to when it is gone, whatever it shows; no two have one; what is made in place of another has that one's.

/** A structure's number; `sub`: its place among the structures its file was opened as (`#2.1`). */
export interface StructureNumber {
  readonly number: number;
  readonly sub?: number;
}

/** The numbers as they are kept, by structure (`2`, `'2.1'`), a gone one's too; and the next. */
export interface SceneNumbers {
  readonly of: Readonly<Record<Ref, number | string>>;
  readonly next?: number;
}

const textOf = ({ number, sub }: StructureNumber) => (sub === undefined ? number : `${number}.${sub}`);

/** Whether a text of one may name the other: `2` is every `2.1`. */
const isSame = (a: StructureNumber, b: StructureNumber) =>
  a.number === b.number && (a.sub === undefined || b.sub === undefined || a.sub === b.sub);

function read(value: unknown): StructureNumber | undefined {
  const m = /^([1-9]\d{0,8})(?:\.([1-9]\d{0,8}))?$/.exec(`${value}`);
  return m ? { number: +m[1], ...(m[2] ? { sub: +m[2] } : {}) } : undefined;
}

export class StructureNumbers {
  #of = new Map<Ref, StructureNumber>();
  #next = 1;
  /** What each structure was read from (`readFrom`), a gone one's too. */
  readonly #from = new Map<Ref, Ref>();
  /** Those that were there when it was last looked. */
  #open: readonly Ref[] = [];
  /** The one that is being made again now. */
  #again: { readonly number: number; readonly from: Ref } | undefined;

  /** Those of the saved view that is being shown now, as they were when it was saved. */
  #saved: SceneNumbers['of'] | undefined;

  constructor(private readonly state: () => EngineState) {}

  /** What comes until the function it gives is called is a saved view's, and has the number it had there. */
  bringBack(saved: SceneNumbers['of']): () => void {
    this.#saved = saved;
    return () => {
      if (this.#saved === saved) this.#saved = undefined;
    };
  }

  get(ref: Ref): StructureNumber | undefined {
    return this.#of.get(ref);
  }

  /** What is made of the same file until the function it gives is called is in place of `ref`. */
  makeAgain(ref: Ref): () => void {
    const number = this.#of.get(ref)?.number;
    const again = number === undefined ? undefined : { number, from: readFrom(this.state(), ref) };
    this.#again = again;
    return () => {
      if (this.#again === again) this.#again = undefined;
    };
  }

  /** Numbers those of `structures` (in the tree's order) that have none. */
  follow(structures: readonly Ref[]): void {
    const state = this.state();
    const open = structures.filter((ref) => state.cells.has(ref));
    // all closed: from 1 again (not while a structure is made again of what stays)
    if (!open.length && ![...this.#of.keys()].some((ref) => state.cells.has(this.#from.get(ref) ?? ref))) {
      this.#of.clear();
      this.#from.clear();
      this.#next = 1;
    }
    const isNew = open.some((ref) => !this.#of.has(ref));
    if (isNew) this.#back(open);
    const made = new Map<Ref, Ref[]>();
    for (const ref of open) {
      const from = readFrom(state, ref);
      this.#from.set(ref, from);
      if (!this.#of.has(ref)) made.set(from, [...(made.get(from) ?? []), ref]);
    }
    const gone = this.#open.filter((ref) => !state.cells.has(ref));
    for (const [from, refs] of made) this.#number(from, refs, gone, open);
    this.#open = open;
  }

  /** Those a saved view brings back: as they were there, where no other that is open has it. */
  #back(open: readonly Ref[]) {
    const saved = this.#saved;
    if (!saved) return;
    for (const ref of open) {
      const n = !this.#of.has(ref) && Object.hasOwn(saved, ref) ? read(saved[ref]) : undefined;
      if (!n) continue;
      const others = [...this.#of].filter(([, o]) => isSame(n, o));
      if (others.some(([o]) => open.includes(o))) continue;
      for (const [gone] of others) this.#of.delete(gone);
      this.#of.set(ref, n);
      this.#next = Math.max(this.#next, n.number + 1);
    }
  }

  /** The numbers of what was made of one file at once. */
  #number(from: Ref, refs: readonly Ref[], gone: readonly Ref[], open: readonly Ref[]) {
    // one that went as another came: that one's place
    const left = gone.filter((ref) => this.#from.get(ref) === from).flatMap((ref) => this.#of.get(ref) ?? []);
    const isUsed = (n: number) => open.some((ref) => this.#of.get(ref)?.number === n);
    if (!this.#again && refs.length === left.length && left.some((l) => isUsed(l.number))) {
      this.#take(refs, left, gone);
      return;
    }
    // (a session of before kept a file's number by what was read, not by the structure)
    const kept = from === refs[0] ? undefined : this.#of.get(from);
    if (kept) this.#of.delete(from);
    const instead = this.#again;
    const again = instead?.from === from ? [instead.number] : left.map((l) => l.number);
    const free = [...new Set([...(kept ? [kept.number] : []), ...again])].filter((n) => !isUsed(n));
    // given again, they are no more those of what is gone (an undo restores all of them with it)
    const { cells } = this.state();
    for (const [ref, { number }] of [...this.#of]) if (free.includes(number) && !cells.has(ref)) this.#of.delete(ref);
    for (const set of modelSets(this.state(), refs)) {
      const number = free.shift() ?? this.#next++;
      set.forEach((ref, i) => this.#of.set(ref, set.length > 1 ? { number, sub: i + 1 } : { number }));
    }
  }

  #take(refs: readonly Ref[], places: readonly StructureNumber[], gone: readonly Ref[]) {
    refs.forEach((ref, i) => this.#of.set(ref, places[i]));
    for (const ref of gone) this.#of.delete(ref);
  }

  save(): SceneNumbers {
    return { of: Object.fromEntries([...this.#of].map(([ref, n]) => [ref, textOf(n)])), next: this.#next };
  }

  /** What was saved, of a file maybe: a number that two have there is the first one's. */
  restore({ of, next }: SceneNumbers): void {
    this.#of = new Map();
    const has = new Set<string>();
    for (const [ref, value] of Object.entries(of)) {
      const n = read(value);
      // (`2` beside `2.1` would be both)
      const all = n && (n.sub === undefined ? `${n.number}.` : `${n.number}`);
      if (!n || has.has(`${textOf(n)}`) || has.has(all!)) continue;
      has.add(`${textOf(n)}`);
      if (n.sub !== undefined) has.add(`${n.number}.`);
      this.#of.set(ref, n);
    }
    const last = Math.max(0, ...[...this.#of.values()].map((n) => n.number));
    this.#next = Math.max(next ?? 0, last + 1);
    this.#open = [];
  }

  /** Those of what is open, as a saved view keeps them. */
  of(structures: readonly Ref[]): SceneNumbers['of'] {
    return Object.fromEntries(
      structures.flatMap((ref) => (this.#of.has(ref) ? [[ref, textOf(this.#of.get(ref)!)]] : [])),
    );
  }

  /** Those of what is open, to be saved; none where an open gives them the same anyway: 1, 2, 3, each its own file. */
  ofOpen(structures: readonly Ref[]): SceneNumbers['of'] {
    const all = structures.flatMap((ref) => {
      const n = this.#of.get(ref);
      return n ? [[ref, textOf(n)] as const] : [];
    });
    const state = this.state();
    const isPlain =
      all.every(([, n], i) => n === i + 1) && new Set(all.map(([ref]) => readFrom(state, ref))).size === all.length;
    return isPlain ? {} : Object.fromEntries(all);
  }
}

/**
 * Structures of one file in sets that have one number: the first is those of different models, `#2.1`, `#2.2`; a further
 * one of a model is a copy, alone.
 */
function modelSets(state: EngineState, refs: readonly Ref[]): Ref[][] {
  const first: Ref[] = [];
  const copies: Ref[][] = [];
  const models = new Set<number>();
  for (const ref of refs) {
    const model = modelIndexOf(state, ref);
    // (one of all the models is of each)
    if (first.length && (model === undefined || !models.size || models.has(model))) copies.push([ref]);
    else first.push(ref);
    if (model !== undefined && first.at(-1) === ref) models.add(model);
  }
  return [first, ...copies];
}

/** Which model of its file a structure is of; none: all of them, or it does not say. */
function modelIndexOf(state: EngineState, structure: Ref): number | undefined {
  for (const t of above(state, structure)) {
    const index = (t.params as { modelIndex?: unknown } | undefined)?.modelIndex;
    if (typeof index === 'number') return index;
    if (isTrajectory(state, t.ref)) return undefined;
  }
  return undefined;
}

/** What a structure was read from: its trajectory, which stays when the structure is made again. */
export function readFrom(state: EngineState, structure: Ref): Ref {
  for (const t of above(state, structure)) if (isTrajectory(state, t.ref)) return t.ref;
  return structure;
}

const isTrajectory = (state: EngineState, ref: Ref) =>
  state.cells.get(ref)?.obj?.type.name === EngineObjectTypes.trajectory;

function* above(state: EngineState, ref: Ref) {
  for (let t = state.cells.get(ref)?.transform; t && t.parent !== t.ref; t = state.cells.get(t.parent)?.transform)
    yield t;
}
