/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Whether a structure is still the same one (plugin › Selection, Structures change): a ref can come to hold another
// entry.

import { murmurHash3_128 } from '@molstar/core/data/util';
import { IndexPairBonds } from '@molstar/model/formats/structure/property/bonds/index-pair';
import { align } from '@molstar/model/model/sequence/alignment/alignment';
import { Model } from '@molstar/model/model/structure/model/model';
import type { StructureSequence } from '@molstar/model/model/structure/model/properties/sequence';
import type { Structure } from '@molstar/model/model/structure/structure/structure';

const Hashes = new WeakMap<StructureSequence, string>();

/** A structure's identity: its entry and its sequences, never its ref or its chains' names. */
export function identityOf(structure: Pick<Structure, 'models'>): string {
  const model = structure.models[0];
  if (!model) return '';
  let hash = Hashes.get(model.sequence);
  if (hash === undefined) {
    const letters = model.sequence.sequences.map(({ sequence: { kind, length, code, seqId } }) => {
      let s = `${kind}`;
      for (let i = 0; i < length; i++) s += ` ${seqId.value(i)}${code.value(i)}`;
      return s;
    });
    Hashes.set(model.sequence, (hash = murmurHash3_128(letters.join('\n'), 42)));
  }
  return `${model.entryId.toLowerCase()} ${hash}`;
}

type Models = Pick<Structure, 'models'>;

/**
 * What an entry is told by: its id, and its polymers' letters (`kind:letters`), or with none the atoms of its first
 * model and their bonds (a hash, hydrogens left out). Small plain JSON: a measurement saves it.
 */
export interface EntryFacts {
  readonly id: string;
  readonly seqs: readonly string[];
  readonly atoms?: string;
}

/** At most this many letters of a sequence, and this many sequences, the longest first. */
const [MaxLetters, MaxSequences] = [1000, 4];
/** Sequences agree when this share of the shorter's letters is in the other, aligned: "for the most part". */
const Agree = 0.8;

const Letters = new WeakMap<StructureSequence.Entity, string>();
/** A polymer's letters at their numbers, `kind:first number:letters`, `-` where a number has none. */
export function lettersOf(entity: StructureSequence.Entity): string {
  let s = Letters.get(entity);
  if (s === undefined) {
    const { kind, length, code, seqId } = entity.sequence;
    const first = length ? seqId.value(0) : 1;
    let text = '';
    for (let i = 0; i < length; i++) {
      const at = seqId.value(i) - first;
      if (at >= MaxLetters) break;
      // a second component at one number: the first's letter
      if (at >= text.length) text = text.padEnd(at, '-') + (code.value(i) || 'X');
    }
    Letters.set(entity, (s = `${kind}:${first}:${text}`));
  }
  return s;
}
const partsOf = (letters: string) => {
  const [kind, first, text] = letters.split(':');
  return { kind, first: Number(first), text: text ?? '' };
};

const Sequences = new WeakMap<StructureSequence, readonly string[]>();
function sequencesOf(model: Model): readonly string[] {
  let out = Sequences.get(model.sequence);
  if (!out) {
    const all = [...new Set(model.sequence.sequences.map(lettersOf))].sort((a, b) => b.length - a.length);
    Sequences.set(model.sequence, (out = all.slice(0, MaxSequences)));
  }
  return out;
}

const Atoms = new WeakMap<Model['atomicHierarchy'], string>();
function atomsOf(model: Model): string {
  const { atomicHierarchy: h } = model;
  let hash = Atoms.get(h);
  if (hash === undefined) {
    const { type_symbol, label_atom_id, label_comp_id, _rowCount: n } = h.atoms;
    const words: string[] = [];
    const heavy = new Int32Array(n).fill(-1);
    for (let i = 0, k = 0; i < n; i++) {
      if (type_symbol.value(i) === 'H' || type_symbol.value(i) === 'D') continue;
      heavy[i] = k++;
      words.push(`${label_comp_id.value(i)} ${label_atom_id.value(i)}`);
    }
    const bonds = IndexPairBonds.Provider.get(model)?.bonds;
    const pairs: string[] = [];
    const { invertedIndex: atoms } = bonds ? Model.getInvertedAtomSourceIndex(model) : { invertedIndex: [] };
    for (let e = 0; bonds && e < bonds.a.length; e++) {
      const [a, b] = [heavy[atoms[bonds.a[e]]], heavy[atoms[bonds.b[e]]]];
      if (a >= 0 && b > a) pairs.push(`${a}-${b}`);
    }
    Atoms.set(h, (hash = murmurHash3_128(`${words.join('\n')}\n${pairs.sort().join()}`, 42)));
  }
  return hash;
}

export function factsOf(structure: Models): EntryFacts {
  const model = structure.models[0];
  if (!model) return { id: '', seqs: [] };
  const seqs = sequencesOf(model);
  return { id: model.entryId.toLowerCase(), seqs, ...(seqs.length ? {} : { atoms: atomsOf(model) }) };
}

/** Alignments asked for, the last few: one pair of chains is asked for by every point on them. */
const Asked = new Map<string, number>();
/** The letters two sequences share, aligned. */
function shared(a: string, b: string): number {
  if (a === b) return a.length;
  const key = `${a}\n${b}`;
  let same = Asked.get(key);
  if (same !== undefined) return same;
  // what they begin and end with is aligned as it is
  const n = Math.min(a.length, b.length);
  let from = 0;
  while (from < n && a[from] === b[from]) from++;
  let to = 0;
  while (to < n - from && a[a.length - 1 - to] === b[b.length - 1 - to]) to++;
  same = from + to;
  const [x, y] = [a.slice(from, a.length - to), b.slice(from, b.length - to)];
  if (x && y) {
    const { aliA, aliB } = align(x, y);
    for (let i = 0; i < aliA.length; i++) if (aliA[i] !== '-' && aliA[i] === aliB[i]) same++;
  }
  if (Asked.size >= 64) Asked.clear();
  Asked.set(key, same);
  return same;
}

/** Whether two sequences (`lettersOf`) are of one polymer: some residues not modeled (half at most), a few changed. */
function sameSequence(a: string, b: string): boolean {
  if (a === b) return true;
  const [p, q] = [partsOf(a), partsOf(b)];
  if (p.kind !== q.kind) return false;
  const [x, y] = [p.text.replaceAll('-', ''), q.text.replaceAll('-', '')];
  const n = Math.min(x.length, y.length);
  return 2 * n >= Math.max(x.length, y.length) && shared(x, y) >= Agree * n;
}

/** This many letters on each side of a residue tell whether it is still where it was: half of them the same. */
const Beside = 5;

/**
 * Whether residue `n` of one sequence is residue `n` of the other: the letters at the same numbers agree, along them
 * and beside it. A chain numbered anew, or another one under its letter, has other letters there.
 */
export function sameNumbers(a: string, b: string, n: number): boolean {
  if (a === b) return true;
  const [p, q] = [partsOf(a), partsOf(b)];
  if (p.kind !== q.kind) return false;
  /** Of the numbers both have a letter at, the share that is the same; none: -1. */
  const share = (from: number, to: number, but = Number.NaN) => {
    let [both, same] = [0, 0];
    for (let i = Math.max(from, p.first, q.first), l = Math.min(to, p.first + p.text.length - 1); i <= l; i++) {
      const [x, y] = [p.text[i - p.first], q.text[i - q.first]];
      if (i === but || x === '-' || y === '-' || y === undefined) continue;
      both++;
      if (x === y) same++;
    }
    return both ? same / both : -1;
  };
  const beside = share(n - Beside, n + Beside, n);
  return share(-Infinity, Infinity) >= Agree && (beside < 0 || beside >= 0.5);
}

/** Two structures' facts are of one entry: one id, and the polymers (or the atoms) for the most part the same. */
export function sameEntry(a: EntryFacts, b: EntryFacts): boolean {
  if (a.id !== b.id) return false;
  if (!a.seqs.length || !b.seqs.length) return a.seqs.length === b.seqs.length && a.atoms === b.atoms;
  if (a.seqs === b.seqs) return true;
  const total = (l: readonly string[]) => l.reduce((n, s) => n + s.length, 0);
  const [few, many] = total(a.seqs) <= total(b.seqs) ? [a.seqs, b.seqs] : [b.seqs, a.seqs];
  let same = 0;
  for (const s of few) if (many.includes(s) || many.some((t) => sameSequence(s, t))) same += s.length;
  return same >= Agree * total(few);
}

/**
 * Whether `b` is the structure `a` was: another model of its file, another assembly or symmetry, moved, styled, loaded
 * again (which of its atoms are which is by name, `places.ts`); never another entry, nor the next molecule of a file of
 * many (an SDF's). Asked at each frame: nothing allocated for the frames of a file.
 */
export function sameStructure(a: Models, b: Models): boolean {
  const [m, n] = [a.models[0], b.models[0]];
  if (m === n) return true;
  return !!m && !!n && (sameFile(m, n) ?? sameEntry(factsOf(a), factsOf(b)));
}

/** Two models of one file: of one structure; undefined: not of one file. */
function sameFile(m: Model, n: Model): boolean | undefined {
  if (m.sourceData !== n.sourceData) return undefined;
  if (m.atomicHierarchy === n.atomicHierarchy) return true;
  return sequencesOf(m).length > 0 || sequencesOf(n).length > 0 || atomsOf(m) === atomsOf(n);
}

/** A structure remembered without being held: its entry, and whether another one is it (`sameStructure`). */
export interface StructureTrace {
  readonly facts: EntryFacts;
  is(now: Models): boolean;
}

/** The trace of a structure. */
export function traceOf(structure: Models): StructureTrace {
  const facts = factsOf(structure);
  const model = structure.models[0] && new WeakRef(structure.models[0]);
  return {
    facts,
    is: (now) => {
      const [m, n] = [model?.deref(), now.models[0]];
      return (m && n && (m === n || sameFile(m, n))) || sameEntry(factsOf(now), facts);
    },
  };
}

const isText = (v: unknown) => typeof v === 'string';
/** Whether what a session has reads as an entry's facts. */
export function isEntryFacts(v: unknown): v is EntryFacts {
  if (typeof v !== 'object' || v === null) return false;
  const { id, seqs, atoms } = v as EntryFacts;
  return (
    isText(id) && Array.isArray(seqs) && seqs.every(isText) && (seqs.length > 0 ? atoms === undefined : isText(atoms))
  );
}

/** The trace of what was written down of one. */
export const traceOfFacts = (facts: EntryFacts): StructureTrace => ({
  facts,
  is: (now) => sameEntry(factsOf(now), facts),
});

/** What the readers put where a file names no entry: data given with no name, a format's name. */
const NoIds: ReadonlySet<string> = new Set(['', 'string', 'binary', 'pdb', 'pdbqt', 'pqr']);

/** A structure's entry as people write it: "1CBS", a file without an id by its name ("model-3.pdb"). */
export function entryNameOf(structure: Models): string {
  const id = structure.models[0]?.entryId ?? '';
  if (NoIds.has(id.toLowerCase())) return 'another structure';
  // a PDB id is written in capitals, a name as its file has it
  return /^(?:\d[a-z\d]{3}|pdb_[a-z\d]{8})$/i.test(id) ? id.toUpperCase() : id;
}
