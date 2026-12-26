/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Atoms by name (plugin › Selection, Structures change): a unit's id and an index in it are other atoms as soon as the
// structure is made of others (the file again without some residues, a model with fewer, another assembly). What must
// outlive its structure is written as chain, copy, residue, component, atom, alternate location and which of those that
// share all that (an SDF's carbons), and found again by those: at its new indices, or missing. Plain JSON: a measurement saves it.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { murmurHash3_32, murmurHash3_128 } from '@molstar/core/data/util';
import type { ChainIndex, ElementIndex, ResidueIndex } from '@molstar/model/model/structure/model/indexing';
import type { AtomicHierarchy } from '@molstar/model/model/structure/model/properties/atomic/hierarchy';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { lettersOf, sameNumbers, sameStructure } from './identity.js';
import type { Address, Ref, Target } from './types.js';
import { chainNames, inRow, type Numbering, residueNames } from './words.js';

type UnitIndex = StructureElement.UnitIndex;

/** Which of those that share its whole name, in the file's order (0 first), and how many they are; alone: none. */
type Rank = readonly [at: number, of: number];

/** An atom of a residue: its name; with an alternate location or a rank among its namesakes, all of them. */
type AtomPlace = string | readonly [name: string, alt: string, ...rank: Rank | []];

/**
 * Picks (their loci or bundle) made as residues or more: a residue of one atom in them is that residue, whatever atoms
 * it has later; in any other it is its atom (a water's O stays the O once the file has hydrogens).
 */
const Residues = new WeakSet<object>();
export const isOfResidues = (pick: object): boolean => Residues.has(pick);
export function ofResidues<T extends object>(pick: T, is = true): T {
  if (is) Residues.add(pick);
  return pick;
}

/** A residue: `n` its number in the sequence (0: it has none), `a` the author's with its code, where it is another. */
interface ResiduePlace {
  readonly n: number;
  readonly a?: string;
  readonly c: string;
  /** Its atoms; none: all of it. */
  readonly t?: readonly AtomPlace[];
  /** Whole: its rank among the residues of its number and component. */
  readonly o?: Rank;
  /** Of no polymer, and not the one of its author's chain, number, code and component: told by the file's chain too. */
  readonly w?: 1;
  /** Whole, `exact`: its atoms' names but the hydrogens', as one hash. */
  readonly k?: string;
}

/** Whole residues that count on, `n` to `to` (`d`: the author's number less `n`; `cs`: their components). */
interface RunPlace {
  readonly n: number;
  readonly to: number;
  readonly d: number;
  readonly cs: string;
  readonly k: string;
}

/** The residues of one chain (both its ids) in one copy (`op`; `i`: where the file has it) of a model. */
interface ChainPlace {
  readonly m: number;
  readonly op: string;
  readonly i?: 1;
  readonly l: string;
  readonly a: string;
  /** Its sequence, in `seqs`: a polymer's. */
  readonly s?: number;
  readonly r: readonly (ResiduePlace | RunPlace)[];
}

/** Atoms by name; `many`: their structure held several models; `seqs`: the sequences of the chains they are in. */
export interface Places {
  readonly many?: true;
  readonly seqs: readonly string[];
  readonly at: readonly ChainPlace[];
}

/**
 * The first atoms not found: the copy, a chain of another sequence, the residue (what stands at its number, `is`; `to`:
 * a run of them) or an atom of it; `count`: how many are named so now, and were.
 */
export interface MissingPlace {
  readonly chain: ChainPlace;
  readonly why: 'copy' | 'sequence' | 'gone' | 'atoms' | 'count';
  readonly residue?: ResiduePlace;
  readonly to?: number;
  readonly is?: string;
  readonly atom?: string;
  readonly count?: readonly [now: number, was: number];
}

/** The operator a unit is made with, whatever assembly names it (`''`: none); a move of the structure keeps it. */
export function copyOf(unit: Unit): string {
  const { instanceId } = unit.conformation.operator;
  return instanceId === '1_555' ? '' : instanceId;
}
/** Where the file has it: no operator, or an assembly's identity. */
const isInPlace = (unit: Unit) => unit.conformation.operator.isIdentity || copyOf(unit) === '';

const isRun = (r: ResiduePlace | RunPlace): r is RunPlace => 'to' in r;
const authorOf = (h: AtomicHierarchy, r: number) =>
  `${h.residues.auth_seq_id.value(r)}${h.residues.pdbx_PDB_ins_code.value(r)}`;
const keyOf = (n: number, author: string) => `${n}/${author}`;

/** Residues that count on are written as runs from this many (`exact`). */
const RunFrom = 8;

/** A hash of the names of a residue's atoms, whatever their order and the hydrogens; `atoms`: those of it there are. */
function namesHash(h: AtomicHierarchy, atoms: readonly number[]): string {
  const { type_symbol, label_comp_id, label_atom_id, label_alt_id } = h.atoms;
  const names: string[] = [];
  for (const e of atoms) {
    const el = type_symbol.value(e);
    if (el !== 'H' && el !== 'D')
      names.push(`${label_comp_id.value(e)} ${label_atom_id.value(e)} ${label_alt_id.value(e)}`);
  }
  return (murmurHash3_32(names.sort().join('\n'), 7) >>> 0).toString(36);
}

const sequenceOf = (h: AtomicHierarchy, model: Unit['model'], chain: ChainIndex): string | undefined => {
  const entity = model.sequence.byEntityKey[h.index.getEntityFromChain(chain)];
  return entity && lettersOf(entity);
};

/**
 * The atoms by name; undefined where some are no atoms (coarse units: their structure's identity is all there is).
 * `exact` (a measurement, saved): a whole residue says which atoms it has, and those that count on are written as one
 * run (what is saved of a chain is a line, not a residue each). `residues`: a residue of one atom is a residue.
 */
export function placesOf(
  loci: StructureElement.Loci,
  exact = false,
  residues = isOfResidues(loci),
): Places | undefined {
  // a chain of one atom a residue (CA alone) is saved as its residues, in runs
  const asAtoms = !residues && (!exact || StructureElement.Loci.size(loci) < RunFrom);
  const at: ChainPlace[] = [];
  const seqs: string[] = [];
  for (const { unit, indices } of loci.elements) {
    if (!Unit.isAtomic(unit)) return undefined;
    const { atomicHierarchy: h, modelNum } = unit.model;
    const { atoms, chains } = h;
    const { offsets } = h.residueAtomSegments;
    const names = NamesOf.of(h);
    const op = copyOf(unit);
    let chain = -1;
    let r: ResiduePlace[] = [];
    let [l, a] = ['', ''];
    const n = OrderedSet.size(indices);
    for (let i = 0; i < n; ) {
      const e = unit.elements[OrderedSet.getAt(indices, i)];
      const ri = unit.residueIndex[e];
      if (unit.chainIndex[e] !== chain) {
        chain = unit.chainIndex[e];
        r = [];
        [l, a] = [chains.label_asym_id.value(chain), chains.auth_asym_id.value(chain)];
        const letters = sequenceOf(h, unit.model, chain as ChainIndex);
        let s = letters === undefined ? undefined : seqs.indexOf(letters);
        if (s === -1) s = seqs.push(letters!) - 1;
        const inPlace = isInPlace(unit) ? { i: 1 as const } : {};
        at.push({ m: modelNum, op, ...inPlace, l, a, ...(s === undefined ? {} : { s }), r });
      }
      let j = i + 1;
      while (j < n && unit.residueIndex[unit.elements[OrderedSet.getAt(indices, j)]] === ri) j++;
      const seq = h.residues.label_seq_id.value(ri);
      const author = authorOf(h, ri);
      const key = keyOf(seq, author);
      const c = atoms.label_comp_id.value(e);
      const among = at[at.length - 1].s === undefined && names.byAuthor(unit.model, a, author, c).length !== 1;
      const base = { n: seq, ...(author === `${seq}` ? {} : { a: author }), c, ...(among ? { w: 1 as const } : {}) };
      const size = offsets[ri + 1] - offsets[ri];
      if (j - i === size && (size > 1 || !asAtoms)) {
        const o = names.rankOfResidue(l, a, key, ri);
        const its = exact ? { k: namesHash(h, range(offsets[ri], offsets[ri + 1])) } : {};
        r.push({ ...base, ...(o ? { o } : {}), ...its });
      } else {
        // a position with two components (microheterogeneity): each its own
        const by = new Map<string, AtomPlace[]>();
        for (let k = i; k < j; k++) {
          const x = unit.elements[OrderedSet.getAt(indices, k)];
          const alt = atoms.label_alt_id.value(x);
          const name = atoms.label_atom_id.value(x);
          const c = atoms.label_comp_id.value(x);
          const list = by.get(c) ?? [];
          const rank = names.rankOfAtom(l, a, key, x);
          list.push(rank ? [name, alt, ...rank] : alt ? [name, alt] : name);
          by.set(c, list);
        }
        for (const [c, t] of by) r.push({ ...base, c, t });
      }
      i = j;
    }
  }
  return {
    ...(loci.structure.models.length > 1 ? { many: true as const } : {}),
    seqs,
    at: exact ? at.map((c) => (c.s === undefined ? c : { ...c, r: withRuns(c.r as readonly ResiduePlace[]) })) : at,
  };
}

const range = (from: number, to: number) => Array.from({ length: to - from }, (_, i) => from + i);

function withRuns(list: readonly ResiduePlace[]): readonly (ResiduePlace | RunPlace)[] {
  const out: (ResiduePlace | RunPlace)[] = [];
  const shift = (r: ResiduePlace) => (r.t || r.o || !r.n ? Number.NaN : r.a === undefined ? 0 : Number(r.a) - r.n);
  for (let i = 0; i < list.length; ) {
    const d = shift(list[i]);
    let j = i + 1;
    while (j < list.length && shift(list[j]) === d && list[j].n === list[j - 1].n + 1) j++;
    if (j - i < RunFrom) for (let k = i; k < j; k++) out.push(list[k]);
    else {
      const run = list.slice(i, j);
      const k = runHash(run.map((r) => r.k!));
      out.push({ n: list[i].n, to: list[j - 1].n, d, cs: run.map((r) => r.c).join(' '), k });
    }
    i = j;
  }
  return out;
}
const runHash = (ks: readonly string[]) => murmurHash3_128(ks.join(' '), 7);

/** Residues or atoms that share a name, from this many, are listed once rather than looked through at each ask. */
const ListFrom = 48;

/**
 * A hierarchy's residues by chain (both ids) and number (both), and which of its namesakes a residue or an atom is; a
 * chain's when first asked. In the file's order: ascending.
 */
class NamesOf {
  static readonly #of = new WeakMap<AtomicHierarchy, NamesOf>();
  static of(h: AtomicHierarchy): NamesOf {
    let x = NamesOf.#of.get(h);
    if (!x) NamesOf.#of.set(h, (x = new NamesOf(h)));
    return x;
  }
  readonly #chains = new Map<string, { readonly first: ChainIndex; readonly by: Map<string, ResidueIndex[]> }>();
  /** The namesakes listed (`ListFrom`), by chain and number, then by name. */
  readonly #listed = new Map<string, Map<string, number[]>>();
  #byAuthor: Map<string, number[]> | undefined;
  private constructor(readonly h: AtomicHierarchy) {}

  #chain(label: string, auth: string) {
    const id = `${label}/${auth}`;
    let chain = this.#chains.get(id);
    if (!chain) {
      const { chains, chainAtomSegments, residueAtomSegments, residues } = this.h;
      const by = new Map<string, ResidueIndex[]>();
      let first = -1 as ChainIndex;
      for (let c = 0 as ChainIndex; c < chainAtomSegments.count; c++) {
        if (chains.label_asym_id.value(c) !== label || chains.auth_asym_id.value(c) !== auth) continue;
        if (first < 0) first = c;
        const from = residueAtomSegments.index[chainAtomSegments.offsets[c]];
        const to = residueAtomSegments.index[chainAtomSegments.offsets[c + 1] - 1];
        for (let r = from; r <= to; r++) {
          const k = keyOf(residues.label_seq_id.value(r), authorOf(this.h, r));
          const same = by.get(k);
          if (same) same.push(r);
          else by.set(k, [r]);
        }
      }
      this.#chains.set(id, (chain = { first, by }));
    }
    return chain;
  }

  chain(label: string, auth: string): ChainIndex {
    return this.#chain(label, auth).first;
  }
  at(label: string, auth: string, key: string): readonly ResidueIndex[] {
    return this.#chain(label, auth).by.get(key) ?? NoResidues;
  }

  /** What shares a name among the residues of one number: `ofName` of each candidate. */
  #namesakes(id: string, size: number, each: (fn: (x: number) => void) => void, nameOf: (x: number) => string) {
    if (size < ListFrom)
      return (name: string) => {
        const out: number[] = [];
        each((x) => {
          if (nameOf(x) === name) out.push(x);
        });
        return out;
      };
    let by = this.#listed.get(id);
    if (!by) {
      const lists = (by = new Map<string, number[]>());
      each((x) => {
        const name = nameOf(x);
        const list = lists.get(name);
        if (list) list.push(x);
        else lists.set(name, [x]);
      });
      this.#listed.set(id, by);
    }
    return (name: string) => by.get(name) ?? None;
  }

  /** The residues of a number and a component (its first atom's). */
  residues(label: string, auth: string, key: string, comp: string): readonly number[] {
    const at = this.at(label, auth, key);
    const { offsets } = this.h.residueAtomSegments;
    return this.#namesakes(
      `r ${label}/${auth}/${key}`,
      at.length,
      (fn) => at.forEach(fn),
      (r) => this.h.atoms.label_comp_id.value(offsets[r]),
    )(comp);
  }

  #atomName(e: number): string {
    const { label_comp_id, label_atom_id, label_alt_id } = this.h.atoms;
    return `${label_comp_id.value(e)}\n${label_atom_id.value(e)}\n${label_alt_id.value(e)}`;
  }

  /** The atoms of a component, a name and an alternate location in one residue. */
  atomsIn(r: number, comp: string, name: string, alt: string): readonly number[] {
    const { offsets } = this.h.residueAtomSegments;
    const is = `${comp}\n${name}\n${alt}`;
    const out: number[] = [];
    for (let e = offsets[r]; e < offsets[r + 1]; e++) if (this.#atomName(e) === is) out.push(e);
    return out;
  }

  /** The atoms of a component, a name and an alternate location in the residues of a number. */
  atoms(label: string, auth: string, key: string, comp: string, name: string, alt: string): readonly number[] {
    const at = this.at(label, auth, key);
    const { offsets } = this.h.residueAtomSegments;
    let size = 0;
    for (const r of at) size += offsets[r + 1] - offsets[r];
    return this.#namesakes(
      `a ${label}/${auth}/${key}`,
      size,
      (fn) => {
        for (const r of at) for (let e = offsets[r]; e < offsets[r + 1]; e++) fn(e);
      },
      (e) => this.#atomName(e),
    )(`${comp}\n${name}\n${alt}`);
  }

  /** The residues of no polymer by the author's chain, number and code, and component: the same in PDB and mmCIF. */
  byAuthor(model: Unit['model'], auth: string, author: string, comp: string): readonly number[] {
    if (!this.#byAuthor) {
      this.#byAuthor = new Map();
      const { chains, chainAtomSegments, residueAtomSegments, atoms } = this.h;
      for (let c = 0 as ChainIndex; c < chainAtomSegments.count; c++) {
        if (model.sequence.byEntityKey[this.h.index.getEntityFromChain(c)]) continue;
        const from = residueAtomSegments.index[chainAtomSegments.offsets[c]];
        const to = residueAtomSegments.index[chainAtomSegments.offsets[c + 1] - 1];
        for (let r = from; r <= to; r++) {
          const name = atoms.label_comp_id.value(residueAtomSegments.offsets[r]);
          const k = `${chains.auth_asym_id.value(c)}/${authorOf(this.h, r)}/${name}`;
          const same = this.#byAuthor.get(k);
          if (same) same.push(r);
          else this.#byAuthor.set(k, [r]);
        }
      }
    }
    return this.#byAuthor.get(`${auth}/${author}/${comp}`) ?? None;
  }

  rankOfResidue(label: string, auth: string, key: string, r: ResidueIndex): Rank | undefined {
    if (this.at(label, auth, key).length === 1) return undefined;
    const comp = this.h.atoms.label_comp_id.value(this.h.residueAtomSegments.offsets[r]);
    return rankIn(this.residues(label, auth, key, comp), r);
  }

  rankOfAtom(label: string, auth: string, key: string, e: number): Rank | undefined {
    const { label_comp_id, label_atom_id, label_alt_id } = this.h.atoms;
    const [comp, name, alt] = [label_comp_id.value(e), label_atom_id.value(e), label_alt_id.value(e)];
    return rankIn(this.atoms(label, auth, key, comp, name, alt), e);
  }
}
const NoResidues: readonly ResidueIndex[] = [];
const None: readonly number[] = [];

const rankIn = (list: readonly number[], x: number): Rank | undefined =>
  list.length > 1 ? [SortedArray.indexOf(list as unknown as SortedArray, x), list.length] : undefined;

/** A structure's atomic units by model and copy. */
class CopiesOf {
  static readonly #of = new WeakMap<Structure, CopiesOf>();
  static of(s: Structure): CopiesOf {
    let x = CopiesOf.#of.get(s);
    if (!x) CopiesOf.#of.set(s, (x = new CopiesOf(s)));
    return x;
  }
  readonly #units = new Map<string, Unit.Atomic[]>();
  readonly copies: readonly string[];
  /** The copy where the file has it, by any name. */
  readonly #inPlace: string | undefined;
  private constructor(s: Structure) {
    const copies = new Set<string>();
    let inPlace: string | undefined;
    for (const u of s.units) {
      if (!Unit.isAtomic(u)) continue;
      const op = copyOf(u);
      copies.add(op);
      if (inPlace === undefined && isInPlace(u)) inPlace = op;
      const k = `${u.model.id}/${op}`;
      const of = this.#units.get(k);
      if (of) of.push(u);
      else this.#units.set(k, [u]);
    }
    this.copies = [...copies];
    this.#inPlace = inPlace;
  }
  /** The name here of the copy a place is in: its own, or for one where the file has it, that. */
  nameOf({ op, i }: ChainPlace): string {
    return i && this.#inPlace !== undefined && !this.copies.includes(op) ? this.#inPlace : op;
  }
  units(model: Unit['model'], op: string): readonly Unit.Atomic[] {
    return this.#units.get(`${model.id}/${op}`) ?? NoUnits;
  }
}
const NoUnits: readonly Unit.Atomic[] = [];

/** What was found, by unit. */
type Found = Map<Unit.Atomic, UnitIndex[]>;

/** Finds one chain's residues in its copy `op`; the first missing, or none. */
function findChain(
  now: Structure,
  places: Places,
  chain: ChainPlace,
  op: string,
  out: Found,
): MissingPlace | undefined {
  // one model shown: that one, unless the atoms were told apart by their models
  const model = now.models.length > 1 || places.many ? now.models.find((m) => m.modelNum === chain.m) : now.models[0];
  const units = model ? CopiesOf.of(now).units(model, op) : NoUnits;
  if (!model || !units.length) return { chain, why: 'copy' };
  const h = model.atomicHierarchy;
  const { offsets } = h.residueAtomSegments;
  const { label_comp_id } = h.atoms;
  const names = NamesOf.of(h);
  // a chain of the same letters with another sequence, or numbered anew: other residues, though named alike
  const first = names.chain(chain.l, chain.a);
  if (chain.s !== undefined && first >= 0) {
    const letters = sequenceOf(h, model, first);
    const is = places.seqs[chain.s];
    const same = (r: ResiduePlace | RunPlace) =>
      sameNumbers(is, letters!, r.n) && (!isRun(r) || sameNumbers(is, letters!, r.to));
    if (letters === undefined || (letters !== is && !chain.r.every(same))) return { chain, why: 'sequence' };
  }
  let missing: MissingPlace | undefined;
  let last = units[0];
  const add = (e: number): boolean => {
    let i = SortedArray.indexOf(last.elements, e as ElementIndex);
    if (i < 0)
      for (const u of units) {
        if (u === last || e < u.elements[0] || e > u.elements[u.elements.length - 1]) continue;
        i = SortedArray.indexOf(u.elements, e as ElementIndex);
        if (i < 0) continue;
        last = u;
        break;
      }
    if (i < 0) return false;
    const of = out.get(last);
    if (of) of.push(i as UnitIndex);
    else out.set(last, [i as UnitIndex]);
    return true;
  };
  /** The atoms of a residue that are there, added. */
  const whole = (ri: number): number[] => {
    const added: number[] = [];
    for (let e = offsets[ri]; e < offsets[ri + 1]; e++) if (add(e)) added.push(e);
    return added;
  };
  const miss = (residue: ResiduePlace, more: Omit<MissingPlace, 'chain' | 'residue' | 'why'> = {}) => {
    if (missing) return;
    const { count, atom } = more;
    const key = keyOf(residue.n, residue.a ?? `${residue.n}`);
    if (count?.[0]) missing = { chain, why: 'count', residue, ...more };
    else if (names.residues(chain.l, chain.a, key, residue.c).length)
      missing = { chain, why: 'gone', residue, ...(atom ? { atom } : {}) };
    else {
      // the residue is not there: what stands at its number
      const [here] = names.at(chain.l, chain.a, key);
      const is = here === undefined ? {} : { is: label_comp_id.value(offsets[here]) };
      missing = { chain, why: 'gone', residue, ...is };
    }
  };
  /** The one of its namesakes: as many as there were, and it is the same one of them. */
  const pick = (list: readonly number[], rank: Rank | undefined): number | undefined =>
    list.length === (rank ? rank[1] : 1) ? list[rank ? rank[0] : 0] : undefined;
  const one = (r: ResiduePlace) => {
    const author = r.a ?? `${r.n}`;
    const key = keyOf(r.n, author);
    const own = names.residues(chain.l, chain.a, key, r.c);
    // a ligand or a water whose chain the file calls otherwise (PDB has the author's ids alone): the one of its name
    const other = own.length || chain.s !== undefined || r.w ? None : names.byAuthor(model, chain.a, author, r.c);
    const alone = other.length === 1 ? other : undefined;
    if (!r.t) {
      const list = alone ?? own;
      const ri = pick(list, r.o);
      if (ri === undefined) return miss(r, { count: [list.length, r.o?.[1] ?? 1] });
      const added = whole(ri);
      if (!added.length) miss(r);
      else if (r.k !== undefined && namesHash(h, added) !== r.k) missing ??= { chain, why: 'atoms', residue: r };
      return;
    }
    for (const t of r.t) {
      const [name, alt, at, of] = typeof t === 'string' ? [t, ''] : t;
      const rank: Rank | undefined = at === undefined ? undefined : [at, of!];
      const list = alone ? names.atomsIn(alone[0], r.c, name, alt) : names.atoms(chain.l, chain.a, key, r.c, name, alt);
      const e = pick(list, rank);
      if (e === undefined) miss(r, { atom: name, count: [list.length, rank?.[1] ?? 1] });
      else if (!add(e)) miss(r, { atom: name });
    }
  };
  for (const r of chain.r) {
    if (!isRun(r)) {
      one(r);
      continue;
    }
    const ks: string[] = [];
    const comps = r.cs.split(' ');
    for (let n = r.n; n <= r.to; n++) {
      const a = `${n + r.d}`;
      const residue = { n, ...(r.d ? { a } : {}), c: comps[n - r.n] ?? '' };
      const list = names.residues(chain.l, chain.a, keyOf(n, a), residue.c);
      const added = list.length === 1 ? whole(list[0]) : [];
      if (added.length) ks.push(namesHash(h, added));
      else miss(residue, { count: [list.length, 1] });
    }
    if (!missing && runHash(ks) !== r.k)
      missing = {
        chain,
        why: 'atoms',
        residue: { n: r.n, ...(r.d ? { a: `${r.n + r.d}` } : {}), c: '' },
        to: r.to + r.d,
      };
  }
  return missing;
}

/**
 * The atoms in what stands there now, at their new indices, and the first missing: in their own copies, or all in
 * `copy`. `loose` (a selection, whose atoms are each their own): copies none of which is there (an assembly without
 * their operators) all in the first that has some, a molecule being the same in each.
 */
export function findPlaces(
  places: Places,
  now: Structure,
  { loose = false, copy: only }: { readonly loose?: boolean; readonly copy?: string } = {},
): { loci: StructureElement.Loci; missing?: MissingPlace } {
  const copies = CopiesOf.of(now);
  const find = (to: (chain: ChainPlace) => string) => {
    const found: Found = new Map();
    let missing: MissingPlace | undefined;
    for (const c of places.at) missing = findChain(now, places, c, to(c), found) ?? missing;
    return { found, missing };
  };
  let best = find((c) => only ?? copies.nameOf(c));
  if (loose && !best.found.size)
    for (const copy of copies.copies) {
      best = find(() => copy);
      if (best.found.size) break;
    }
  const elements = [...best.found]
    .sort(([a], [b]) => now.unitIndexMap.get(a.id) - now.unitIndexMap.get(b.id))
    .map(([unit, indices]) => ({
      unit,
      indices: OrderedSet.ofSortedArray(SortedArray.deduplicate(SortedArray.ofUnsortedArray<UnitIndex>(indices))),
    }));
  return { loci: StructureElement.Loci(now, elements), ...(best.missing ? { missing: best.missing } : {}) };
}

/**
 * Whether the loci's units are in `now` as they were: the same atoms at the same indices (another frame, a property).
 * Asked at each frame: no name read, nothing made.
 */
export function sameAtoms(loci: StructureElement.Loci, now: Structure): boolean {
  for (const { unit } of loci.elements) if (!sameUnit(unit, now)) return false;
  return true;
}

function sameUnit(unit: Unit, now: Structure): boolean {
  const u = now.unitMap.has(unit.id) ? now.unitMap.get(unit.id) : undefined;
  if (!u || u.kind !== unit.kind || copyOf(u) !== copyOf(unit)) return false;
  const [a, b] = [u.model, unit.model];
  if (a !== b) {
    if (Unit.isAtomic(u) ? a.atomicHierarchy !== b.atomicHierarchy : a.coarseHierarchy !== b.coarseHierarchy)
      return false;
    if (a.modelNum !== b.modelNum && now.models.length > 1) return false;
  }
  return u.elements === unit.elements || SortedArray.areEqual(u.elements, unit.elements);
}

/** The loci's atoms in what their structure's ref holds now; undefined: another entry, or none of them there. */
export function moveLoci(
  loci: StructureElement.Loci,
  now: Structure,
  residues = isOfResidues(loci),
): StructureElement.Loci | undefined {
  if (loci.structure === now) return loci;
  if (!sameStructure(loci.structure, now)) return undefined;
  if (sameAtoms(loci, now))
    return ofResidues(
      StructureElement.Loci(
        now,
        loci.elements.map((e) => ({ unit: now.unitMap.get(e.unit.id), indices: e.indices })),
      ),
      residues,
    );
  const places = placesOf(loci, false, residues);
  const found = places && findPlaces(places, now, { loose: true }).loci;
  return found && !StructureElement.Loci.isEmpty(found) ? ofResidues(found, residues) : undefined;
}

type Bundled = Extract<Address, { readonly bundle: unknown }>;

/** What a bundle was made on, without its structure held: its units as they were, its atoms by name once asked. */
interface Named {
  readonly units: readonly UnitTrace[];
  readonly places: Places | undefined;
}
export interface UnitTrace {
  readonly id: number;
  readonly model: number;
  readonly op: string;
  readonly hierarchy: WeakRef<object>;
  readonly elements: SortedArray<ElementIndex>;
}
/** By the bundle: one written for another structure keeps the names of the first, so what one lacked comes back. */
const Names = new WeakMap<StructureElement.Bundle, Named>();

const hierarchyOf = (u: Unit): object => (Unit.isAtomic(u) ? u.model.atomicHierarchy : u.model.coarseHierarchy);
const isOf = (a: Bundled, s: Structure) => (a.structureHash ?? `${a.bundle.hash}`) === `${s.hashCode}`;

function namesOf(a: Bundled, s: Structure | undefined): Named | undefined {
  let names = Names.get(a.bundle);
  if (names || !s || !isOf(a, s)) return names;
  const loci = StructureElement.Bundle.toLoci(a.bundle, s);
  Names.set(a.bundle, (names = { units: tracesOf(loci), places: placesOf(loci, false, isOfResidues(a.bundle)) }));
  return names;
}

export const tracesOf = (loci: StructureElement.Loci) =>
  loci.elements.map(
    ({ unit: u }): UnitTrace => ({
      id: u.id,
      model: u.model.modelNum,
      op: copyOf(u),
      hierarchy: new WeakRef(hierarchyOf(u)),
      elements: u.elements as SortedArray<ElementIndex>,
    }),
  );

/** Whether the units are in `now` as they were: their atoms at the same indices. */
export function stands(units: readonly UnitTrace[], now: Structure): boolean {
  return units.every((t) => {
    const u = now.unitMap.has(t.id) ? now.unitMap.get(t.id) : undefined;
    return (
      !!u &&
      copyOf(u) === t.op &&
      hierarchyOf(u) === t.hierarchy.deref() &&
      (u.model.modelNum === t.model || now.models.length === 1) &&
      SortedArray.areEqual(u.elements as SortedArray<ElementIndex>, t.elements)
    );
  });
}

type StructureOf = (ref: Ref) => Structure | undefined;

/** `own`: the one structure the bundle is of, where the address says it. */
function eachBundle(a: Address, fn: (b: Bundled, own?: Ref) => Address, own?: Ref): Address {
  if ('bundle' in a) return fn(a, own);
  if ('combine' in a) {
    const of = a.of.map((x) => eachBundle(x, fn, own));
    return of.some((x, i) => x !== a.of[i]) ? { ...a, of } : a;
  }
  if ('per' in a) {
    const per = Object.entries(a.per).map(([ref, x]) => [ref, eachBundle(x, fn, ref)] as const);
    return per.some(([ref, x]) => x !== a.per[ref]) ? { per: Object.fromEntries(per) } : a;
  }
  if ('around' in a) {
    const around = eachBundle(a.around, fn, own);
    return around === a.around ? a : { ...a, around };
  }
  return a;
}

/** Remembers a target's exact atoms by name while their structures are there (`moveTarget` without `was`). */
export function nameTarget(target: Target, structure: StructureOf): void {
  if (!Array.isArray(target.structures)) return;
  for (const ref of target.structures as readonly Ref[])
    eachBundle(target.select, (a, own) => (namesOf(a, structure(own ?? ref)), a));
}

/**
 * A target that keeps exact atoms, on what its structures are now (`was`: what they were); the same one where it has
 * none (an address, a keyword: read anew) or they stand as they were, undefined where none of its atoms is there.
 */
export function moveTarget(target: Target, now: StructureOf, was?: StructureOf): Target | undefined {
  if (!Array.isArray(target.structures)) return target;
  const refs = target.structures as readonly Ref[];
  let bundles = 0;
  let gone = 0;
  const select = eachBundle(target.select, (a, own) => {
    bundles++;
    for (const ref of own === undefined ? refs : [own]) {
      const n = now(ref);
      if (!n) continue;
      const s = was?.(ref);
      if (s === n) continue;
      const names = namesOf(a, s);
      if (!names) continue;
      const stood = stands(names.units, n);
      if (stood) {
        if (isOf(a, n)) return a;
      } else if (!names.places) {
        // no atoms (coarse units): of that structure alone
        gone++;
        return { bundle: StructureElement.Bundle.Empty };
      }
      // its own units as they were (a frame, another part changed): by its indices, no name read
      const loci =
        stood || !names.places
          ? StructureElement.Bundle.toLoci(a.bundle, n)
          : findPlaces(names.places, n, { loose: true }).loci;
      if (StructureElement.Loci.isEmpty(loci)) {
        gone++;
        return { bundle: StructureElement.Bundle.Empty };
      }
      const bundle = ofResidues(StructureElement.Bundle.fromLoci(loci), isOfResidues(a.bundle));
      Names.set(bundle, { units: tracesOf(loci), places: names.places });
      return { bundle, structureHash: `${n.hashCode}` };
    }
    // not of a structure that changed: as it is
    return a;
  });
  if (bundles > 0 && gone === bundles) return undefined;
  return select === target.select ? target : { ...target, select };
}

/**
 * Follows the refs' structures: told of each engine update, tells `then` the refs that hold another entry than before
 * it, and what puts a target on its atoms in what is there now (`moveTarget`; for the call alone: no structure gone is
 * held).
 */
export function followStructures(
  structure: StructureOf,
  then: (other: ReadonlySet<Ref>, move: (target: Target) => Target | undefined) => void,
): (change: { readonly changed: Iterable<Ref>; readonly removed: Iterable<Ref> }) => void {
  const was = new Map<Ref, Structure>();
  const before = new Map<Ref, Structure>();
  const move = (t: Target) => (before.size ? moveTarget(t, structure, (ref) => before.get(ref) ?? structure(ref)) : t);
  return ({ changed, removed }) => {
    let other: Set<Ref> | undefined;
    for (const ref of removed) was.delete(ref);
    for (const ref of changed) {
      const now = structure(ref);
      const last = was.get(ref);
      if (!now || last === now) continue;
      was.set(ref, now);
      if (!last) continue;
      if (sameStructure(last, now)) before.set(ref, last);
      else (other ??= new Set()).add(ref);
    }
    then(other ?? NoRefs, move);
    before.clear();
  };
}
const NoRefs: ReadonlySet<Ref> = new Set();

/**
 * What is not there: "CA · ALA 9 · A is not in the structure", "ALA 12 · A is GLY in the structure", "C · UNL 1 · A: 5
 * are named so in the structure, not 6".
 */
export function missingWords(m: MissingPlace, numbering: Numbering): string {
  const { chain, why, residue, to, is, atom, count } = m;
  const where = inRow(chainNames(chain.l, chain.a, numbering));
  if (why === 'sequence') return `${where} has another sequence in the structure`;
  if (why === 'copy' || !residue) return `${where}${chain.op ? ` (${chain.op})` : ''} is not in the structure`;
  if (to !== undefined) return `${where} ${residue.a ?? residue.n}–${to} has other atoms in the structure`;
  const [, seq, ins] = /^(-?\d+)(.*)$/.exec(residue.a ?? `${residue.n}`) ?? ['', '0', ''];
  const name = inRow(residueNames(residue.c, residue.n || undefined, Number(seq), ins, numbering)).trim();
  const what = `${atom ? `${atom} · ` : ''}${name} · ${where}`;
  if (why === 'atoms') return `${what} has other atoms in the structure`;
  if (why === 'count')
    return `${what}: ${count![0]} ${count![0] === 1 ? 'is' : 'are'} named so in the structure, not ${count![1]}`;
  return `${what} is ${is ? `${is} in the structure` : 'not in the structure'}`;
}

type Checks = Readonly<Record<string, (v: unknown) => boolean>>;
const isText = (v: unknown) => typeof v === 'string';
const isCount = (v: unknown) => Number.isInteger(v) && (v as number) >= 0;
const isInt = (v: unknown) => Number.isInteger(v);
const isOne = (v: unknown) => v === undefined || v === 1;
const maybe = (fn: (v: unknown) => boolean) => (v: unknown) => v === undefined || fn(v);
const listOf = (fn: (v: unknown) => boolean) => (v: unknown) => Array.isArray(v) && v.length > 0 && v.every(fn);
const has = (checks: Checks) => (v: unknown) =>
  typeof v === 'object' && v !== null && Object.entries(checks).every(([k, fn]) => fn((v as Checks)[k]));
const isRank = (v: unknown) => Array.isArray(v) && v.length === 2 && v.every(isCount) && v[0] < v[1];
const isAtomPlace = (v: unknown) =>
  isText(v) ||
  (Array.isArray(v) && isText(v[0]) && isText(v[1]) && (v.length === 2 || (v.length === 4 && isRank(v.slice(2)))));
const isResidue = has({
  n: isInt,
  a: maybe(isText),
  c: isText,
  t: maybe(listOf(isAtomPlace)),
  o: maybe(isRank),
  w: isOne,
  k: maybe(isText),
});
const isRunPlace = has({ n: isInt, to: isInt, d: isInt, cs: isText, k: isText });
const isChain = has({
  m: isInt,
  op: isText,
  i: isOne,
  l: isText,
  a: isText,
  s: maybe(isCount),
  r: listOf((v) => (typeof v === 'object' && v !== null && 'to' in v ? isRunPlace(v) : isResidue(v))),
});

/** Whether what a session has reads as places. */
export function isPlaces(v: unknown): v is Places {
  if (!has({ many: maybe((x) => x === true), at: listOf(isChain) })(v)) return false;
  const { seqs, at } = v as Places;
  return Array.isArray(seqs) && seqs.every(isText) && at.every((c) => c.s === undefined || c.s < seqs.length);
}
