/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a part is (`_spec` §4): a text, a place or a list of them found in one structure and written as MolViewSpec's
// selector, in the shortest form that says the same: a word of its own, its rows, else MolQL.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Model } from '@molstar/model/model/structure/model';
import { StructureElement as SE } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { expressionKey } from '@molstar/struct-query-language/language/key';
import type { Address, Place, StructPlugin, Target } from '@molstar/struct-plugin';
import { shortPdbId } from '@molstar/core/util/pdb-id';
import { codedError } from '@molstar/struct-plugin';
import {
  isCopy,
  nameInWords,
  placeAddress,
  readPlace,
  residueSpans,
  type StructTargetReader,
  whereTarget,
} from '@molstar/struct-plugin/extension';
import { toLoci } from '@molstar/struct-plugin/loci';
import { isMolQL, type StructureInfo, type Where } from '../parts.js';

type Loci = SE.Loci;
export type Row = Record<string, string | number>;
export type Selector = string | Row | readonly Row[] | { readonly molql: unknown };

/** A place found: its atoms, and how a document says it. */
export interface Found {
  readonly loci: Loci;
  readonly address: Address;
  readonly selector: Selector;
  /** It is of another structure than this one: nothing is missing here. */
  readonly isElsewhere?: true;
}

/** The words that are a document's own. */
const Words = new Set(['all', 'polymer', 'protein', 'nucleic', 'branched', 'ligand', 'ion', 'water', 'coarse']);

const isEmpty = (loci: Loci) => SE.Loci.isEmpty(loci);

/** A structure of the page, as a place names it: by the page's `ref`, its entry, or its ref in the scene. */
export interface NamedStructure {
  readonly ref: string;
  readonly name?: string;
  readonly entry?: string;
}

/** Whether `where` is one the page looked for and did not find, or a part of it is. */
export const isNone = (where: Where | undefined): boolean =>
  where === undefined ||
  (Array.isArray(where)
    ? where.some(isNone)
    : typeof where === 'object' && 'around' in where && isNone((where as { around: Where }).around));

const refused = (message: string) => codedError('struct.parts.no-place', message);
const entryKey = (entry: string) => shortPdbId(entry).toLowerCase();

/** The places of one structure of the scene. */
export class Places {
  readonly #found = new Map<string, Promise<Found>>();

  readonly #targets: StructTargetReader;

  constructor(
    private readonly plugin: StructPlugin,
    readonly ref: string,
    readonly structure: Structure,
    /** Every structure of the page. */
    private readonly structures: readonly NamedStructure[] = [],
  ) {
    this.#targets = plugin.targets as StructTargetReader;
  }

  /** What `where` is here, nothing too; a text that cannot be read throws. Left out: everything. */
  find(where: Where | undefined): Promise<Found> {
    const key = expressionKey(where);
    let found = this.#found.get(key);
    if (!found) this.#found.set(key, (found = this.#find(where)));
    return found;
  }

  /** Whether it names a structure by a viewer's number, which a page must not: it would follow what was shown before. */
  isNumbered(where: Where | undefined): boolean {
    // ("#1: ligand", as a viewer's description has it, beside ChimeraX's own)
    if (typeof where === 'string')
      return /^\s*#\d[\d.]*\s*(?::\s|$)/.test(where) || this.#targets.readsNumbers(this.#targets.read(where).select);
    if (Array.isArray(where)) return where.some((w) => this.isNumbered(w));
    return !!where && 'around' in where && this.isNumbered(where.around);
  }

  async #find(where: Where | undefined): Promise<Found> {
    if (where === undefined) return { ...(await this.#at({ all: true })), selector: 'all' };
    const { select, structures } = this.#read(where);
    const found = await this.#at(select);
    if (Array.isArray(structures) && !structures.includes(this.ref))
      return { address: select, selector: 'all', loci: SE.Loci.none(this.structure), isElsewhere: true };
    const word = typeof where === 'string' ? where.trim().toLowerCase() : '';
    const selector = Words.has(word) ? word : (rowsOf(where, this.structure) ?? this.#molql(select));
    return { ...found, selector };
  }

  async #at(address: Address): Promise<{ address: Address; loci: Loci }> {
    const target: Target = { structures: [this.ref], select: address };
    await this.#targets.prepare(target);
    const loci = toLoci(this.plugin, this.#targets.resolve(target)).get(this.ref);
    return { address, loci: loci ?? SE.Loci.none(this.structure) };
  }

  /** `where` as a command takes it: of this structure, unless it names another. */
  target(where: Where): Target {
    return { structures: [this.ref], ...this.#read(where) };
  }

  /** A place read as a command's target is (plugin › Targets › Places), its texts and structures the page's. */
  #read(where: Where): Target {
    const targets = this.#targets;
    return whereTarget(where, {
      // what a person has selected is no part of what a page says: written down as it is now
      text: (text) => {
        const target = targets.read(text);
        return targets.snapshot({ ...target, structures: target.structures ?? [this.ref] });
      },
      place: placeAddress,
      named: (structure) => this.#named(structure),
      current: () => [this.ref],
    });
  }

  #named(name: string): string[] {
    const { structures } = this;
    const own = structures.filter((s) => s.ref === name || s.name === name);
    const found = own.length ? own : structures.filter((s) => s.entry && entryKey(s.entry) === entryKey(name));
    if (found.length) return found.map((s) => s.ref);
    const there = structures
      .map((s) =>
        s.name ? `'${s.name}'${s.entry ? ` (${nameInWords(s.entry)})` : ''}` : s.entry && nameInWords(s.entry),
      )
      .filter(Boolean);
    throw refused(
      `there is no structure '${name.slice(0, 40)}'${there.length ? `, there is ${there.join(', ')}` : ''}`,
    );
  }

  #molql(address: Address): Selector {
    return { molql: this.#targets.compile(address, this.ref) };
  }

  /**
   * The first copy of a place that symmetry makes several of (a label, a focus and a measurement are of one), or of
   * `copy` where it is there.
   */
  one(found: Found, copy?: string): Found {
    const { loci } = found;
    const copies = copiesOf(loci);
    if (!copies.size) return found;
    const id = copy !== undefined && copies.has(copy) ? copy : copies.values().next().value!;
    const elements = loci.elements.filter((e) => e.unit.conformation.operator.instanceId === id);
    const address: Address = { combine: 'intersect', of: [found.address, { expression: inCopy(id) }] };
    const only = SE.Loci(this.structure, elements);
    return { address, loci: only, selector: residueRow(only) ?? this.#molql(address) };
  }

  /** `found` as a position: of a primitive, which takes one row or MolQL, no word and no list. */
  position({ selector, loci, address }: Found): Selector {
    const isOne = typeof selector === 'object' && !Array.isArray(selector);
    return isOne ? selector : (residueRow(loci) ?? this.#molql(address));
  }
}

const inCopy = (id: string) =>
  MS.struct.generator.atomGroups({ 'chain-test': MS.core.rel.eq([MS.acp('instanceId'), id]) }) as never;

/** The names of the copies a place is in, in the assembly's order; none where nothing of it is a copy. */
export function copiesOf(loci: Loci): ReadonlySet<string> {
  const out = new Set<string>();
  if (!loci.elements.some((e) => isCopy(loci.structure, e.unit))) return out;
  for (const e of loci.elements) out.add(e.unit.conformation.operator.instanceId);
  return out;
}

/** Whether any residue has an insertion code: a row's numbers are then not a place's (52 is not 52A). */
function hasInsertions(structure: Structure): boolean {
  return structure.models.some((m) => {
    const codes = m.atomicHierarchy.residues.pdbx_PDB_ins_code;
    if (!codes.isDefined) return false;
    for (let i = 0; i < codes.rowCount; i++) if (codes.value(i)) return true;
    return false;
  });
}

const namesStructure = (where: Where): boolean =>
  Array.isArray(where) ? where.some(namesStructure) : typeof where === 'object' && 'structure' in where;

/** Places as a document's rows, where those say the same. */
function rowsOf(where: Where, structure: Structure): Row | readonly Row[] | undefined {
  if (typeof where === 'string') return undefined;
  if (Array.isArray(where)) {
    // (one of another structure is no row of this one: the list is each structure's own)
    if (where.some(namesStructure)) return undefined;
    const rows = where.map((p) => rowsOf(p, structure));
    return rows.length && rows.every((r) => r) ? (rows as (Row | readonly Row[])[]).flat() : undefined;
  }
  if ('around' in where || isMolQL(where)) return undefined;
  const given = Object.fromEntries(Object.entries(where).filter(([k, v]) => v !== undefined && k !== 'structure'));
  if (!Object.keys(given).length) return undefined;
  const p = readPlace(given as Place) as Place;
  // (one of an atom's places has no name in a row)
  if (p.alt !== undefined) return undefined;
  if (!p.residues && !Object.keys(p).some((k) => PlaceRow[k])) return p as Row;
  if (p.insertion === undefined && (p.residue !== undefined || p.residues) && hasInsertions(structure))
    return undefined;
  const row: Row = {};
  for (const [k, v] of Object.entries(p)) if (PlaceRow[k]) row[PlaceRow[k]] = v as string | number;
  if (!p.residues) return row;
  const spans = residueSpans(p.residues);
  if (spans.some((s) => s.from.ins || s.to.ins)) return undefined;
  const rows = spans.map(({ from, to }) =>
    from.seq === to.seq
      ? { ...row, auth_seq_id: from.seq }
      : { ...row, beg_auth_seq_id: from.seq, end_auth_seq_id: to.seq },
  );
  return rows.length === 1 ? rows[0] : rows;
}
const PlaceRow: Readonly<Record<string, string>> = {
  chain: 'auth_asym_id',
  residue: 'auth_seq_id',
  insertion: 'pdbx_PDB_ins_code',
  name: 'label_comp_id',
  atom: 'auth_atom_id',
  copy: 'instance_id',
};

// --- Of the atoms ---------------------------------------------------------------------------------------------------

export function* atomsOf(loci: Loci): Iterable<SE.Location<Unit.Atomic>> {
  const l = SE.Location.create(loci.structure) as SE.Location<Unit.Atomic>;
  for (const { unit, indices } of loci.elements) {
    if (!Unit.isAtomic(unit)) continue;
    l.unit = unit;
    for (let i = 0, n = OrderedSet.size(indices); i < n; i++) {
      l.element = unit.elements[OrderedSet.getAt(indices, i)];
      yield l;
    }
  }
}

function rowOf(l: SE.Location<Unit.Atomic>): Row {
  const row: Row = { label_asym_id: P.chain.label_asym_id(l), auth_seq_id: P.residue.auth_seq_id(l) };
  const seq = P.residue.label_seq_id(l);
  if (seq) row.label_seq_id = seq;
  const insertion = P.residue.pdbx_PDB_ins_code(l);
  if (insertion) row.pdbx_PDB_ins_code = insertion;
  row.label_comp_id = P.atom.label_comp_id(l);
  if (isCopy(l.structure, l.unit)) row.instance_id = l.unit.conformation.operator.instanceId;
  return row;
}

const residueKey = (l: SE.Location<Unit.Atomic>) => `${l.unit.id}:${l.unit.residueIndex[l.element]}`;

/** The row of the whole residue the atoms are, if they are one. */
function residueRow(loci: Loci): Row | undefined {
  const first = atomsOf(loci)[Symbol.iterator]().next().value as SE.Location<Unit.Atomic> | undefined;
  if (!first || loci.elements.length !== 1) return undefined;
  const row = rowOf(first);
  const key = residueKey(first);
  const { unit } = first;
  let n = 0;
  for (const l of atomsOf(loci)) {
    if (residueKey(l) !== key) return undefined;
    n++;
  }
  const residue = unit.residueIndex[unit.elements[OrderedSet.getAt(loci.elements[0].indices, 0)]];
  let whole = 0;
  for (let i = 0; i < unit.elements.length; i++) if (unit.residueIndex[unit.elements[i]] === residue) whole++;
  return n === whole ? row : undefined;
}

/** Each residue of the place once, by the copies' first: its row and what a paper calls it (`ARG 111`). */
export function residuesOf(loci: Loci): { readonly row: Row; readonly name: string; readonly place: Place }[] {
  const out: ReturnType<typeof residuesOf> = [];
  let last = '';
  for (const l of atomsOf(loci)) {
    const key = residueKey(l);
    if (key === last) continue;
    last = key;
    const row = rowOf(l);
    const insertion = P.residue.pdbx_PDB_ins_code(l);
    const place: Place = {
      chain: P.chain.auth_asym_id(l),
      residue: P.residue.auth_seq_id(l),
      ...(insertion ? { insertion } : {}),
      name: String(row.label_comp_id),
    };
    out.push({ row, name: `${nameInWords(place.name!)} ${place.residue}${nameInWords(insertion)}`, place });
  }
  return out;
}

/** The one atom of a place, as a row that is it and no other; else the atoms' names, some of them. */
export function oneAtom(loci: Loci): Row | readonly string[] {
  const names = new Map<string, Row>();
  for (const l of atomsOf(loci)) {
    const atom = P.atom.label_atom_id(l);
    const key = `${residueKey(l)}:${atom}`;
    // (an atom in two places at once, by its alternate locations: the first of them, by its number)
    if (names.has(key)) continue;
    names.set(key, {
      ...rowOf(l),
      auth_asym_id: P.chain.auth_asym_id(l),
      label_atom_id: atom,
      ...(P.atom.label_alt_id(l) ? { atom_id: P.atom.id(l) } : {}),
    });
    if (names.size > 6) break;
  }
  if (names.size === 1) {
    const { auth_asym_id: _, ...row } = names.values().next().value!;
    return row;
  }
  const atoms = [...names.values()];
  const isOneChain = new Set(atoms.map((r) => r.auth_asym_id)).size < 2;
  return atoms.map(
    (r) =>
      `${isOneChain ? '' : `chain ${nameInWords(String(r.auth_asym_id))} `}${nameInWords(String(r.label_comp_id))} ${r.auth_seq_id}${nameInWords(String(r.pdbx_PDB_ins_code ?? ''))} ${nameInWords(String(r.label_atom_id))}`,
  );
}

// --- What was loaded ------------------------------------------------------------------------------------------------

export async function infoOf(plugin: StructPlugin, places: Places): Promise<StructureInfo> {
  const { ref, structure } = places;
  const [polymer, ligand] = await Promise.all([places.find('polymer'), places.find('ligand')]);
  const chains = new Set<string>();
  const l = SE.Location.create(structure);
  for (const { unit, indices } of polymer.loci.elements) {
    l.unit = unit;
    l.element = unit.elements[OrderedSet.getAt(indices, 0)];
    chains.add(P.chain.auth_asym_id(l));
  }
  const copy = copiesOf(ligand.loci).values().next().value;
  const ligands = new Map<string, Place>();
  for (const { place } of isEmpty(ligand.loci) ? [] : residuesOf(places.one(ligand, copy).loci))
    ligands.set(JSON.stringify(place), place);
  return Object.freeze({
    ref,
    label: plugin.models.scene.get(ref)?.label ?? ref,
    chains: [...chains].map((chain) => ({ chain })),
    ligands: [...ligands.values()],
    copies: [...copiesOf(SE.Loci.all(structure))],
    models: modelCount(structure),
  });
}

const modelCount = (structure: Structure): number => {
  const model = structure.models[0];
  return (model && Model.TrajectoryInfo.get(model).size) || structure.models.length;
};
