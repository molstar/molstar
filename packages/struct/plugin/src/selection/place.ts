/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A place in a structure as plain data (plugin › Targets › Places): out of a pick, in the author's numbers and in the
// file's (MolViewSpec's names), and in again as a target.

import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import { residueRangeTest } from '@molstar/struct-query-language/language/residue-range';
import { shortPdbId } from '@molstar/core/util/pdb-id';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { codedError } from '../reporting/errors.js';
import { codeMessage } from '../reporting/codes.js';
import { ComponentFields, PlaceFields } from './place-names.js';
import { onScene, structureRef } from './pick.js';
import type { Address, Ref, ScriptExpression, Target } from './types.js';
import { oneLine } from '../security/text.js';
import { type NamedStructure, structuresCalled, structuresInWords } from './where.js';
import { isCopy } from './words.js';

/** Residues from one to another, both in it; as text with insertion codes too (`'52A-54'`). */
export type ResidueRange = { readonly from: number; readonly to: number } | string;

/** A place in the numbers a paper has (the author's); what is left out is not asked for. */
export interface Place {
  readonly chain?: string;
  readonly residue?: number;
  /** Several: a list is those (`[45, 60, 72]`), a range its two ends, both in it (`{ from: 45, to: 60 }`, `'45-60'`). */
  readonly residues?: ResidueRange | readonly (number | ResidueRange)[];
  /** The residue's insertion code (`residue: 52, insertion: 'A'`). */
  readonly insertion?: string;
  /** The residue's name: `ARG`, `REA`. */
  readonly name?: string;
  readonly atom?: string;
  /** Which of an atom's places where the file has several (its alternate location, `A`); none: all of them. */
  readonly alt?: string;
  /** One copy of a chain an assembly has several of (`ASM-2`); none: every copy. */
  readonly copy?: string;
  /** The structure's entry (`1CBS`), or its scene ref (what a pick says of an entry loaded twice); none: the current ones. */
  readonly structure?: string;
}

/** A place in the file's own names, as MolViewSpec writes them (a `component`'s selector). */
export interface PlaceComponent {
  readonly label_entity_id?: string;
  readonly label_asym_id?: string;
  readonly auth_asym_id?: string;
  readonly label_seq_id?: number;
  readonly auth_seq_id?: number;
  readonly pdbx_PDB_ins_code?: string;
  readonly beg_label_seq_id?: number;
  readonly end_label_seq_id?: number;
  readonly beg_auth_seq_id?: number;
  readonly end_auth_seq_id?: number;
  readonly label_comp_id?: string;
  readonly auth_comp_id?: string;
  readonly label_atom_id?: string;
  readonly auth_atom_id?: string;
  readonly type_symbol?: string;
  /** The atom's number in the file: of an atom in several places at once, the one picked. */
  readonly atom_id?: number;
  readonly instance_id?: string;
}

/** What was picked, said twice: the author's numbers and the file's. */
export interface PickedPlace {
  readonly at: Place;
  readonly component: PlaceComponent;
}

const short = (id: string) => shortPdbId(id).toLowerCase();
const entryOf = (s: Structure) => s.models[0]?.entryId || undefined;

/** What names `structure` on the scene: its entry, or its ref (`own`) where another there is of the same entry. */
export function nameOf(engine: PluginContext, structure: Structure, own: Ref): string | undefined {
  const entry = entryOf(structure);
  if (!entry) return undefined;
  for (const { obj } of engine.state.data.cells.values()) {
    const other = PluginStateObject.Molecule.Structure.is(obj) ? obj.data : undefined;
    const name = other && entryOf(other);
    if (!name || short(name) !== short(entry)) continue;
    const ref = structureRef(engine, other);
    if (ref !== undefined && ref !== own) return own;
  }
  return entry;
}

/**
 * The place of a pick's atoms: as deep as they agree (an atom, else its residue, else its chain), of the first where
 * they do not; none for atoms outside the scene and for coarse units.
 */
export function placeOf(engine: PluginContext, picked: StructureElement.Loci): PickedPlace | undefined {
  const ref = structureRef(engine, picked.structure);
  if (ref === undefined) return undefined;
  const loci = onScene(engine, picked);
  const first = loci.elements[0];
  if (!first || !Unit.isAtomic(first.unit) || !OrderedSet.size(first.indices)) return undefined;
  const { unit, indices } = first;
  const n = OrderedSet.size(indices);
  const elementAt = (i: number) => unit.elements[OrderedSet.getAt(indices, i)];
  const one = loci.elements.length === 1;
  const l = StructureElement.Location.create(loci.structure, unit, elementAt(0));
  const structure = nameOf(engine, loci.structure, ref);
  const copy = isCopy(loci.structure, unit) ? unit.conformation.operator.instanceId : undefined;
  const at: { -readonly [K in keyof Place]: Place[K] } = { chain: P.chain.auth_asym_id(l) };
  const component: { -readonly [K in keyof PlaceComponent]: PlaceComponent[K] } = {
    label_asym_id: P.chain.label_asym_id(l),
    auth_asym_id: P.chain.auth_asym_id(l),
  };
  // sorted by element, so the first and the last tell
  if (one && unit.residueIndex[elementAt(0)] === unit.residueIndex[elementAt(n - 1)]) {
    at.residue = P.residue.auth_seq_id(l);
    const insertion = P.residue.pdbx_PDB_ins_code(l);
    if (insertion) at.insertion = component.pdbx_PDB_ins_code = insertion;
    at.name = component.label_comp_id = P.atom.label_comp_id(l);
    const seq = P.residue.label_seq_id(l);
    if (seq) component.label_seq_id = seq;
    component.auth_seq_id = at.residue;
    if (n === 1) {
      at.atom = P.atom.auth_atom_id(l);
      component.label_atom_id = P.atom.label_atom_id(l);
      const alt = P.atom.label_alt_id(l);
      if (alt) {
        at.alt = alt;
        component.atom_id = P.atom.id(l);
      }
    }
  }
  if (copy) at.copy = component.instance_id = copy;
  if (structure) at.structure = structure;
  return { at, component };
}

const eq = (name: Parameters<typeof MS.ammp>[0], value: string | number) => MS.core.rel.eq([MS.ammp(name), value]);
const all = (tests: readonly Expression[]) =>
  tests.length === 1 ? tests[0] : MS.core.logic.and(tests as Expression[]);

const invalid = (problem: string, field?: string) => {
  const code = 'struct.target.invalid-place';
  return codedError(code, codeMessage(code, { problem }), undefined, undefined, field ? { field } : undefined);
};

interface ResidueEnd {
  readonly seq: number;
  readonly ins: string;
}
/** Residues read: one (`from` is `to`), or from one to another. */
export interface ResidueSpan {
  readonly from: ResidueEnd;
  readonly to: ResidueEnd;
}

const End = String.raw`(-?\d+)([A-Za-z]?)`;
const OneResidue = new RegExp(`^${End}$`);
const Residues = new RegExp(`^${End}(?:\\s*[-:–]\\s*${End})?$`);
const shown = (v: unknown) =>
  typeof v === 'string' ? `'${v.slice(0, 40)}'` : (JSON.stringify(v) ?? String(v)).slice(0, 40).replaceAll('"', "'");
const isNumber = (v: unknown): v is number => typeof v === 'number' && Number.isInteger(v);

function residueOf(v: unknown): ResidueEnd {
  if (isNumber(v)) return { seq: v, ins: '' };
  const text = typeof v === 'string' ? OneResidue.exec(v.trim()) : undefined;
  if (text) return { seq: +text[1], ins: text[2].toUpperCase() };
  const [from, to] = Array.isArray(v) ? v : [];
  throw invalid(
    isNumber(from)
      ? `'residue' is one: write residues: ${shown(v)} for those${isNumber(to) && to > from ? `, residues: { from: ${from}, to: ${to} } for the range` : ''}`
      : Residues.test(String(v))
        ? `'residue' is one: write residues: ${shown(v)}`
        : `residue: ${typeof v === 'number' ? v : shown(v)} is no number: { residue: 45 }`,
    'residue',
  );
}

function spanOf(v: unknown): ResidueSpan {
  if (isNumber(v)) return { from: { seq: v, ins: '' }, to: { seq: v, ins: '' } };
  if (typeof v === 'object' && v !== null && 'from' in v && 'to' in v)
    return { from: residueOf(v.from), to: residueOf(v.to) };
  const text = typeof v === 'string' ? Residues.exec(v.trim()) : undefined;
  if (text) {
    const from = { seq: +text[1], ins: text[2].toUpperCase() };
    return { from, to: text[3] === undefined ? from : { seq: +text[3], ins: text[4].toUpperCase() } };
  }
  throw invalid(
    `residues: ${typeof v === 'number' ? v : shown(v)} is none: those of a list, [45, 60, 72], or a range, { from: 45, to: 60 }`,
    'residues',
  );
}

/** The residues of `residues`, in its order. */
export function residueSpans(residues: NonNullable<Place['residues']>): readonly ResidueSpan[] {
  return Array.isArray(residues) ? residues.map(spanOf) : [spanOf(residues)];
}

/** A number written as text is that number: what a form gives. */
function numbersRead<T extends Place | PlaceComponent>(place: T): T {
  const out: Record<string, unknown> = { ...place };
  for (const [k, v] of Object.entries(place)) {
    if (v === undefined) continue;
    if (k === 'residue') {
      const { seq, ins } = residueOf(v);
      out.residue = seq;
      if (ins && out.insertion === undefined) out.insertion = ins;
    } else if (NumberFields.has(k)) {
      const n = typeof v === 'string' && /^\s*-?\d+\s*$/.test(v) ? Number(v) : v;
      if (!isNumber(n)) throw invalid(`${k}: ${typeof v === 'number' ? v : shown(v)} is no number`, k);
      out[k] = n;
    } else if (typeof v === 'number') out[k] = String(v);
    else if (k !== 'residues' && typeof v !== 'string') throw invalid(`${k}: ${shown(v)} is no text`, k);
  }
  return out as T;
}
const NumberFields: ReadonlySet<string> = new Set([
  'label_seq_id',
  'auth_seq_id',
  'beg_label_seq_id',
  'end_label_seq_id',
  'beg_auth_seq_id',
  'end_auth_seq_id',
  'atom_id',
]);

function testsOf(p: Place & PlaceComponent) {
  const entity: Expression[] = [];
  const chain: Expression[] = [];
  const residue: Expression[] = [];
  const atom: Expression[] = [];
  if (p.label_entity_id !== undefined) entity.push(eq('label_entity_id', p.label_entity_id));
  const auth = p.chain ?? p.auth_asym_id;
  if (auth !== undefined) chain.push(eq('auth_asym_id', auth));
  if (p.label_asym_id !== undefined) chain.push(eq('label_asym_id', p.label_asym_id));
  const copy = p.copy ?? p.instance_id;
  if (copy !== undefined) chain.push(MS.core.rel.eq([MS.acp('instanceId'), copy]));
  // a number alone is that residue, never its insertions (52, not 52A): what a click of it says
  if (p.residue !== undefined) residue.push(eq('auth_seq_id', p.residue), eq('pdbx_PDB_ins_code', p.insertion ?? ''));
  if (p.residues) {
    // (a number of a list is that residue alone, as `residue` is; a range has the insertions in it)
    const tests = residueSpans(p.residues).map(({ from, to }) =>
      from.seq === to.seq && from.ins === to.ins
        ? all([eq('auth_seq_id', from.seq), eq('pdbx_PDB_ins_code', from.ins)])
        : residueRangeTest(from, to, true),
    );
    residue.push(tests.length === 1 ? tests[0] : MS.core.logic.or(tests));
  }
  if (p.auth_seq_id !== undefined) residue.push(eq('auth_seq_id', p.auth_seq_id));
  if (p.label_seq_id !== undefined) residue.push(eq('label_seq_id', p.label_seq_id));
  if (p.pdbx_PDB_ins_code !== undefined) residue.push(eq('pdbx_PDB_ins_code', p.pdbx_PDB_ins_code));
  for (const name of ['label_seq_id', 'auth_seq_id'] as const) {
    const [from, to] = [p[`beg_${name}`], p[`end_${name}`]];
    if (from !== undefined) residue.push(MS.core.rel.gre([MS.ammp(name), from]));
    if (to !== undefined) residue.push(MS.core.rel.lte([MS.ammp(name), to]));
  }
  // (a position with two components: the atoms of the one named)
  const comp = p.name ?? p.label_comp_id;
  if (comp !== undefined) atom.push(eq('label_comp_id', comp));
  if (p.auth_comp_id !== undefined) atom.push(eq('auth_comp_id', p.auth_comp_id));
  const name = p.atom ?? p.auth_atom_id;
  if (name !== undefined) atom.push(eq('auth_atom_id', name));
  if (p.label_atom_id !== undefined) atom.push(eq('label_atom_id', p.label_atom_id));
  if (p.alt !== undefined) atom.push(eq('label_alt_id', p.alt));
  if (p.atom_id !== undefined) atom.push(eq('id', p.atom_id));
  if (p.type_symbol !== undefined) atom.push(MS.core.rel.eq([MS.acp('elementSymbol'), MS.es(p.type_symbol)]));
  return {
    ...(entity.length ? { 'entity-test': all(entity) } : {}),
    ...(chain.length ? { 'chain-test': all(chain) } : {}),
    ...(residue.length ? { 'residue-test': all(residue) } : {}),
    ...(atom.length ? { 'atom-test': all(atom) } : {}),
  };
}

/**
 * A place as it is read: one kind of names, its numbers numbers (`residue: '111'`, `'52A'`). Mixed, unknown or none at
 * all is refused.
 */
export function readPlace<T extends Place | PlaceComponent>(place: T): T {
  if (typeof place !== 'object' || place === null || Array.isArray(place))
    throw invalid("it is no object: { chain: 'A', residue: 45 }");
  const given = Object.keys(place).filter((k) => (place as Record<string, unknown>)[k] !== undefined);
  const known = new Set<string>([...PlaceFields, ...ComponentFields]);
  const unknown = given.find((k) => !known.has(k));
  if (unknown) throw invalid(`it has no '${unknown}'; it has ${PlaceFields.join(', ')}`, unknown);
  const [mine, files] = [PlaceFields, ComponentFields].map((names) =>
    given.find((k) => k !== 'structure' && (names as readonly string[]).includes(k)),
  );
  if (mine && files) throw invalid(`'${mine}' and '${files}' are of two kinds of names: write one kind`, files);
  // everything is asked for by name: a field that came out undefined must not color the whole structure
  if (!mine && !files) throw invalid('it names nothing');
  const p = numbersRead(place) as Place;
  if (p.insertion !== undefined && p.residue === undefined)
    throw invalid("'insertion' is a residue's: give its `residue`", 'insertion');
  if (p.residue !== undefined && p.residues)
    throw invalid("'residue' is one and 'residues' several: write one of them", 'residues');
  if (p.residues && !residueSpans(p.residues).length) throw invalid('its `residues` are none', 'residues');
  return p as T;
}

/** What a place selects, in whichever names it is written. */
export function placeAddress(place: Place | PlaceComponent): Address {
  return { expression: MS.struct.generator.atomGroups(testsOf(readPlace(place))) as ScriptExpression };
}

/** The structures a place's `structure` names (`structuresCalled`). One that is not there is refused. */
export function structuresNamed(structure: string, structures: readonly NamedStructure[]): readonly Ref[] {
  const refs = structuresCalled(structure, structures);
  if (refs.length) return refs;
  throw invalid(
    `there is no structure '${oneLine(structure, 80)}'${structures.length ? `, there is ${structuresInWords(structures)}` : ''}`,
    'structure',
  );
}

/** A place as a target of `structures` (the scene's): the ones it names, else the current ones. */
export function placeTarget(place: Place | PlaceComponent, structures: readonly NamedStructure[]): Target {
  const select = placeAddress(place);
  const { structure } = place as Place;
  return structure === undefined ? { select } : { structures: structuresNamed(structure, structures), select };
}
