/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one reading of a "where" given as data (plugin › Targets › Places): a place, what is around one, MolQL or a list
// of those, as a `Target`. What a command's target takes, and a page's part (`@molstar/parts-extension`), which reads
// texts and names of structures its own way (`WhereReading`).

import { shortPdbId } from '@molstar/core/util/pdb-id';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { sortedExpression } from '@molstar/struct-query-language/language/key';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import { nameInWords, oneLine, plainText } from '../security/text.js';
import { expressionProblem } from './molscript.js';
import type { Place, PlaceComponent } from './place.js';
import { PlaceKeys } from './place-names.js';
import type { Address, MolQL, Ref, ScriptExpression, Target, TargetInput, Where } from './types.js';
import { isMolQL, whereWords } from './where-words.js';

/** What a structure of the scene is called by. */
export interface NamedStructure {
  readonly ref: Ref;
  /** `1`; `1.2`, one of the models of a file (`#1.2`). */
  readonly number?: string;
  /** As the scene shows it, no two alike: "1CBS", "1CBS (2)". */
  readonly name?: string;
  /** What it was called as it was loaded, others like it. */
  readonly label?: string;
  readonly entry?: string;
}

const lower = (name: string | undefined) => (name ? shortPdbId(name).toLowerCase() : undefined);

/**
 * The structures `name` calls (plugin › Targets › Names of structures), the one reading for every command, target and
 * place: its ref, `#1` with every model of that file, its entry or its label in any case (all that have it), the name it
 * is shown by ("1CBS (2)"). None: there is none.
 */
export function structuresCalled(name: string, all: readonly NamedStructure[]): readonly Ref[] {
  const t = name.trim();
  const refs = (is: (s: NamedStructure) => boolean) => all.filter(is).map((s) => s.ref);
  const own = refs((s) => s.ref === t || `@${s.ref}` === t);
  if (own.length) return own;
  const number = /^#(\d+(?:\.\d+)*)$/.exec(t)?.[1];
  if (number) return refs((s) => s.number === number || !!s.number?.startsWith(`${number}.`));
  const called = lower(t);
  if (!called) return [];
  const alike = refs((s) => lower(s.entry) === called || lower(s.label) === called);
  return alike.length ? alike : refs((s) => lower(s.name) === called);
}

/** What names a structure and no other, short: its number; its ref where that is of several (the models of one file). */
export const ownName = ({ number, ref }: NamedStructure, all: readonly NamedStructure[]): string =>
  number && structuresCalled(`#${number}`, all).length === 1 ? `#${number}` : ref;

/**
 * Structures as a line says them, each as it can be written: `#1 1CBS, #2 2OCJ`. A name that several have is refused, so
 * it is said as no name to write: `#1 (one of 2 called 1CBS)`.
 */
export const structuresInWords = (all: readonly NamedStructure[]): string =>
  all
    .slice(0, MaxTold)
    .map((s) => {
      const name = s.name ?? s.entry ?? s.ref;
      const alike = structuresCalled(name, all).length;
      const own = ownName(s, all);
      if (alike > 1) return `${own} (one of ${alike} called ${nameInWords(name, 80)})`;
      return own === name ? own : `${own} ${nameInWords(name, 80)}`;
    })
    .join(', ') + (all.length > MaxTold ? ` and ${all.length - MaxTold} more` : '');
const MaxTold = 24;

/** The same by what names each alone: `#1 or #2`. */
const eachOf = (some: readonly NamedStructure[], all: readonly NamedStructure[], or: string): string => {
  const names = some.slice(0, MaxTold).map((s) => ownName(s, all));
  if (some.length > MaxTold) return `${names.join(', ')} and ${some.length - MaxTold} more`;
  return names.length < 2 ? names.join('') : `${names.slice(0, -1).join(', ')} ${or} ${names.at(-1)}`;
};

/**
 * Why a name that several have calls no one of them, with what to write: where one structure is meant the first is never
 * taken for it.
 */
export function sharedName(name: string, refs: readonly Ref[], all: readonly NamedStructure[]) {
  const alike = all.filter((s) => refs.includes(s.ref));
  return {
    message: codeMessage('struct.scene.ambiguous', { count: refs.length, what: 'structures', name: oneLine(name, 80) }),
    hint: `Write ${eachOf(alike, all, 'or')}`,
  };
}

/** That a target took all of the structures that `name` calls: `1CBS is 2 structures, #1 and #2`; none: it calls one. */
export function takesAll(name: string, all: readonly NamedStructure[]): string | undefined {
  const refs = structuresCalled(name, all);
  if (refs.length < 2) return undefined;
  const alike = all.filter((s) => refs.includes(s.ref));
  return `${nameInWords(name)} is ${alike.length} structures, ${eachOf(alike, all, 'and')}`;
}

/** What whoever reads a where brings: its texts, its structures. */
export interface WhereReading {
  /** A text of it, as a target. */
  text(text: string): Target;
  /** A place's atoms, its `structure` left out. */
  place(place: Place | PlaceComponent): Address;
  /** The structures a place's `structure` names; throws where there is none. */
  named(structure: string): readonly Ref[];
  /** The same for a `Target`'s `structures`, which may be of a structure that is gone: that one as it is. */
  refs?(structure: string): readonly Ref[];
  /** The structures of what names none. */
  current(): readonly Ref[];
}

const refused = (problem: string) =>
  codedError('struct.target.invalid-place', codeMessage('struct.target.invalid-place', { problem }));

const unreadable = (problem: string) => codedError('struct.target.unreadable', `Not a target: ${problem}`);

const AddressForms = [
  'all',
  'selection',
  'keyword',
  'address',
  'query',
  'expression',
  'bundle',
  'node',
  'per',
  'combine',
  'around',
  'live',
];
const TargetKeys: ReadonlySet<string> = new Set(['select', 'structures', 'label']);
const WhereKeys: ReadonlySet<string> = new Set([...PlaceKeys, 'around', 'radius', 'head', 'args']);
const Current = (MS.internal.generator.current().head as { name: string }).name;

/**
 * Whether an object is a `Target` or a where, by its own keys: a `Target` has its `select`, a where never a key of a
 * `Target`. Of both, or of neither: why it is refused, with the line to write.
 */
export function kindOfInput(input: object): 'target' | 'where' | { readonly problem: string } {
  if (Array.isArray(input)) return 'where';
  const keys = Object.keys(input);
  const ofTarget = keys.find((k) => TargetKeys.has(k));
  const ofWhere = keys.find((k) => WhereKeys.has(k));
  if (ofTarget && ofWhere)
    return {
      problem: `'${ofWhere}' is of a place and '${ofTarget}' of a target: write the place alone, { chain: 'A', residue: 45, structure: '1CBS' }, or { structures, select }`,
    };
  if ('select' in input) return 'target';
  if (ofWhere) return 'where';
  const known = keys.length ? `it has ${keys.slice(0, 4).join(', ')}` : 'it is empty';
  return {
    problem: `${known}: write a text, 'ligand', a place, { chain: 'A', residue: 45 }, what is around one, { around: 'ligand', radius: 5 }, or a list of those`,
  };
}

function expressionOf(where: MolQL): ScriptExpression {
  const problem = expressionProblem(where);
  if (problem)
    throw refused(
      `${problem}${/a value/.test(problem) ? ": it goes into a test, MS.struct.generator.atomGroups({ 'residue-test': … })" : ''}`,
    );
  if (JSON.stringify(where).includes(Current)) throw refused("What is selected is a text: 'selection'");
  // (in one order of its fields: an equal one is the same picture)
  return sortedExpression(where) as ScriptExpression;
}

/** A list as one address: a union, of each structure its own where the members name several. */
function listOf(all: readonly Target[], reading: WhereReading): Target {
  const union = (of: readonly Address[]): Address => (of.length === 1 ? of[0] : { combine: 'union', of });
  if (!all.some((t) => Array.isArray(t.structures))) return { select: union(all.map((t) => t.select)) };
  const refs = (t: Target) => (Array.isArray(t.structures) ? (t.structures as readonly Ref[]) : reading.current());
  const by = new Map<Ref, Address[]>();
  for (const t of all)
    for (const ref of refs(t)) {
      const of = by.get(ref);
      if (of) of.push(t.select);
      else by.set(ref, [t.select]);
    }
  const structures = [...by.keys()];
  if (structures.length === 1) return { structures, select: union(by.get(structures[0])!) };
  return { structures, select: { per: Object.fromEntries([...by].map(([ref, of]) => [ref, union(of)])) } };
}

function read(where: Where, reading: WhereReading): Target {
  if (typeof where === 'string') return reading.text(where);
  if (Array.isArray(where))
    return listOf(
      (where as readonly Where[]).map((w) => read(w, reading)),
      reading,
    );
  if (typeof where !== 'object' || where === null)
    throw refused(`${String(where)} is none: { chain: 'A', residue: 45 }`);
  if (isMolQL(where)) return { select: { expression: expressionOf(where) } };
  const kind = kindOfInput(where);
  if (typeof kind === 'object') throw refused(kind.problem);
  if (kind === 'target') throw refused('a target is no place in one: write what is in its `select`');
  if ('around' in where) {
    const more = Object.keys(where).find((k) => k !== 'around' && k !== 'radius');
    if (more) throw refused(`what is around a place has no '${more}': { around: 'ligand', radius: 5 }`);
    if (!(where.radius > 0 && where.radius < Infinity))
      throw refused(`radius: ${where.radius} is none: how far around it, in Å, as 5`);
    const of = read(where.around, reading);
    const around = (a: Address): Address => ({ around: a, radius: where.radius, wholeResidues: true });
    const select =
      'per' in of.select
        ? { per: Object.fromEntries(Object.entries(of.select.per).map(([ref, a]) => [ref, around(a)])) }
        : around(of.select);
    return { ...(of.structures ? { structures: of.structures } : {}), select };
  }
  const { structure, ...place } = where as Place;
  if (structure === undefined) return { select: reading.place(place) };
  const structures = reading.named(String(structure));
  // (nothing but its structure: all of that)
  const isAll = Object.values(place).every((v) => v === undefined);
  return { structures, select: isAll ? { all: true } : reading.place(place) };
}

/** `where` as a target, with its words: a text as `reading` has it, the rest checked before anything runs. */
export function whereTarget(where: Where, reading: WhereReading): Target {
  const target = read(where, reading);
  return typeof where === 'string' ? target : { ...target, label: whereWords(where) };
}

/** An input that is no text: a `Target` as it is, a where read. */
export function readTargetData(input: Exclude<TargetInput, string>, reading: WhereReading): Target {
  if (typeof input !== 'object' || input === null) throw unreadable(`${String(input)} is none: write a text, 'ligand'`);
  const kind = kindOfInput(input);
  if (typeof kind === 'object') throw unreadable(kind.problem);
  if (kind === 'where') return whereTarget(input as Where, reading);
  const { select } = input as Target;
  if (typeof select === 'string')
    throw unreadable(`a text is a target as it is: write '${plainText(select, 80).text}'`);
  if (!select || typeof select !== 'object' || !AddressForms.some((k) => k in select))
    throw unreadable(
      `its select is one of ${AddressForms.join(', ')}; a place is a target as it is: { chain: 'A', residue: 45 }`,
    );
  checkExpressions(select);
  return withRefs(input as Target, reading);
}

/** A `Target` whose structures are called by their names, by their refs; as it is where they already are. */
function withRefs(target: Target, { refs }: WhereReading): Target {
  const { structures, select } = target;
  if (!refs || !Array.isArray(structures)) return target;
  const now = [...new Set((structures as readonly string[]).flatMap((s) => refs(s)))];
  const isSame = now.length === structures.length && now.every((ref, i) => ref === structures[i]);
  if (isSame) return target;
  const per =
    'per' in select && Object.fromEntries(Object.entries(select.per).flatMap(([s, a]) => refs(s).map((r) => [r, a])));
  return { ...target, structures: now, ...(per ? { select: { per } } : {}) };
}

/** Throws at an expression of `address`, wherever it is in it, that would run into an engine error. */
function checkExpressions(address: Address): void {
  if (typeof address !== 'object' || address === null) return;
  if ('expression' in address) expressionOf(address.expression as unknown as MolQL);
  if ('of' in address && Array.isArray(address.of)) address.of.forEach(checkExpressions);
  if ('around' in address) checkExpressions(address.around as Address);
  if ('per' in address) Object.values(address.per).forEach(checkExpressions);
}
