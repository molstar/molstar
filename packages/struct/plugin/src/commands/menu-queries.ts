/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's queries in the command menu (plugin › Commands › Generated, the selection's queries): v5's selection
// queries by category under Select, each a generated command running `selection.set` with the group's shared Mode. The
// keyword registry's by kind (Type, Structure, Rings and bridges, Manipulate), the amino acids and nucleotides (v5's
// lists, greyed with why where no current structure has them), the elements the current structures hold, and each
// part's keywords under its own title. Each says on its highlighted row what it selects (By chain's count).

import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { ElementNames } from '@molstar/model/model/structure/model/properties/atomic/types';
import type { Model } from '@molstar/model/model/structure/model/model';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { CommandGroup } from '@molstar/ui/commands/types';
import { BuiltInKeywords } from '../selection/keywords.js';
import type { ScriptExpression, Target, TargetKeyword } from '../selection/types.js';
import type { GeneratedPrefix } from './menu-generated.js';

/** The queries' declared prefixes: a keyword's name, a residue's component id, an element's symbol. */
export const QueryGenerated: readonly GeneratedPrefix[] = [
  { prefix: 'selection.set.keyword', key: /^[a-z0-9][a-z0-9-]*$/ },
  { prefix: 'selection.set.residue', key: /^[A-Z0-9]{1,5}$/ },
  { prefix: 'selection.set.element', key: /^[A-Z]{1,2}$/ },
];

/** The built-in keywords by group (v5's categories); a built-in one listed nowhere goes under Type. */
const KeywordGroups: readonly (readonly [id: string, title: string, names: readonly string[]])[] = [
  [
    'select.type',
    'Type',
    [
      'polymer',
      'protein',
      'nucleic',
      'ligand',
      'ligand-with-connected',
      'water',
      'ion',
      'lipid',
      'branched',
      'coarse',
      'non-standard',
      'hydrogens',
    ],
  ],
  ['select.structure', 'Structure', ['helix', 'sheet', 'backbone', 'sidechain', 'sidechain-with-trace', 'trace']],
  ['select.rings', 'Rings and bridges', ['ring', 'aromatic-ring', 'disulfide-bridge', 'nos-bridge']],
  [
    'select.manipulate',
    'Manipulate',
    [
      'surroundings',
      'surrounding-ligands',
      'surrounding-atoms',
      'complement',
      'covalently-bonded',
      'covalently-or-metallic-bonded',
      'bonded-component',
      'whole-residues',
    ],
  ],
];

/** v5's amino acids (`AminoAcidSelectionQueries`), by name. */
const AminoAcids: readonly (readonly [codes: readonly string[], name: string])[] = [
  [['ALA'], 'Alanine'],
  [['ARG'], 'Arginine'],
  [['ASN'], 'Asparagine'],
  [['ASP'], 'Aspartic acid'],
  [['CYS'], 'Cysteine'],
  [['GLN'], 'Glutamine'],
  [['GLU'], 'Glutamic acid'],
  [['GLY'], 'Glycine'],
  [['HIS'], 'Histidine'],
  [['ILE'], 'Isoleucine'],
  [['LEU'], 'Leucine'],
  [['LYS'], 'Lysine'],
  [['MET'], 'Methionine'],
  [['PHE'], 'Phenylalanine'],
  [['PRO'], 'Proline'],
  [['PYL'], 'Pyrrolysine'],
  [['SEC'], 'Selenocysteine'],
  [['SER'], 'Serine'],
  [['THR'], 'Threonine'],
  [['TRP'], 'Tryptophan'],
  [['TYR'], 'Tyrosine'],
  [['UNK'], 'Unknown amino acid'],
  [['VAL'], 'Valine'],
];

/** v5's nucleotides (`NucleicBaseSelectionQueries`): RNA's and DNA's together, by name. */
const Nucleotides: readonly (readonly [codes: readonly string[], name: string])[] = [
  [['A', 'DA'], 'Adenosine'],
  [['C', 'DC'], 'Cytidine'],
  [['G', 'DG'], 'Guanosine'],
  [['I', 'DI'], 'Inosine'],
  [['T', 'DT'], 'Thymidine'],
  [['U', 'DU'], 'Uridine'],
  [['N', 'DN'], 'Unknown nucleotide'],
];

/** A part's keywords under its own title (an extension's, a feature's beyond the built-in set). */
export interface KeywordSource {
  readonly id: string;
  readonly title: string;
  readonly keywords: readonly TargetKeyword[];
}

/** A query to make: its id, title, group and target; `residues` the component ids it needs (greyed without them). */
export interface QuerySpec {
  readonly id: string;
  readonly title: string;
  readonly group: string;
  readonly target: Target;
  /** Reads the live selection (Manipulate's): greyed while nothing is selected. */
  readonly ofSelection?: boolean;
  /** The component ids it selects: greyed with why where no current structure has one. */
  readonly residues?: readonly string[];
}

/** A keyword no known part adds (one registered later): its heading. */
export const MoreSource = { id: 'more', title: 'More' } as const;

/**
 * The groups, in the menu's order after Select's own: the keywords', then residues and elements, then the parts' and
 * More (a keyword registered later).
 */
export function queryGroups(sources: readonly KeywordSource[]): CommandGroup[] {
  const at = (id: string, title: string): CommandGroup => ({ id, title, parent: 'select' });
  const parts = sources.filter((s) => s.id !== MoreSource.id);
  return [
    ...KeywordGroups.slice(0, 3).map(([id, title]) => at(id, title)),
    at('select.amino-acid', 'Amino acid'),
    at('select.nucleotide', 'Nucleotide'),
    at('select.element', 'Element'),
    at(KeywordGroups[3][0], KeywordGroups[3][1]),
    ...parts.map((s) => at(`select.part.${s.id}`, s.title)),
    at(`select.part.${MoreSource.id}`, MoreSource.title),
  ];
}

/** "Polymer chains" → "polymer chains"; a word in capitals ("NOS bridges") kept. */
function lowerFirst(text: string): string {
  return /^[A-Z][a-z]/.test(text) ? text[0].toLowerCase() + text.slice(1) : text;
}

const keywordTarget = (name: string): Target => ({ select: { keyword: name } });

/** Atoms of these residue names (author component ids, as v5's). */
function residuesTarget(codes: readonly string[]): Target {
  const expression = MS.struct.generator.atomGroups({
    'residue-test': MS.core.set.has([MS.set(...codes), MS.ammp('auth_comp_id')]),
  }) as ScriptExpression;
  return { select: { expression } };
}

/** Atoms of an element. */
function elementTarget(symbol: string): Target {
  const expression = MS.struct.generator.atomGroups({
    'atom-test': MS.core.rel.eq([MS.acp('elementSymbol'), MS.es(symbol)]),
  }) as ScriptExpression;
  return { select: { expression } };
}

const KeywordKey = QueryGenerated[0].key!;

/** A keyword's query key: its name, else made from it (lower case, any other character `-`): never dropped. */
export function keywordKey(name: string): string {
  if (KeywordKey.test(name)) return name;
  return name
    .toLowerCase()
    .replace(/[^a-z0-9-]+/g, '-')
    .replace(/^-+|-+$/g, '');
}

/**
 * The keywords', amino acids' and nucleotides' queries (they follow nothing loaded); `taken` is told a keyword whose
 * key another already has (left out).
 */
export function fixedQueries(
  sources: readonly KeywordSource[],
  taken: (name: string, key: string) => void = () => {},
): QuerySpec[] {
  const out: QuerySpec[] = [];
  const builtIn = new Map(BuiltInKeywords.map((k) => [k.name, k]));
  const listed = new Map<string, string>();
  const keyword = (k: TargetKeyword, group: string) => {
    const key = keywordKey(k.name);
    const had = listed.get(key);
    if (had !== undefined) {
      if (had !== k.name) taken(k.name, key);
      return;
    }
    if (!KeywordKey.test(key)) {
      taken(k.name, key);
      return;
    }
    listed.set(key, k.name);
    out.push({
      id: `selection.set.keyword.${key}`,
      title: `Select ${lowerFirst(k.description)}`,
      group,
      target: keywordTarget(k.name),
      ...(k.ofSelection ? { ofSelection: true } : {}),
    });
  };
  for (const [group, , names] of KeywordGroups) {
    for (const name of names) {
      const k = builtIn.get(name);
      if (k) keyword(k, group);
    }
  }
  // a built-in keyword no group lists ('all' is Select all's)
  for (const k of BuiltInKeywords) if (k.name !== 'all') keyword(k, KeywordGroups[0][0]);
  for (const [codes, name] of AminoAcids) {
    out.push({
      id: `selection.set.residue.${codes[0]}`,
      title: `Select ${lowerFirst(name)} (${codes.join(', ')})`,
      group: 'select.amino-acid',
      target: residuesTarget(codes),
      residues: codes,
    });
  }
  for (const [codes, name] of Nucleotides) {
    out.push({
      id: `selection.set.residue.${codes[0]}`,
      title: `Select ${lowerFirst(name)} (${codes.join(', ')})`,
      group: 'select.nucleotide',
      target: residuesTarget(codes),
      residues: codes,
    });
  }
  for (const s of sources) for (const k of s.keywords) keyword(k, `select.part.${s.id}`);
  return out;
}

/** The elements the structures hold, by name ("Select iron (FE)"). */
export function elementQueries(structures: readonly Structure[]): QuerySpec[] {
  const symbols = new Set<string>();
  for (const s of structures) for (const e of s.uniqueElementSymbols) symbols.add(e);
  const ElementKey = QueryGenerated[2].key!;
  return [...symbols]
    .filter((e) => ElementKey.test(e))
    .map((e) => [e, ElementNames[e] ?? e] as const)
    .sort((a, b) => a[1].localeCompare(b[1]))
    .map(([e, name]) => ({
      id: `selection.set.element.${e}`,
      title: `Select ${lowerFirst(name)} (${e})`,
      group: 'select.element',
      target: elementTarget(e),
    }));
}

/** A model's residue names as the queries read them (author component ids), read once. */
const AuthNames = new WeakMap<Model, ReadonlySet<string>>();
function authResidueNames(model: Model): ReadonlySet<string> {
  let names = AuthNames.get(model);
  if (names) return names;
  const { residueAtomSegments, atoms } = model.atomicHierarchy;
  const set = new Set<string>();
  for (let r = 0; r < residueAtomSegments.count; r++) set.add(atoms.auth_comp_id.value(residueAtomSegments.offsets[r]));
  AuthNames.set(model, (names = set));
  return names;
}

/** Why a residues' query is greyed: none of its components (author ids, as the query reads) in the current structures. */
export function missingResidues(spec: QuerySpec, structures: readonly Structure[]): string | undefined {
  if (!spec.residues) return undefined;
  for (const s of structures)
    for (const m of s.models) {
      const names = authResidueNames(m);
      for (const code of spec.residues) if (names.has(code)) return undefined;
    }
  return `None in the loaded structures`;
}
