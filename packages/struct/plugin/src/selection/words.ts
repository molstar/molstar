/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's words (plugin › Selection, Words): where, then how many: "A 23–38, 52–60 · B 7 · 26 residues"; one
// residue by its name ("ALA 23 A (8 atoms)", a ligand "HEM 501 A"), atoms of one residue "ALA 23 A · 3 atoms". In the
// person's numbering (`config.targets.numbering`: author chain ids and numbers with insertion codes by default): a range goes on only to the next number (or the next insertion code of one number), so a gap
// in the numbering starts another; residues sharing one number (microheterogeneity) are one. One printer for the
// summary, the bar, the panel's lines, the status words and the hover's line over several residues. A walk costs the
// residues, never the atoms (a residue's end found by search), and a `Sel` keeps each unit's runs (a toggle walks the
// units it touched); the hover's walk stops past the ranges it names.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { Column } from '@molstar/core/data/db/column';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import { nameInWords } from '../security/text.js';
import type { Counts } from './types.js';

export type Numbering = 'auth' | 'label';

/**
 * The words of the two numberings, wherever both numbers of a residue are said (plugin › Interaction › Labels):
 * `label` is mmCIF's own word for the place in the chain's full sequence, which its reader need not know.
 */
export const NumberingWords: Readonly<Record<Numbering, string>> = { auth: 'author', label: 'sequence' };

/** A residue or a chain in words: `text`, the `other` numbering's where it differs ("43 sequence", "C in the file"). */
export interface TwoNames {
  readonly text: string;
  readonly other?: string;
}

/**
 * A residue's name and its number in the person's numbering, the other numbering's after it where they differ: the one
 * place both are put in words (the hover label, the lens's cells, the rows of Measure and Scene). `label` is `undefined`
 * for a residue of no polymer (it has no place in a sequence); the insertion code is the author's number's.
 */
export function residueNames(
  comp: string,
  label: number | undefined,
  auth: number,
  ins: string,
  numbering: Numbering,
): TwoNames & { readonly number: string } {
  const author = `${auth}${nameInWords(ins)}`;
  const byLabel = numbering === 'label' && label !== undefined;
  const number = byLabel ? `${label}` : author;
  const text = `${nameInWords(comp)} ${number}`;
  if (label === undefined || `${label}` === author) return { text, number };
  return { text, number, other: byLabel ? `${author} ${NumberingWords.auth}` : `${label} ${NumberingWords.label}` };
}

/**
 * A chain's id in the person's numbering, the other after it where they differ: "C in the file" (its `label_asym_id`),
 * "A by the author". Not the numbers' words: a chain is in no sequence.
 */
export function chainNames(label: string, auth: string, numbering: Numbering): TwoNames {
  [label, auth] = [nameInWords(label), nameInWords(auth)];
  if (label === auth) return { text: auth };
  return numbering === 'auth'
    ? { text: auth, other: `${label} in the file` }
    : { text: label, other: `${auth} by the author` };
}

/** Both names on one line of a list: the other in brackets, "ARG 111 [108 sequence]", "A [B in the file]". */
export const inRow = (n: TwoNames): string => (n.other === undefined ? n.text : `${n.text} [${n.other}]`);

/**
 * One residue as a person reads it: its name, its number, and where the two numberings differ which this one is and the
 * other ("GLN 136", "author · 43 sequence"); equal, one number. What the hover label and the sequence lens's cells say.
 */
export function residueWords(l: StructureElement.Location, numbering: Numbering) {
  const name = nameInWords(P.atom.label_comp_id(l));
  const { number, other } = residueNames(
    name,
    P.residue.label_seq_id(l) || undefined,
    P.residue.auth_seq_id(l),
    P.residue.pdbx_PDB_ins_code(l),
    numbering,
  );
  return { name, number, note: other && `${NumberingWords[numbering]} · ${other}` };
}

/** Consecutive residues of one chain: a polymer's by number, a non-polymer's of one name (`comp`). */
export interface ResidueRun {
  /** The chain as shown ("A"; a symmetry or assembly copy's operator beside it, "A (ASM-2)"). */
  readonly chain: string;
  /** A non-polymer's residue name ("HEM", "HOH"); none for a polymer's. */
  readonly comp?: string;
  readonly from: string;
  readonly to: string;
  /** Its residues, those sharing one number counted once. */
  readonly residues: number;
}

/** The ranges named before "+N more ranges" (three). */
export const ShownRanges = 3;

interface MutableRun {
  chain: string;
  comp?: string;
  from: string;
  to: string;
  residues: number;
  /** The first and last residues' indices in the model (a run goes on only at the next one). */
  first: number;
  last: number;
  /** The last residue's number and insertion code. */
  seq: number;
  ins: string;
}

/**
 * Whether a unit is a symmetry or an assembly copy its chain id needs the operator to tell apart: its operator is an
 * assembly's or a symmetry's, and its structure holds other copies of it. A structure moved (superposed, transformed)
 * keeps its chains as they are.
 */
export function isCopy(structure: Structure, unit: Unit): boolean {
  const op = unit.conformation.operator;
  if (op.assembly === undefined && op.spgrOp === -1) return false;
  const group = structure.unitSymmetryGroups[structure.unitSymmetryGroupsIndexMap.get(unit.id)];
  return !!group && group.units.length > 1;
}

const chainText = (unit: Unit, id: string, copy: boolean) =>
  `${nameInWords(id)}${copy ? ` (${unit.conformation.operator.instanceId})` : ''}`;

/**
 * One unit's selected atoms as residue runs, in order: a residue's end found by search (residues, not atoms). `copy`
 * names the operator; past `limit` runs the walk stops (one more run says there are more).
 */
export function unitRuns(
  unit: Unit,
  indices: OrderedSet<UnitIndex>,
  numbering: Numbering = 'auth',
  copy = false,
  limit = Number.POSITIVE_INFINITY,
): ResidueRun[] {
  const runs: MutableRun[] = [];
  const n = OrderedSet.size(indices);
  if (n === 0) return runs;
  if (!Unit.isAtomic(unit)) {
    const { elements } = unit;
    const { asym_id, seq_id_begin, seq_id_end } = Unit.isSpheres(unit)
      ? unit.model.coarseHierarchy.spheres
      : unit.model.coarseHierarchy.gaussians;
    for (let i = 0; i < n; i++) {
      const e = elements[OrderedSet.getAt(indices, i)];
      const chain = chainText(unit, asym_id.value(e), copy);
      const a = seq_id_begin.value(e);
      const b = seq_id_end.value(e);
      const prev = runs[runs.length - 1];
      if (prev && prev.chain === chain && prev.last === e - 1 && prev.seq + 1 === a) {
        prev.to = `${b}`;
        prev.last = e;
        prev.seq = b;
        prev.residues++;
      } else {
        if (runs.length > limit) break;
        runs.push({ chain, from: `${a}`, to: `${b}`, residues: 1, first: e, last: e, seq: b, ins: '' });
      }
    }
    return runs;
  }
  const { elements, residueIndex, chainIndex } = unit;
  const { atomicHierarchy: h, entities } = unit.model;
  const offsets = h.residueAtomSegments.offsets;
  const { residues, chains, atoms } = h;
  const label = numbering === 'label';
  const polymerOf = new Map<number, boolean>();
  for (let i = 0; i < n; ) {
    const e = elements[OrderedSet.getAt(indices, i)];
    const ri = residueIndex[e];
    const ci = chainIndex[e];
    // the next residue's first atom in the unit, then in the selection: two searches a residue
    const end = SortedArray.findPredecessorIndex(elements, offsets[ri + 1]);
    const j = Math.max(i + 1, OrderedSet.findPredecessorIndex(indices, end));
    let polymer = polymerOf.get(ci);
    if (polymer === undefined) {
      polymer = entities.data.type.value(h.index.getEntityFromChain(ci as never)) === 'polymer';
      polymerOf.set(ci, polymer);
    }
    const chain = chainText(unit, (label ? chains.label_asym_id : chains.auth_asym_id).value(ci), copy);
    const byLabel = label && residues.label_seq_id.valueKind(ri) === Column.ValueKinds.Present;
    const seq = byLabel ? residues.label_seq_id.value(ri) : residues.auth_seq_id.value(ri);
    const ins = byLabel ? '' : nameInWords(residues.pdbx_PDB_ins_code.value(ri));
    const comp = polymer ? undefined : nameInWords(atoms.label_comp_id.value(e));
    const prev = runs[runs.length - 1];
    const next = prev && prev.chain === chain && prev.comp === comp && prev.last === ri - 1;
    // one number again (microheterogeneity): the same residue in the words
    const same = next && seq === prev.seq && ins === prev.ins;
    // the next number, or the next insertion code of the same number (23, 23A, 23B, 24)
    const after = next && ((seq === prev.seq && ins > prev.ins) || (seq === prev.seq + 1 && ins === ''));
    if (same || after) {
      if (after) {
        prev.to = `${seq}${ins}`;
        prev.residues++;
      }
      prev.last = ri;
      prev.seq = seq;
      prev.ins = ins;
    } else {
      if (runs.length > limit) break;
      const number = `${seq}${ins}`;
      runs.push({
        chain,
        ...(comp ? { comp } : {}),
        from: number,
        to: number,
        residues: 1,
        first: ri,
        last: ri,
        seq,
        ins,
      });
    }
    i = j;
  }
  return runs;
}

/** A structure's selected atoms as residue runs (each unit's in order); past `limit` runs the walk stops. */
export function lociRuns(
  loci: StructureElement.Loci,
  numbering: Numbering = 'auth',
  limit = Number.POSITIVE_INFINITY,
): ResidueRun[] {
  const out: ResidueRun[] = [];
  for (const { unit, indices } of loci.elements) {
    if (out.length > limit) break;
    out.push(...unitRuns(unit, indices, numbering, isCopy(loci.structure, unit), limit - out.length));
  }
  return out;
}

const span = (r: ResidueRun) => (r.from === r.to ? r.from : `${r.from}–${r.to}`);

export interface WhereOptions {
  /** The runs named (three); past them "+N more ranges". */
  readonly max?: number;
  /** The words for a name (a component's): the first range only, "…" where more follow; no "+N more". */
  readonly forName?: boolean;
  /** The runs were walked only past `max`: how many more is unknown ("more ranges"). */
  readonly bounded?: boolean;
}

/**
 * Where, in words: a chain's runs after its id ("A 23–38, 52–60 · B 7"), a non-polymer's by name ("A HEM 501"), a
 * structure's name before its first chain where several are named; the first `max` runs, then "+4 more ranges".
 */
export function whereWords(
  groups: readonly { readonly name?: string; readonly runs: readonly ResidueRun[] }[],
  options: WhereOptions = {},
): string {
  const max = options.forName ? 1 : (options.max ?? ShownRanges);
  const chunks: string[] = [];
  let shown = 0;
  let total = 0;
  for (const g of groups) {
    let named = false;
    let chain: string | undefined;
    let items: string[] = [];
    let prefix = '';
    const flush = () => {
      if (items.length) chunks.push(`${prefix}${chain} ${items.join(', ')}`);
      items = [];
    };
    for (const r of g.runs) {
      total++;
      if (shown >= max) continue;
      shown++;
      const item = r.comp ? `${r.comp} ${span(r)}` : span(r);
      if (items.length && chain === r.chain) {
        items.push(item);
        continue;
      }
      flush();
      chain = r.chain;
      items = [item];
      prefix = !named && g.name ? `${g.name} ` : '';
      named = true;
    }
    flush();
  }
  const more = total - shown;
  if (more > 0) {
    if (options.forName) chunks[chunks.length - 1] += '…';
    else if (options.bounded) chunks.push('more ranges');
    else chunks.push(`+${more} more range${more === 1 ? '' : 's'}`);
  }
  return chunks.join(' · ');
}

const many = (n: number, one: string, more: string) => `${n} ${n === 1 ? one : more}`;

/** How many: "16 residues", "1 residue", "Nothing selected". */
export function countWords(c: Counts): string {
  if (c.atoms === 0) return 'Nothing selected';
  return many(c.residues, 'residue', 'residues');
}

/** A structure's part to word: its name (several named), its atoms, its runs (a `Sel`'s kept ones). */
export interface WordsPart {
  readonly name?: string;
  readonly loci: StructureElement.Loci;
  runs(): readonly ResidueRun[];
}

/**
 * One residue by its name: "ALA 23 A (8 atoms)" whole, a ligand or another non-polymer residue "HEM 501 A", atoms of
 * it "ALA 23 A · 3 atoms", one atom "ALA 23 A · atom CA"; none for a coarse element.
 */
function oneResidue(loci: StructureElement.Loci, atomCount: number, numbering: Numbering): string | undefined {
  const first = loci.elements.find((e) => OrderedSet.size(e.indices) > 0);
  if (!first || !Unit.isAtomic(first.unit)) return undefined;
  const unit = first.unit;
  const e = unit.elements[OrderedSet.getAt(first.indices, 0)];
  const [run] = unitRuns(unit, first.indices, numbering, isCopy(loci.structure, unit)) as MutableRun[];
  const h = unit.model.atomicHierarchy;
  const name = `${nameInWords(h.atoms.label_comp_id.value(e))} ${run.from} ${run.chain}`;
  // whole: every atom of the residues the number names (one, or a microheterogeneity's)
  const offsets = h.residueAtomSegments.offsets;
  const whole = atomCount === offsets[run.last + 1] - offsets[run.first];
  if (whole) return run.comp ? name : `${name} (${many(atomCount, 'atom', 'atoms')})`;
  if (atomCount === 1) return `${name} · atom ${nameInWords(h.atoms.label_atom_id.value(e))}`;
  return `${name} · ${atomCount} atoms`;
}

export interface WordsOptions extends Pick<WhereOptions, 'max' | 'forName'> {}

/**
 * The atoms' words: one residue by its name, more where then how many ("A 23–38 · 16 residues"; several structures
 * each named: "1CBS A 23–38 · 1TQN B 7 · 17 residues"); "Nothing selected" for none. The count is the runs' residues
 * (one number once).
 */
export function atomWords(
  parts: readonly WordsPart[],
  count: Counts,
  numbering: Numbering = 'auth',
  options: WordsOptions = {},
): string {
  if (count.atoms === 0) return 'Nothing selected';
  const groups = parts.map((p) => ({
    ...(parts.length > 1 && p.name ? { name: p.name } : {}),
    runs: p.runs(),
  }));
  let residues = 0;
  for (const g of groups) for (const r of g.runs) residues += r.residues;
  if (residues === 1 && parts.length === 1) {
    const one = oneResidue(parts[0].loci, count.atoms, numbering);
    if (one) return one;
  }
  const how = countWords({ ...count, residues });
  const where = whereWords(groups, options);
  return where ? `${where} · ${how}` : how;
}

/** The hover's words, by loci: a hover over the same atoms again reads them. */
const Hovered = new WeakMap<StructureElement.Loci, { readonly key: string; readonly text: string }>();

/**
 * A loci's words (the hover's line over several residues): its runs walked only past the ranges named, the count the
 * target's ("A 1–5, 7, 9 · more ranges · 120 residues"); kept per loci.
 */
export function lociWords(
  loci: StructureElement.Loci,
  count: Counts,
  numbering: Numbering = 'auth',
  max = ShownRanges,
): string {
  const key = `${numbering}:${max}:${count.residues}:${count.atoms}`;
  const kept = Hovered.get(loci);
  if (kept?.key === key) return kept.text;
  const runs = lociRuns(loci, numbering, max);
  let text: string;
  if (runs.length <= max && runs.reduce((n, r) => n + r.residues, 0) === 1) {
    text = atomWords([{ loci, runs: () => runs }], count, numbering, { max });
  } else {
    const where = whereWords([{ runs }], { max, bounded: true });
    text = where ? `${where} · ${countWords(count)}` : countWords(count);
  }
  Hovered.set(loci, { key, text });
  return text;
}
