/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's words (plugin › Selection, Words): where, then how many: "A 23–38, 52–60 · B 7 · 26 residues"; one
// residue by its name ("ALA 23 A (8 atoms)", a ligand "HEM 501 A"), atoms of one residue "ALA 23 A · 3 atoms". In the
// person's numbering (`config.targets.numbering`: author chain ids and numbers with insertion codes by default, as the
// sequence shows them). One printer for the summary, the bar, the panel's lines, the status words and the hover's line
// over several residues. A walk costs the residues, never the atoms (a residue's end found by search), and a `Sel`
// keeps each unit's runs (a toggle walks the units it touched).

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { Column } from '@molstar/core/data/db/column';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import type { Counts } from './types.js';

export type Numbering = 'auth' | 'label';

/** Consecutive residues of one chain: a polymer's by number, a non-polymer's of one name (`comp`). */
export interface ResidueRun {
  /** The chain as shown ("A"; a copy's operator beside it, "A (ASM-2)"). */
  readonly chain: string;
  /** A non-polymer's residue name ("HEM", "HOH"); none for a polymer's. */
  readonly comp?: string;
  readonly from: string;
  readonly to: string;
}

/** The ranges named before "+N more" (three). */
export const ShownRanges = 3;

interface MutableRun {
  chain: string;
  comp?: string;
  from: string;
  to: string;
  /** The last residue's index in the model (a run goes on only at the next one). */
  last: number;
}

/** A chain's id in the numbering, its copy's operator beside it. */
function chainText(unit: Unit, id: string): string {
  const op = unit.conformation.operator;
  return op.isIdentity ? id : `${id} (${op.instanceId})`;
}

/** One unit's selected atoms as residue runs, in order: a residue's end found by search (residues, not atoms). */
export function unitRuns(unit: Unit, indices: OrderedSet<UnitIndex>, numbering: Numbering = 'auth'): ResidueRun[] {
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
      const chain = chainText(unit, asym_id.value(e));
      const a = seq_id_begin.value(e);
      const b = seq_id_end.value(e);
      const prev = runs[runs.length - 1];
      if (prev && prev.chain === chain && prev.last === e - 1 && +prev.to + 1 === a) {
        prev.to = `${b}`;
        prev.last = e;
      } else runs.push({ chain, from: `${a}`, to: `${b}`, last: e });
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
    const chain = chainText(unit, (label ? chains.label_asym_id : chains.auth_asym_id).value(ci));
    const hasLabel = residues.label_seq_id.valueKind(ri) === Column.ValueKinds.Present;
    const number =
      label && hasLabel
        ? `${residues.label_seq_id.value(ri)}`
        : `${residues.auth_seq_id.value(ri)}${residues.pdbx_PDB_ins_code.value(ri)}`;
    const comp = polymer ? undefined : atoms.label_comp_id.value(e);
    const prev = runs[runs.length - 1];
    if (prev && prev.chain === chain && prev.comp === comp && prev.last === ri - 1) {
      prev.to = number;
      prev.last = ri;
    } else runs.push({ chain, ...(comp ? { comp } : {}), from: number, to: number, last: ri });
    i = j;
  }
  return runs;
}

/** A structure's selected atoms as residue runs (each unit's in order). */
export function lociRuns(loci: StructureElement.Loci, numbering: Numbering = 'auth'): ResidueRun[] {
  const out: ResidueRun[] = [];
  for (const { unit, indices } of loci.elements) out.push(...unitRuns(unit, indices, numbering));
  return out;
}

const span = (r: ResidueRun) => (r.from === r.to ? r.from : `${r.from}–${r.to}`);

/**
 * Where, in words: a chain's runs after its id ("A 23–38, 52–60 · B 7"), a non-polymer's by name ("A HEM 501"), a
 * structure's name before its first chain where several are named; the first `max` runs, then "+N more".
 */
export function whereWords(
  groups: readonly { readonly name?: string; readonly runs: readonly ResidueRun[] }[],
  max = ShownRanges,
): string {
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
  if (total > shown) chunks.push(`+${total - shown} more`);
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
  const [run] = unitRuns(unit, OrderedSet.ofSingleton(OrderedSet.getAt(first.indices, 0)), numbering);
  const h = unit.model.atomicHierarchy;
  const ri = unit.residueIndex[e];
  const comp = h.atoms.label_comp_id.value(e);
  const name = `${comp} ${run.from} ${run.chain}`;
  const whole = atomCount === h.residueAtomSegments.offsets[ri + 1] - h.residueAtomSegments.offsets[ri];
  if (whole) return run.comp ? name : `${name} (${many(atomCount, 'atom', 'atoms')})`;
  if (atomCount === 1) return `${name} · atom ${h.atoms.label_atom_id.value(e)}`;
  return `${name} · ${atomCount} atoms`;
}

/**
 * The atoms' words: one residue by its name, more where then how many ("A 23–38 · 16 residues"; several structures
 * each named: "1CBS A 23–38 · 1TQN B 7 · 17 residues"); "Nothing selected" for none.
 */
export function atomWords(
  parts: readonly WordsPart[],
  count: Counts,
  numbering: Numbering = 'auth',
  max = ShownRanges,
): string {
  if (count.atoms === 0) return 'Nothing selected';
  if (count.residues === 1 && parts.length === 1) {
    const one = oneResidue(parts[0].loci, count.atoms, numbering);
    if (one) return one;
  }
  const where = whereWords(
    parts.map((p) => ({ ...(parts.length > 1 && p.name ? { name: p.name } : {}), runs: p.runs() })),
    max,
  );
  return where ? `${where} · ${countWords(count)}` : countWords(count);
}

/** A loci's words (the hover's line over several residues): its runs walked once. */
export function lociWords(
  loci: StructureElement.Loci,
  count: Counts,
  numbering: Numbering = 'auth',
  max = ShownRanges,
): string {
  return atomWords([{ loci, runs: () => lociRuns(loci, numbering) }], count, numbering, max);
}
