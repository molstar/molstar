/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Which chain goes on which (plugin › Tools › Superposition): of two sets of several chains the pair of one kind whose
// sequences align best, as the superposition aligns them. In the runs' chunk, for the alignment.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { Sequence } from '@molstar/model/model/sequence';
import { AlignSequences, getSequence } from '@molstar/model/model/sequence/alignment/sequence';
import { StructureElement, StructureProperties, Unit } from '@molstar/model/model/structure';
import { nameInWords } from '../../security/text.js';

type Element = StructureElement.Loci.Element;

export type ChainKind = 'protein' | 'nucleic acid';

export interface ChainPair {
  readonly reference: StructureElement.Loci;
  readonly moved: StructureElement.Loci;
}

const sequenceOf = ({ unit }: Element): Sequence | undefined => {
  try {
    return getSequence(unit);
  } catch {
    // (an entity with no sequence of its own)
    return undefined;
  }
};

const kindIn = (s: Sequence | undefined): ChainKind | undefined =>
  s?.kind === 'protein' ? 'protein' : s?.kind === 'DNA' || s?.kind === 'RNA' ? 'nucleic acid' : undefined;

/** What the first chain of `loci` is; undefined: its file does not say. */
export const kindOf = (loci: StructureElement.Loci): ChainKind | undefined =>
  loci.elements.length ? kindIn(sequenceOf(loci.elements[0])) : undefined;

/** The author's name of the first chain of `loci`. */
export function chainNameOf(loci: StructureElement.Loci): string {
  const at = StructureElement.Loci.getFirstLocation(loci);
  return at ? nameInWords(StructureProperties.chain.auth_asym_id(at)) : '';
}

/** Each sequence of `loci` once, by its chain with the most residues seen, the first of those alike. */
function chainsOf({ elements }: StructureElement.Loci) {
  const best = new Map<Sequence, { element: Element; seen: number }>();
  for (const element of elements) {
    const sequence = sequenceOf(element);
    if (!sequence) continue;
    const seen = residueCount(element);
    const has = best.get(sequence);
    if (!has || seen > has.seen) best.set(sequence, { element, seen });
  }
  return [...best].map(([sequence, { element }]) => ({ element, kind: kindIn(sequence), length: sequence.length }));
}

function residueCount({ unit, indices }: Element): number {
  if (!Unit.isAtomic(unit)) return OrderedSet.size(indices);
  const { residueIndex } = unit;
  let count = 0;
  let last = -1;
  OrderedSet.forEach(indices, (i) => {
    const residue = residueIndex[unit.elements[i]];
    if (residue !== last) count++;
    last = residue;
  });
  return count;
}

/** The most one residue adds to a score (BLOSUM62's tryptophan). */
const MaxResidueScore = 11;

/** The two chains of the sets that align best; undefined: there are no two of one kind. */
export function bestChains(reference: StructureElement.Loci, moved: StructureElement.Loci): ChainPair | undefined {
  const others = chainsOf(moved);
  const pairs = chainsOf(reference)
    .flatMap((a) => others.filter((b) => a.kind === b.kind).map((b) => ({ a, b, least: Math.min(a.length, b.length) })))
    // the long ones first, so that the many short ones of a ribosome are not aligned at all
    .sort((x, y) => y.least - x.least);
  let best: ChainPair | undefined;
  let score = -Infinity;
  for (const { a, b, least } of pairs) {
    if (least * MaxResidueScore <= score) break;
    const found = AlignSequences.compute(
      { a: a.element, b: b.element },
      { substMatrix: a.kind === 'protein' ? 'blosum62' : 'default' },
    );
    if (found.score <= score || !OrderedSet.size(found.a.indices)) continue;
    score = found.score;
    best = {
      reference: StructureElement.Loci(reference.structure, [a.element]),
      moved: StructureElement.Loci(moved.structure, [b.element]),
    };
  }
  return best;
}
