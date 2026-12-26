/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A part's name on a line of a list (plugin › Selection, Names): the residue and the chain in the person's numbering, the
// other in brackets where it differs ("ARG 111 [108 sequence]", a chain "A [B in the file]"), in the hover label's words
// (`words.ts`), the atom by its label atom id. Measure's points and what else names a pick.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { nameInWords } from '../security/text.js';
import { printAddress } from './address.js';
import type { Counts } from './types.js';
import { chainNames, inRow, isCopy, lociWords, type Numbering, residueNames } from './words.js';

/** A residue at an atomic location: "ARG 111 [108 sequence]", "REA 200". */
function residueName(l: StructureElement.Location<Unit.Atomic>, numbering: Numbering): string {
  const label = P.residue.label_seq_id(l) || undefined;
  const { auth_seq_id, pdbx_PDB_ins_code } = P.residue;
  return inRow(residueNames(P.atom.label_comp_id(l), label, auth_seq_id(l), pdbx_PDB_ins_code(l), numbering));
}

/**
 * A part in words, what a measurement's point is called: an atom "CA · ARG 111 [108 sequence] · A", a residue
 * "REA 200 · A [B in the file]"; anything larger its address (`printAddress`, at most `maxRanges`), else its count.
 */
export function printPartName(loci: StructureElement.Loci, numbering: Numbering, maxRanges = 4): string {
  const first = loci.elements[0];
  const size = StructureElement.Loci.size(loci);
  if (!first || size === 0) return 'nothing';
  const unit = first.unit;
  if (Unit.isAtomic(unit) && loci.elements.length === 1 && OrderedSet.size(first.indices) === size) {
    const { residueIndex } = unit;
    const element = unit.elements[OrderedSet.getAt(first.indices, 0)];
    if (residueIndex[unit.elements[OrderedSet.max(first.indices)]] === residueIndex[element]) {
      const l = StructureElement.Location.create(
        loci.structure,
        unit,
        element,
      ) as StructureElement.Location<Unit.Atomic>;
      const chain = chainNames(P.chain.label_asym_id(l), P.chain.auth_asym_id(l), numbering);
      const where = `${residueName(l, numbering)} · ${inRow(chain)}`;
      return size === 1 ? `${nameInWords(P.atom.label_atom_id(l))} · ${where}` : where;
    }
  }
  return printAddress(loci, maxRanges) ?? `${size} atoms`;
}

/**
 * A part's short name, a menu's title (viewer › Selection › Menus): a residue "HOH 333 · Chain A" (both numbers where
 * they differ, "ARG 111 [108 sequence] · Chain A"), an atom before it, an assembly's copy after its chain
 * ("Chain A (ASM-2)"), a whole chain "Chain A"; anything larger in the selection's words.
 */
export function shortName(loci: StructureElement.Loci, count: Counts, numbering: Numbering): string {
  const first = loci.elements[0];
  if (!first || count.chains !== 1 || loci.elements.length !== 1 || !Unit.isAtomic(first.unit))
    return lociWords(loci, count, numbering);
  const { unit } = first;
  const l = StructureElement.Location.create(
    loci.structure,
    unit,
    unit.elements[OrderedSet.getAt(first.indices, 0)],
  ) as StructureElement.Location<Unit.Atomic>;
  const copy = isCopy(loci.structure, unit) ? ` (${unit.conformation.operator.instanceId})` : '';
  const chain = `Chain ${chainNames(P.chain.label_asym_id(l), P.chain.auth_asym_id(l), numbering).text}${copy}`;
  if (count.residues === 1) {
    const where = `${residueName(l, numbering)} · ${chain}`;
    // (a water, an ion: its one atom is the residue)
    const { offsets } = unit.model.atomicHierarchy.residueAtomSegments;
    const ri = unit.residueIndex[l.element];
    const part = count.atoms === 1 && offsets[ri + 1] - offsets[ri] > 1;
    return part ? `${nameInWords(P.atom.label_atom_id(l))} · ${where}` : where;
  }
  return count.atoms === unit.elements.length ? chain : lociWords(loci, count, numbering);
}
