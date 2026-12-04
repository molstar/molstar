/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Names in v5's form (plugin › Selection, Names; the engine's `lociLabel`): the label numbering first, the author's in
// brackets where it differs ("ARG 108 [auth 111]", a chain "B [auth A]"), the atom by its label atom id. One printer
// for every view that names a residue or a chain: Measure's points, Scene's entities and chains.

import { Column } from '@molstar/core/data/db/column';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { printAddress } from './address.js';

/** A residue at an atomic location: "ARG 108 [auth 111]", "REA 200" (as v5: the label number, the author's beside). */
export function residueName(l: StructureElement.Location<Unit.Atomic>): string {
  const rI = l.unit.residueIndex[l.element];
  const hasLabel = l.unit.model.atomicHierarchy.residues.label_seq_id.valueKind(rI) === Column.ValueKinds.Present;
  const label = P.residue.label_seq_id(l);
  const auth = P.residue.auth_seq_id(l);
  const seq = label === auth || !hasLabel ? auth : label;
  const ins = P.residue.pdbx_PDB_ins_code(l);
  return `${P.atom.label_comp_id(l)} ${seq}${seq !== auth ? ` [auth ${auth}]` : ''}${ins}`;
}

/** A chain at an atomic location: "A", "B [auth A]" (as v5). */
export function chainName(l: StructureElement.Location<Unit.Atomic>): string {
  const label = P.chain.label_asym_id(l);
  const auth = P.chain.auth_asym_id(l);
  return label === auth ? label : `${label} [auth ${auth}]`;
}

/**
 * A part in words, what a measurement's point is called: an atom "CA · ARG 108 [auth 111] · A", a residue "REA 200 ·
 * B [auth A]"; anything larger its address (`printAddress`, at most `maxRanges`), else its count.
 */
export function printPartName(loci: StructureElement.Loci, maxRanges = 4): string {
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
      const where = `${residueName(l)} · ${chainName(l)}`;
      return size === 1 ? `${P.atom.label_atom_id(l)} · ${where}` : where;
    }
  }
  return printAddress(loci, maxRanges) ?? `${size} atoms`;
}
