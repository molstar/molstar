/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Terry <186405119+tlq5l@users.noreply.github.com>
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import type { Structure, Unit } from '@molstar/model/model/structure';
import type { StructureElement } from '@molstar/model/model/structure/structure';
import type { Elements } from '@molstar/model/model/structure/model/properties/atomic/types';
import { AtomicNumbers } from '@molstar/model/model/structure/model/properties/atomic/measures';
import { BondType } from '@molstar/model/model/structure/model/types';
import { SortedArray } from '@molstar/core/data/int';

export function typeSymbol(unit: Unit.Atomic, index: StructureElement.UnitIndex) {
  return unit.model.atomicHierarchy.atoms.type_symbol.value(unit.elements[index]);
}

const AtomicNumberH = AtomicNumbers['H']!;

/**
 * Whether the atom is hydrogen of any isotope (H, D or T: atomic number 1). Never test hydrogen by `typeSymbol`:
 * neutron structures type hydrogens as D or T (`properties.md` §2).
 */
export function isHydrogen(unit: Unit.Atomic, index: StructureElement.UnitIndex) {
  return unit.model.atomicHierarchy.derived.atom.atomicNumber[unit.elements[index]] === AtomicNumberH;
}

export function formalCharge(unit: Unit.Atomic, index: StructureElement.UnitIndex) {
  return unit.model.atomicHierarchy.atoms.pdbx_formal_charge.value(unit.elements[index]);
}

export function atomId(unit: Unit.Atomic, index: StructureElement.UnitIndex) {
  return unit.model.atomicHierarchy.atoms.label_atom_id.value(unit.elements[index]);
}

export function altLoc(unit: Unit.Atomic, index: StructureElement.UnitIndex) {
  return unit.model.atomicHierarchy.atoms.label_alt_id.value(unit.elements[index]);
}

export function compId(unit: Unit.Atomic, index: StructureElement.UnitIndex) {
  return unit.model.atomicHierarchy.atoms.label_comp_id.value(unit.elements[index]);
}

//

export function interBondCount(structure: Structure, unit: Unit.Atomic, index: StructureElement.UnitIndex): number {
  let count = 0;
  const indices = structure.interUnitBonds.getEdgeIndices(index, unit.id);
  for (let i = 0, il = indices.length; i < il; ++i) {
    const b = structure.interUnitBonds.edges[indices[i]];
    if (BondType.isCovalent(b.props.flag)) count += 1;
  }
  return count;
}

export function intraBondCount(unit: Unit.Atomic, index: StructureElement.UnitIndex): number {
  let count = 0;
  const {
    offset,
    edgeProps: { flags },
  } = unit.bonds;
  for (let i = offset[index], il = offset[index + 1]; i < il; ++i) {
    if (BondType.isCovalent(flags[i])) count += 1;
  }
  return count;
}

export function bondCount(structure: Structure, unit: Unit.Atomic, index: StructureElement.UnitIndex): number {
  return interBondCount(structure, unit, index) + intraBondCount(unit, index);
}

/**
 * The number of atoms of exactly `element` covalently bonded to the atom. Not for hydrogen, which the type refuses:
 * `Elements.H` would miss D and T, use `bondToHydrogenCount` (`properties.md` §2). `Elements.D` or `Elements.T` is an
 * isotope asked for by name.
 */
export function bondToElementCount(
  structure: Structure,
  unit: Unit.Atomic,
  index: StructureElement.UnitIndex,
  element: Exclude<Elements, Elements.H>,
): number {
  let count = 0;
  eachBondedAtom(structure, unit, index, (unit: Unit.Atomic, index: StructureElement.UnitIndex) => {
    if (typeSymbol(unit, index) === element) count += 1;
  });
  return count;
}

/** The number of hydrogens (H, D or T) covalently bonded to the atom */
export function bondToHydrogenCount(
  structure: Structure,
  unit: Unit.Atomic,
  index: StructureElement.UnitIndex,
): number {
  let count = 0;
  eachBondedAtom(structure, unit, index, (unit: Unit.Atomic, index: StructureElement.UnitIndex) => {
    if (isHydrogen(unit, index)) count += 1;
  });
  return count;
}

//

export function intraConnectedTo(
  unit: Unit.Atomic,
  indexA: StructureElement.UnitIndex,
  indexB: StructureElement.UnitIndex,
) {
  const {
    offset,
    b,
    edgeProps: { flags },
  } = unit.bonds;
  BondType.is;
  for (let i = offset[indexA], il = offset[indexA + 1]; i < il; ++i) {
    if (b[i] === indexB && BondType.isCovalent(flags[i])) return true;
  }
  return false;
}

export function interConnectedTo(
  structure: Structure,
  unitA: Unit.Atomic,
  indexA: StructureElement.UnitIndex,
  unitB: Unit.Atomic,
  indexB: StructureElement.UnitIndex,
) {
  const b = structure.interUnitBonds.getEdge(indexA, unitA.id, indexB, unitB.id);
  return b && BondType.isCovalent(b.props.flag);
}

export function connectedTo(
  structure: Structure,
  unitA: Unit.Atomic,
  indexA: StructureElement.UnitIndex,
  unitB: Unit.Atomic,
  indexB: StructureElement.UnitIndex,
) {
  return unitA === unitB
    ? intraConnectedTo(unitA, indexA, indexB)
    : interConnectedTo(structure, unitA, indexA, unitB, indexB);
}

//

export function eachInterBondedAtom(
  structure: Structure,
  unit: Unit.Atomic,
  index: StructureElement.UnitIndex,
  cb: (unit: Unit.Atomic, index: StructureElement.UnitIndex) => void,
): void {
  const indices = structure.interUnitBonds.getEdgeIndices(index, unit.id);
  for (let i = 0, il = indices.length; i < il; ++i) {
    const b = structure.interUnitBonds.edges[indices[i]];
    const uB = structure.unitMap.get(b.unitB) as Unit.Atomic;
    if (BondType.isCovalent(b.props.flag)) cb(uB, b.indexB);
  }
}

export function eachIntraBondedAtom(
  unit: Unit.Atomic,
  index: StructureElement.UnitIndex,
  cb: (unit: Unit.Atomic, index: StructureElement.UnitIndex) => void,
): void {
  const {
    offset,
    b,
    edgeProps: { flags },
  } = unit.bonds;
  for (let i = offset[index], il = offset[index + 1]; i < il; ++i) {
    if (BondType.isCovalent(flags[i])) cb(unit, b[i] as StructureElement.UnitIndex);
  }
}

export function eachBondedAtom(
  structure: Structure,
  unit: Unit.Atomic,
  index: StructureElement.UnitIndex,
  cb: (unit: Unit.Atomic, index: StructureElement.UnitIndex) => void,
): void {
  eachInterBondedAtom(structure, unit, index, cb);
  eachIntraBondedAtom(unit, index, cb);
}

//

export function eachResidueAtom(
  unit: Unit.Atomic,
  index: StructureElement.UnitIndex,
  cb: (index: StructureElement.UnitIndex) => void,
): void {
  const { offsets } = unit.model.atomicHierarchy.residueAtomSegments;
  const rI = unit.getResidueIndex(index);
  for (let i = offsets[rI], il = offsets[rI + 1]; i < il; ++i) {
    // TODO optimize, avoid search with .indexOf
    const idx = SortedArray.indexOf(unit.elements, i);
    if (idx !== -1) cb(idx as StructureElement.UnitIndex);
  }
}
