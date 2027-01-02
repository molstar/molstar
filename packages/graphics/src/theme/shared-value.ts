/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Unit, type Model, type StructureElement } from '@molstar/model/model/structure';

/**
 * `get`, a value that the atoms of a chain share, called once a chain and then read by the chain's index: a theme is
 * asked for every atom, and a lookup by text (an asym or entity id) costs several times the rest of a location. Called
 * for every coarse element: those of one asym id can be of several entities
 */
export function byChain<T extends {}>(
  get: (location: StructureElement.Location) => T,
): (location: StructureElement.Location) => T {
  const tables = new WeakMap<Model, (T | undefined)[]>();

  // the last unit's: consecutive locations are mostly of one unit
  let lastUnit: Unit | undefined;
  let chainIndex: ArrayLike<number> = [];
  let values: (T | undefined)[] = [];

  const setUnit = (unit: Unit.Atomic) => {
    const { count, index } = unit.model.atomicHierarchy.chainAtomSegments;
    let table = tables.get(unit.model);
    if (!table) tables.set(unit.model, (table = new Array(count).fill(undefined)));
    values = table;
    chainIndex = index;
    lastUnit = unit;
  };

  return (location) => {
    const { unit } = location;
    if (unit !== lastUnit) {
      if (!Unit.isAtomic(unit)) return get(location);
      setUnit(unit);
    }
    const index = chainIndex[location.element];
    return (values[index] ??= get(location));
  };
}

/**
 * `get`, a value that the atoms of a residue share, called once for those that follow each other, and for every coarse
 * element. Not for what differs between them: the name with microheterogeneity, what a computation left atoms out of
 */
export function byResidue<T>(
  get: (location: StructureElement.Location) => T,
): (location: StructureElement.Location) => T {
  let lastUnit: Unit | undefined;
  let lastResidue = -1;
  let value: T;

  return (location) => {
    const { unit, element } = location;
    if (!Unit.isAtomic(unit)) return get(location);
    const residue = unit.residueIndex[element];
    if (residue !== lastResidue || unit !== lastUnit) {
      value = get(location);
      lastUnit = unit;
      lastResidue = residue;
    }
    return value;
  };
}
