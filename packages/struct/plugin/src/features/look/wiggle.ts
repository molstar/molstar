/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The uncertainty wiggle (plugin › Presets › Styles), as v5's (`structure-wiggle.ts`): per-group wiggle from the
// B-factor of atoms and the RMSF of coarse spheres, each structure normalised on its own range, in 256 levels. A wiggle
// layer `{ uncertainty: scale }` compiles into one entry per level over the target's atoms of the structure's root.

import { OrderedSet } from '@molstar/core/data/int';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';

/** v5's levels (a Uint8 texture's). */
const Levels = 256;

/** An element's uncertainty: an atom's B-factor, a coarse sphere's RMSF; none else. */
function uncertainty(unit: Unit, element: number): number {
  if (Unit.isAtomic(unit)) return unit.model.atomicConformation.B_iso_or_equiv.value(element);
  if (Unit.isSpheres(unit)) return unit.model.coarseConformation.spheres.rmsf[element];
  return 0;
}

/** The uncertainty range of a structure's elements. */
export function uncertaintyRange(structure: Structure): { min: number; max: number } {
  let min = Infinity;
  let max = -Infinity;
  for (const unit of structure.units) {
    for (let i = 0, n = unit.elements.length; i < n; i++) {
      const v = uncertainty(unit, unit.elements[i]);
      if (v < min) min = v;
      if (v > max) max = v;
    }
  }
  return Number.isFinite(min) ? { min, max } : { min: 0, max: 0 };
}

/** The wiggle entries of `{ uncertainty: scale }` over `loci` (on its structure's root): one per level present. */
export function uncertaintyEntries(value: unknown, loci: StructureElement.Loci): readonly object[] | undefined {
  const scale = (value as { uncertainty?: number }).uncertainty;
  if (typeof scale !== 'number') return undefined;
  const root = loci.structure.root;
  const { min, max } = uncertaintyRange(root);
  const range = max - min;
  if (!(range > 0)) return [];
  const levels = new Map<number, Map<Unit, number[]>>();
  for (const { unit, indices } of loci.elements) {
    for (let i = 0, n = OrderedSet.size(indices); i < n; i++) {
      const index = OrderedSet.getAt(indices, i);
      const level = Math.min(Levels - 1, Math.round(((uncertainty(unit, unit.elements[index]) - min) / range) * 255));
      let byUnit = levels.get(level);
      if (!byUnit) levels.set(level, (byUnit = new Map()));
      let list = byUnit.get(unit);
      if (!list) byUnit.set(unit, (list = []));
      list.push(index);
    }
  }
  const out: object[] = [];
  for (const [level, byUnit] of levels) {
    const elements = [...byUnit].map(([unit, indices]) => ({
      unit,
      indices: OrderedSet.ofSortedArray(Int32Array.from(indices) as never) as StructureElement.UnitIndex[] & never,
    }));
    const part = StructureElement.Loci(root, elements as never);
    out.push({ bundle: StructureElement.Bundle.fromLoci(part), value: (level / (Levels - 1)) * scale });
  }
  return out;
}
