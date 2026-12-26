/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { Counts } from './types.js';

export const Empty: Counts = { atoms: 0, residues: 0, chains: 0 };

/** Atoms, residues and chains (a chain per unit: symmetry mates count apart); computed when read, never per toggle. */
export function countsOf(loci: StructureElement.Loci): Counts {
  if (StructureElement.Loci.isEmpty(loci)) return Empty;
  let atoms = 0;
  let residues = 0;
  let chains = 0;
  for (const { unit, indices } of loci.elements) {
    const n = OrderedSet.size(indices);
    atoms += n;
    if (!Unit.isAtomic(unit)) {
      residues += n;
      chains += 1;
      continue;
    }
    let lastResidue = -1;
    let lastChain = -1;
    for (let i = 0; i < n; i++) {
      const e = unit.elements[OrderedSet.getAt(indices, i)];
      const r = unit.residueIndex[e];
      const c = unit.chainIndex[e];
      if (r !== lastResidue) residues++;
      if (c !== lastChain) chains++;
      lastResidue = r;
      lastChain = c;
    }
  }
  return { atoms, residues, chains };
}

export function addCounts(a: Counts, b: Counts): Counts {
  return { atoms: a.atoms + b.atoms, residues: a.residues + b.residues, chains: a.chains + b.chains };
}
