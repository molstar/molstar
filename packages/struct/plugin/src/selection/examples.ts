/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a field gives as an example of a target (plugin › Targets): residues and a ligand of the structure that is there,
// so an example typed as it stands selects something.

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { StructPlugin } from '../plugin.js';

const Shown = 11;

/** A range of the first chain's residues and the first ligand's name, of the first structure; what it has of them. */
export function examplesOf({ models: { scene } }: StructPlugin): readonly string[] {
  const first = scene.roots.value.find((n) => n.kind === 'structure');
  const structure = first && scene.structureData(first.id);
  if (!structure) return [];
  let range: string | undefined;
  let ligand: string | undefined;
  const l = StructureElement.Location.create(structure);
  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit)) continue;
    l.unit = unit;
    l.element = unit.elements[0];
    const type = P.entity.type(l);
    if (type === 'polymer' && !range) {
      const number = (at: number) => {
        l.element = unit.elements[at];
        return P.residue.auth_seq_id(l);
      };
      const from = number(0);
      const to = Math.min(from + Shown - 1, number(unit.elements.length - 1));
      const chain = P.chain.auth_asym_id(l);
      // a number below 1 or a long chain name reads, and is no example
      if (from > 0 && to > from && /^[A-Z]$/.test(chain)) range = `${chain}:${from}-${to}`;
    } else if (type === 'non-polymer' && !ligand) {
      const name = P.atom.label_comp_id(l);
      // digits alone are an entity's
      if (/^(?=.*[A-Z])[A-Z0-9]{2,5}$/.test(name)) ligand = name;
    }
    if (range && ligand) break;
  }
  return [range, ligand].filter((t) => t !== undefined);
}
