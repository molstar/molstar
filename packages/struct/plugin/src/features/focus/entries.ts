/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What can be focused in a structure (plugin › Focus › Entries): v5's focus menu's entries, read from the structure.

import { OrderedSet, SortedArray } from '@molstar/core/data/int';
import { lociLabel } from '@molstar/model/model/label';
import { oneLine } from '../../security/text.js';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/element';
import { StructureProperties } from '@molstar/model/model/structure/structure/properties';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { structureHash } from '../../selection/reader.js';
import type { Ref, Target } from '../../selection/types.js';

export type FocusEntryKind = 'ligand' | 'branched' | 'bird';

export interface FocusEntry {
  /** v5's label: the residue or chain (`HEM 201 | A`), its operator when its group has several; the entity's name first
   * when the entity has one entry. */
  readonly label: string;
  /** The entity's description (v5's category). */
  readonly category: string;
  readonly kind: FocusEntryKind;
  /** Its exact atoms (a bundle on the structure's version). */
  readonly target: Target;
}

/** An entity with this many entries or more is left out, as v5 did: a list no one scrolls. */
export const FocusEntriesPerEntity = 2000;

interface Raw {
  readonly label: string;
  readonly category: string;
  readonly kind: FocusEntryKind;
  readonly loci: StructureElement.Loci;
}

const lociCache = new WeakMap<Structure, readonly Raw[]>();

/**
 * v5's entries: per atomic symmetry group, a BIRD molecule per chain, a single-chain non-polymer per residue, a branched
 * entity (carbohydrates) or a multi-chain non-polymer per residue; each instance its own entry (two HEM copies, two
 * rows). Polymers are not entries (a chain is focused from Entities). Computed once per structure version.
 */
export function focusEntries(structure: Structure, ref: Ref): FocusEntry[] {
  let raw = lociCache.get(structure);
  if (!raw) lociCache.set(structure, (raw = collect(structure)));
  const hash = structureHash(structure);
  return raw.map(({ loci, ...e }) => ({
    ...e,
    target: { structures: [ref], select: { bundle: StructureElement.Bundle.fromLoci(loci), structureHash: hash } },
  }));
}

function collect(structure: Structure): Raw[] {
  const byEntity = new Map<string, Raw[]>();
  const l = StructureElement.Location.create(structure);
  for (const ug of structure.unitSymmetryGroups) {
    if (!Unit.isAtomic(ug.units[0])) continue;
    l.unit = ug.units[0];
    l.element = ug.elements[0];
    const multiChain = Unit.Traits.is(l.unit.traits, Unit.Trait.MultiChain);
    const type = StructureProperties.entity.type(l);
    const nonPolymer = type === 'non-polymer';
    if (StructureProperties.entity.prd_id(l)) {
      add(byEntity, l, ug, 'chain', 'bird');
    } else if (nonPolymer && !multiChain) {
      add(byEntity, l, ug, 'residue', 'ligand');
    } else if (type === 'branched' || (nonPolymer && multiChain)) {
      const u = l.unit;
      const { index } = u.model.atomicHierarchy.residueAtomSegments;
      let prev = -1;
      for (let i = 0, il = u.elements.length; i < il; ++i) {
        const e = u.elements[i];
        if (index[e] === prev) continue;
        prev = index[e];
        l.element = e;
        add(byEntity, l, ug, 'residue', type === 'branched' ? 'branched' : 'ligand');
      }
    }
  }
  const out: Raw[] = [];
  for (const [name, list] of byEntity) {
    if (list.length === 1) out.push({ ...list[0], label: `${name}: ${list[0].label}` });
    else if (list.length < FocusEntriesPerEntity) out.push(...list);
  }
  return out;
}

function add(
  byEntity: Map<string, Raw[]>,
  location: StructureElement.Location,
  group: Unit.SymmetryGroup,
  granularity: 'residue' | 'chain',
  kind: FocusEntryKind,
) {
  const idx = SortedArray.indexOf(location.unit.elements, location.element) as UnitIndex;
  const base = StructureElement.Loci(location.structure, [
    { unit: location.unit, indices: OrderedSet.ofSingleton(idx) },
  ]);
  const extended =
    granularity === 'residue'
      ? StructureElement.Loci.extendToWholeResidues(base)
      : StructureElement.Loci.extendToWholeChains(base);
  const category = oneLine(StructureProperties.entity.pdbx_description(location).join(', '));
  let list = byEntity.get(category);
  if (!list) byEntity.set(category, (list = []));
  for (const u of group.units) {
    const loci = StructureElement.Loci(extended.structure, [{ unit: u, indices: extended.elements[0].indices }]);
    let label = lociLabel(loci, { reverse: true, hidePrefix: true, htmlStyling: false, granularity });
    if (!label) label = lociLabel(loci, { hidePrefix: false, htmlStyling: false });
    if (group.units.length > 1) label += ` | ${u.conformation.operator.name}`;
    list.push({ label: oneLine(label), category, kind, loci });
  }
}
