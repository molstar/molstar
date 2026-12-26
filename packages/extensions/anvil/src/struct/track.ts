/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The membrane's sequence track (the package's `_spec`, Plugin part; plugin › Sequence › Tracks): the residues in the
// membrane while it is shown, the same test as "Select residues embedded in the membrane" (any atom of the residue
// between the planes). Hidden or removed, the track draws nothing; placed again, it is drawn again.

import { StructureElement, Unit } from '@molstar/model/model/structure';
import type { SequenceTrackContext, SequenceTrackProvider } from '@molstar/struct-plugin/extension';
import { MembraneOrientation } from '../prop.js';
import { Engines, isShown, membraneRef, placed, structureAt } from './engine.js';
import { MembraneTrackId, ShowMembraneFirst as ShowFirst } from './types.js';

/** The membrane shown on a structure. */
function shownMembrane({ models, structure }: SequenceTrackContext): MembraneOrientation | undefined {
  const engine = Engines.get(models)?.engine;
  return engine && isShown(engine, membraneRef(engine, structure)) ? placed(structureAt(engine, structure)) : undefined;
}

const probe = StructureElement.Location.create();
/** Whether any atom of a residue is in the membrane. */
function isEmbedded({ structure, unit, element }: StructureElement.Location, membrane: MembraneOrientation): boolean {
  if (!Unit.isAtomic(unit)) return false;
  const { index, offsets } = unit.model.atomicHierarchy.residueAtomSegments;
  const r = index[element];
  StructureElement.Location.set(probe, structure, unit);
  for (let e = offsets[r]; e < offsets[r + 1]; e++) {
    probe.element = e as typeof element;
    if (MembraneOrientation.isTransmembrane(probe, membrane)) return true;
  }
  return false;
}

export const MembraneTrack: SequenceTrackProvider = {
  id: MembraneTrackId,
  label: 'Membrane',
  applies: (at) => !!shownMembrane(at) || ShowFirst,
  version: shownMembrane,
  readsPositions: true,
  layer(at) {
    const membrane = shownMembrane(at);
    if (!membrane) return undefined;
    return { ranges: (residue) => (isEmbedded(residue, membrane) ? 'membrane' : undefined) };
  },
  cell: (r) => r.item && 'In the membrane',
};
