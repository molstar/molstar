/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The built-in secondary structure track (plugin › Sequence, Band): a provider as an extension's, so it is read, followed
// and said by the one path (plugin › Sequence › Tracks, Following).

import { ModelSecondaryStructure } from '@molstar/model/formats/structure/property/secondary-structure';
import type { StructureElement } from '@molstar/model/model/structure';
import { Model } from '@molstar/model/model/structure/model';
import type { SecondaryStructure } from '@molstar/model/model/structure/model/properties/secondary-structure';
import { SecondaryStructureType } from '@molstar/model/model/structure/model/types';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { SecondaryStructureProvider as Computed } from '@molstar/model/props/computed/secondary-structure';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import type { SequenceTrackLayer, SequenceTrackProvider } from '../../spec.js';
import { BandTracks, BuiltInTrackLabels } from './band.js';

/** A `ranges` layer's element at a residue: consecutive residues of one category are a range each element (two helices). */
export const RangeElement: unique symbol = Symbol('range element');
export interface DescribedLayer extends SequenceTrackLayer {
  readonly [RangeElement]?: (at: StructureElement.Location) => unknown;
}

/** A track the band describes: a provider, and what only a built-in one knows. */
export interface DescribedTrack extends SequenceTrackProvider {
  /** Whether it draws the same for another model or frame: then there is nothing to follow, and nothing to read. */
  sameFor?(drawn: Structure, now: Structure): boolean;
}

/** A residue's class from Mol*'s flags: a helix (any), a strand, a turn (a bend too when the file lists it); else coil. */
export function secondaryCategory(
  type: SecondaryStructureType,
  bends: boolean,
): 'helix' | 'strand' | 'turn' | undefined {
  const is = (f: SecondaryStructureType.Flag) => SecondaryStructureType.is(type, f);
  if (is(SecondaryStructureType.Flag.Helix) || is(SecondaryStructureType.Flag.DoubleHelix)) return 'helix';
  if (is(SecondaryStructureType.Flag.Beta)) return 'strand';
  if (is(SecondaryStructureType.Flag.Turn) || (bends && is(SecondaryStructureType.Flag.Bend))) return 'turn';
  return undefined;
}

const ownOf = (m: Model): SecondaryStructure | undefined => ModelSecondaryStructure.Provider.get(m);

/** Whether Mol*'s automatic assignment is the model's own (its file says it): nothing to compute. */
const takesOwn = (m: Model) =>
  Model.hasSecondaryStructure(m) || (Model.isFromPdbArchive(m) && Model.isExperimental(m) && !Model.isCoarseGrained(m));

/** The assignment computed for the structure where it is not the models' own (DSSP); undefined: the files' stand. */
function computedOf(structure: Structure) {
  const value = Computed.get(structure.root).value;
  if (value)
    for (const { units } of structure.root.unitSymmetryGroups) {
      const ss = value.get(units[0].invariantId);
      if (ss && ss !== ownOf(units[0].model)) return value;
    }
  return undefined;
}

/**
 * The helices, strands and turns of the assignment the 3D view draws: Mol*'s computed one where the structure has it (a
 * cartoon computed it), else the model's own (mmCIF's `struct_conf`, `struct_sheet_range`).
 */
export function secondaryLayer(structure: Structure): DescribedLayer {
  const computed = Computed.get(structure.root).value;
  const of = (u: Unit) => computed?.get(u.invariantId) ?? ownOf(u.model);
  const residueOf = ({ unit, element }: StructureElement.Location) =>
    unit.model.atomicHierarchy.residueAtomSegments.index[element];
  return {
    type: 'secondary',
    ranges: (at) => {
      const ss = of(at.unit);
      // a file's bends are turns; a computed assignment's are not (DSSP assigns them freely, the cartoon draws none)
      return ss && secondaryCategory(ss.type[ss.getIndex(residueOf(at))], ss === ownOf(at.unit.model));
    },
    [RangeElement]: (at) => {
      const ss = of(at.unit);
      return ss?.key[ss.getIndex(residueOf(at))];
    },
  };
}

export const SecondaryTrack: DescribedTrack = {
  id: BandTracks.secondary,
  label: BuiltInTrackLabels.secondary,
  layer: ({ data }) => data && secondaryLayer(data),
  // the cartoon's own computation, made once a structure; none where the files say it. One that cannot be computed: the
  // model's own stays
  prepare({ data, assets }) {
    const root = data?.root;
    if (!root || Computed.get(root).value || root.models.every(takesOwn)) return undefined;
    return Computed.attach({ runtime: SyncRuntimeContext, assetManager: assets }, root).catch(() => undefined);
  },
  version: ({ data }) => data && computedOf(data),
  // models of one file with one hierarchy share what the file says of it
  sameFor: (drawn, now) =>
    drawn.models.length === now.models.length &&
    now.models.every((m, i) => {
      const was = drawn.models[i];
      return was.sourceData === m.sourceData && was.atomicHierarchy === m.atomicHierarchy && takesOwn(m);
    }) &&
    !computedOf(drawn) &&
    !computedOf(now),
};
