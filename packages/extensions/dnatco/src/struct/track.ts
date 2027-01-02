/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The NtC classes' sequence track (the package's `_spec`, Plugin part; plugin › Sequence › Tracks): each nucleotide's step
// to the next one, a range a class in the pyramids' colors (the step's first half's), its cell the class and its confal
// score, the views' hover text's. Read from the file, once.

import { OrderedSet } from '@molstar/core/data/int';
import { Model, StructureElement, StructureProperties, Unit } from '@molstar/model/model/structure';
import type { LabelProvider } from '@molstar/struct-plugin';
import { categoryColor, type SequenceTrackProvider } from '@molstar/struct-plugin/extension';
import { ErrorColor, NtCColors } from '../color.js';
import { Dnatco } from '../property.js';
import type { DnatcoTypes } from '../types.js';
import { NtcLabelId, NtcTrackId } from './types.js';

/** Of a file: the steps of all its models, and of the frames of coordinates that move them. */
const Read = new WeakMap<Model['sourceData'], DnatcoTypes.Steps | undefined>();
function stepsOf(model: Model): DnatcoTypes.Steps | undefined {
  const { sourceData } = model;
  if (!Read.has(sourceData)) {
    const data = Dnatco.isApplicable(model) ? Dnatco.getCifData(model) : undefined;
    Read.set(sourceData, data && Dnatco.getStepsFromCif(model, data.steps, data.stepsSummary));
  }
  return Read.get(sourceData);
}

const { chain, residue } = StructureProperties;
/** The step a nucleotide begins (its first alternate conformation's); undefined: the last of its chain, or none. */
export function stepAt(at: StructureElement.Location): DnatcoTypes.Step | undefined {
  if (!Unit.isAtomic(at.unit)) return undefined;
  const { model } = at.unit;
  const steps = stepsOf(model);
  const on = steps?.mapping[Model.getNumInFile(model) - 1]?.get(chain.auth_asym_id(at))?.get(residue.auth_seq_id(at));
  const ins = residue.pdbx_PDB_ins_code(at);
  const i = on?.find((k) => steps!.steps[k].PDB_ins_code_1 === ins);
  return i === undefined ? undefined : steps!.steps[i];
}

const confalText = (step: DnatcoTypes.Step) => `confal ${step.confal_score}`;

/** Each class's color: its upper half's in the pyramids' theme. */
const ClassColors: Record<string, number> = {};
for (const [key, color] of Object.entries(NtCColors)) if (key.endsWith('_Upr')) ClassColors[key.slice(0, -4)] = color;

export const NtcTrack: SequenceTrackProvider = {
  id: NtcTrackId,
  label: 'NtC class',
  layer: () => ({
    // a class the theme has no color for, in its error color
    ranges: (at) => {
      const ntc = stepAt(at)?.NtC;
      return ntc === undefined || ntc in ClassColors ? ntc : 'other';
    },
    color: categoryColor({ ...ClassColors, other: ErrorColor }),
  }),
  cell(_r, at) {
    const step = at && stepAt(at);
    return step && { text: step.NtC, note: confalText(step) };
  },
};

/** The hover line of a nucleotide: its step's class and score, the track's words. */
export const NtcLabel: LabelProvider = {
  id: NtcLabelId,
  priority: 5,
  line(_t, ctx) {
    const loci = ctx.loci();
    if (loci?.elements.length !== 1) return undefined;
    const { unit, indices } = loci.elements[0];
    const at = (i: number) => unit.elements[OrderedSet.getAt(indices, i)];
    const { index } = unit.model.atomicHierarchy.residueAtomSegments;
    // a step is a nucleotide's: nothing for a chain
    if (!Unit.isAtomic(unit) || index[at(0)] !== index[at(OrderedSet.size(indices) - 1)]) return undefined;
    const step = stepAt(StructureElement.Location.create(loci.structure, unit, at(0)));
    return step && { text: `NtC: ${step.NtC} (${confalText(step)})`, format: 'text' };
  },
};
