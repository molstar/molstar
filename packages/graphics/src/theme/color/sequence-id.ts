/**
 * Copyright (c) 2018-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Unit, StructureElement, Bond, type ElementIndex } from '@molstar/model/model/structure';

import { ColorScale, Color } from '@molstar/core/util/color';
import type { Location } from '@molstar/model/model/location';
import type { ColorTheme } from '../color.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ThemeDataContext } from '../theme.js';
import { byChain, byResidue } from '../shared-value.js';
import { ColorThemeCategory } from './categories.js';

const DefaultColor = Color(0xcccccc);
const Description = 'Gives every polymer residue a color based on its `seq_id` value.';

export const SequenceIdColorThemeParams = {
  list: PD.ColorList('turbo-no-black', { presetKind: 'scale' }),
};
export type SequenceIdColorThemeParams = typeof SequenceIdColorThemeParams;
export function getSequenceIdColorThemeParams(ctx: ThemeDataContext) {
  return SequenceIdColorThemeParams; // TODO return copy
}

/** The `label_seq_id` of an atom's residue, the middle of the range of a coarse element */
export function getSeqId(unit: Unit, element: ElementIndex): number {
  const { model } = unit;
  switch (unit.kind) {
    case Unit.Kind.Atomic:
      const residueIndex = model.atomicHierarchy.residueAtomSegments.index[element];
      return model.atomicHierarchy.residues.label_seq_id.value(residueIndex);
    case Unit.Kind.Spheres:
      return Math.round(
        (model.coarseHierarchy.spheres.seq_id_begin.value(element) +
          model.coarseHierarchy.spheres.seq_id_end.value(element)) /
          2,
      );
    case Unit.Kind.Gaussians:
      return Math.round(
        (model.coarseHierarchy.gaussians.seq_id_begin.value(element) +
          model.coarseHierarchy.gaussians.seq_id_end.value(element)) /
          2,
      );
  }
}

function getSequenceLength({ unit, element }: StructureElement.Location) {
  const { model } = unit;
  let entityId = '';
  switch (unit.kind) {
    case Unit.Kind.Atomic:
      const chainIndex = model.atomicHierarchy.chainAtomSegments.index[element];
      entityId = model.atomicHierarchy.chains.label_entity_id.value(chainIndex);
      break;
    case Unit.Kind.Spheres:
      entityId = model.coarseHierarchy.spheres.entity_id.value(element);
      break;
    case Unit.Kind.Gaussians:
      entityId = model.coarseHierarchy.gaussians.entity_id.value(element);
      break;
  }
  if (entityId === '') return 0;

  const entityIndex = model.entities.getEntityIndex(entityId);
  if (entityIndex === -1) return 0;

  const entity = model.sequence.byEntityKey[entityIndex];
  if (entity === undefined) return 0;

  return entity.sequence.length;
}

export function SequenceIdColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<SequenceIdColorThemeParams>,
): ColorTheme<SequenceIdColorThemeParams> {
  const scale = ColorScale.create({
    listOrName: props.list.colors,
    minLabel: 'Start',
    maxLabel: 'End',
  });
  const l = StructureElement.Location.create(ctx.structure);
  const chainSequenceLength = byChain(getSequenceLength);
  const getColor = byResidue((location): Color => {
    const seq_id = getSeqId(location.unit, location.element);
    if (seq_id > 0) {
      const seqLen = chainSequenceLength(location);
      if (seqLen) {
        scale.setDomain(0, seqLen - 1);
        return scale.color(seq_id);
      }
    }
    return DefaultColor;
  });
  const color = (location: Location): Color => {
    if (StructureElement.Location.is(location)) {
      return getColor(location);
    } else if (Bond.isLocation(location)) {
      l.unit = location.aUnit;
      l.element = location.aUnit.elements[location.aIndex];
      return getColor(l);
    }
    return DefaultColor;
  };

  return {
    factory: SequenceIdColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color,
    props,
    description: Description,
    legend: scale ? scale.legend : undefined,
  };
}

export const SequenceIdColorThemeProvider: ColorTheme.Provider<SequenceIdColorThemeParams, 'sequence-id'> = {
  name: 'sequence-id',
  label: 'Sequence Id',
  category: ColorThemeCategory.Residue,
  factory: SequenceIdColorTheme,
  getParams: getSequenceIdColorThemeParams,
  defaultValues: PD.getDefaultValues(SequenceIdColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure,
};
