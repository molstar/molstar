/**
 * Copyright (c) 2019-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type Color, ColorScale } from '@molstar/core/util/color';
import { StructureElement, Unit, Bond, type ElementIndex } from '@molstar/model/model/structure';
import type { Location } from '@molstar/model/model/location';
import type { ColorTheme } from '../color.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ThemeDataContext } from '../theme.js';
import { ResidueHydrophobicity } from '@molstar/model/model/structure/model/types';
import { ColorThemeCategory } from './categories.js';

const Description =
  'Assigns a color to every amino acid according to the "Experimentally determined hydrophobicity scale for proteins at membrane interfaces" by Wimely and White (doi:10.1038/nsb1096-842).';

export const HydrophobicityColorThemeParams = {
  list: PD.ColorList('red-yellow-green', { presetKind: 'scale' }),
  scale: PD.Select('DGwif', [
    ['DGwif', 'DG water-membrane'],
    ['DGwoct', 'DG water-octanol'],
    ['Oct-IF', 'DG difference'],
  ] as const),
};
export type HydrophobicityColorThemeParams = typeof HydrophobicityColorThemeParams;
export function getHydrophobicityColorThemeParams(ctx: ThemeDataContext) {
  return HydrophobicityColorThemeParams; // TODO return copy
}

const scaleIndexMap = { DGwif: 0, DGwoct: 1, 'Oct-IF': 2 };

export function hydrophobicity(compId: string, scaleIndex: number): number {
  const c = (ResidueHydrophobicity as { [k: string]: number[] })[compId];
  return c === undefined ? 0 : c[scaleIndex];
}

function getAtomicCompId(unit: Unit.Atomic, element: ElementIndex) {
  return unit.model.atomicHierarchy.atoms.label_comp_id.value(element);
}

function getCoarseCompId(unit: Unit.Spheres | Unit.Gaussians, element: ElementIndex) {
  const seqIdBegin = unit.coarseElements.seq_id_begin.value(element);
  const seqIdEnd = unit.coarseElements.seq_id_end.value(element);
  if (seqIdBegin === seqIdEnd) {
    const entityKey = unit.coarseElements.entityKey[element];
    // none for an entity without a sequence
    const seq = unit.model.sequence.byEntityKey[entityKey]?.sequence;
    return seq?.compId.value(seqIdBegin - 1); // 1-indexed
  }
}

/** The scale of `props` and a residue's color on it by its name (`label_comp_id`); of none or an unlisted one: at 0 */
export function getHydrophobicityScale(props: PD.Values<HydrophobicityColorThemeParams>) {
  const scaleIndex = scaleIndexMap[props.scale];

  // get domain
  let min = Infinity;
  let max = -Infinity;
  for (const name in ResidueHydrophobicity) {
    const val = (ResidueHydrophobicity as { [k: string]: number[] })[name][scaleIndex];
    min = Math.min(min, val);
    max = Math.max(max, val);
  }

  const scale = ColorScale.create({
    listOrName: props.list.colors,
    domain: [max, min],
    minLabel: 'Hydrophilic',
    maxLabel: 'Hydrophobic',
  });
  return { scale, color: (compId?: string) => scale.color(compId ? hydrophobicity(compId, scaleIndex) : 0) };
}

export function HydrophobicityColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<HydrophobicityColorThemeParams>,
): ColorTheme<HydrophobicityColorThemeParams> {
  const { scale, color: colorOf } = getHydrophobicityScale(props);
  // the last name's: the atoms of a residue follow each other
  let lastCompId: string | undefined;
  let lastColor = colorOf();

  function color(location: Location): Color {
    let compId: string | undefined;
    if (StructureElement.Location.is(location)) {
      if (Unit.isAtomic(location.unit)) {
        compId = getAtomicCompId(location.unit, location.element);
      } else {
        compId = getCoarseCompId(location.unit, location.element);
      }
    } else if (Bond.isLocation(location)) {
      if (Unit.isAtomic(location.aUnit)) {
        compId = getAtomicCompId(location.aUnit, location.aUnit.elements[location.aIndex]);
      } else {
        compId = getCoarseCompId(location.aUnit, location.aUnit.elements[location.aIndex]);
      }
    }
    if (compId !== lastCompId) {
      lastColor = colorOf(compId);
      lastCompId = compId;
    }
    return lastColor;
  }

  return {
    factory: HydrophobicityColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color,
    props,
    description: Description,
    legend: scale ? scale.legend : undefined,
  };
}

export const HydrophobicityColorThemeProvider: ColorTheme.Provider<HydrophobicityColorThemeParams, 'hydrophobicity'> = {
  name: 'hydrophobicity',
  label: 'Hydrophobicity',
  category: ColorThemeCategory.Residue,
  factory: HydrophobicityColorTheme,
  getParams: getHydrophobicityColorThemeParams,
  defaultValues: PD.getDefaultValues(HydrophobicityColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure,
};
