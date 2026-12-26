/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Lukáš Polák <admin@lukaspolak.cz>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Color, ColorScale } from '@molstar/core/util/color';
import { StructureElement, Unit, Bond, type ElementIndex, type Structure } from '@molstar/model/model/structure';
import type { Location } from '@molstar/model/model/location';
import type { ColorTheme } from '../color.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ThemeDataContext } from '../theme.js';
import { contextId } from '../context-id.js';
import { hashFnv32a } from '@molstar/core/data/util/hash-functions';
import { ColorThemeCategory } from './categories.js';

const DefaultUncertaintyColor = Color(0xffff99);
const Description = `Assigns a color based on the uncertainty or disorder of an element's position, e.g. B-factor or RMSF, depending on the data availability and experimental technique.`;

export const UncertaintyColorThemeParams = {
  domain: PD.Interval([0, 100]),
  list: PD.ColorList('red-white-blue', { presetKind: 'scale' }),
};
export type UncertaintyColorThemeParams = typeof UncertaintyColorThemeParams;
export function getUncertaintyColorThemeParams(ctx: ThemeDataContext) {
  return UncertaintyColorThemeParams; // TODO return copy
}

export function getUncertainty(unit: Unit, element: ElementIndex): number {
  if (Unit.isAtomic(unit)) {
    return unit.model.atomicConformation.B_iso_or_equiv.value(element);
  } else if (Unit.isSpheres(unit)) {
    return unit.model.coarseConformation.spheres.rmsf[element];
  } else {
    return 0;
  }
}

/**
 * By the values themselves: they differ between the models of a file (NMR), and are one column for the frames of a
 * coordinate trajectory, which need no new colors
 */
function getContextHash(structure: Structure): number {
  const ids: number[] = [];
  for (const { atomicConformation, coarseHierarchy, coarseConformation } of structure.models) {
    ids.push(contextId(atomicConformation.B_iso_or_equiv));
    if (coarseHierarchy.isDefined) ids.push(contextId(coarseConformation.spheres.rmsf));
  }
  return hashFnv32a(ids);
}

export function UncertaintyColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<UncertaintyColorThemeParams>,
): ColorTheme<UncertaintyColorThemeParams> {
  let scale: ColorScale;

  if (props.list.kind === 'set') {
    scale = ColorScale.createDiscrete({
      reverse: true,
      domain: props.domain,
      listOrName: props.list.colors,
    });
  } else {
    scale = ColorScale.create({
      reverse: true,
      domain: props.domain,
      listOrName: props.list.colors,
    });
  }

  // TODO calc domain based on data, set min/max as 10/90 percentile to be robust against outliers

  function color(location: Location): Color {
    if (StructureElement.Location.is(location)) {
      return scale.color(getUncertainty(location.unit, location.element));
    } else if (Bond.isLocation(location)) {
      return scale.color(getUncertainty(location.aUnit, location.aUnit.elements[location.aIndex]));
    }
    return DefaultUncertaintyColor;
  }

  return {
    factory: UncertaintyColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color,
    props,
    contextHash: ctx.structure ? getContextHash(ctx.structure) : -1,
    description: Description,
    legend: scale ? scale.legend : undefined,
  };
}

export const UncertaintyColorThemeProvider: ColorTheme.Provider<UncertaintyColorThemeParams, 'uncertainty'> = {
  name: 'uncertainty',
  label: 'Uncertainty/Disorder',
  category: ColorThemeCategory.Atom,
  factory: UncertaintyColorTheme,
  getParams: getUncertaintyColorThemeParams,
  defaultValues: PD.getDefaultValues(UncertaintyColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) =>
    !!ctx.structure &&
    ctx.structure.models.some((m) => m.atomicConformation.B_iso_or_equiv.isDefined || m.coarseHierarchy.isDefined),
};
