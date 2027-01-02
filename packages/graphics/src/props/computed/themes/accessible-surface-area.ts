/**
 * Copyright (c) 2019-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.bittrich@rcsb.org>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color, ColorScale } from '@molstar/core/util/color';
import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import type { ColorTheme, LocationColor } from '@molstar/graphics/theme/color';
import { Bond, StructureElement, StructureProperties, Unit } from '@molstar/model/model/structure';
import { AccessibleSurfaceAreaProvider } from '@molstar/model/props/computed/accessible-surface-area';
import { AccessibleSurfaceArea } from '@molstar/model/props/computed/accessible-surface-area/shrake-rupley';
import type { CustomProperty } from '@molstar/model/props/common/custom-property';
import type { Location } from '@molstar/model/model/location';
import { hash2 } from '@molstar/core/data/util';
import { ColorThemeCategory } from '@molstar/graphics/theme/color/categories';

const DefaultColor = Color(0xfafafa);
const Description = 'Assigns a color based on the relative accessible surface area of a residue.';

export const AccessibleSurfaceAreaColorThemeParams = {
  list: PD.ColorList('yellow-green-blue', { presetKind: 'scale' }),
};
export type AccessibleSurfaceAreaColorThemeParams = typeof AccessibleSurfaceAreaColorThemeParams;
export function getAccessibleSurfaceAreaColorThemeParams(ctx: ThemeDataContext) {
  return AccessibleSurfaceAreaColorThemeParams; // TODO return copy
}
export function AccessibleSurfaceAreaColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<AccessibleSurfaceAreaColorThemeParams>,
): ColorTheme<AccessibleSurfaceAreaColorThemeParams> {
  let color: LocationColor;

  const scale = ColorScale.create({
    listOrName: props.list.colors,
    minLabel: 'buried',
    maxLabel: 'exposed',
    domain: [0.0, 1.0],
  });

  const accessibleSurfaceArea = ctx.structure && AccessibleSurfaceAreaProvider.get(ctx.structure);
  const contextHash = accessibleSurfaceArea ? hash2(accessibleSurfaceArea.id, accessibleSurfaceArea.version) : -1;

  if (accessibleSurfaceArea?.value && ctx.structure) {
    const l = StructureElement.Location.create(ctx.structure);
    const getValue = AccessibleSurfaceArea.createGetValue(accessibleSurfaceArea.value);
    // the last area's and name's: the atoms of a residue follow each other, those left out of the computation between
    let lastValue = -1;
    let lastCompId = '';
    let lastColor = DefaultColor;
    const getColor = (location: StructureElement.Location) => {
      const value = getValue(location);
      if (value === -1) return DefaultColor;
      const compId = StructureProperties.atom.label_comp_id(location);
      if (value !== lastValue || compId !== lastCompId) {
        lastColor = scale.color(AccessibleSurfaceArea.normalize(compId, value));
        lastValue = value;
        lastCompId = compId;
      }
      return lastColor;
    };

    color = (location: Location): Color => {
      if (StructureElement.Location.is(location) && Unit.isAtomic(location.unit)) {
        return getColor(location);
      } else if (Bond.isLocation(location)) {
        l.unit = location.aUnit;
        l.element = location.aUnit.elements[location.aIndex];
        return getColor(l);
      }
      return DefaultColor;
    };
  } else {
    color = () => DefaultColor;
  }

  return {
    factory: AccessibleSurfaceAreaColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color,
    props,
    contextHash,
    description: Description,
    legend: scale ? scale.legend : undefined,
  };
}

export const AccessibleSurfaceAreaColorThemeProvider: ColorTheme.Provider<
  AccessibleSurfaceAreaColorThemeParams,
  'accessible-surface-area'
> = {
  name: 'accessible-surface-area',
  label: 'Accessible Surface Area',
  category: ColorThemeCategory.Residue,
  factory: AccessibleSurfaceAreaColorTheme,
  getParams: getAccessibleSurfaceAreaColorThemeParams,
  defaultValues: PD.getDefaultValues(AccessibleSurfaceAreaColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure,
  ensureCustomProperties: {
    attach: (ctx: CustomProperty.Context, data: ThemeDataContext) =>
      data.structure ? AccessibleSurfaceAreaProvider.attach(ctx, data.structure, void 0, true) : Promise.resolve(),
    detach: (data) => data.structure && AccessibleSurfaceAreaProvider.ref(data.structure, false),
  },
};
