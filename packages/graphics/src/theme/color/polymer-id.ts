/**
 * Copyright (c) 2018-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Unit, StructureProperties, StructureElement, Bond, type Structure } from '@molstar/model/model/structure';

import { Color } from '@molstar/core/util/color';
import type { Location } from '@molstar/model/model/location';
import type { ColorTheme, LocationColor } from '../color.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ThemeDataContext } from '../theme.js';
import { byChain } from '../shared-value.js';
import { getPalette, getPaletteParams } from '@molstar/core/util/color/palette';
import type { TableLegend, ScaleLegend } from '@molstar/core/util/legend';
import { Segmentation } from '@molstar/core/data/int/segmentation';
import { ColorLists, getColorListFromName } from '@molstar/core/util/color/lists';
import { ColorThemeCategory } from './categories.js';

const DefaultList = 'dark-2';
const DefaultColor = Color(0xfafafa);
const Description = 'Gives every polymer chain a color based on its `asym_id` value.';

export const PolymerIdColorThemeParams = {
  ...getPaletteParams({ type: 'colors', colorList: DefaultList }),
};
export type PolymerIdColorThemeParams = typeof PolymerIdColorThemeParams;
export function getPolymerIdColorThemeParams(ctx: ThemeDataContext) {
  const params = PD.clone(PolymerIdColorThemeParams);
  if (ctx.structure) {
    if (getPolymerAsymIdSerialMap(ctx.structure.root).size > ColorLists[DefaultList].list.length) {
      params.palette.defaultValue.name = 'colors';
      params.palette.defaultValue.params = {
        ...params.palette.defaultValue.params,
        list: { kind: 'interpolate', colors: getColorListFromName(DefaultList).list },
      };
    }
  }
  return params;
}

function getAsymId(unit: Unit): StructureElement.Property<string> {
  switch (unit.kind) {
    case Unit.Kind.Atomic:
      return StructureProperties.chain.label_asym_id;
    case Unit.Kind.Spheres:
    case Unit.Kind.Gaussians:
      return StructureProperties.coarse.asym_id;
  }
}

function getPolymerAsymIdSerialMap(structure: Structure) {
  const map = new Map<string, number>();
  for (let i = 0, il = structure.unitSymmetryGroups.length; i < il; ++i) {
    const unit = structure.unitSymmetryGroups[i].units[0];
    const { model } = unit;
    if (Unit.isAtomic(unit)) {
      const { chainAtomSegments, chains } = model.atomicHierarchy;
      const chainIt = Segmentation.transientSegments(chainAtomSegments, unit.elements);
      while (chainIt.hasNext) {
        const { index: chainIndex } = chainIt.move();
        const entityId = chains.label_entity_id.value(chainIndex);
        const eI = model.entities.getEntityIndex(entityId);
        if (model.entities.data.type.value(eI) === 'polymer') {
          const asymId = chains.label_asym_id.value(chainIndex);
          if (!map.has(asymId)) map.set(asymId, map.size);
        }
      }
    } else if (Unit.isCoarse(unit)) {
      const { chainElementSegments, asym_id, entityKey } = unit.coarseElements;
      const chainIt = Segmentation.transientSegments(chainElementSegments, unit.elements);
      while (chainIt.hasNext) {
        const { start, end } = chainIt.move();
        // (of one asym id, its elements can be of several entities)
        for (let j = start; j < end; ++j) {
          if (model.entities.data.type.value(entityKey[unit.elements[j]]) !== 'polymer') continue;
          const asymId = asym_id.value(unit.elements[j]);
          if (!map.has(asymId)) map.set(asymId, map.size);
          break;
        }
      }
    }
  }
  return map;
}

export function PolymerIdColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<PolymerIdColorThemeParams>,
): ColorTheme<PolymerIdColorThemeParams> {
  let color: LocationColor;
  let legend: ScaleLegend | TableLegend | undefined;

  if (ctx.structure) {
    const l = StructureElement.Location.create(ctx.structure);
    const polymerAsymIdSerialMap = getPolymerAsymIdSerialMap(ctx.structure.root);

    const labelTable = Array.from(polymerAsymIdSerialMap.keys());
    const valueLabel = (i: number) => labelTable[i];

    const palette = getPalette(polymerAsymIdSerialMap.size, props, { valueLabel });
    legend = palette.legend;

    const chainColor = byChain((location) => {
      if (Unit.isCoarse(location.unit) && StructureProperties.entity.type(location) !== 'polymer') return DefaultColor;
      const serial = polymerAsymIdSerialMap.get(getAsymId(location.unit)(location));
      return serial === undefined ? DefaultColor : palette.color(serial);
    });

    color = (location: Location): Color => {
      if (StructureElement.Location.is(location)) {
        return chainColor(location);
      } else if (Bond.isLocation(location)) {
        l.unit = location.aUnit;
        l.element = location.aUnit.elements[location.aIndex];
        return chainColor(l);
      }
      return DefaultColor;
    };
  } else {
    color = () => DefaultColor;
  }

  return {
    factory: PolymerIdColorTheme,
    granularity: 'group',
    color,
    props,
    description: Description,
    legend,
  };
}

export const PolymerIdColorThemeProvider: ColorTheme.Provider<PolymerIdColorThemeParams, 'polymer-id'> = {
  name: 'polymer-id',
  label: 'Polymer Chain Id',
  category: ColorThemeCategory.Chain,
  factory: PolymerIdColorTheme,
  getParams: getPolymerIdColorThemeParams,
  defaultValues: PD.getDefaultValues(PolymerIdColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure,
};
