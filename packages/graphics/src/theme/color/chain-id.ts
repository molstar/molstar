/**
 * Copyright (c) 2018-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Taylor Hoffmann <taylor@hoffmann.io>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  Unit,
  StructureProperties,
  StructureElement,
  Bond,
  type Structure,
  Model,
} from '@molstar/model/model/structure';
import { Color } from '@molstar/core/util/color';
import type { Location } from '@molstar/model/model/location';
import type { ColorTheme, LocationColor } from '../color.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ThemeDataContext } from '../theme.js';
import { byChain } from '../shared-value.js';
import { getPaletteParams, getPalette } from '@molstar/core/util/color/palette';
import { type ScaleLegend, TableLegend } from '@molstar/core/util/legend';
import { ColorThemeCategory } from './categories.js';

const DefaultList = 'many-distinct';
const DefaultColor = Color(0xfafafa);
const Description = 'Gives every chain a color based on its `asym_id` value.';

export const ChainIdColorThemeParams = {
  asymId: PD.Select('auth', PD.arrayToOptions<AsymIdType>(['auth', 'label'])),
  ...getPaletteParams({ type: 'colors', colorList: DefaultList }),
};
export type ChainIdColorThemeParams = typeof ChainIdColorThemeParams;
export function getChainIdColorThemeParams(ctx: ThemeDataContext) {
  const params = PD.clone(ChainIdColorThemeParams);
  if (ctx.structure?.models.some((m) => m.coarseHierarchy.isDefined)) {
    params.asymId.defaultValue = 'label';
  }
  return params;
}

type AsymIdType = 'auth' | 'label';

function getAsymId(unit: Unit, type: AsymIdType): StructureElement.Property<string> {
  switch (unit.kind) {
    case Unit.Kind.Atomic:
      return type === 'auth' ? StructureProperties.chain.auth_asym_id : StructureProperties.chain.label_asym_id;
    case Unit.Kind.Spheres:
    case Unit.Kind.Gaussians:
      return StructureProperties.coarse.asym_id;
  }
}

function getAsymIdKey(location: StructureElement.Location, type: AsymIdType) {
  const asymId = getAsymId(location.unit, type)(location);
  return location.structure.root.models.length > 1 ? getKey(location.unit.model, asymId) : asymId;
}

function getKey(model: Model, asymId: string) {
  return `${asymId}|${(Model.Index.get(model).value || 0) + 1}`;
}

/**
 * Cached on the structure: every theme created for it (one per representation) shares the map, while its models keep
 * their numbers (the engine may give them after the first pictures of an update are made: a map kept past that would
 * hold the structure to the palette's start)
 */
function getAsymIdSerialMap(structure: Structure, type: AsymIdType): Map<string, number> {
  const prop = `__ChainIdColorTheme_AsymIdSerialMap_${type}__`;
  // (a single model's index is in no key)
  const { models } = structure;
  const numbers = models
    .map((m) => `${models.length > 1 ? Model.Index.get(m).value : ''}|${Model.AsymIdOffset.get(m).value?.[type]}`)
    .join();
  const cached: { numbers: string; map: Map<string, number> } | undefined = structure.currentPropertyData[prop];
  if (cached?.numbers === numbers) return cached.map;

  const map = new Map<string, number>();
  for (const m of structure.models) {
    const asymIdOffset = Model.AsymIdOffset.get(m).value;
    const offset = (type === 'auth' ? asymIdOffset?.auth : asymIdOffset?.label) || 0;
    let count = 0;
    m.properties.structAsymMap.forEach(({ auth_id }, label_id) => {
      const asymId = type === 'auth' ? auth_id : label_id;
      const k = structure.models.length > 1 ? getKey(m, asymId) : asymId;
      if (!map.has(k)) {
        map.set(k, count + offset);
        ++count;
      }
    });
  }
  structure.currentPropertyData[prop] = { numbers, map };
  return map;
}

export function ChainIdColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<ChainIdColorThemeParams>,
): ColorTheme<ChainIdColorThemeParams> {
  let color: LocationColor;
  let legend: ScaleLegend | TableLegend | undefined;

  if (ctx.structure) {
    const l = StructureElement.Location.create(ctx.structure.root);
    const asymIdSerialMap = getAsymIdSerialMap(ctx.structure.root, props.asymId);

    const labelTable = Array.from(asymIdSerialMap.keys());
    const valueLabel = (i: number) => labelTable[i];

    const palette = getPalette(asymIdSerialMap.size, props, { valueLabel });
    legend = palette.legend;
    // a further structure's chains go on in the palette (`Model.AsymIdOffset`): the table says the colors they have
    if (legend?.kind === 'table-legend') {
      const labels = new Map<Color, string>();
      asymIdSerialMap.forEach((serial, label) => {
        const color = palette.color(serial);
        const others = labels.get(color);
        labels.set(color, others === undefined ? label : `${others}, ${label}`);
      });
      legend = TableLegend(Array.from(labels, ([color, label]) => [label, color]));
    }

    const chainColor = byChain((location) => {
      const serial = asymIdSerialMap.get(getAsymIdKey(location, props.asymId));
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
    factory: ChainIdColorTheme,
    granularity: 'group',
    color,
    props,
    description: Description,
    legend,
  };
}

export const ChainIdColorThemeProvider: ColorTheme.Provider<ChainIdColorThemeParams, 'chain-id'> = {
  name: 'chain-id',
  label: 'Chain Id',
  category: ColorThemeCategory.Chain,
  factory: ChainIdColorTheme,
  getParams: getChainIdColorThemeParams,
  defaultValues: PD.getDefaultValues(ChainIdColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure,
};
