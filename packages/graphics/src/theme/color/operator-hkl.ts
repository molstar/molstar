/**
 * Copyright (c) 2019-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Taylor Hoffmann <taylor@hoffmann.io>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Color } from '@molstar/core/util/color';
import { StructureElement, Bond, type Structure } from '@molstar/model/model/structure';
import type { Location } from '@molstar/model/model/location';
import type { ColorTheme, LocationColor } from '../color.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ThemeDataContext } from '../theme.js';
import { getPaletteParams, getPalette } from '@molstar/core/util/color/palette';
import type { ScaleLegend, TableLegend } from '@molstar/core/util/legend';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { integerDigitCount } from '@molstar/core/util/number';
import { ColorLists, getColorListFromName } from '@molstar/core/util/color/lists';
import { ColorThemeCategory } from './categories.js';

const DefaultList = 'dark-2';
const DefaultColor = Color(0xcccccc);
const Description = `Assigns a color based on the operator HKL value of a transformed chain.`;

export const OperatorHklColorThemeParams = {
  ...getPaletteParams({ type: 'colors', colorList: DefaultList }),
};
export type OperatorHklColorThemeParams = typeof OperatorHklColorThemeParams;
export function getOperatorHklColorThemeParams(ctx: ThemeDataContext) {
  const params = PD.clone(OperatorHklColorThemeParams);
  if (ctx.structure && !ctx.structure.isEmpty) {
    if (getOperatorHklSerialMap(ctx.structure.root).map.size > ColorLists[DefaultList].list.length) {
      params.palette.defaultValue.name = 'colors';
      params.palette.defaultValue.params = {
        ...params.palette.defaultValue.params,
        list: { kind: 'interpolate', colors: getColorListFromName(DefaultList).list },
      };
    }
  }
  return params;
}

const hklOffset = 10000;

function hklKey(hkl: Vec3) {
  return hkl.map((v) => `${v + hklOffset}`.padStart(5, '0')).join('');
}

function hklKeySplit(key: string) {
  const len = integerDigitCount(hklOffset, 0);
  const h = parseInt(key.substr(0, len));
  const k = parseInt(key.substr(len, len));
  const l = parseInt(key.substr(len + len, len));
  return Vec3.create(h - hklOffset, k - hklOffset, l - hklOffset);
}

function formatHkl(hkl: Vec3) {
  return hkl.map((v) => v + 5).join('');
}

const OperatorHklSerialMapProp = '__OperatorHklColorTheme_SerialMap__';

/** Cached on the structure: read by the params getter and every theme created for it */
function getOperatorHklSerialMap(structure: Structure): { min: Vec3; max: Vec3; map: Map<string, number> } {
  const cached = structure.currentPropertyData[OperatorHklSerialMapProp];
  if (cached) return cached;

  const map = new Map<string, number>();
  const set = new Set<string>();
  for (let i = 0, il = structure.units.length; i < il; ++i) {
    const k = hklKey(structure.units[i].conformation.operator.hkl);
    set.add(k);
  }
  const arr = Array.from(set.values()).sort();
  arr.forEach((k) => map.set(k, map.size));
  // (a structure without atoms has no operators)
  const min = arr.length > 0 ? hklKeySplit(arr[0]) : Vec3();
  const max = arr.length > 0 ? hklKeySplit(arr[arr.length - 1]) : Vec3();
  const result = { min, max, map };
  structure.currentPropertyData[OperatorHklSerialMapProp] = result;
  return result;
}

export function OperatorHklColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<OperatorHklColorThemeParams>,
): ColorTheme<OperatorHklColorThemeParams> {
  let color: LocationColor;
  let legend: ScaleLegend | TableLegend | undefined;

  if (ctx.structure) {
    const { min, max, map } = getOperatorHklSerialMap(ctx.structure.root);

    const labelTable: string[] = [];
    map.forEach((v, k) => {
      const i = v % map.size;
      const label = formatHkl(hklKeySplit(k));
      if (labelTable[i] === undefined) labelTable[i] = label;
      else labelTable[i] += `, ${label}`;
    });

    const labelOptions = {
      minLabel: formatHkl(min),
      maxLabel: formatHkl(max),
      valueLabel: (i: number) => labelTable[i],
    };

    const palette = getPalette(map.size, props, labelOptions);
    legend = palette.legend;

    color = (location: Location): Color => {
      let serial: number | undefined = undefined;
      if (StructureElement.Location.is(location)) {
        const k = hklKey(location.unit.conformation.operator.hkl);
        serial = map.get(k);
      } else if (Bond.isLocation(location)) {
        const k = hklKey(location.aUnit.conformation.operator.hkl);
        serial = map.get(k);
      }
      return serial === undefined ? DefaultColor : palette.color(serial);
    };
  } else {
    color = () => DefaultColor;
  }

  return {
    factory: OperatorHklColorTheme,
    granularity: 'instance',
    color,
    props,
    description: Description,
    legend,
  };
}

export const OperatorHklColorThemeProvider: ColorTheme.Provider<OperatorHklColorThemeParams, 'operator-hkl'> = {
  name: 'operator-hkl',
  label: 'Operator HKL',
  category: ColorThemeCategory.Symmetry,
  factory: OperatorHklColorTheme,
  getParams: getOperatorHklColorThemeParams,
  defaultValues: PD.getDefaultValues(OperatorHklColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure,
};
