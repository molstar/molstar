/**
 * Copyright (c) 2023-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Dominik Tichý <tichydominik451@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Bond, type Model, StructureElement, StructureProperties, Unit } from '@molstar/model/model/structure';
import { ColorTheme, type LocationColor } from '@molstar/graphics/theme/color';
import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Location } from '@molstar/model/model/location';
import { readTypeId, SbNcbrPartialChargesPropertyProvider } from './property.js';
import { ColorThemeCategory } from '@molstar/graphics/theme/color/categories';
import { modelPropertyHash } from '@molstar/graphics/theme/context-id';
import { ensureModelProperty } from '@molstar/graphics/theme/model-property';
import { byResidue } from '@molstar/graphics/theme/shared-value';
import { hashFnv32a } from '@molstar/core/data/util/hash-functions';

/** v5's: negative red, positive blue. */
export const ChargeColors = {
  Bond: Color(0xffffff),
  Error: Color(0x00ff00),
  MissingCharge: Color(0x66ff00),

  Negative: Color(0xff0000),
  Zero: Color(0xffffff),
  Positive: Color(0x0000ff),

  getColor: (charge: number, maxCharge: number): Color => {
    if (charge === 0) return ChargeColors.Zero;
    if (charge <= -maxCharge) return ChargeColors.Negative;
    if (charge >= maxCharge) return ChargeColors.Positive;

    const t = maxCharge !== 0 ? Math.abs(charge) / maxCharge : 1;
    const endColor = charge < 0 ? ChargeColors.Negative : ChargeColors.Positive;

    return Color.interpolate(ChargeColors.Zero, endColor, t);
  },
};

export const PartialChargesThemeParams = {
  maxAbsoluteCharge: PD.Numeric(
    0,
    { min: 0 },
    {
      label: 'Charge Range',
    },
  ),
  absolute: PD.Boolean(false, { isHidden: false, label: 'Use Range' }),
  chargeType: PD.Select(
    'residue',
    [
      ['atom', 'Atom charges'],
      ['residue', 'Residue charges'],
    ],
    { isHidden: false },
  ),
};
export type PartialChargesThemeParams = typeof PartialChargesThemeParams;

export function getPartialChargesThemeParams() {
  return PD.clone(PartialChargesThemeParams);
}

export function PartialChargesColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<PartialChargesThemeParams>,
): ColorTheme<PartialChargesThemeParams> {
  const models = ctx.structure?.models;
  if (!models?.length) {
    throw new Error('No model found');
  }
  if (!models.some((model) => SbNcbrPartialChargesPropertyProvider.get(model).value)) {
    throw new Error('No partial charges data found');
  }

  const { absolute, chargeType } = props;
  // each model by the set it reads, all on one scale
  const charges = new Map<Model, ReadonlyMap<number, number>>();
  const typeIds = models.map(readTypeId);
  let maxCharge = 0;
  models.forEach((model, i) => {
    const data = SbNcbrPartialChargesPropertyProvider.get(model).value;
    if (!data) return;
    const [ofModel, max] =
      chargeType === 'atom'
        ? [data.typeIdToAtomIdToCharge, data.maxAbsoluteAtomCharges]
        : [data.typeIdToResidueToCharge, data.maxAbsoluteResidueCharges];
    const chargeMap = ofModel.get(typeIds[i]);
    if (chargeMap) charges.set(model, chargeMap);
    maxCharge = Math.max(maxCharge, max.get(typeIds[i]) || 0);
  });
  if (absolute) maxCharge = Math.max(0, props.maxAbsoluteCharge);

  // forces coloring updates
  const contextHash = hashFnv32a([modelPropertyHash(ctx.structure, SbNcbrPartialChargesPropertyProvider), ...typeIds]);

  let color: LocationColor;

  if (charges.size === 0) {
    color = (_: Location): Color => ChargeColors.MissingCharge;
  } else {
    const l = StructureElement.Location.create(ctx.structure?.root);
    // once a theme: it is asked for every atom, and a console line costs far more than a color
    let isMissingReported = false;
    const reportMissing = (id: number) => {
      if (!isMissingReported) console.warn('No charge found for some atoms, the first of id', id);
      isMissingReported = true;
    };

    let model: Model | undefined;
    let chargeMap: ReadonlyMap<number, number> | undefined;
    const getChargeColor = (location: StructureElement.Location): Color => {
      const { unit } = location;
      if (!Unit.isAtomic(unit)) return ChargeColors.MissingCharge;
      if (unit.model !== model) {
        model = unit.model;
        chargeMap = charges.get(model);
      }
      if (!chargeMap) return ChargeColors.MissingCharge;

      const id = StructureProperties.atom.id(location);
      const charge = chargeMap.get(id);
      if (charge !== undefined) return ChargeColors.getColor(charge, maxCharge);

      reportMissing(id);
      return ChargeColors.MissingCharge;
    };
    const getColor = chargeType === 'residue' ? byResidue(getChargeColor) : getChargeColor;

    color = (location: Location): Color => {
      if (StructureElement.Location.is(location)) {
        return getColor(location);
      } else if (Bond.isLocation(location)) {
        l.unit = location.aUnit;
        l.element = location.aUnit.elements[location.aIndex];
        return getColor(l);
      }
      return ChargeColors.MissingCharge;
    };
  }

  return {
    factory: PartialChargesColorTheme,
    granularity: 'group',
    color,
    props,
    description: 'Color atoms and residues based on their partial charge.',
    preferSmoothing: false,
    contextHash,
  };
}

export const SbNcbrPartialChargesColorThemeProvider: ColorTheme.Provider<
  PartialChargesThemeParams,
  'sb-ncbr-partial-charges'
> = {
  label: 'SB NCBR Partial Charges',
  name: 'sb-ncbr-partial-charges',
  category: ColorThemeCategory.Atom,
  factory: PartialChargesColorTheme,
  getParams: getPartialChargesThemeParams,
  defaultValues: PD.getDefaultValues(PartialChargesThemeParams),
  isApplicable: (ctx: ThemeDataContext) =>
    !!ctx.structure && ctx.structure.models.some((model) => SbNcbrPartialChargesPropertyProvider.isApplicable(model)),
  ensureCustomProperties: ensureModelProperty(SbNcbrPartialChargesPropertyProvider),
};
