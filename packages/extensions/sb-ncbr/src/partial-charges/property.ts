/**
 * Copyright (c) 2023-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Dominik Tichý <tichydominik451@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Model } from '@molstar/model/model/structure';
import { CustomProperty } from '@molstar/model/props/common/custom-property';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { arrayMinMax } from '@molstar/core/util/array';
import { Column } from '@molstar/core/data/db';

type TypeId = number;
type IdToCharge = Map<number, number>;
export interface SBNcbrPartialChargeData {
  typeIdToMethod: Map<TypeId, string>;
  typeIdToAtomIdToCharge: Map<TypeId, IdToCharge>;
  typeIdToResidueToCharge: Map<TypeId, IdToCharge>;
  maxAbsoluteAtomCharges: IdToCharge;
  maxAbsoluteResidueCharges: IdToCharge;
  maxAbsoluteAtomChargeAll: number;
  params: PartialChargesPropertyParams;
}

const PartialChargesPropertyParams = {
  typeId: PD.Select<number>(0, [[0, '0']]),
};
type PartialChargesPropertyParams = typeof PartialChargesPropertyParams;
const DefaultPartialChargesPropertyParams = PD.clone(PartialChargesPropertyParams);

function getParams(model: Model) {
  return getData(model).value?.params ?? DefaultPartialChargesPropertyParams;
}

type FileCharges = Pick<
  SBNcbrPartialChargeData,
  'typeIdToMethod' | 'typeIdToAtomIdToCharge' | 'maxAbsoluteAtomCharges' | 'params'
>;

const PropertyKey = 'sb-ncbr-partial-charges-property-data';

/** What the models of a file share: its charges, by atom id. */
function getFileCharges(model: Model): FileCharges {
  if (PropertyKey in model._staticPropertyData) return model._staticPropertyData[PropertyKey];

  const typeIdToMethod = getTypeIdToMethod(model);
  const typeIdToAtomIdToCharge = getTypeIdToAtomIdToCharge(model);
  const options = Array.from(typeIdToMethod.entries()).map(([typeId, method]) => [typeId, method] as [number, string]);

  const charges: FileCharges = {
    typeIdToMethod,
    typeIdToAtomIdToCharge,
    maxAbsoluteAtomCharges: getMaxAbsoluteCharges(typeIdToAtomIdToCharge),
    params: { typeId: PD.Select<number>(1, options) },
  };
  model._staticPropertyData[PropertyKey] = charges;
  return charges;
}

function getData(model: Model): CustomProperty.Data<SBNcbrPartialChargeData | undefined> {
  if (!SbNcbrPartialChargesPropertyProvider.isApplicable(model)) return { value: undefined };

  // the residues' charges are a model's own
  const data = CustomModelProperty.perModelData(model);
  let value = data[PropertyKey] as SBNcbrPartialChargeData | undefined;
  if (!value) {
    const file = getFileCharges(model);
    const typeIdToResidueToCharge = getTypeIdToResidueIdToCharge(model, file.typeIdToAtomIdToCharge);
    const maxAbsoluteResidueCharges = getMaxAbsoluteCharges(typeIdToResidueToCharge);
    value = {
      ...file,
      typeIdToResidueToCharge,
      maxAbsoluteResidueCharges,
      maxAbsoluteAtomChargeAll: getMaxAbsoluteAtomChargeAll(file.maxAbsoluteAtomCharges, maxAbsoluteResidueCharges),
    };
    data[PropertyKey] = value;
  }
  return { value };
}

function getTypeIdToMethod(model: Model) {
  const typeIdToMethod: SBNcbrPartialChargeData['typeIdToMethod'] = new Map();

  const sourceData = model.sourceData as MmcifFormat;
  const rowCount = sourceData.data.frame.categories.sb_ncbr_partial_atomic_charges_meta.rowCount;
  const typeIds = sourceData.data.frame.categories.sb_ncbr_partial_atomic_charges_meta.getField('id');
  const methods = sourceData.data.frame.categories.sb_ncbr_partial_atomic_charges_meta.getField('method');

  if (!typeIds || !methods) {
    return typeIdToMethod;
  }

  for (let i = 0; i < rowCount; ++i) {
    const typeId = typeIds.int(i);
    const method = methods.str(i);
    typeIdToMethod.set(typeId, method);
  }

  return typeIdToMethod;
}

function getTypeIdToAtomIdToCharge(model: Model): SBNcbrPartialChargeData['typeIdToAtomIdToCharge'] {
  const atomIdToCharge: SBNcbrPartialChargeData['typeIdToAtomIdToCharge'] = new Map();

  const sourceData = model.sourceData as MmcifFormat;
  const rowCount = sourceData.data.frame.categories.sb_ncbr_partial_atomic_charges.rowCount;
  const typeIds = sourceData.data.frame.categories.sb_ncbr_partial_atomic_charges.getField('type_id');
  const atomIds = sourceData.data.frame.categories.sb_ncbr_partial_atomic_charges.getField('atom_id');
  const charges = sourceData.data.frame.categories.sb_ncbr_partial_atomic_charges.getField('charge');

  if (!typeIds || !atomIds || !charges) return atomIdToCharge;

  for (let i = 0; i < rowCount; ++i) {
    const typeId = typeIds.int(i);
    const atomId = atomIds.int(i);
    const isPresent = charges.valueKind(i) === Column.ValueKind.Present;
    if (!isPresent) continue;
    const charge = charges.float(i);
    if (!atomIdToCharge.has(typeId)) atomIdToCharge.set(typeId, new Map());
    atomIdToCharge.get(typeId)?.set(atomId, charge);
  }

  return atomIdToCharge;
}

function getTypeIdToResidueIdToCharge(
  model: Model,
  typeIdToAtomIdToCharge: SBNcbrPartialChargeData['typeIdToAtomIdToCharge'],
) {
  const { offsets, count } = model.atomicHierarchy.residueAtomSegments;
  const { atomId: atomIds } = model.atomicConformation;

  const residueToCharge: SBNcbrPartialChargeData['typeIdToResidueToCharge'] = new Map();

  typeIdToAtomIdToCharge.forEach((atomIdToCharge, typeId: number) => {
    if (!residueToCharge.has(typeId)) residueToCharge.set(typeId, new Map());
    const residueCharges = residueToCharge.get(typeId)!;
    let isCharged = false;
    for (let rI = 0; rI < count; rI++) {
      let charge = 0;
      for (let aI = offsets[rI], _aI = offsets[rI + 1]; aI < _aI; aI++) {
        const atom_id = atomIds.value(aI);
        const atomCharge = atomIdToCharge.get(atom_id);
        if (atomCharge === undefined) continue;
        charge += atomCharge;
        isCharged = true;
      }
      for (let aI = offsets[rI], _aI = offsets[rI + 1]; aI < _aI; aI++) {
        const atom_id = atomIds.value(aI);
        residueCharges.set(atom_id, charge);
      }
    }
    // a model the file has no charges of: none, not ones of zero
    if (!isCharged) residueCharges.clear();
  });

  return residueToCharge;
}

function getMaxAbsoluteCharges(
  typeIdToCharge: SBNcbrPartialChargeData['typeIdToAtomIdToCharge'],
): SBNcbrPartialChargeData['maxAbsoluteAtomCharges'];
function getMaxAbsoluteCharges(
  typeIdToCharge: SBNcbrPartialChargeData['typeIdToResidueToCharge'],
): SBNcbrPartialChargeData['maxAbsoluteResidueCharges'] {
  const maxAbsoluteCharges: Map<number, number> = new Map();

  typeIdToCharge.forEach((idToCharge, typeId) => {
    if (idToCharge.size === 0) return;
    const charges = Array.from(idToCharge.values());
    const [min, max] = arrayMinMax(charges);
    const bound = Math.max(Math.abs(min), max);
    maxAbsoluteCharges.set(typeId, bound);
  });

  return maxAbsoluteCharges;
}

function getMaxAbsoluteAtomChargeAll(
  maxAbsoluteAtomCharges: SBNcbrPartialChargeData['maxAbsoluteAtomCharges'],
  maxAbsoluteResidueCharges: SBNcbrPartialChargeData['maxAbsoluteResidueCharges'],
): number {
  let maxAbsoluteCharge = 0;

  maxAbsoluteAtomCharges.forEach((_, typeId) => {
    const maxCharge = maxAbsoluteAtomCharges.get(typeId) || 0;
    if (maxCharge > maxAbsoluteCharge) maxAbsoluteCharge = maxCharge;
  });
  maxAbsoluteResidueCharges.forEach((_, typeId) => {
    const maxCharge = maxAbsoluteResidueCharges.get(typeId) || 0;
    if (maxCharge > maxAbsoluteCharge) maxAbsoluteCharge = maxCharge;
  });

  return maxAbsoluteCharge;
}

export function hasPartialChargesCategories(model: Model): boolean {
  if (!model || !MmcifFormat.is(model.sourceData)) return false;
  const { categories } = model.sourceData.data.frame;
  return (
    'atom_site' in categories &&
    'sb_ncbr_partial_atomic_charges' in categories &&
    'sb_ncbr_partial_atomic_charges_meta' in categories
  );
}

export const SbNcbrPartialChargesPropertyProvider: CustomModelProperty.Provider<
  PartialChargesPropertyParams,
  SBNcbrPartialChargeData | undefined
> = CustomModelProperty.createProvider({
  label: 'SB NCBR Partial Charges Property Provider',
  descriptor: CustomPropertyDescriptor({
    name: 'sb-ncbr-partial-charges-property-provider',
  }),
  type: 'per-model',
  defaultParams: DefaultPartialChargesPropertyParams,
  getParams: (data: Model) => getParams(data),
  isApplicable: (model: Model) => hasPartialChargesCategories(model),
  obtain: (_ctx: CustomProperty.Context, model: Model) => Promise.resolve(getData(model)),
});

/**
 * The charge set a model reads: its props' set, or, when that is not one of the file's (the provider's placeholder
 * default 0, a property never set or set back to its defaults), the file's default: set 1, else its first.
 */
export function readTypeId(model: Model): TypeId {
  const typeId = SbNcbrPartialChargesPropertyProvider.props(model).typeId;
  const ids = SbNcbrPartialChargesPropertyProvider.get(model).value?.typeIdToMethod;
  if (!ids || ids.has(typeId)) return typeId;
  return ids.has(1) ? 1 : (ids.keys().next().value ?? typeId);
}
