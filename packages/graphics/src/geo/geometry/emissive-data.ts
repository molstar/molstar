/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import { Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { type DataArray, createDataArray, releaseGpuData } from '@molstar/graphics/gl/renderable/util';
import type { Texture } from '@molstar/graphics/gl/texture';
import { getLayerTypeDefine, type LayerType, NoLayerGrid } from './layer-type.js';

export type EmissiveType = LayerType;

export type EmissiveData = {
  tEmissive: ValueCell<DataArray<Uint8Array>>;
  dEmissive: ValueCell<boolean>;
  emissiveAverage: ValueCell<number>;

  tEmissiveGrid: ValueCell<Texture>;
  uEmissiveGridDim: ValueCell<Vec3>;
  uEmissiveGridTexDim: ValueCell<Vec2>;
  uEmissiveGridTransform: ValueCell<Vec4>;
  /** the layer type (`EmissiveType`) */
  emissiveType: ValueCell<string>;
  /** its define (`getLayerTypeDefine`) */
  dEmissiveType: ValueCell<string>;
  uEmissiveStrength: ValueCell<number>;
};

export function applyEmissiveValue(array: Uint8Array, start: number, end: number, value: number) {
  for (let i = start; i < end; ++i) {
    array[i] = value * 255;
  }
  return true;
}

export function getEmissiveAverage(array: Uint8Array, count: number): number {
  if (count === 0 || array.length < count) return 0;
  let sum = 0;
  for (let i = 0; i < count; ++i) {
    sum += array[i];
  }
  return sum / (255 * count);
}

export function clearEmissive(array: Uint8Array, start: number, end: number) {
  array.fill(0, start, end);
}

/** Sets the layer type `type` and its define (`getLayerTypeDefine`) of `values` */
export function setEmissiveType(
  values: Pick<EmissiveData, 'emissiveType' | 'dEmissiveType'>,
  type: EmissiveType | string,
) {
  ValueCell.updateIfChanged(values.emissiveType, type);
  ValueCell.updateIfChanged(values.dEmissiveType, getLayerTypeDefine(type));
}

export function createEmissive(count: number, type: EmissiveType, emissiveData?: EmissiveData): EmissiveData {
  const emissive = createDataArray(
    Math.max(1, count),
    1,
    Uint8Array,
    // its array reused, not the empty one: shared by every object (one's layer another's)
    emissiveData && emissiveData.tEmissive.ref.value !== emptyEmissiveTexture
      ? (emissiveData.tEmissive.ref.value.spare ?? emissiveData.tEmissive.ref.value.array)
      : undefined,
  );
  if (emissiveData) {
    // what wrote its elements on the GPU (`DataArray.gpu`) released
    releaseGpuData(emissiveData.tEmissive.ref.value);
    ValueCell.update(emissiveData.tEmissive, emissive);
    ValueCell.updateIfChanged(emissiveData.dEmissive, count > 0);
    ValueCell.updateIfChanged(emissiveData.emissiveAverage, getEmissiveAverage(emissive.array, count));
    setEmissiveType(emissiveData, type);
    return emissiveData;
  } else {
    return {
      tEmissive: ValueCell.create(emissive),
      dEmissive: ValueCell.create(count > 0),
      emissiveAverage: ValueCell.create(0),

      tEmissiveGrid: ValueCell.create(NoLayerGrid.texture),
      uEmissiveGridDim: ValueCell.create(NoLayerGrid.dim),
      uEmissiveGridTexDim: ValueCell.create(NoLayerGrid.texDim),
      uEmissiveGridTransform: ValueCell.create(NoLayerGrid.transform),
      emissiveType: ValueCell.create<string>(type),
      dEmissiveType: ValueCell.create(getLayerTypeDefine(type)),
      uEmissiveStrength: ValueCell.create(1),
    };
  }
}

const emptyEmissiveTexture = { array: new Uint8Array(4), count: 1 };
export function createEmptyEmissive(emissiveData?: EmissiveData): EmissiveData {
  if (emissiveData) {
    // what wrote its elements on the GPU (`DataArray.gpu`) released
    releaseGpuData(emissiveData.tEmissive.ref.value);
    ValueCell.update(emissiveData.tEmissive, emptyEmissiveTexture);
    return emissiveData;
  } else {
    return { ...createEmptyEmissiveMember(), ...createEmptyEmissiveShared() };
  }
}

/** The empty layer's cells a merged member owns: its record's (`MergeRecordKeys`, its texture and aggregates) */
export function createEmptyEmissiveMember() {
  return {
    tEmissive: ValueCell.create(emptyEmissiveTexture),
    emissiveAverage: ValueCell.create(0),
  };
}

/**
 * The empty layer's other cells (`createEmptyEmissive`: both): a merged visual's template's for its members,
 * a member's own once its layer is written
 */
export function createEmptyEmissiveShared() {
  return {
    dEmissive: ValueCell.create(false),
    tEmissiveGrid: ValueCell.create(NoLayerGrid.texture),
    uEmissiveGridDim: ValueCell.create(NoLayerGrid.dim),
    uEmissiveGridTexDim: ValueCell.create(NoLayerGrid.texDim),
    uEmissiveGridTransform: ValueCell.create(NoLayerGrid.transform),
    emissiveType: ValueCell.create<string>('groupInstance'),
    dEmissiveType: ValueCell.create(getLayerTypeDefine('groupInstance')),
    uEmissiveStrength: ValueCell.create(1),
  };
}
