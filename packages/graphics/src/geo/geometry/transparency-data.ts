/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import { Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { type DataArray, createDataArray, releaseGpuData } from '@molstar/graphics/gl/renderable/util';
import type { Texture } from '@molstar/graphics/gl/texture';
import { getLayerTypeDefine, type LayerType, NoLayerGrid } from './layer-type.js';

export type TransparencyType = LayerType;

export type TransparencyData = {
  tTransparency: ValueCell<DataArray<Uint8Array>>;
  dTransparency: ValueCell<boolean>;
  transparencyAverage: ValueCell<number>;
  transparencyMin: ValueCell<number>;

  tTransparencyGrid: ValueCell<Texture>;
  uTransparencyGridDim: ValueCell<Vec3>;
  uTransparencyGridTexDim: ValueCell<Vec2>;
  uTransparencyGridTransform: ValueCell<Vec4>;
  /** the layer type (`TransparencyType`) */
  transparencyType: ValueCell<string>;
  /** its define (`getLayerTypeDefine`) */
  dTransparencyType: ValueCell<string>;
  uTransparencyStrength: ValueCell<number>;
};

export function applyTransparencyValue(array: Uint8Array, start: number, end: number, value: number) {
  for (let i = start; i < end; ++i) {
    array[i] = value * 255;
  }
  return true;
}

export function getTransparencyAverage(array: Uint8Array, count: number): number {
  if (count === 0 || array.length < count) return 0;
  let sum = 0;
  for (let i = 0; i < count; ++i) {
    sum += array[i];
  }
  return sum / (255 * count);
}

/** exclude fully opaque parts */
export function getTransparencyMin(array: Uint8Array, count: number): number {
  if (count === 0 || array.length < count) return 1;
  let min = 255;
  for (let i = 0; i < count; ++i) {
    if (array[i] > 0 && array[i] < min) min = array[i];
  }
  return min / 255;
}

export function clearTransparency(array: Uint8Array, start: number, end: number) {
  array.fill(0, start, end);
}

/** Sets the layer type `type` and its define (`getLayerTypeDefine`) of `values` */
export function setTransparencyType(
  values: Pick<TransparencyData, 'transparencyType' | 'dTransparencyType'>,
  type: TransparencyType | string,
) {
  ValueCell.updateIfChanged(values.transparencyType, type);
  ValueCell.updateIfChanged(values.dTransparencyType, getLayerTypeDefine(type));
}

export function createTransparency(
  count: number,
  type: TransparencyType,
  transparencyData?: TransparencyData,
): TransparencyData {
  const transparency = createDataArray(
    Math.max(1, count),
    1,
    Uint8Array,
    // its array reused, not the empty one: shared by every object (one's layer another's)
    transparencyData && transparencyData.tTransparency.ref.value !== emptyTransparencyTexture
      ? (transparencyData.tTransparency.ref.value.spare ?? transparencyData.tTransparency.ref.value.array)
      : undefined,
  );
  if (transparencyData) {
    // what wrote its elements on the GPU (`DataArray.gpu`) released
    releaseGpuData(transparencyData.tTransparency.ref.value);
    ValueCell.update(transparencyData.tTransparency, transparency);
    ValueCell.updateIfChanged(transparencyData.dTransparency, count > 0);
    ValueCell.updateIfChanged(transparencyData.transparencyAverage, getTransparencyAverage(transparency.array, count));
    ValueCell.updateIfChanged(transparencyData.transparencyMin, getTransparencyMin(transparency.array, count));
    setTransparencyType(transparencyData, type);
    return transparencyData;
  } else {
    return {
      tTransparency: ValueCell.create(transparency),
      dTransparency: ValueCell.create(count > 0),
      transparencyAverage: ValueCell.create(0),
      transparencyMin: ValueCell.create(1),

      tTransparencyGrid: ValueCell.create(NoLayerGrid.texture),
      uTransparencyGridDim: ValueCell.create(NoLayerGrid.dim),
      uTransparencyGridTexDim: ValueCell.create(NoLayerGrid.texDim),
      uTransparencyGridTransform: ValueCell.create(NoLayerGrid.transform),
      transparencyType: ValueCell.create<string>(type),
      dTransparencyType: ValueCell.create(getLayerTypeDefine(type)),
      uTransparencyStrength: ValueCell.create(1),
    };
  }
}

const emptyTransparencyTexture = { array: new Uint8Array(4), count: 1 };
export function createEmptyTransparency(transparencyData?: TransparencyData): TransparencyData {
  if (transparencyData) {
    // what wrote its elements on the GPU (`DataArray.gpu`) released
    releaseGpuData(transparencyData.tTransparency.ref.value);
    ValueCell.update(transparencyData.tTransparency, emptyTransparencyTexture);
    return transparencyData;
  } else {
    return { ...createEmptyTransparencyMember(), ...createEmptyTransparencyShared() };
  }
}

/** The empty layer's cells a merged member owns: its record's (`MergeRecordKeys`, its texture and aggregates) */
export function createEmptyTransparencyMember() {
  return {
    tTransparency: ValueCell.create(emptyTransparencyTexture),
    transparencyAverage: ValueCell.create(0),
    transparencyMin: ValueCell.create(1),
  };
}

/**
 * The empty layer's other cells (`createEmptyTransparency`: both): a merged visual's template's for its members,
 * a member's own once its layer is written
 */
export function createEmptyTransparencyShared() {
  return {
    dTransparency: ValueCell.create(false),
    tTransparencyGrid: ValueCell.create(NoLayerGrid.texture),
    uTransparencyGridDim: ValueCell.create(NoLayerGrid.dim),
    uTransparencyGridTexDim: ValueCell.create(NoLayerGrid.texDim),
    uTransparencyGridTransform: ValueCell.create(NoLayerGrid.transform),
    transparencyType: ValueCell.create<string>('groupInstance'),
    dTransparencyType: ValueCell.create(getLayerTypeDefine('groupInstance')),
    uTransparencyStrength: ValueCell.create(1),
  };
}
