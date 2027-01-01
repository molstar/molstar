/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ValueCell } from '@molstar/core/util/value-cell';

/** Vec4s per clip object in storage (`clip_storage_wgsl`): its frame's columns, its shape */
export const ClipStorageVec4s = 5;

/** The clip values of an object a kernel reads (`BaseSchema`'s, `dClipPrimitive` the spheres') */
export interface ClipStorageValues {
  readonly dClipObjects: ValueCell<boolean>;
  readonly dClipVariant: ValueCell<string>;
  readonly dClipping: ValueCell<boolean>;
  readonly uClipObjectCount: ValueCell<number>;
  readonly uClipObjectFrame: ValueCell<ArrayLike<number>>;
  readonly uClipObjectShape: ValueCell<ArrayLike<number>>;
}

/** The clip objects of an object, for the kernels (`packStorageClipObjects`), 0 without */
export function getStorageClipCount(values: ClipStorageValues) {
  return values.dClipObjects.ref.value ? values.uClipObjectCount.ref.value : 0;
}

/**
 * Those of instance clipping (the vertex stage's, `clip_instance_wgsl`): an instance's center tested; none with a
 * clipping layer (its flags per group exempt the spheres of an instance apart, not the instance)
 */
export function getInstanceClipCount(values: ClipStorageValues) {
  if (values.dClipVariant.ref.value !== 'instance' || values.dClipping.ref.value) return 0;
  return getStorageClipCount(values);
}

/**
 * Those of pixel clipping (the fragment stage's, `clip_pixel_wgsl`, or a primitive's center with `dClipPrimitive`), a
 * clipping layer's flags read per sphere
 */
export function getPixelClipCount(values: ClipStorageValues) {
  return values.dClipVariant.ref.value === 'pixel' ? getStorageClipCount(values) : 0;
}

/** Whether an object has any of those: known by its defines alone too (a signature's, without its clip objects) */
export function hasPixelClip(values: Partial<Pick<ClipStorageValues, 'dClipObjects' | 'dClipVariant'>>) {
  return !!values.dClipObjects?.ref.value && values.dClipVariant?.ref.value === 'pixel';
}

/**
 * Those culling spheres they clip whole (`clipSphereClass`), either variant: none with a clipping
 * layer (its flags exempt groups)
 */
export function getCullClipCount(values: ClipStorageValues) {
  return values.dClipping.ref.value ? 0 : getStorageClipCount(values);
}

/**
 * A number, above 0, that advances where what a cull reads of the clip objects changed since it was last asked: the
 * objects, how many cull (`getCullClipCount`), whether by instances' centers too (`getInstanceClipCount`)
 */
export function createCullClipVersion(values: ClipStorageValues) {
  let version = 0;
  let count = -1;
  let instance = false;
  let frame = -1;
  let shape = -1;
  return () => {
    const c = getCullClipCount(values);
    const i = getInstanceClipCount(values) > 0;
    const f = values.uClipObjectFrame.ref.version;
    const s = values.uClipObjectShape.ref.version;
    if (c !== count || i !== instance || f !== frame || s !== shape) version += 1;
    count = c;
    instance = i;
    frame = f;
    shape = s;
    return version;
  };
}

/** Whether the kernels clip `values` as the programs do: not instance clipping with a clipping layer */
export function isStorageClipSupported(values: ClipStorageValues) {
  return !values.dClipObjects.ref.value || values.dClipVariant.ref.value !== 'instance' || !values.dClipping.ref.value;
}

/** The versions of what `packStorageClipObjects` reads: its result is the same while they are */
export function getStorageClipVersion(values: ClipStorageValues) {
  return `${getStorageClipCount(values)},${values.uClipObjectFrame.ref.version},${values.uClipObjectShape.ref.version}`;
}

/** The clip objects of `values` (`getStorageClipCount` of them) into `out` from vec4 `base`, `ClipStorageVec4s` each */
export function packStorageClipObjects(values: ClipStorageValues, out: Float32Array, base = 0) {
  const count = getStorageClipCount(values);
  const frame = values.uClipObjectFrame.ref.value;
  const shape = values.uClipObjectShape.ref.value;
  for (let i = 0; i < count; ++i) {
    const o = (base + i * ClipStorageVec4s) * 4;
    for (let k = 0; k < 16; ++k) out[o + k] = frame[i * 16 + k];
    for (let k = 0; k < 4; ++k) out[o + 16 + k] = shape[i * 4 + k];
  }
  return count;
}

/** Whether the clip objects of `a` and `b` are the same */
export function isSameStorageClip(a: ClipStorageValues, b: ClipStorageValues) {
  const count = getStorageClipCount(a);
  if (count !== getStorageClipCount(b)) return false;
  const [frameA, frameB] = [a.uClipObjectFrame.ref.value, b.uClipObjectFrame.ref.value];
  for (let i = 0; i < count * 16; ++i) if (frameA[i] !== frameB[i]) return false;
  const [shapeA, shapeB] = [a.uClipObjectShape.ref.value, b.uClipObjectShape.ref.value];
  for (let i = 0; i < count * 4; ++i) if (shapeA[i] !== shapeB[i]) return false;
  return true;
}
