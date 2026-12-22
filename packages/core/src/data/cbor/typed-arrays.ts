/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// RFC 8746's typed arrays as the tag hooks for plain values: a typed array is a tag over a byte string of its
// elements. Written little-endian (uint8 64, uint16 69, uint32 70, uint64 71, int8 72, int16 77, int32 78, float32 85, float64
// 86), from the array's bytes where they lie; read also big-endian (65, 66, 67, 73, 74, 81, 82) with a swap, and
// uint8-clamped (68) as uint8. The signed 64-bit integers (75, 79), float16 (80, 84) and float128 (83, 87) are
// refused: no column holds them. A column is written aligned for its element type (`CborAligned`), and read as a view
// into the input where its bytes are aligned and in the host's order, else one copy.

import { CborAligned, type CborTagEncoder } from './encode.js';
import { type CborTagDecoder, copyBytes } from './decode.js';

type TypedArrayCtor =
  | Uint8ArrayConstructor
  | Int8ArrayConstructor
  | Uint16ArrayConstructor
  | Int16ArrayConstructor
  | Uint32ArrayConstructor
  | BigUint64ArrayConstructor
  | Int32ArrayConstructor
  | Float32ArrayConstructor
  | Float64ArrayConstructor;

/** The typed arrays' tags (RFC 8746 §2.1), little-endian: the ones written. */
export const CborTypedArrayTag = {
  uint8: 64,
  uint16: 69,
  uint32: 70,
  uint64: 71,
  int8: 72,
  int16: 77,
  int32: 78,
  float32: 85,
  float64: 86,
} as const;

const HostLittleEndian = new Uint8Array(new Uint16Array([1]).buffer)[0] === 1;

/** The tags read: the element type and whether the bytes are little-endian. */
const Readable = new Map<number, { ctor: TypedArrayCtor; little: boolean }>([
  [64, { ctor: Uint8Array, little: true }],
  [68, { ctor: Uint8Array, little: true }],
  [72, { ctor: Int8Array, little: true }],
  [69, { ctor: Uint16Array, little: true }],
  [70, { ctor: Uint32Array, little: true }],
  [71, { ctor: BigUint64Array, little: true }],
  [77, { ctor: Int16Array, little: true }],
  [78, { ctor: Int32Array, little: true }],
  [85, { ctor: Float32Array, little: true }],
  [86, { ctor: Float64Array, little: true }],
  [65, { ctor: Uint16Array, little: false }],
  [66, { ctor: Uint32Array, little: false }],
  [67, { ctor: BigUint64Array, little: false }],
  [73, { ctor: Int16Array, little: false }],
  [74, { ctor: Int32Array, little: false }],
  [81, { ctor: Float32Array, little: false }],
  [82, { ctor: Float64Array, little: false }],
]);

/** The typed-array tags with no column, each with what it holds: signed 64-bit integers, float16, float128. */
export const CborRefusedTypedArrayTags: ReadonlyMap<number, string> = new Map<number, string>([
  [75, 'int64, big-endian'],
  [79, 'int64, little-endian'],
  [80, 'float16, big-endian'],
  [84, 'float16, little-endian'],
  [83, 'float128, big-endian'],
  [87, 'float128, little-endian'],
]);

/** A copy of `bytes` with each `size`-byte element reversed. */
function swapBytes(bytes: Uint8Array, size: number): Uint8Array {
  const out = new Uint8Array(bytes.length);
  for (let i = 0; i + size <= bytes.length; i += size)
    for (let k = 0; k < size; k++) out[i + k] = bytes[i + size - 1 - k];
  return out;
}

/**
 * The typed-array tags as a tag decoder for plain values (`decodeCbor(bytes, { tags: cborColumnDecoder })`): a
 * view where aligned and in the host's order, else one copy; a refused type or a byte string that does not divide
 * into elements throws (the decoder makes it a `tag` error); any other tag is the decoder's `CborTag`.
 */
export const cborColumnDecoder: CborTagDecoder = (tag, content) => {
  const refused = CborRefusedTypedArrayTags.get(tag);
  if (refused) throw new Error(`A typed array of ${refused} (tag ${tag}): no column holds it`);
  const read = Readable.get(tag);
  if (!read) return undefined;
  if (!(content instanceof Uint8Array)) throw new Error(`A typed array (tag ${tag}) over no byte string`);
  const { ctor: Ctor, little } = read;
  const size = Ctor.BYTES_PER_ELEMENT;
  if (content.length % size !== 0)
    throw new Error(`A typed array (tag ${tag}) of ${content.length} bytes, not a multiple of ${size}`);
  const swap = size > 1 && little !== HostLittleEndian;
  if (!swap && content.byteOffset % size === 0)
    return new Ctor(content.buffer as ArrayBuffer, content.byteOffset, content.length / size);
  const copy = swap ? swapBytes(content, size) : copyBytes(content);
  return new Ctor(copy.buffer as ArrayBuffer, 0, content.length / size);
};

function tagOf(value: object): number | undefined {
  if (value instanceof Uint8Array) return CborTypedArrayTag.uint8;
  if (value instanceof Float32Array) return CborTypedArrayTag.float32;
  if (value instanceof Float64Array) return CborTypedArrayTag.float64;
  if (value instanceof Int32Array) return CborTypedArrayTag.int32;
  if (value instanceof Uint32Array) return CborTypedArrayTag.uint32;
  if (value instanceof Int16Array) return CborTypedArrayTag.int16;
  if (value instanceof Uint16Array) return CborTypedArrayTag.uint16;
  if (value instanceof Int8Array) return CborTypedArrayTag.int8;
  if (value instanceof BigUint64Array) return CborTypedArrayTag.uint64;
  return undefined;
}

/**
 * The typed arrays as a tag encoder (`encodeCbor(value, { tags: cborColumnEncoder })`): each of the nine a
 * little-endian typed-array tag over its bytes, written where they lie (a big-endian host writes a swapped copy) and
 * aligned to its element size, so an aligned input reads it as a view. A `Uint8Array` is a uint8 typed array (64), not
 * a byte string; other values are the encoder's.
 */
export const cborColumnEncoder: CborTagEncoder = (value) => {
  const tag = tagOf(value);
  if (tag === undefined) return undefined;
  const array = value as ArrayBufferView & { BYTES_PER_ELEMENT: number };
  const bytes = new Uint8Array(array.buffer, array.byteOffset, array.byteLength);
  const size = array.BYTES_PER_ELEMENT;
  return new CborAligned(tag, size > 1 && !HostLittleEndian ? swapBytes(bytes, size) : bytes, size);
};
