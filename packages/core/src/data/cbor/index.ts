/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/core/data/cbor: CBOR's (RFC 8949) encoder and decoder with their tag hooks, as `data/msgpack`'s.

export {
  CborAligned,
  CborSelfDescribeTag,
  CborSimple,
  CborTag,
  type CborEncodeOptions,
  type CborTagEncoder,
  encodeCbor,
} from './encode.js';
export {
  CborError,
  type CborErrorKind,
  CborMaxDepth,
  type CborDecodeOptions,
  type CborTagDecoder,
  decodeCbor,
} from './decode.js';
export {
  CborRefusedTypedArrayTags,
  CborTypedArrayTag,
  cborColumnDecoder,
  cborColumnEncoder,
} from './typed-arrays.js';
