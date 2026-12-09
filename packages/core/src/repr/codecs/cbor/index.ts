/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/core/repr/codecs/cbor: the CBOR codec of the tree, its tag block and its issues (_spec/codecs.md "Codecs").
// The typed-array tags as hooks for a plain value are `@molstar/core/data/cbor`'s (`cborColumnDecoder`).

export {
  CborCodec,
  CborIssues,
  type CborOptions,
  CborTreeTag,
  cborCodec,
  DefaultCborTagBase,
} from './cbor.js';
