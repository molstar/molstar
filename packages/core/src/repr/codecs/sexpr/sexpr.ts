/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The S-expression printing of the tree and its reader (_spec/codecs.md "Codecs", S-expressions), in two printings of
// one grammar: the people's (docs, tests, agents), which elides long columns, and the stored one (`stored`), a document
// holding every column whole. The reader lowers the same spelling to the same tree: a column in a declared column param
// (the printer is given the language) prints as a list, any other tagged, `(:$column int32 :values [1 2])`, and an
// address atom in a declared plain ref param bare (normalization reads it back), any other tagged under `strings`,
// `(:$addr "/a")`; in the people's printing a column past its head is elided in a brace form the reader refuses,
// `{float32 × 3,000,000: 0.12 0.15 …}`.
//
//   node    (kind [id] :param value … :$custom (…) child …)   a word head; an optional id; keyword params; custom
//                                                 data under the reserved keyword `:$custom`; children are forms
//   value   atom | [value …] | (:key value …) | node   a list, a record (a form opening with a keyword or empty),
//                                                 a node
//   atoms   tree/atoms.ts: "string" or a bare word (94A, #ff0000), numbers as JavaScript reads them, nan, +inf, -inf,
//           123n, true, false, nil; the tagged forms (:$sym a) (:$q nan uM) (:$addr "/a/b") (:$bytes "AQI=")
//   address /data/p53/(range :from 94 :to 292)   a word opening with `/` is an address, read through its query forms
//                                                 (tree/address.ts): a string value in its canonical spelling, an
//                                                 address atom under `typed`
//   ;       a comment, to the end of the line; a run of them on adjacent lines is one comment remark where read
//   remark  (@type "text" :key value … :$at anchor)   a remark; `:$at` only where its place does not say its anchor
//
// A printing, not the canonical text (that is the hash's). Atoms are tree/atoms.ts's, in the reader's and the printer's
// dialect (`atoms`: `strings` by default, a word that is no number a string; `typed`, a symbol or a quantity); a node's
// kind and id and a keyword are words read as strings in both. `:$custom` holds custom data, the people's printing
// elides columns, and definitions' declared params wait for definitions. Remarks (remarks.ts) print unless
// `remarks: false`; they are read only when asked (`ReadOptions.remarks`, the stored codec's), else skipped, the `;`
// comments and the `(@…)` forms alike.

import type { Codec, DecodeOptions } from '../../codec/codec.js';
import { idIsHeadOf } from '../../schema/language.js';
import { type PrintOptions, printSexpr } from './print.js';
import { parseSexpr } from './read.js';

/** The S-expression codec's options: a printing's, and which printing it is. */
export interface SexprCodecOptions extends PrintOptions {
  /**
   * The stored printing (default false: the people's): every column whole as its literal, so nothing is elided
   * (`elides: false`), and every remark printed and read back, the `;` runs and the `(@…)` forms
   * (`ReadOptions.remarks`). A stored text is a document: `decode(encode(x))` is `x` by both hashes. When set, `head`
   * and `remarks` are ignored: a stored text holds everything.
   */
  readonly stored?: boolean;
}

/**
 * The S-expression codec, in one dialect (`atoms`, `strings` by default): the people's printing elides long columns
 * (`head`), whose reader refuses them, and skips remarks on reading, so a text read today keeps its revision; the
 * stored printing (`stored`) prints every column whole and reads remarks back.
 */
export function sexprCodec(options: SexprCodecOptions = {}): Codec<string> {
  const { stored = false, ...print } = options;
  const printing: PrintOptions = stored ? { ...print, head: Number.POSITIVE_INFINITY, remarks: true } : print;
  // the ids its language's printing leaves implied are read back by the same language (_spec/codecs.md "Codecs")
  const idIsHead = options.language ? idIsHeadOf([options.language]) : undefined;
  return {
    id: 'sexpr',
    output: 'text',
    typedColumns: false,
    elides: !stored,
    encode: (node) => printSexpr(node, printing),
    decode: (text: string, o: DecodeOptions = {}) =>
      parseSexpr(text, { ...o, idIsHead, atoms: options.atoms, remarks: stored }),
  };
}

export const SexprCodec = sexprCodec();
