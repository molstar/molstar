/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Jason Pattle <jpattle@exscientia.co.uk>
 * @author Panagiotis Tourlas <panagiot_tourlov@hotmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author SuhrudhC <152193534+SuhrudhC@users.noreply.github.com>
 */

import { Column } from '@molstar/core/data/db';
import { asciiStartsWith, utf8ReadValue } from '@molstar/core/util/utf8';
import type { MolFile } from '../mol/parser.js';
import {
  TextByteTokenizer as Tokenizer,
  TextByteTokenBuilder as TokenBuilder,
  type TextByteTokens as Tokens,
} from '../common/text/text-byte-tokenizer.js';
import { TextByteTokenColumnProvider as TokenColumn } from '../common/text/column/text-byte-token.js';

export function isV3(versionLine: string): boolean {
  return versionLine.trim().endsWith('V3000');
}

export function handleCountsV3(tokenizer: Tokenizer): { atomCount: number; bondCount: number } {
  const atomCount = TokenBuilder.create(tokenizer.data, 1);
  const bondCount = TokenBuilder.create(tokenizer.data, 1);

  Tokenizer.eatLine(tokenizer); // BEGIN CTAB
  skipSingleValue(tokenizer); // M
  skipSingleValue(tokenizer); // V30
  skipSingleValue(tokenizer); // COUNTS

  addSingleValue(tokenizer, atomCount);
  addSingleValue(tokenizer, bondCount);
  Tokenizer.eatLine(tokenizer);

  return {
    atomCount: TokenColumn(atomCount)(Column.Schema.int).value(0),
    bondCount: TokenColumn(bondCount)(Column.Schema.int).value(0),
  };
}

/** Reads the atoms, and their formal charges (`CHG=-1`, 0 if not given) into `charges`. */
export function handleAtomsV3(
  tokenizer: Tokenizer,
  atomCount: number,
  charges = new Int32Array(atomCount),
): MolFile['atoms'] {
  const x = TokenBuilder.create(tokenizer.data, atomCount * 2);
  const y = TokenBuilder.create(tokenizer.data, atomCount * 2);
  const z = TokenBuilder.create(tokenizer.data, atomCount * 2);
  const type_symbol = TokenBuilder.create(tokenizer.data, atomCount * 2);

  for (let i = 0; i < atomCount; ++i) {
    eatEntry(tokenizer);
    skipSingleValue(tokenizer); // M
    skipSingleValue(tokenizer); // V30
    skipSingleValue(tokenizer); // Index

    const { position } = tokenizer;
    addSingleValue(tokenizer, type_symbol);
    addSingleValue(tokenizer, x);
    addSingleValue(tokenizer, y);
    addSingleValue(tokenizer, z);
    charges[i] = readCharge(tokenizer);
    tokenizer.position = position;
  }
  eatEntry(tokenizer); // Previous Line
  Tokenizer.eatLine(tokenizer); // END ATOM

  return {
    count: atomCount,
    x: TokenColumn(x)(Column.Schema.float),
    y: TokenColumn(y)(Column.Schema.float),
    z: TokenColumn(z)(Column.Schema.float),
    type_symbol: TokenColumn(type_symbol)(Column.Schema.str),
    // the codes of V2000 atom lines; the charges of V3000 atoms are in `charges`
    formal_charge: Column.ofConst(0, atomCount, Column.Schema.int),
  };
}

export function handleBondsV3(tokenizer: Tokenizer, bondCount: number): MolFile['bonds'] {
  const atomIdxA = TokenBuilder.create(tokenizer.data, bondCount * 2);
  const atomIdxB = TokenBuilder.create(tokenizer.data, bondCount * 2);
  const order = TokenBuilder.create(tokenizer.data, bondCount * 2);

  for (let i = 0; i < bondCount; ++i) {
    eatEntry(tokenizer);
    skipSingleValue(tokenizer); // M
    skipSingleValue(tokenizer); // V30
    skipSingleValue(tokenizer); // Index

    const { position } = tokenizer;
    addSingleValue(tokenizer, order);
    addSingleValue(tokenizer, atomIdxA);
    addSingleValue(tokenizer, atomIdxB);
    tokenizer.position = position;
  }
  eatEntry(tokenizer); // Previous Line
  Tokenizer.eatLine(tokenizer); // END BOND

  return {
    count: bondCount,
    atomIdxA: TokenColumn(atomIdxA)(Column.Schema.float),
    atomIdxB: TokenColumn(atomIdxB)(Column.Schema.float),
    order: TokenColumn(order)(Column.Schema.float),
  };
}

const Dash = 45;

function isLineEnd(c: number | undefined) {
  return c === 10 || c === 13 || c === undefined;
}

/** Moves past the rest of an entry: after a line that ends with `-`, it continues on the next `M  V30` line. */
function eatEntry(tokenizer: Tokenizer) {
  do Tokenizer.markLine(tokenizer);
  while (tokenizer.data[tokenizer.tokenEnd - 1] === Dash && tokenizer.position < tokenizer.length);
}

/** Moves past the next value, on the next line if the entry continues there, and returns its start. */
function eatEntryValue(tokenizer: Tokenizer): number {
  const { data } = tokenizer;
  while (true) {
    Tokenizer.skipWhitespace(tokenizer);
    const { position: start } = tokenizer;
    Tokenizer.eatValue(tokenizer);
    const isContinued = data[start] === Dash && tokenizer.position === start + 1 && isLineEnd(data[start + 1]);
    if (!isContinued) return start;
    skipSingleValue(tokenizer); // M
    skipSingleValue(tokenizer); // V30
  }
}

/** The formal charge among the values after the coordinates of an atom, 0 if it is not given. */
function readCharge(tokenizer: Tokenizer): number {
  const { data } = tokenizer;
  while (true) {
    Tokenizer.skipStrictWhitespace(tokenizer);
    if (isLineEnd(data[tokenizer.position])) return 0;
    const start = eatEntryValue(tokenizer);
    if (asciiStartsWith(data, 'CHG=', start)) {
      return parseInt(utf8ReadValue(data, start + 4, tokenizer.position - start - 4)) || 0;
    }
  }
}

function skipSingleValue(tokenizer: Tokenizer) {
  Tokenizer.skipWhitespace(tokenizer);
  Tokenizer.eatValue(tokenizer);
}

function addSingleValue(tokenizer: Tokenizer, tokens: Tokens) {
  const start = eatEntryValue(tokenizer);
  TokenBuilder.addUnchecked(tokens, start, tokenizer.position);
}
