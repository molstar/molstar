/**
 * Copyright (c) 2022-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task, type RuntimeContext } from '@molstar/core/task';
import {
  TextByteTokenizer,
  TextByteTokenBuilder as TokenBuilder,
  type TextByteTokens,
} from '../common/text/text-byte-tokenizer.js';
import { ReaderResult as Result } from '../result.js';
import { TextByteTokenColumnProvider as TokenColumn } from '../common/text/column/text-byte-token.js';
import { Column } from '@molstar/core/data/db';
import type { Mutable } from '@molstar/core/util/type-helpers';
import type { StringLike } from '@molstar/core/util/string-like';
import type { ReadonlyUint8Array } from '@molstar/core/util/type-helpers';

// http://ambermd.org/prmtop.pdf
// https://ambermd.org/FileFormats.php#topology

const Pointers = {
  NATOM: '',
  NTYPES: '',
  NBONH: '',
  MBONA: '',
  NTHETH: '',
  MTHETA: '',
  NPHIH: '',
  MPHIA: '',
  NHPARM: '',
  NPARM: '',
  NNB: '',
  NRES: '',
  NBONA: '',
  NTHETA: '',
  NPHIA: '',
  NUMBND: '',
  NUMANG: '',
  NPTRA: '',
  NATYP: '',
  NPHB: '',
  IFPERT: '',
  NBPER: '',
  NGPER: '',
  NDPER: '',
  MBPER: '',
  MGPER: '',
  MDPER: '',
  IFBOX: '',
  NMXRS: '',
  IFCAP: '',
  NUMEXTRA: '',
  NCOPY: '',
};
type PointerName = keyof typeof Pointers;
const PointersNames = Object.keys(Pointers) as PointerName[];

export interface PrmtopFile {
  readonly version: string;
  readonly title: ReadonlyArray<string>;
  readonly pointers: Readonly<Record<PointerName, number>>;
  readonly atomName: Column<string>;
  /** Older files have none; -1 for an atom whose element is not known */
  readonly atomicNumber?: Column<number>;
  readonly charge: Column<number>;
  readonly mass: Column<number>;
  readonly residueLabel: Column<string>;
  readonly residuePointer: Column<number>;
  readonly bondsIncHydrogen: Column<number>;
  readonly bondsWithoutHydrogen: Column<number>;
  readonly radii: Column<number>;
}

const { readLine, markLine, trim } = TextByteTokenizer;

function State(tokenizer: TextByteTokenizer, runtimeCtx: RuntimeContext) {
  return {
    tokenizer,
    runtimeCtx,
  };
}
type State = ReturnType<typeof State>;

function handleTitle(state: State): string[] {
  const { tokenizer } = state;
  const title: string[] = [];

  while (tokenizer.tokenEnd < tokenizer.length) {
    if (tokenizer.data[tokenizer.position] === 37 /* % */) break;
    const line = readLine(tokenizer).trim();
    if (line) title.push(line);
  }

  return title;
}

function handlePointers(state: State): Record<PointerName, number> {
  const { tokenizer } = state;

  const pointers: Record<PointerName, number> = Object.create(null);
  PointersNames.forEach((name) => {
    pointers[name] = 0;
  });

  let curIdx = 0;
  while (tokenizer.tokenEnd < tokenizer.length) {
    if (tokenizer.data[tokenizer.position] === 37 /* % */) break;
    const line = readLine(tokenizer);

    const n = Math.min(curIdx + 10, 32);
    for (let i = 0; curIdx < n; ++i, ++curIdx) {
      pointers[PointersNames[curIdx]] = parseInt(line.substring(i * 8, i * 8 + 8).trim());
    }
  }

  return pointers;
}

function handleTokens(state: State, count: number, countPerLine: number, itemSize: number): TextByteTokens {
  const { tokenizer } = state;

  const tokens = TokenBuilder.create(tokenizer.data, count * 2);

  let curIdx = 0;
  while (tokenizer.tokenEnd < tokenizer.length) {
    if (tokenizer.data[tokenizer.position] === 37 /* % */) break;

    tokenizer.tokenStart = tokenizer.position;
    const n = Math.min(curIdx + countPerLine, count);
    for (let i = 0; curIdx < n; ++i, ++curIdx) {
      const p = tokenizer.position;
      trim(tokenizer, tokenizer.position, tokenizer.position + itemSize);
      TokenBuilder.addUnchecked(tokens, tokenizer.tokenStart, tokenizer.tokenEnd);
      tokenizer.position = p + itemSize;
    }

    markLine(tokenizer);
  }

  return tokens;
}

async function parseInternal(data: ReadonlyUint8Array, ctx: RuntimeContext): Promise<Result<PrmtopFile>> {
  const t = TextByteTokenizer(data);
  const state = State(t, ctx);

  const result: Mutable<PrmtopFile> = Object.create(null);
  let prevPosition = 0;

  while (t.tokenEnd < t.length) {
    if (t.position - prevPosition > 100000 && ctx.shouldUpdate) {
      prevPosition = t.position;
      await ctx.update({ current: t.position, max: t.length });
    }

    const line = readLine(state.tokenizer).trim();
    if (line.startsWith('%VERSION')) {
      result.version = line.substring(8).trim();
    } else if (line.startsWith('%FLAG')) {
      const flag = line.substring(5).trim();
      let formatLine = readLine(state.tokenizer).trim();
      while (formatLine.startsWith('%COMMENT')) {
        formatLine = readLine(state.tokenizer).trim();
      }
      if (!formatLine.startsWith('%FORMAT')) throw new Error(`expected %FORMAT got "${formatLine}"`);

      if (flag === 'TITLE' || flag === 'CTITLE') {
        result.title = handleTitle(state);
      } else if (flag === 'POINTERS') {
        result.pointers = handlePointers(state);
      } else if (flag === 'ATOM_NAME') {
        const tokens = handleTokens(state, result.pointers['NATOM'], 20, 4);
        result.atomName = TokenColumn(tokens)(Column.Schema.str);
      } else if (flag === 'ATOMIC_NUMBER') {
        const tokens = handleTokens(state, result.pointers['NATOM'], 10, 8);
        result.atomicNumber = TokenColumn(tokens)(Column.Schema.int);
      } else if (flag === 'CHARGE') {
        const tokens = handleTokens(state, result.pointers['NATOM'], 5, 16);
        result.charge = TokenColumn(tokens)(Column.Schema.float);
      } else if (flag === 'MASS') {
        const tokens = handleTokens(state, result.pointers['NATOM'], 5, 16);
        result.mass = TokenColumn(tokens)(Column.Schema.float);
      } else if (flag === 'RESIDUE_LABEL') {
        const tokens = handleTokens(state, result.pointers['NRES'], 20, 4);
        result.residueLabel = TokenColumn(tokens)(Column.Schema.str);
      } else if (flag === 'RESIDUE_POINTER') {
        const tokens = handleTokens(state, result.pointers['NRES'], 10, 8);
        result.residuePointer = TokenColumn(tokens)(Column.Schema.int);
      } else if (flag === 'BONDS_INC_HYDROGEN') {
        const tokens = handleTokens(state, result.pointers['NBONH'] * 3, 10, 8);
        result.bondsIncHydrogen = TokenColumn(tokens)(Column.Schema.int);
      } else if (flag === 'BONDS_WITHOUT_HYDROGEN') {
        const tokens = handleTokens(state, result.pointers['NBONA'] * 3, 10, 8);
        result.bondsWithoutHydrogen = TokenColumn(tokens)(Column.Schema.int);
      } else if (flag === 'RADII') {
        const tokens = handleTokens(state, result.pointers['NATOM'], 5, 16);
        result.radii = TokenColumn(tokens)(Column.Schema.float);
      } else {
        while (t.tokenEnd < t.length) {
          if (t.data[t.position] === 37 /* % */) break;
          markLine(t);
        }
      }
    }
  }

  return Result.success(result);
}

/** Parses an Amber topology from its text or its UTF-8 bytes (scanned as bytes: `TextByteTokenizer`). */
export function parsePrmtop(data: StringLike | ReadonlyUint8Array) {
  return Task.create<Result<PrmtopFile>>('Parse PRMTOP', async (ctx) => {
    return await parseInternal(TextByteTokenizer.bytesOf(data), ctx);
  });
}
