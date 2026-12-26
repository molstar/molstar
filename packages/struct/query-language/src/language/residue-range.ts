/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MolScriptBuilder as B } from './builder.js';
import type { Expression } from './expression.js';

/** A residue as written: its number and its insertion code (`''`: none given). */
export interface ResidueNumber {
  readonly seq: number;
  readonly ins: string;
}

/** A range that ends before it begins selects nothing: an error that says so. `to`: what the language puts between. */
export function backwardsRange(from: string | number, to: string | number, between: string): Error {
  return new Error(`the range ${from}${between}${to} ends before it begins: write ${to}${between}${from}`);
}

/**
 * Residues from `a` to `b` as a residue test (author numbering: with insertion codes, which sort after the plain
 * number). Two residues sharing a number both match unless the code is given.
 */
export function residueRangeTest(a: ResidueNumber, b: ResidueNumber, auth: boolean): Expression {
  if (b.seq < a.seq) throw backwardsRange(`${a.seq}${a.ins}`, `${b.seq}${b.ins}`, '-');
  const seq = B.ammp(auth ? 'auth_seq_id' : 'label_seq_id');
  const ins = B.ammp('pdbx_PDB_ins_code');
  if (a.seq === b.seq && a.ins === b.ins) {
    const eq = B.core.rel.eq([seq, a.seq]);
    return auth && a.ins ? B.core.logic.and([eq, B.core.rel.eq([ins, a.ins])]) : eq;
  }
  if (!auth || (!a.ins && !b.ins)) return B.core.rel.inRange([seq, a.seq, b.seq]);
  const start = a.ins
    ? B.core.logic.or([
        B.core.rel.gr([seq, a.seq]),
        B.core.logic.and([B.core.rel.eq([seq, a.seq]), B.core.rel.gre([ins, a.ins])]),
      ])
    : B.core.rel.gre([seq, a.seq]);
  const end = b.ins
    ? B.core.logic.or([
        B.core.rel.lt([seq, b.seq]),
        B.core.logic.and([B.core.rel.eq([seq, b.seq]), B.core.rel.lte([ins, b.ins])]),
      ])
    : B.core.rel.lte([seq, b.seq]);
  return B.core.logic.and([start, end]);
}
