/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Column as DbColumn } from '@molstar/core/data/db';
import { type QueryContext, type QueryFn, Unit } from '@molstar/model/model/structure';
import type { AtomicHierarchy } from '@molstar/model/model/structure/model/properties/atomic';

// A test of an atom often follows from less than the atom: its chain, its residue, its name. Such a test is asked once
// of each (`onceIn`), so what a query costs follows the distinct values of a structure, not its atoms.

/** What a value follows from: its chain's or residue's row, a value of its residue's, or a text of its own. */
export type Column =
  | 'chain'
  | 'residue'
  | { readonly residue: (of: AtomicHierarchy['residues']) => DbColumn<string | number> }
  | { readonly atom: (of: AtomicHierarchy['atoms']) => DbColumn<string> };

/** The rows whose atoms all have the same of it. */
export const rowsOf = (column: Column | null | undefined): 'chain' | 'residue' | undefined => {
  if (typeof column === 'string') return column;
  return column && 'residue' in column ? 'residue' : undefined;
};

/** What a value made of two follows from. `null`: from nothing, it is constant; `undefined`: from more than a column. */
export function joinColumns(a: Column | null | undefined, b: Column | null | undefined): Column | null | undefined {
  if (a === null || a === b) return b;
  if (b === null) return a;
  if (rowsOf(a) && rowsOf(b)) return 'residue';
  return undefined;
}

interface Codes {
  /** The number of each row's value among the distinct ones. */
  readonly of: Int32Array;
  readonly count: number;
}
type Values = DbColumn<string | number>;
const ValueCodes = new WeakMap<Values, Codes>();
function codesOf(column: Values): Codes {
  let codes = ValueCodes.get(column);
  if (!codes) {
    const numbers = new Map<string | number, number>();
    const of = new Int32Array(column.rowCount);
    for (let i = 0; i < of.length; i++) {
      const value = column.value(i);
      let n = numbers.get(value);
      if (n === undefined) numbers.set(value, (n = numbers.size));
      of[i] = n;
    }
    ValueCodes.set(column, (codes = { of, count: numbers.size }));
  }
  return codes;
}

/**
 * `test`, which follows from `column`, asked once of each of its values: of a chain or a residue where its atoms come
 * one after the other, of a value anywhere. `atEnd` is told what to do once the query has run, so that no structure is kept.
 */
export function onceIn(column: Column, test: QueryFn, atEnd: (() => void)[]): QueryFn {
  if (typeof column === 'string') {
    const isChain = column === 'chain';
    let model = '';
    let at = -1;
    let answer: any;
    return (ctx: QueryContext) => {
      const { unit, element } = ctx.element;
      if (unit?.kind !== Unit.Kind.Atomic) return test(ctx);
      ctx.called(1);
      const i = isChain ? unit.chainIndex[element] : unit.residueIndex[element];
      if (i !== at || unit.model.id !== model) {
        answer = test(ctx);
        at = i;
        model = unit.model.id;
      }
      return answer;
    };
  }

  let of: Values | undefined;
  let codes: Int32Array;
  /** 0: not asked. */
  let answers: Uint8Array;
  atEnd.push(() => {
    of = codes = answers = undefined as any;
  });
  return (ctx: QueryContext) => {
    const { unit, element } = ctx.element;
    if (unit?.kind !== Unit.Kind.Atomic) return test(ctx);
    ctx.called(1);
    const { atoms, residues } = unit.model.atomicHierarchy;
    const values = 'atom' in column ? column.atom(atoms) : column.residue(residues);
    if (values !== of) {
      const c = codesOf(values);
      codes = c.of;
      answers = new Uint8Array(c.count);
      of = values;
    }
    const code = codes['atom' in column ? element : unit.residueIndex[element]];
    if (answers[code] === 0) {
      const answer = test(ctx) ? 2 : 1;
      // (asked of another structure meanwhile, or ended)
      if (values === of) answers[code] = answer;
      return answer === 2;
    }
    return answers[code] === 2;
  };
}
