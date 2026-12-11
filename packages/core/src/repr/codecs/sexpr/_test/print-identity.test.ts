/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The printer's output byte for byte as before its layout measured widths once and `float32Text` left its string
// search (_spec/codecs.md "Codecs"): seeded trees laid out around the 80-column break and float32 bit patterns, each
// printed by the printer and by its earlier self (`legacy-print.ts`, `legacy-float32.ts`, kept here as the oracle).

import { describe, expect, it } from 'vitest';
import { PCG } from '../../../../data/util/hash-functions.js';
import { float32Text } from '../../../../util/number.js';
import { patterns, powers } from '../../../../util/_test/float-oracle.js';
import type { Node, Remark, Value } from '../../../tree/index.js';
import { type PrintOptions, printForm, printSexpr, printSexprLine } from '../print.js';
import { legacyFloat32Text } from './legacy-float32.js';
import { legacyPrintForm, legacyPrintSexpr, legacyPrintSexprLine } from './legacy-print.js';

/** Seeded trees whose forms' one-line widths fall on both sides of the break: words of 1 to `wide` letters. */
function trees(seed: number) {
  const rng = new PCG(seed);
  const int = (n: number) => rng.int() % n;
  const word = (max: number) => {
    let s = '';
    const n = 1 + int(max);
    for (let i = 0; i < n; i++) s += String.fromCharCode(97 + int(26));
    return s;
  };
  const f32 = () => {
    const bits = patterns(rng.int(), 1 + int(12), 1);
    return new Float32Array(bits.buffer);
  };
  const atom = (): Value => {
    switch (int(8)) {
      case 0:
        return word(12);
      case 1:
        return `${word(8)} ${word(20)}`;
      case 2:
        return int(100000) - 50000;
      case 3:
        return (rng.float() - 0.5) * 10 ** (int(12) - 4);
      case 4:
        return int(2) === 0;
      case 5:
        return null;
      case 6:
        return Array.from({ length: int(30) }, () => word(int(2) ? 3 : 14));
      default:
        return f32();
    }
  };
  const value = (depth: number): Value => {
    const k = int(10);
    if (depth > 0 && k === 0)
      return Object.fromEntries(Array.from({ length: 1 + int(3) }, () => [`k${word(6)}`, value(depth - 1)]));
    if (depth > 0 && k === 1) return Array.from({ length: int(5) }, () => value(depth - 1));
    if (k === 2) return Float64Array.from({ length: int(12) }, () => (rng.float() - 0.5) * 1e6);
    if (k === 3) return Int32Array.from({ length: int(40) }, () => int(1e6));
    return atom();
  };
  const remarks = (keys: readonly string[]): Remark[] =>
    Array.from({ length: int(4) === 0 ? 1 + int(2) : 0 }, () => {
      const where = int(3);
      const at = where === 0 ? 'head' : where === 1 || !keys.length ? 'tail' : { key: keys[int(keys.length)] };
      return int(3) === 0
        ? { type: 'tool', data: { [`k${word(4)}`]: atom() }, at }
        : { type: 'comment', text: `${word(10)} ${word(30)}`, at };
    }) as Remark[];
  const node = (depth: number, wide: number): Node => {
    if (depth > 0 && int(6) === 0) return { kind: word(6), args: Array.from({ length: 1 + int(4) }, () => atom()) };
    const params: Record<string, Value> = {};
    for (let i = int(5); i > 0; i--) params[`k${word(wide)}`] = value(2);
    const children = depth > 0 ? Array.from({ length: int(4) }, () => node(depth - 1, wide)) : [];
    const ids = new Set<string>();
    for (const c of children)
      if (c.id !== undefined && ids.has(c.id)) (c as { id?: string }).id = undefined;
      else if (c.id !== undefined) ids.add(c.id);
    const n: Node = {
      kind: word(8),
      ...(int(3) ? { id: word(wide) } : {}),
      ...(Object.keys(params).length ? { params } : {}),
      ...(children.length ? { children } : {}),
    };
    const r = remarks(Object.keys(params));
    return r.length ? { ...n, remarks: r } : n;
  };
  return (count: number) => Array.from({ length: count }, (_, i) => node(1 + (i % 4), 4 + (i % 24)));
}

const Options: readonly PrintOptions[] = [
  {},
  { atoms: 'typed' },
  { head: Number.POSITIVE_INFINITY },
  { remarks: false },
  { remarks: 'comments', order: 'declared' },
];

/** Both printers' answer, a thrown error's message in place of the text. */
const either = (f: () => string) => {
  try {
    return f();
  } catch (e) {
    return `threw: ${(e as Error).message}`;
  }
};

function same(count: number, seed: number) {
  let printed = 0;
  for (const tree of trees(seed)(count)) {
    for (const o of Options) {
      const text = either(() => printSexpr(tree, o));
      expect(text).toBe(either(() => legacyPrintSexpr(tree, o)));
      if (!text.startsWith('threw:')) printed++;
    }
    expect(either(() => printSexprLine(tree))).toBe(either(() => legacyPrintSexprLine(tree)));
    const args = Object.entries(tree.params ?? {}) as [string, Value][];
    for (const column of [0, 9, 40])
      expect(either(() => printForm('set', args, column))).toBe(either(() => legacyPrintForm('set', args, column)));
  }
  return printed;
}

describe('repr/codecs/sexpr: the printer as before, byte for byte', () => {
  it('seeded trees around the break, in every printing', () => {
    // most trees print (the rest throw alike): the comparison is of texts, not of errors
    expect(same(300, 11)).toBeGreaterThan(300 * Options.length * 0.8);
  });

  it('float32 words: the edges, every power of two, seeded bit patterns', () => {
    const edges = new Float32Array(patterns(3, 20_000, 1).buffer);
    for (const v of [...edges, ...powers('float32'), 3.4028235e38, -3.4028235e38, 1.4e-45, -1.4e-45, 1.1754942e-38])
      expect(float32Text(v), `${v}`).toBe(legacyFloat32Text(v));
    const node: Node = { kind: 'x', params: { c: edges } };
    const o = { head: Number.POSITIVE_INFINITY };
    expect(printSexpr(node, o)).toBe(legacyPrintSexpr(node, o));
  });

  it('the sweeps whole: more trees, 10^6 bit patterns', { tags: ['medium'] }, () => {
    expect(same(3000, 12)).toBeGreaterThan(3000 * Options.length * 0.8);
    const values = new Float32Array(patterns(4, 1_000_000, 1).buffer);
    for (const v of values)
      if (float32Text(v) !== legacyFloat32Text(v)) expect(float32Text(v), `${v}`).toBe(legacyFloat32Text(v));
  });
});
