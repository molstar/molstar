/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Annotations held whole in the static model (_spec/resolve.md "Resolve", Pairs and grids): a `pairs` node's ends and a
// `grid` node's values, read once from the spec into typed arrays (typed arrays by reference) and kept with the entry,
// never through the store: they are inline, and read by region only with the Genomes milestone.

import { refsAsText } from '@molstar/seq-core/lang';
import { heldAtom, isLongId } from '@molstar/seq-core/theme/ids';
import { DefaultMaxBlockValues } from '@molstar/seq-core/data';
import { type Issue, issueOf, isColumn, type Node, type Value } from '@molstar/core/repr/tree';
import { ResolveIssues } from './issues.js';

/**
 * A `pairs` node's rows as arrays: each pair's two ends, `[aStart, aEnd)` on `a`'s system and `[bStart, bEnd)` on
 * `b`'s; its kind (the `type` column) as an index into `kinds` (−1 none), its key (its `id`, else its row), its label, each end's strand.
 */
export interface PairsData {
  readonly n: number;
  readonly aStart: Int32Array;
  readonly aEnd: Int32Array;
  readonly bStart: Int32Array;
  readonly bEnd: Int32Array;
  readonly kind: Int16Array;
  /** The kinds in order of first appearance. */
  readonly kinds: readonly string[];
  readonly keys: readonly (string | number)[];
  readonly labels?: readonly (string | null)[];
  /** −1 where an end is on its `-` strand, else 1 (EC-206: a reversed side is valid). */
  readonly aStrand: Int8Array;
  readonly bStrand: Int8Array;
  /**
   * Which ends' strands the data gives (bit 1 `a`, bit 2 `b`); absent: both. An end unstranded (`.`, none) keeps 1 in
   * its strand (the twist reads it as `+`), and a theme or a card reads it as `.`.
   */
  readonly strandKnown?: Uint8Array;
  /**
   * Any other column of the rows, by name, a value a kept pair: text (a flag a filter reads: `tertiary`) or numbers (an
   * occupancy a theme reads; NaN read as missing).
   */
  readonly extra?: Readonly<Record<string, readonly (string | number | null)[]>>;
  /**
   * Links of a complex (_spec/resolve.md "Resolve", Pairs and grids): each end's unit, an index into the annotation's
   * `units`; a row naming no unit of the complex is left out.
   */
  readonly aUnit?: Int32Array;
  readonly bUnit?: Int32Array;
}

/** A `grid` node's values: `nx × ny`, x-major (`values[i × ny + j]` at x i, y j), NaN missing. */
export interface GridData {
  readonly nx: number;
  readonly ny: number;
  readonly values: Float32Array;
}

/** A param, its refs read as text (`refsAsText`). */
const p = (n: Node, key: string): Value | undefined => refsAsText(n.params?.[key]);

type Category = { get(i: number): string | null };

/** A category column as normalized, or its values as a list (a tree read without normalizing). */
function category(v: Value | undefined): Category | undefined {
  if (v === undefined || v === null) return undefined;
  if (Array.isArray(v)) return { get: (i) => (typeof v[i] === 'string' ? (v[i] as string) : null) };
  return typeof (v as unknown as Category).get === 'function' ? (v as unknown as Category) : undefined;
}

type Extra = { get(i: number): string | number | null };

/** A column past the pairs' own: text (a category column, a list or ids), or numbers (a list or a typed column). */
function extraColumn(v: Value | undefined): Extra | undefined {
  if (Array.isArray(v)) {
    // one long id: the field holds ids, all text (_spec/data.md "Data", Long integers)
    const ids = v.some(isLongId);
    return {
      get: (i) => {
        const x = heldAtom(v[i]);
        if (typeof x === 'number') return Number.isNaN(x) ? null : ids ? String(x) : x;
        return typeof x === 'string' ? x : null;
      },
    };
  }
  // a column of 64-bit ids: text
  if (v instanceof BigUint64Array) return { get: (i) => String(v[i]) };
  if (isColumn(v) && typeof (v as unknown as Category).get !== 'function') {
    const a = v as unknown as ArrayLike<number>;
    return { get: (i) => (Number.isNaN(a[i]) ? null : a[i]) };
  }
  return category(v);
}

const PairColumns = new Set([
  'a_start',
  'a_end',
  'b_start',
  'b_end',
  'id',
  'type',
  'label',
  'a_strand',
  'b_strand',
  'a_unit',
  'b_unit',
  // the sequences of an assembly's ends: read over an assembly only (`genome-inline.ts`)
  'a_name',
  'b_name',
]);

/**
 * Each end's unit, read from a column a side: a complex's `a_unit`/`b_unit` (a unit's id), or over an assembly
 * `a_name`/`b_name` (a sequence's name, through the names rule). A row an end of which is on no unit is left out.
 */
export interface EndUnits {
  readonly columns: readonly [string, string];
  /** An end's unit from its column's value (null: none, or no string), −1 for none. */
  unit(value: string | null, side: 0 | 1, row: number): number;
}

/**
 * A pairs node's rows read into arrays; rows whose ends are not intervals are left out (the checks said so). Under a
 * complex (`unitOf`: a unit's index by its id, −1 for none) or over an assembly (`EndUnits`) each end's unit is read
 * too, a row naming none left out.
 */
export function readPairs(node: Node, unitOf?: ((id: string) => number) | EndUnits): PairsData {
  const units: EndUnits | undefined =
    typeof unitOf === 'function'
      ? { columns: ['a_unit', 'b_unit'], unit: (id) => (id === null ? -1 : unitOf(id)) }
      : unitOf;
  const rows = (p(node, 'rows') ?? {}) as Record<string, Value>;
  const col = (k: string): ArrayLike<number> => (isColumn(rows[k]) ? (rows[k] as unknown as ArrayLike<number>) : []);
  const as = col('a_start');
  const ae = col('a_end');
  const bs = col('b_start');
  const be = col('b_end');
  const n0 = Math.min(as.length, ae.length, bs.length, be.length);
  const kindCol = category(rows.type);
  const idCol = category(rows.id);
  const aStr = category(rows.a_strand);
  const bStr = category(rows.b_strand);
  const label = Array.isArray(rows.label) ? (rows.label as (string | null)[]) : undefined;
  const aUnits = units && category(rows[units.columns[0]]);
  const bUnits = units && category(rows[units.columns[1]]);
  const aUnit = units ? new Int32Array(n0) : undefined;
  const bUnit = units ? new Int32Array(n0) : undefined;
  const unitAt = (c: Category | undefined, side: 0 | 1, i: number) => units!.unit(c?.get(i) ?? null, side, i);
  const aStart = new Int32Array(n0);
  const aEnd = new Int32Array(n0);
  const bStart = new Int32Array(n0);
  const bEnd = new Int32Array(n0);
  const kind = new Int16Array(n0);
  const aStrand = new Int8Array(n0);
  const known = new Uint8Array(n0);
  const given = (v: string | null | undefined) => v === '+' || v === '-';
  const bStrand = new Int8Array(n0);
  const kinds: string[] = [];
  const kindIndex = new Map<string, number>();
  const keys: (string | number)[] = [];
  const labels: (string | null)[] = [];
  const extraCols = Object.entries(rows)
    .filter(([k]) => !PairColumns.has(k))
    .flatMap(([k, v]) => {
      const c = extraColumn(v);
      return c ? [[k, c, [] as (string | number | null)[]] as const] : [];
    });
  let n = 0;
  for (let i = 0; i < n0; i++) {
    if (!(as[i] >= 0 && ae[i] > as[i] && bs[i] >= 0 && be[i] > bs[i])) continue;
    if (aUnit && bUnit) {
      const ua = unitAt(aUnits, 0, i);
      const ub = unitAt(bUnits, 1, i);
      if (ua < 0 || ub < 0) continue;
      aUnit[n] = ua;
      bUnit[n] = ub;
    }
    aStart[n] = as[i];
    aEnd[n] = ae[i];
    bStart[n] = bs[i];
    bEnd[n] = be[i];
    const k = kindCol?.get(i);
    if (k === null || k === undefined) kind[n] = -1;
    else {
      let ki = kindIndex.get(k);
      if (ki === undefined) {
        ki = kinds.length;
        kinds.push(k);
        kindIndex.set(k, ki);
      }
      kind[n] = ki;
    }
    known[n] = (given(aStr?.get(i)) ? 1 : 0) | (given(bStr?.get(i)) ? 2 : 0);
    aStrand[n] = aStr?.get(i) === '-' ? -1 : 1;
    bStrand[n] = bStr?.get(i) === '-' ? -1 : 1;
    keys.push(idCol?.get(i) ?? i);
    if (label) labels.push(label[i] ?? null);
    for (const [, c, out] of extraCols) out.push(c.get(i));
    n++;
  }
  return {
    n,
    aStart: aStart.subarray(0, n),
    aEnd: aEnd.subarray(0, n),
    bStart: bStart.subarray(0, n),
    bEnd: bEnd.subarray(0, n),
    kind: kind.subarray(0, n),
    kinds,
    keys,
    ...(label ? { labels } : {}),
    aStrand: aStrand.subarray(0, n),
    strandKnown: known.subarray(0, n),
    bStrand: bStrand.subarray(0, n),
    ...(extraCols.length ? { extra: Object.fromEntries(extraCols.map(([k, , out]) => [k, out])) } : {}),
    ...(aUnit && bUnit ? { aUnit: aUnit.subarray(0, n), bUnit: bUnit.subarray(0, n) } : {}),
  };
}

/**
 * A grid node's values on its two systems' lengths: a wrong length or more than `DefaultMaxBlockValues` values (the
 * bound the store checks a block) is dropped with an issue saying the count it expected.
 */
export function readGrid(
  address: string,
  node: Node,
  nx: number | undefined,
  ny: number | undefined,
): { grid?: GridData; issues: Issue[] } {
  const values = p(node, 'values');
  if (!isColumn(values) || nx === undefined || ny === undefined) return { issues: [] };
  const v = values as unknown as Float32Array;
  if (nx * ny > DefaultMaxBlockValues)
    return {
      issues: [
        issueOf(
          ResolveIssues,
          'seq.resolve.grid.size',
          `A grid of ${nx * ny} values is past ${DefaultMaxBlockValues}`,
          {
            address,
            hint: ResolveIssues.codes['seq.resolve.grid.size'].hint,
          },
        ),
      ],
    };
  if (v.length !== nx * ny)
    return {
      issues: [
        issueOf(ResolveIssues, 'seq.resolve.grid.size', `The grid has ${v.length} values, not ${nx * ny}`, {
          address,
          hint: ResolveIssues.codes['seq.resolve.grid.size'].hint,
        }),
      ],
    };
  return { grid: { nx, ny, values: v instanceof Float32Array ? v : Float32Array.from(v) }, issues: [] };
}
