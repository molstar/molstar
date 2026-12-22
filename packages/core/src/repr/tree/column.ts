/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Typed columns (_spec/README.md "Values", Typed columns): real data without a per-value cost. A column is a typed
// array of one of eight numeric element types, one of 64-bit ids (`uint64`), or a dictionary-coded category. Its identity is its element type and its bytes:
// two columns are equal when both are, and its hash is over them, computed once per column object (a column is never
// mutated once it is in a tree). A category is kept canonical (its dictionary in the order of first use, no unused
// entry), so its identity is the sequence of its values and any encoding that writes the values gives it back.

import { murmurHash3_128, murmurHash3_128_fromBytes } from '../../data/util/hash-functions.js';
import { arrayEqual } from '../../util/array.js';
import { integerId } from './ids.js';

export type NumericColumn =
  | Int8Array
  | Uint8Array
  | Int16Array
  | Uint16Array
  | Int32Array
  | Uint32Array
  | Float32Array
  | Float64Array;

export type NumericColumnType = 'int8' | 'uint8' | 'int16' | 'uint16' | 'int32' | 'uint32' | 'float32' | 'float64';

/**
 * A column of 64-bit ids (_spec/README.md "Values", Integer ids), apart from the numeric ones: their code does
 * arithmetic, and a bigint times a number throws. `columnItem` reads an id in its one form.
 */
export type IdColumn = BigUint64Array;

export type ColumnType = NumericColumnType | 'category' | 'uint64';

export const ColumnTypes: readonly ColumnType[] = [
  'int8',
  'uint8',
  'int16',
  'uint16',
  'int32',
  'uint32',
  'float32',
  'float64',
  'category',
  // a type's place is in its columns' hash: a new one goes last
  'uint64',
];

/**
 * A dictionary-coded column of strings: `codes[i]` indexes `dict`, `-1` is a missing value. Made by `categoryColumn`
 * only, so it is canonical: `dict` in the order of first use, every entry used.
 */
export class CategoryColumn {
  /** Use `categoryColumn` (it keeps the column canonical). */
  constructor(
    readonly dict: readonly string[],
    readonly codes: Int32Array,
  ) {}

  get length(): number {
    return this.codes.length;
  }

  /** The value at `i`; `null` when missing. */
  get(i: number): string | null {
    const c = this.codes[i];
    return c < 0 ? null : this.dict[c];
  }
}

export type Column = NumericColumn | IdColumn | CategoryColumn;

const Constructors = {
  int8: Int8Array,
  uint8: Uint8Array,
  int16: Int16Array,
  uint16: Uint16Array,
  int32: Int32Array,
  uint32: Uint32Array,
  float32: Float32Array,
  float64: Float64Array,
} as const;

/** The typed array constructor of a numeric element type. */
export function columnConstructor(type: NumericColumnType) {
  return Constructors[type];
}

/** The integer range of an integer element type; undefined for the float types. */
export function integerRange(type: NumericColumnType): readonly [number, number] | undefined {
  switch (type) {
    case 'int8':
      return [-128, 127];
    case 'uint8':
      return [0, 255];
    case 'int16':
      return [-32768, 32767];
    case 'uint16':
      return [0, 65535];
    case 'int32':
      return [-2147483648, 2147483647];
    case 'uint32':
      return [0, 4294967295];
    default:
      return undefined;
  }
}

export function isFloatType(type: ColumnType): type is 'float32' | 'float64' {
  return type === 'float32' || type === 'float64';
}

/** The element type of a column, or undefined when the value is no column (a DataView, a BigInt64Array, …). */
export function columnType(value: unknown): ColumnType | undefined {
  if (value instanceof CategoryColumn) return 'category';
  if (!ArrayBuffer.isView(value)) return undefined;
  if (value instanceof Float64Array) return 'float64';
  if (value instanceof Float32Array) return 'float32';
  if (value instanceof Int32Array) return 'int32';
  if (value instanceof Uint32Array) return 'uint32';
  if (value instanceof Int16Array) return 'int16';
  if (value instanceof Uint16Array) return 'uint16';
  if (value instanceof Int8Array) return 'int8';
  // a Uint8ClampedArray is no column: its writes clamp, so its bytes are not what was written
  if (value instanceof Uint8Array && !(value instanceof Uint8ClampedArray)) return 'uint8';
  if (value instanceof BigUint64Array) return 'uint64';
  return undefined;
}

export function isColumn(value: unknown): value is Column {
  return columnType(value) !== undefined;
}

/** The value at `i`: a category's string or `null`, a `uint64`'s id in its one form (`integerId`), else the number. */
export function columnItem(column: Column, i: number): number | bigint | string | null {
  if (column instanceof CategoryColumn) return column.get(i);
  const v = column[i];
  return typeof v === 'bigint' ? integerId(v)! : v;
}

/** A canonical category column of `values` (`null`: missing). */
export function categoryColumn(values: ArrayLike<string | null>): CategoryColumn {
  const dict: string[] = [];
  const index = new Map<string, number>();
  const codes = new Int32Array(values.length);
  for (let i = 0; i < values.length; i++) {
    const v = values[i];
    if (v === null) {
      codes[i] = -1;
      continue;
    }
    let c = index.get(v);
    if (c === undefined) {
      c = dict.length;
      dict.push(v);
      index.set(v, c);
    }
    codes[i] = c;
  }
  return new CategoryColumn(dict, codes);
}

/** Whether no string is in `dict` twice: a small one pairwise, as a set allocated per column costs more. */
function distinct(dict: readonly string[]): boolean {
  if (dict.length > 16) return new Set(dict).size === dict.length;
  for (let i = 1; i < dict.length; i++) for (let j = 0; j < i; j++) if (dict[i] === dict[j]) return false;
  return true;
}

/**
 * Whether `dict` and `codes` are a canonical category as they stand (one scan): no entry twice, every code `-1` or the
 * next unused entry or one used before, every entry used. A code out of range or not an integer is not.
 */
function isCanonicalCategory(dict: readonly string[], codes: ArrayLike<number>): boolean {
  if (!distinct(dict)) return false;
  let next = 0;
  for (let i = 0; i < codes.length; i++) {
    const c = codes[i];
    if (c === next) next++;
    else if (c !== -1 && !(Number.isInteger(c) && c >= 0 && c < next)) return false;
  }
  return next === dict.length;
}

/**
 * A canonical category column from a dictionary and codes in any order (`-1`: missing); a code out of range throws.
 * Codes already canonical (first-use order, no unused entry: one scan) are kept: an `Int32Array` is taken as it is,
 * no copy (a decoder's view into its input among them), the tree owning it from then on as it owns any column it is
 * given; other codes are rebuilt, so the column, its hash and equality are the same either way.
 */
export function categoryFromCodes(dict: readonly string[], codes: ArrayLike<number>): CategoryColumn {
  if (isCanonicalCategory(dict, codes))
    return new CategoryColumn(dict.slice(), codes instanceof Int32Array ? codes : Int32Array.from(codes));
  const values: (string | null)[] = new Array(codes.length);
  for (let i = 0; i < codes.length; i++) {
    const c = codes[i];
    if (c === -1) values[i] = null;
    else if (Number.isInteger(c) && c >= 0 && c < dict.length) values[i] = dict[c];
    else throw new Error('A category code is out of its dictionary');
  }
  return categoryColumn(values);
}

/** A column's values as a plain array (a category's as strings and `null`, ids in their one form). */
export function columnValues(column: Column): (number | bigint | string | null)[] {
  if (column instanceof CategoryColumn) {
    const out: (string | null)[] = new Array(column.length);
    for (let i = 0; i < column.length; i++) out[i] = column.get(i);
    return out;
  }
  if (column instanceof BigUint64Array) return Array.from(column, (v) => integerId(v)!);
  return Array.from(column);
}

function bytesOf(view: ArrayBufferView): Uint8Array {
  return new Uint8Array(view.buffer, view.byteOffset, view.byteLength);
}

const Canonical = new WeakSet<Column>();

/**
 * The column with every NaN of a float column made the canonical NaN (any payload or sign bit), in place: the tree
 * owns a column once it is given one, so NaN is one value for hashing and equality. Once per column object.
 */
export function canonicalColumn<C extends Column>(column: C): C {
  // an integer or category column has no NaN: canonical as it is, no mark (a WeakSet add per column is most of a
  // small column's read)
  if (!(column instanceof Float32Array || column instanceof Float64Array)) return column;
  if (Canonical.has(column)) return column;
  for (let i = 0; i < column.length; i++) if (Number.isNaN(column[i])) column[i] = Number.NaN;
  Canonical.add(column);
  return column;
}

/** The index of the first NaN in a float column, or -1: float32 by its bits (an exponent of ones, a mantissa not zero). */
function firstNaN(column: Float32Array | Float64Array): number {
  if (column instanceof Float32Array) {
    // the bits as integers: no float compare per element, about twice as fast
    const bits = new Int32Array(column.buffer, column.byteOffset, column.length);
    for (let i = 0; i < bits.length; i++) if ((bits[i] & 0x7fffffff) > 0x7f800000) return i;
    return -1;
  }
  // as fast as a self-compare (measured), which the lint refuses
  for (let i = 0; i < column.length; i++) if (Number.isNaN(column[i])) return i;
  return -1;
}

/**
 * A column over bytes the tree does not own (a decoder's view into its input), made canonical with one scan and never
 * written: a float column holding a NaN gives a copy, its NaNs canonical; a float column without one the view itself,
 * marked canonical so hashing and equality do not scan it again; an integer or category column the view itself.
 */
export function canonicalView<C extends Column>(view: C): C {
  // an integer or category column has no NaN: the view itself, unmarked (as `canonicalColumn`)
  if (!(view instanceof Float32Array || view instanceof Float64Array)) return view;
  if (Canonical.has(view)) return view;
  const at = firstNaN(view);
  if (at >= 0) {
    const copy = view.slice();
    for (let i = at; i < copy.length; i++) if (Number.isNaN(copy[i])) copy[i] = Number.NaN;
    Canonical.add(copy);
    return copy as C;
  }
  Canonical.add(view);
  return view;
}

const Seed = 0x72657072; // 'repr'
const Hashes = new WeakMap<Column, string>();

/**
 * A column's identity as 32 hex digits: its element type and its bytes (a category: its dictionary and its codes),
 * hashed once per column object (the tree owns it: never mutated after). Its NaNs are made canonical first. Bytes are
 * the platform's, little-endian on every engine that runs this.
 */
export function hashColumn(column: Column): string {
  let hash = Hashes.get(column);
  if (hash !== undefined) return hash;
  canonicalColumn(column);
  if (column instanceof CategoryColumn) {
    const codes = murmurHash3_128_fromBytes(bytesOf(column.codes), Seed);
    hash = murmurHash3_128(`category:${JSON.stringify(column.dict)}:${codes}`, Seed);
  } else {
    // the element type is in the seed, so equal bytes of two types hash apart
    const type = ColumnTypes.indexOf(columnType(column)!);
    hash = murmurHash3_128_fromBytes(bytesOf(column), Seed + type + 1);
  }
  Hashes.set(column, hash);
  return hash;
}

/**
 * Whether two columns are equal: the same element type and the same bytes, NaNs canonical (so NaN is NaN, and -0 is
 * not 0). Two columns whose hashes are both cached and differ are unequal at once.
 */
export function columnsEqual(a: Column, b: Column): boolean {
  if (a === b) return true;
  const type = columnType(a);
  if (type !== columnType(b) || a.length !== b.length) return false;
  const ha = Hashes.get(a);
  const hb = Hashes.get(b);
  if (ha !== undefined && hb !== undefined && ha !== hb) return false;
  if (a instanceof CategoryColumn) {
    const c = b as CategoryColumn;
    return arrayEqual(a.dict, c.dict) && arrayEqual(a.codes, c.codes);
  }
  canonicalColumn(a);
  canonicalColumn(b);
  return arrayEqual(bytesOf(a), bytesOf(b as NumericColumn | IdColumn));
}

/**
 * A plain array as a column of `type`, or undefined when an item does not fit: an integer type takes integers in its
 * range (`uint64`: ids, `integerId`); a float type takes numbers, bigints (the nearest number) and `null` (missing,
 * NaN); a category takes strings and, with `missing`, `null`.
 * A column of `type` is taken as it is, no copy: the tree owns it from then on (its NaNs made canonical in place, its
 * hash cached; never mutate it after). A column of another type does not fit.
 */
export function toColumn(type: ColumnType, value: unknown, missing = false): Column | undefined {
  const have = columnType(value);
  if (have !== undefined) return have === type ? canonicalColumn(value as Column) : undefined;
  if (!Array.isArray(value)) return undefined;
  if (type === 'category') {
    for (const v of value) if (typeof v !== 'string' && !(missing && v === null)) return undefined;
    return categoryColumn(value as (string | null)[]);
  }
  if (type === 'uint64') {
    const ids = new BigUint64Array(value.length);
    for (let i = 0; i < value.length; i++) {
      const id = integerId(value[i]);
      if (id === undefined) return undefined;
      ids[i] = BigInt(id);
    }
    return ids;
  }
  const out = new Constructors[type](value.length);
  const range = integerRange(type);
  for (let i = 0; i < value.length; i++) {
    const v = value[i];
    if (range) {
      if (typeof v !== 'number' || !Number.isInteger(v) || v < range[0] || v > range[1]) return undefined;
      out[i] = v;
    } else if (v === null) out[i] = Number.NaN;
    // a bigint: a measured value's nearest number
    else if (typeof v === 'number' || typeof v === 'bigint') out[i] = Number(v);
    else return undefined;
  }
  return canonicalColumn(out);
}

/**
 * The index of the first item of a plain array that does not fit a column of `type`, or -1 (see `toColumn`); `onBigint`
 * is called for each bigint a float column takes as its nearest number.
 */
export function columnMisfit(
  type: ColumnType,
  value: readonly unknown[],
  missing = false,
  onBigint?: (v: bigint) => void,
): number {
  const range = type === 'category' || type === 'uint64' ? undefined : integerRange(type);
  for (let i = 0; i < value.length; i++) {
    const v = value[i];
    if (type === 'category') {
      if (typeof v !== 'string' && !(missing && v === null)) return i;
    } else if (type === 'uint64') {
      if (integerId(v) === undefined) return i;
    } else if (range) {
      if (typeof v !== 'number' || !Number.isInteger(v) || v < range[0] || v > range[1]) return i;
    } else if (typeof v === 'bigint') onBigint?.(v);
    else if (v !== null && typeof v !== 'number') return i;
  }
  return -1;
}
