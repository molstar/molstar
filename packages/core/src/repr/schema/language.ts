/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A language described as data (_spec/schema.md "Schema"): its node kinds, which kinds each
// may sit under, typed params with defaults and docs. A description is plain data (no functions, no classes, a pattern
// is a string), so it can be printed, hashed, sent to an agent and turned into docs without a second description.
// Slots (`type: 'node'`) name the language they embed by id, resolved late at validation. Definitions are a
// language's opt-in (`definitions`): the kinds, forms and keys it names for them (definitions.ts).

import type { AddressAtom, Bytes, CategoryColumn, ColumnType, Node, Quantity, Sym, Value } from '../tree/index.js';
import type { DefinitionsSpec } from './definitions.js';

export type ParamType =
  | { readonly type: 'string'; readonly enum?: readonly string[]; readonly pattern?: string }
  | {
      readonly type: 'number' | 'integer';
      readonly min?: number;
      readonly max?: number;
      /**
       * A number's unit: its bare numbers are in it, `min` and `max` too. It also takes a quantity (a `Quantity`, kept
       * as written: never converted) the units hook accepts (`UnitsHook.accepts`; any, without a hook), and a quantity
       * string (`4.2nm`) the hook reads, which normalization makes a quantity.
       */
      readonly unit?: string;
      /**
       * An integer that is an id, to 2^64 - 1: a number while exact (to 2^53 - 1), a bigint past it (`integerId`).
       * Without it an integer past the exact range is refused, never rounded.
       */
      readonly long?: boolean;
      /** Whether `+inf` and `-inf` pass where it is a list's item; a single number is read by its range alone. */
      readonly infinite?: boolean;
    }
  | { readonly type: 'boolean' }
  /** A symbol (a name, not text); a string here normalizes to one. `enum` and `pattern` read its name. */
  | { readonly type: 'symbol'; readonly enum?: readonly string[]; readonly pattern?: string }
  /** A quantity only (`7.1uM`); with `unit`, one the units hook accepts in it. */
  | { readonly type: 'quantity'; readonly unit?: string }
  /** Bytes (an opaque payload, apart from a `uint8` column). */
  | { readonly type: 'bytes'; readonly 'max-length'?: number }
  | { readonly type: 'list'; readonly of: ParamType; readonly 'min-length'?: number; readonly 'max-length'?: number }
  | { readonly type: 'record'; readonly fields: Fields }
  /** A record whose keys are free and whose values are all of `of`; `max-keys` bounds how many. */
  | { readonly type: 'map'; readonly of: ParamType; readonly 'max-keys'?: number }
  | { readonly type: 'union'; readonly of: readonly ParamType[] }
  /** A slot: a node of another language (or this one), by the language's id. */
  | { readonly type: 'node'; readonly language: string; readonly kinds?: readonly string[] }
  | RefType
  | ColumnSpec
  | TableSpec
  | { readonly type: 'any' };

/**
 * A reference: a value naming another node of the spec, never holding it. Its value is an address (`/data/p53`, with
 * query segments where its slot reads them), an address atom once normalized (an address string read there becomes
 * one), or, with `in`, a bare id resolved where `in` says (a string). Validation reads its spelling
 * (`repr.schema.ref.address`); patches follow it and judge what it names (link integrity).
 */
export interface RefType {
  readonly type: 'ref';
  /** The kinds it may name; all when absent. */
  readonly kinds?: readonly string[];
  /** Where a bare id resolves: a kind (the nearest node of it) or an address (`/views`). */
  readonly in?: string;
}

/**
 * A typed column (_spec/schema.md "Schema", Param types): one element type, read into its typed array on normalization.
 * A float column's missing value is NaN (`null` in JSON); a category's is `null` when `missing` says so; an integer
 * column has none (`missing` on one needs a validity list).
 */
export interface ColumnSpec {
  readonly type: 'column';
  readonly of: ColumnType;
  readonly missing?: boolean;
  readonly 'min-length'?: number;
  readonly 'max-length'?: number;
}

/**
 * A table: a record of columns of equal length (each a `column` or a `list`), checked. A column is required by its own
 * `required`, as a record's field is. Extra columns are allowed and kept (a table's custom fields), each a column or a
 * list of the same length. `key` names a column whose values are unique.
 */
export interface TableSpec {
  readonly type: 'table';
  readonly columns: Fields;
  readonly key?: string;
}

/** A param: its type, its docs, and either `required` or a `default` (or neither: optional, no default). */
export type ParamSpec = ParamType & { readonly doc: string; readonly required?: boolean; readonly default?: Value };

export type Fields = Readonly<Record<string, ParamSpec>>;

/**
 * A data form's positionals: the values its `args` hold, in order, each a param spec with a name for its docs; with
 * `rest`, the last one repeats up to `max` in all.
 */
export interface DataSpec {
  readonly args: readonly ArgSpec[];
  /** The last arg repeats. */
  readonly rest?: boolean;
  /** The fewest args (default: the count of required ones). */
  readonly min?: number;
  /** The most args (default: `args.length`; with `rest`, required: work is bounded). */
  readonly max?: number;
}

export type ArgSpec = ParamSpec & { readonly name: string };

export interface KindSpec {
  readonly doc: string;
  readonly params?: Fields;
  /** The kinds this one may sit under; `[]`: only at the root (or in a slot). */
  readonly parents: readonly string[];
  /** Whether a node of this kind carries an `id`; default `optional`. */
  readonly ids?: 'required' | 'optional' | 'forbidden';
  /** A data form: its positional items are values (`args`), never an id or children. */
  readonly data?: DataSpec;
  /** A built-in kind (or the language's own word for one, a layer type) a reader without this kind uses instead. */
  readonly fallback?: string;
  /**
   * The param whose value, when it is in a foreign namespace (`ext:ribbons`), makes the node an extension's: params
   * the kind does not declare are then kept and not reported (the extension's own, checked by it). Why: an extension's
   * layer type reads plain params beside the built-in ones (_spec/schema.md "Validation", Extension params).
   */
  readonly extensionParam?: string;
  /**
   * The param whose presence keeps the node's undeclared params unchecked too: a node naming what a reader without its
   * type draws (`fallback`) may carry a newer type's params, which an older reader keeps (a warning elsewhere, never an
   * error here).
   */
  readonly fallbackParam?: string;
  /**
   * Whether its children's order is meaning (a sequence's items, a story's steps): a reorder under it is a structural
   * change, not an `order` one (`classifyChanges` with the language). Default false: children are a set by id.
   */
  readonly ordered?: boolean;
  /**
   * Whether a node's id may be left implied by its head in text (_spec/codecs.md "Codecs", An implied id): the
   * S-expression printer writes `(cell …)` for a node of kind `cell` whose id is `cell`, and a reader told the kind
   * (`idIsHeadOf`) gives such a node its head as its id when none is written; any other id prints. Only on a kind that is
   * an id, carries ids (`ids: 'required'`) and is no data form: a node with no id would print as one whose id is its
   * head. Default false: every id printed.
   */
  readonly idIsHead?: true;
}

export interface Language {
  /** The id slots name it by (`seq`). */
  readonly id: string;
  readonly version: string;
  readonly doc: string;
  /** The kind of a spec's root. */
  readonly root: string;
  readonly kinds: Readonly<Record<string, KindSpec>>;
  /**
   * Definitions and uses (_spec/schema.md "Definitions"): the kinds, the forms and the keys the language names for
   * them. Absent: the language has no definitions.
   */
  readonly definitions?: DefinitionsSpec;
}

/**
 * The tie to a units table, a hook (units are a language's table, not the core's). Without it, a param's `unit` is
 * documentation, a quantity string in a number slot is a type issue and any `Quantity` fits a slot with a unit.
 */
export interface UnitsHook {
  /** Whether a unit id is the table's (checked by `checkLanguage`). */
  isUnit(id: string): boolean;
  /**
   * A string in a number slot of `unit` (undefined: a pure number): undefined when it is no quantity; its number in
   * the slot's unit; or why it does not fit (another dimension, a pure number).
   */
  quantity(
    text: string,
    unit: string | undefined,
  ): { readonly value: number } | { readonly message: string; readonly hint?: string } | undefined;
  /** Whether a quantity fits a slot declared in `unit` (its dimension: the table's); never converts it. */
  accepts(quantity: Quantity, unit: string): boolean;
}

/** The kinds a language declares as data forms (`KindSpec.data`): what a reader of its specs is told. */
export function dataFormsOf(languages: Iterable<Language>): ReadonlySet<string> {
  const out = new Set<string>();
  for (const l of languages) for (const [kind, spec] of Object.entries(l.kinds)) if (spec.data) out.add(kind);
  return out;
}

/** The kinds whose id a language leaves implied by their head (`KindSpec.idIsHead`): what a reader of its text is told. */
export function idIsHeadOf(languages: Iterable<Language>): ReadonlySet<string> {
  const out = new Set<string>();
  for (const l of languages) for (const [kind, spec] of Object.entries(l.kinds)) if (spec.idIsHead) out.add(kind);
  return out;
}

// The params' static type, from the description (for builders and the language's own code)

type TypedArrayOf<C> = C extends 'int8'
  ? Int8Array
  : C extends 'uint8'
    ? Uint8Array
    : C extends 'int16'
      ? Int16Array
      : C extends 'uint16'
        ? Uint16Array
        : C extends 'int32'
          ? Int32Array
          : C extends 'uint32'
            ? Uint32Array
            : C extends 'float32'
              ? Float32Array
              : C extends 'float64'
                ? Float64Array
                : C extends 'uint64'
                  ? BigUint64Array
                  : never;

/**
 * A column's value as TypeScript writes it: its typed array, or a plain array normalization types (a float column's
 * `null` is NaN; a category's `null` is missing where it says so).
 */
export type ColumnValue<T> = T extends { of: 'category'; missing: true }
  ? CategoryColumn | readonly (string | null)[]
  : T extends { of: 'category' }
    ? CategoryColumn | readonly string[]
    : T extends { of: 'float32' | 'float64' }
      ? TypedArrayOf<T['of']> | readonly (number | null)[]
      : T extends { of: 'uint64' }
        ? BigUint64Array | readonly (number | bigint)[]
        : T extends { of: infer C }
          ? TypedArrayOf<C> | readonly number[]
          : never;

/**
 * A param's value as TypeScript writes it. `Q` is what a number with a `unit` may be: a number or a quantity (kept as
 * written), a quantity string too where one is authored (the builder). `R` is what a `ref` (not with `in`) may be: its
 * address atom once normalized, an address string too where one is authored. Lists are read-only: a spec's values are
 * never changed in place.
 */
export type ParamValue<T, Q = number | Quantity, R = AddressAtom> = T extends {
  type: 'string';
  enum: readonly (infer E)[];
}
  ? E
  : T extends { type: 'string' }
    ? string
    : T extends { type: 'symbol' }
      ? Sym
      : T extends { type: 'quantity' }
        ? Quantity
        : T extends { type: 'bytes' }
          ? Bytes
          : T extends { type: 'number' | 'integer'; unit: string }
            ? Q
            : T extends { type: 'number' | 'integer' }
              ? T extends { type: 'integer'; long: true }
                ? number | bigint
                : number
              : T extends { type: 'boolean' }
                ? boolean
                : T extends { type: 'list'; of: infer O }
                  ? readonly ParamValue<O, Q, R>[]
                  : T extends { type: 'record'; fields: infer F }
                    ? ParamValues<F, Q, R>
                    : T extends { type: 'map'; of: infer O }
                      ? Readonly<Record<string, ParamValue<O, Q, R>>>
                      : T extends { type: 'union'; of: readonly (infer O)[] }
                        ? ParamValue<O, Q, R>
                        : T extends { type: 'node' }
                          ? Node
                          : T extends { type: 'ref'; in: string }
                            ? string
                            : T extends { type: 'ref' }
                              ? R
                              : T extends { type: 'column' }
                                ? ColumnValue<T>
                                : T extends { type: 'table'; columns: infer C }
                                  ? ParamValues<C, Q, R> & { readonly [extra: string]: Value }
                                  : Value;

/**
 * A kind's params as one object type: its required ones required, the rest optional. The two mapped types are
 * flattened into one.
 */
export type ParamValues<F, Q = number | Quantity, R = AddressAtom> = Flat<
  { [K in keyof F as F[K] extends { required: true } ? K : never]: ParamValue<F[K], Q, R> } & {
    [K in keyof F as F[K] extends { required: true } ? never : K]?: ParamValue<F[K], Q, R>;
  }
>;

type Flat<T> = { [K in keyof T]: T[K] };

/** The params of a node of kind `K` in language `L`, as TypeScript sees them (no params: an object with no keys). */
export type ParamsOf<L extends Language, K extends keyof L['kinds']> = L['kinds'][K] extends { params: infer F }
  ? ParamValues<F>
  : Readonly<Record<string, never>>;
