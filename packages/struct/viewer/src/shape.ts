/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shape of what an app passes, as data, and the one walk that checks it (viewer › Composition, What an app passes).
// In the canvas alone's start: small, and nothing of the viewer's.

import { nearest } from '@molstar/core/util/nearest';
import { codedError } from '@molstar/struct-plugin';

/** Says that `field` does nothing (`why`) beside `with`, or while `without` is left out; `but` its value that says nothing. */
export type Idle<K = string> = {
  readonly field: K;
  readonly but?: unknown;
  readonly why: string;
} & ({ readonly with: K } | { readonly without: K });

type Known =
  | { readonly is: 'any' }
  | { readonly is: 'boolean' | 'string' | 'function' | 'object' }
  | { readonly is: 'number'; readonly min: number; readonly max: number; readonly whole: boolean }
  | { readonly is: 'choice'; readonly words: readonly string[] }
  | { readonly is: 'list'; readonly of: Known; readonly min: number }
  | { readonly is: 'map'; readonly of: Known }
  | { readonly is: 'either'; readonly of: readonly Known[] }
  | {
      readonly is: 'fields';
      readonly fields: Readonly<Record<string, Known>>;
      readonly need: readonly string[];
      readonly idle: readonly Idle[];
    }
  /** Fields by the word in `key` (a load's `kind`). */
  | { readonly is: 'by'; readonly key: string; readonly of: Readonly<Record<string, Known>> }
  /** What only code can tell: why `v` is none, in words. */
  | { readonly is: 'own'; readonly why: (v: unknown) => string | undefined }
  /** A field of another place's: it does nothing here. */
  | { readonly is: 'idle'; readonly why: string };

/** The shape of a `T`: one of another type does not compile (`T` is only a type's). */
export type Shape<T> = Known & { readonly of?: unknown; readonly type?: (v: T) => T };

type RequiredKeys<T> = { [K in keyof T]-?: object extends Pick<T, K> ? never : K }[keyof T] & string;
/** A shape for each field of `T`: one missing or one too many does not compile. */
export type FieldShapes<T> = { readonly [K in keyof Required<T>]: Shape<Exclude<T[K], undefined>> };

export const any: Shape<any> = { is: 'any' };
export const boolean: Shape<boolean> = { is: 'boolean' };
export const string: Shape<string> = { is: 'string' };
/** A callback: its arguments are its type's to say. */
export const fn: Shape<any> = { is: 'function' };
/** An object of another package's, which checks it. */
export const object: Shape<any> = { is: 'object' };
export const number = (min = Number.NEGATIVE_INFINITY, max = Number.POSITIVE_INFINITY): Shape<number> => ({
  is: 'number',
  min,
  max,
  whole: false,
});
export const whole = (min = 0, max = Number.POSITIVE_INFINITY): Shape<number> => ({
  is: 'number',
  min,
  max,
  whole: true,
});
/** One of the words of `T`, all of them named. */
export const choice = <T extends string>(words: Readonly<Record<T, 1>>): Shape<T> => ({
  is: 'choice',
  words: Object.keys(words),
});
/** One of a list the type is made from (`as const`). */
export const oneOf = <T extends string>(words: readonly T[]): Shape<T> => ({ is: 'choice', words });
export const list = <T>(of: Shape<T>, min = 0): Shape<readonly T[]> => ({ is: 'list', of, min });
export const map = <T>(of: Shape<T>): Shape<Readonly<Record<string, T>>> => ({ is: 'map', of });
export const either = <T>(...of: readonly Shape<any>[]): Shape<T> => ({ is: 'either', of });
export const own = <T>(why: (v: unknown) => string | undefined): Shape<T> => ({ is: 'own', why });
export const idle = (why: string): Shape<any> => ({ is: 'idle', why });
/** The fields of `T`, those it needs named again. */
export const fields = <T>(
  shapes: FieldShapes<T>,
  need: Readonly<Record<RequiredKeys<T>, 1>>,
  idle: readonly Idle<keyof T & string>[] = [],
): Shape<T> => ({ is: 'fields', fields: shapes as Readonly<Record<string, Known>>, need: Object.keys(need), idle });
export const by = <T>(key: keyof T & string, of: Readonly<Record<string, Shape<any>>>): Shape<T> => ({
  is: 'by',
  key,
  of,
});

/** `; did you mean 'x'?`, or nothing. */
export const meant = (name: string, names: Iterable<string>) => {
  const n = nearest(name, names);
  return n === undefined ? '' : `; did you mean '${n}'?`;
};

/** What is wrong: a name there is none of, or why the value `at` is none. */
export interface Problem {
  readonly code: 'struct.viewer.unknown-field' | 'struct.viewer.invalid-value';
  /** The field, by its path (`layout.mode`); empty: the whole. */
  readonly at: string;
  readonly why: string;
}

const said = (v: unknown) =>
  typeof v === 'object' && v !== null ? (Array.isArray(v) ? 'a list' : 'an object') : `'${String(v)}'`;
const isRecord = (v: unknown): v is Readonly<Record<string, unknown>> =>
  typeof v === 'object' && v !== null && !Array.isArray(v);
/** An object literal (of any window). An instance of a class is taken by the names it is asked for. */
export const isPlain = (v: unknown): v is Readonly<Record<string, unknown>> => {
  if (!isRecord(v)) return false;
  const p = Object.getPrototypeOf(v);
  return p === null || Object.getPrototypeOf(p) === null;
};

/** `v` with what it says: an `undefined` is left out; of an instance of a class the `names`, its methods its own still. */
export function taken(v: object, names: Iterable<string>): Record<string, unknown> {
  const of = v as Record<string, unknown>;
  const keys = isPlain(v) ? Object.keys(v) : names;
  const out: Record<string, unknown> = {};
  for (const k of keys) {
    const x = of[k];
    if (x !== undefined) out[k] = typeof x === 'function' && !isPlain(v) ? x.bind(v) : x;
  }
  return out;
}

/** A field that says something: `embedded: false` and an empty list say nothing another field gives way to. */
const says = (v: unknown) => v !== undefined && v !== false && !(Array.isArray(v) && !v.length);

/** Why `v` is not of the shape, the first thing wrong; undefined: it is. */
export function problemOf(shape: Shape<any>, v: unknown, at = ''): Problem | undefined {
  const s = shape as Known;
  const no = (why: string): Problem => ({ code: 'struct.viewer.invalid-value', at, why });
  const under = (name: string | number) => (at ? `${at}.${name}` : String(name));
  switch (s.is) {
    case 'any':
      return undefined;
    case 'boolean':
    case 'string':
    case 'function':
      return typeof v === s.is ? undefined : no(`${said(v)} is not a ${s.is}`);
    case 'object':
      return isRecord(v) ? undefined : no(`${said(v)} is not an object`);
    case 'number': {
      if (typeof v === 'number' && v >= s.min && v <= s.max && (!s.whole || v === Math.floor(v))) return undefined;
      const range =
        s.max < Number.POSITIVE_INFINITY
          ? ` from ${s.min} to ${s.max}`
          : s.min > Number.NEGATIVE_INFINITY
            ? ` from ${s.min}`
            : '';
      return no(`${said(v)} is not a ${s.whole ? 'whole ' : ''}number${range}`);
    }
    case 'choice':
      return s.words.includes(v as string)
        ? undefined
        : no(`${said(v)} is not one of ${s.words.join(', ')}${meant(String(v), s.words)}`);
    case 'list':
      if (!Array.isArray(v)) return no(`${said(v)} is not a list`);
      if (v.length < s.min) return no('an empty list');
      for (let i = 0; i < v.length; i++) {
        const p = problemOf(s.of as Shape<any>, v[i], under(i));
        if (p) return p;
      }
      return undefined;
    case 'map':
      if (!isPlain(v)) return no(`${isRecord(v) ? 'an instance of a class' : said(v)} is not a plain object`);
      for (const [k, x] of Object.entries(v)) {
        const p = x === undefined ? undefined : problemOf(s.of as Shape<any>, x, under(k));
        if (p) return p;
      }
      return undefined;
    case 'either': {
      const all = s.of.map((o) => problemOf(o as Shape<any>, v, at));
      if (all.some((p) => !p)) return undefined;
      // the one it was meant to be: the deepest wrong; else what each says
      const deep = all.find((p) => p!.at !== at);
      return deep ?? no([...new Set(all.map((p) => p!.why))].join(', '));
    }
    case 'by': {
      if (!isRecord(v)) return no(`${said(v)} is not an object`);
      const word = v[s.key];
      const words = Object.keys(s.of);
      if (typeof word !== 'string' || !words.includes(word))
        return {
          ...no(`${said(word)} is not one of ${words.join(', ')}${meant(String(word), words)}`),
          at: under(s.key),
        };
      const { [s.key]: _, ...rest } = v;
      return problemOf(s.of[word] as Shape<any>, isPlain(v) ? rest : v, at);
    }
    case 'own': {
      const why = s.why(v);
      return why === undefined ? undefined : no(why);
    }
    case 'idle':
      return no(`does nothing here: ${s.why}`);
    case 'fields': {
      if (!isRecord(v)) return no(`${said(v)} is not an object`);
      // of an instance of a class what it is asked for: its private fields are its own
      for (const k of isPlain(v) ? Object.keys(v) : Object.keys(s.fields)) {
        const x = v[k];
        if (x === undefined) continue;
        const name = under(k);
        if (!Object.hasOwn(s.fields, k))
          return { code: 'struct.viewer.unknown-field', at: name, why: meant(name, Object.keys(s.fields).map(under)) };
        const p = problemOf(s.fields[k] as Shape<any>, x, name);
        if (p) return p;
      }
      for (const k of s.need) if (v[k] === undefined) return { ...no('is needed'), at: under(k) };
      return idleOf(s.idle, v, at);
    }
  }
}

/** The first of `rules` that `v` breaks; only for the fields `wrote` holds (a patch over what was there). */
export function idleOf(
  rules: readonly Idle[],
  v: Readonly<Record<string, unknown>>,
  at = '',
  wrote: object = v,
): Problem | undefined {
  for (const r of rules) {
    if (v[r.field] === undefined || v[r.field] === r.but || !(r.field in wrote)) continue;
    const [word, other] = 'with' in r ? ['beside', r.with] : ['without', r.without];
    if (says(v[other]) === 'with' in r)
      return {
        code: 'struct.viewer.invalid-value',
        at: at ? `${at}.${r.field}` : r.field,
        why: `does nothing ${word} '${other}': ${r.why}`,
      };
  }
  return undefined;
}

/** Throws what is wrong with `v`, said of `what` ("The viewer's spec"). */
export function checkShape(what: string, shape: Shape<any>, v: unknown, id?: string): void {
  refuse(what, problemOf(shape, v), id);
}

export function refuse(what: string, p: Problem | undefined, id?: string): void {
  if (!p) return;
  const text =
    p.code === 'struct.viewer.unknown-field'
      ? `${what} has no field '${p.at}'${p.why}`
      : `${what}${p.at ? `, '${p.at}'` : ''}: ${p.why}`;
  throw codedError(p.code, text, undefined, undefined, { id: id ?? p.at, field: p.at });
}
