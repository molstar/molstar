/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a command takes, as plain fields (commands §2.7): data an app writes by hand, or that its reader makes of the
// definitions it has (`forms/param-fields` reads core's). Everything in the layer reads these: the sentence, the checks,
// the defaults, the catalogue. DOM-free.

import { deepEqual } from '@molstar/core/util/object';
import type { CatalogueArgument } from './catalogue.js';

/** What every field says. */
interface FieldBase<T> {
  /** What it stands for when nobody sets it: a run gets it, unless the field is `optional`. */
  readonly defaultValue: T;
  /** Default: its name in words. */
  readonly label?: string;
  readonly description?: string;
  /** It may be left out, and a run then gets nothing for it: `defaultValue` says what that stands for. */
  readonly optional?: boolean;
  /**
   * A run is refused without it (a command's own field, not one inside a group): `defaultValue` is what a form starts
   * with, a suggestion, and never fills in for a program that gave none.
   */
  readonly required?: boolean;
  /** Never shown in a form; a program may give it. */
  readonly hidden?: boolean;
  /**
   * Whether it says nothing with these values (what a run would get now: the defaults under those set): a form does not
   * show it then, nor asks for it. A value set before stays, and a program may give one.
   */
  hideIf?(values: any): boolean;
  /** Whether two of its values are one; default: they hold the same. */
  same?(a: T, b: T): boolean;
}

export interface FieldOption {
  readonly value: unknown;
  readonly label: string;
  readonly description?: string;
  /** The heading it is listed under in a form. */
  readonly group?: string;
}

interface FieldRange {
  readonly min?: number;
  readonly max?: number;
  readonly step?: number;
}

export interface TextField extends FieldBase<string> {
  readonly kind: 'text';
}
export interface BooleanField extends FieldBase<boolean> {
  readonly kind: 'boolean';
}
/** A number; with `min` and `max`, one on a slider. */
export interface NumberField extends FieldBase<number>, FieldRange {
  readonly kind: 'number';
  /** The slider's spread: `log` over orders of magnitude. */
  readonly scale?: 'log';
}
/** One of `options`. */
export interface SelectField extends FieldBase<unknown> {
  readonly kind: 'select';
  readonly options: readonly FieldOption[];
}
/** A list of some of `options`. */
export interface MultiSelectField extends FieldBase<readonly unknown[]> {
  readonly kind: 'multi-select';
  readonly options: readonly FieldOption[];
}
/** A color as a number, 0x000000–0xFFFFFF. */
export interface ColorField extends FieldBase<number> {
  readonly kind: 'color';
}
/** 2, 3 or 16 numbers. */
export interface VectorField extends FieldBase<ArrayLike<number>>, FieldRange {
  readonly kind: 'interval' | 'vec3' | 'mat4';
}
/** An object of its own `fields`. */
export interface GroupField extends Omit<FieldBase<object>, 'defaultValue'> {
  readonly kind: 'group';
  readonly fields: Fields;
  /** Default: its fields' defaults. */
  readonly defaultValue?: object;
}
/** A list of objects, each of these `fields`. */
export interface ObjectListField extends FieldBase<readonly object[]> {
  readonly kind: 'object-list';
  readonly fields: Fields;
}
/** `{ name, params }`: one of `options` by name, and what that one takes. */
export interface MappedField extends FieldBase<{ readonly name: string; readonly params: unknown }> {
  readonly kind: 'mapped';
  readonly options: readonly FieldOption[];
  map(name: string): Field;
}
/** A value of one of several fields, as it is. */
export interface ConditionedField extends FieldBase<unknown> {
  readonly kind: 'conditioned';
  readonly options: readonly FieldOption[];
  readonly cases: Readonly<Record<string, Field>>;
  /** Which case a value is of. */
  caseOf(value: unknown): string;
}
/** A free value: anything the command knows. With a format in its hint it reads in the sentence as its text (§2.2). */
export interface ValueField extends FieldBase<unknown> {
  readonly kind: 'value';
}
/** A value of the app's own type, which says itself how it is checked and given. In a form, not in the sentence. */
export interface CustomField extends FieldBase<any> {
  readonly kind: 'custom';
  /** Its type's name, the catalogue's `kind`. */
  readonly type: string;
  /** What is wrong with a value; none: any is taken. `at`: how to name the field. */
  check?(value: unknown, at: string): ArgsProblem | undefined;
  /** How to give it, as data (the catalogue's): a note, options, what is inside. */
  describe?(): Partial<CatalogueArgument>;
  /** The catalogue tells it as this field: what it takes is the same. */
  readonly like?: Field;
}

export type Field =
  | TextField
  | BooleanField
  | NumberField
  | SelectField
  | MultiSelectField
  | ColorField
  | VectorField
  | GroupField
  | ObjectListField
  | MappedField
  | ConditionedField
  | ValueField
  | CustomField;

/** What a command takes, by name, in order. */
export type Fields = Readonly<Record<string, Field>>;

/** A definition of the app's own, which its `ParamReader` reads as a field: any object without a `kind`. */
export type ForeignParam = object & { readonly kind?: undefined };
/** What a command's `params` gives: fields, or what the app's reader reads, side by side. */
export type CommandParams = Readonly<Record<string, Field | ForeignParam>>;
/** Reads a definition of the app's own as a field (`CommandManagerOptions.readParam`); `paramField` reads core's. */
export type ParamReader = (param: any) => Field;

/** What is wrong with a value. */
export interface ArgsProblem {
  /** The field it is about (`group.inner` inside a group). */
  field: string;
  message: string;
  /** What is allowed there: the keys, the options, or a range. */
  allowed: readonly string[];
}

export function isField(param: object): param is Field {
  return typeof (param as { kind?: unknown }).kind === 'string';
}

/** The error of a definition that nothing reads: a value of it cannot be checked, filled or shown. */
export function notAField(name: string): Error {
  return new Error(
    `"${name}" is not a field (commands/fields): say it as one, or give what reads it (a command manager's \`readParam\`).`,
  );
}

/** The commands whose unread params were said: every way in meets them again, some at each key typed. */
const said = new WeakSet<object>();

/**
 * A command's params as fields: those that are, and what `read` makes of the others. Where nothing reads one it throws,
 * and says so in the console once a command (`of`), since a menu's row, a preview or a header lives on without it.
 */
export function fieldsOf(params: CommandParams, read?: ParamReader, of?: { readonly id: string }): Fields {
  const entries = Object.entries(params);
  if (entries.every(([, p]) => isField(p))) return params as Fields;
  const out: Record<string, Field> = {};
  for (const [name, p] of entries) {
    if (!isField(p) && !read) {
      const error = notAField(name);
      if (of) {
        error.message = `Command "${of.id}": ${error.message}`;
        if (!said.has(of)) console.error(error.message);
        said.add(of);
      }
      throw error;
    }
    out[name] = isField(p) ? p : read!(p);
  }
  return out;
}

/** The names whose field shows with `values`: the same list while none is hidden. */
export function shownFields(fields: Fields, names: readonly string[], values: object): readonly string[] {
  return names.some((n) => fields[n]?.hideIf?.(values)) ? names.filter((n) => !fields[n]?.hideIf?.(values)) : names;
}

/** What a field stands for when nobody sets it. */
export function defaultOf(field: Field): unknown {
  return field.kind === 'group' && field.defaultValue === undefined ? defaultsOf(field.fields) : field.defaultValue;
}

/** The fields' defaults; an optional one is absent. */
export function defaultsOf(fields: Fields): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  for (const [name, f] of Object.entries(fields)) {
    if (!isField(f)) throw notAField(name);
    if (!f.optional) out[name] = defaultOf(f);
  }
  return out;
}

/** Whether two values of a field are one. */
export function isSameValue(field: Field, a: unknown, b: unknown): boolean {
  if (a === b) return true;
  if (a === undefined || b === undefined) return false;
  return field.same ? (field.same as (a: unknown, b: unknown) => boolean)(a, b) : deepEqual(a, b);
}

/** The problem of a value that is none of the `allowed`. */
export function notOneOf(field: string, value: unknown, allowed: readonly string[]): ArgsProblem {
  return { field, message: `"${field}" cannot be ${JSON.stringify(value)}. Allowed: ${allowed.join(', ')}.`, allowed };
}

/** An integer 0x000000–0xFFFFFF. */
export function isColorValue(v: unknown): v is number {
  return Number.isInteger(v) && (v as number) >= 0 && (v as number) <= 0xffffff;
}
