/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A host's args checked against a command's fields (commands §4.6, EC-246), every kind: an unknown key or a value out
// of range is `invalid`, naming what is allowed. DOM-free.

import {
  type ArgsProblem,
  defaultOf,
  type Field,
  type Fields,
  isColorValue,
  isField,
  type MappedField,
  notAField,
  notOneOf,
  type VectorField,
} from './fields.js';
import type { CommandRefusal } from './types.js';

export type { ArgsProblem } from './fields.js';

/** The first problem with `args` under `fields`, if any; a value left out is fine (its default fills it). */
export function checkArgs(fields: Fields, args: object, path = ''): ArgsProblem | undefined {
  const keys = Object.keys(fields);
  for (const [key, value] of Object.entries(args)) {
    const field = path + key;
    const p = fields[key];
    if (!p) return { field, message: `Unknown argument "${field}". Allowed: ${keys.join(', ')}.`, allowed: keys };
    if (value === undefined) continue;
    const problem = checkValue(p, value, field);
    if (problem) return problem;
  }
  return undefined;
}

function checkValue(p: Field, value: unknown, field: string): ArgsProblem | undefined {
  switch (p.kind) {
    case 'select': {
      const allowed = p.options.map((o) => String(o.value));
      return p.options.some((o) => o.value === value) ? undefined : notOneOf(field, value, allowed);
    }
    case 'multi-select': {
      const allowed = p.options.map((o) => String(o.value));
      if (!Array.isArray(value)) return notOneOf(field, value, allowed);
      const bad = value.find((v) => !p.options.some((o) => o.value === v));
      return bad === undefined ? undefined : notOneOf(field, bad, allowed);
    }
    case 'number': {
      const range = `${p.min ?? '-∞'}–${p.max ?? '∞'}`;
      const out =
        typeof value !== 'number' ||
        Number.isNaN(value) ||
        (p.min !== undefined && value < p.min) ||
        (p.max !== undefined && value > p.max);
      return out ? { field, message: `"${field}" takes a number in ${range}.`, allowed: [range] } : undefined;
    }
    case 'boolean':
      return typeof value === 'boolean' ? undefined : notOneOf(field, value, ['true', 'false']);
    case 'text':
      return typeof value === 'string' ? undefined : { field, message: `"${field}" takes text.`, allowed: ['text'] };
    case 'group':
      return isPlain(value)
        ? checkArgs(p.fields, value, `${field}.`)
        : { field, message: `"${field}" takes an object.`, allowed: Object.keys(p.fields) };
    case 'color':
      return isColorValue(value)
        ? undefined
        : { field, message: `"${field}" takes a color (0x000000–0xFFFFFF).`, allowed: ['0x000000–0xFFFFFF'] };
    case 'vec3':
    case 'interval':
    case 'mat4':
      return checkVector(p, value, field);
    case 'mapped': {
      const allowed = p.options.map((o) => String(o.value));
      if (!isPlain(value)) return { field, message: `"${field}" takes { name, params }.`, allowed: ['name', 'params'] };
      const extra = Object.keys(value).find((k) => k !== 'name' && k !== 'params');
      if (extra)
        return {
          field: `${field}.${extra}`,
          message: `Unknown argument "${field}.${extra}". Allowed: name, params.`,
          allowed: ['name', 'params'],
        };
      // A name left out is the default's (`mergeArgs` fills it, and the params by the param it maps to).
      const name = value.name ?? p.defaultValue.name;
      if (!allowed.includes(name as string)) return notOneOf(`${field}.name`, name, allowed);
      return value.params === undefined
        ? undefined
        : checkValue(p.map(name as string), value.params, `${field}.params`);
    }
    case 'conditioned': {
      const allowed = Object.keys(p.cases);
      let condition: string | undefined;
      try {
        condition = String(p.caseOf(value));
      } catch {
        condition = undefined;
      }
      const inner = condition !== undefined ? p.cases[condition] : undefined;
      return inner ? checkValue(inner, value, field) : notOneOf(field, value, allowed);
    }
    case 'object-list': {
      if (!Array.isArray(value)) return { field, message: `"${field}" takes a list.`, allowed: ['list'] };
      for (let i = 0; i < value.length; i++) {
        const item = value[i];
        const at = `${field}[${i}]`;
        if (!isPlain(item)) return { field: at, message: `"${at}" takes an object.`, allowed: Object.keys(p.fields) };
        const problem = checkArgs(p.fields, item, `${at}.`);
        if (problem) return problem;
      }
      return undefined;
    }
    case 'custom':
      return p.check?.(value, field);
    case 'value':
      return undefined;
    default:
      throw notAField(field);
  }
}

/** A vector, an interval or a matrix: its length of finite numbers, each in the param's range when it has one. */
function checkVector(p: VectorField, value: unknown, field: string): ArgsProblem | undefined {
  const length = p.kind === 'vec3' ? 3 : p.kind === 'interval' ? 2 : 16;
  const min = p.kind === 'mat4' ? undefined : p.min;
  const max = p.kind === 'mat4' ? undefined : p.max;
  const range = min !== undefined || max !== undefined ? ` in ${min ?? '-∞'}–${max ?? '∞'}` : '';
  const ok =
    isNumberArray(value) &&
    value.length === length &&
    value.every((x) => isFiniteNumber(x) && (min === undefined || x >= min) && (max === undefined || x <= max));
  return ok
    ? undefined
    : { field, message: `"${field}" takes ${length} numbers${range}.`, allowed: [`${length} numbers${range}`] };
}

function isFiniteNumber(v: unknown): v is number {
  return typeof v === 'number' && Number.isFinite(v);
}

/** An array or a typed array (a `Vec3` and a `Mat4` are either). */
function isNumberArray(v: unknown): v is ArrayLike<unknown> & { every(f: (x: unknown) => boolean): boolean } {
  return Array.isArray(v) || (ArrayBuffer.isView(v) && !(v instanceof DataView));
}

/**
 * A `when` or `check` answer as a refusal (commands §4.6): a string is its message; `{ message, code, data?, field? }` also
 * carries `detail` (and the `field`). `true`, `undefined` and an empty string are no refusal.
 */
export function refusalOf(
  answer: true | string | undefined | CommandRefusal,
): { message: string; hint?: string; field?: string; detail?: { code: string; data?: unknown } } | undefined {
  if (answer === true || !answer) return undefined;
  if (typeof answer === 'string') return { message: answer };
  const { message, code, data, field, hint } = answer;
  return {
    message,
    ...(hint ? { hint } : {}),
    ...(field !== undefined ? { field } : {}),
    detail: { code, ...(data !== undefined ? { data } : {}) },
  };
}

/**
 * `given` over `base` (the defaults, the shared values) by the fields: a value left `undefined` keeps the default, and a
 * group's object is merged into its default the same way, so a default is never lost (commands §4.6). A mapped value
 * takes its name (else the base's) and its params merged over that name's defaults (the base's when it is the same name).
 */
export function mergeArgs(fields: Fields, base: Record<string, unknown>, given: object): Record<string, unknown> {
  const out: Record<string, unknown> = { ...base };
  for (const [key, value] of Object.entries(given)) {
    if (value === undefined) continue;
    const p = fields[key];
    if (p && !isField(p)) throw notAField(key);
    const inner = out[key];
    if (p?.kind === 'mapped' && isPlain(value)) out[key] = mergeMapped(p, inner, value);
    else out[key] = p?.kind === 'group' && isPlain(value) && isPlain(inner) ? mergeArgs(p.fields, inner, value) : value;
  }
  return out;
}

function mergeMapped(
  p: MappedField,
  inner: unknown,
  value: Record<string, unknown>,
): { name: string; params: unknown } {
  const base = isPlain(inner) ? inner : undefined;
  const name = (value.name ?? base?.name ?? p.defaultValue.name) as string;
  const sub = p.map(name);
  const defaults = base && base.name === name ? base.params : defaultOf(sub);
  const given = value.params;
  const params =
    given === undefined
      ? defaults
      : sub.kind === 'group' && isPlain(given) && isPlain(defaults)
        ? mergeArgs(sub.fields, defaults, given)
        : given;
  return { name, params };
}

function isPlain(v: unknown): v is Record<string, unknown> {
  return !!v && typeof v === 'object' && !Array.isArray(v);
}
