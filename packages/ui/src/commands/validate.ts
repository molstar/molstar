/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A host's args checked against a command's params (commands §4.6, EC-246), every kind: an unknown key or a value out
// of range is `invalid`, naming what is allowed. DOM-free.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandRefusal } from './types.js';

export interface ArgsProblem {
  /** The param it is about (`group.inner` inside a group). */
  field: string;
  message: string;
  /** What is allowed there: the keys, the options, or a range. */
  allowed: readonly string[];
}

/** The first problem with `args` under `params`, if any; a value left out is fine (its default fills it). */
export function checkArgs(params: PD.Params, args: object, path = ''): ArgsProblem | undefined {
  const keys = Object.keys(params);
  for (const [key, value] of Object.entries(args)) {
    const field = path + key;
    const p = params[key];
    if (!p) return { field, message: `Unknown argument "${field}". Allowed: ${keys.join(', ')}.`, allowed: keys };
    if (value === undefined) continue;
    const problem = checkValue(p, value, field);
    if (problem) return problem;
  }
  return undefined;
}

function checkValue(p: PD.Any, value: unknown, field: string): ArgsProblem | undefined {
  switch (p.type) {
    case 'select': {
      const allowed = p.options.map(([o]) => String(o));
      return p.options.some(([o]) => o === value) ? undefined : notOne(field, value, allowed);
    }
    case 'multi-select': {
      const allowed = p.options.map(([o]) => o);
      if (!Array.isArray(value)) return notOne(field, value, allowed);
      const bad = value.find((v) => !allowed.includes(v));
      return bad === undefined ? undefined : notOne(field, bad, allowed);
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
      return typeof value === 'boolean' ? undefined : notOne(field, value, ['true', 'false']);
    case 'text':
      return typeof value === 'string' ? undefined : { field, message: `"${field}" takes text.`, allowed: ['text'] };
    case 'group':
      return isPlain(value)
        ? checkArgs(p.params, value, `${field}.`)
        : { field, message: `"${field}" takes an object.`, allowed: Object.keys(p.params) };
    case 'color':
      return isColor(value)
        ? undefined
        : { field, message: `"${field}" takes a color (0x000000–0xFFFFFF).`, allowed: ['0x000000–0xFFFFFF'] };
    case 'vec3':
    case 'interval':
    case 'mat4':
      return checkVector(p, value, field);
    case 'mapped': {
      const allowed = p.select.options.map(([o]) => o);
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
      if (!allowed.includes(name as string)) return notOne(`${field}.name`, name, allowed);
      return value.params === undefined
        ? undefined
        : checkValue(p.map(name as string), value.params, `${field}.params`);
    }
    case 'conditioned': {
      const allowed = Object.keys(p.conditionParams);
      let condition: string | undefined;
      try {
        condition = String(p.conditionForValue(value));
      } catch {
        condition = undefined;
      }
      const inner = condition !== undefined ? (p.conditionParams as Record<string, PD.Any>)[condition] : undefined;
      return inner ? checkValue(inner, value, field) : notOne(field, value, allowed);
    }
    case 'object-list': {
      if (!Array.isArray(value)) return { field, message: `"${field}" takes a list.`, allowed: ['list'] };
      for (let i = 0; i < value.length; i++) {
        const item = value[i];
        const at = `${field}[${i}]`;
        if (!isPlain(item)) return { field: at, message: `"${at}" takes an object.`, allowed: Object.keys(p.element) };
        const problem = checkArgs(p.element, item, `${at}.`);
        if (problem) return problem;
      }
      return undefined;
    }
    case 'color-list': {
      const kinds = ['interpolate', 'set'];
      if (!isPlain(value) || !Array.isArray(value.colors))
        return { field, message: `"${field}" takes { kind, colors }.`, allowed: ['kind', 'colors'] };
      if (!kinds.includes(value.kind as string)) return notOne(`${field}.kind`, value.kind, kinds);
      const bad = value.colors.findIndex(
        (c) => !(isColor(c) || (Array.isArray(c) && c.length === 2 && isColor(c[0]) && isFiniteNumber(c[1]))),
      );
      return bad < 0
        ? undefined
        : {
            field: `${field}.colors[${bad}]`,
            message: `"${field}.colors[${bad}]" takes a color or [color, offset].`,
            allowed: ['color', '[color, offset]'],
          };
    }
    default:
      return undefined;
  }
}

/** A vector, an interval or a matrix: its length of finite numbers, each in the param's range when it has one. */
function checkVector(p: PD.Vec3 | PD.Interval | PD.Mat4, value: unknown, field: string): ArgsProblem | undefined {
  const length = p.type === 'vec3' ? 3 : p.type === 'interval' ? 2 : 16;
  const min = p.type === 'mat4' ? undefined : p.min;
  const max = p.type === 'mat4' ? undefined : p.max;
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

/** A color: an integer 0x000000–0xFFFFFF (core's `Color`). */
function isColor(v: unknown): boolean {
  return Number.isInteger(v) && (v as number) >= 0 && (v as number) <= 0xffffff;
}

/** A promise-like: a `check` answer that is read by awaiting it. */
export function isThenable(v: unknown): v is PromiseLike<unknown> {
  return typeof v === 'object' && v !== null && typeof (v as { then?: unknown }).then === 'function';
}

/**
 * A `when` or `check` answer as a refusal (commands §4.6): a string is its message; `{ message, code, data?, field? }` also
 * carries `detail` (and the `field`). `true`, `undefined` and an empty string are no refusal.
 */
export function refusalOf(
  answer: true | string | undefined | CommandRefusal | PromiseLike<string | undefined | CommandRefusal>,
): { message: string; field?: string; detail?: { code: string; data?: unknown } } | undefined {
  if (answer === true || !answer) return undefined;
  // a `check` that awaits (a lazy part's definitions) is read by a host's run only, which awaits it
  if (isThenable(answer)) return undefined;
  if (typeof answer === 'string') return { message: answer };
  const { message, code, data, field } = answer;
  return {
    message,
    ...(field !== undefined ? { field } : {}),
    detail: { code, ...(data !== undefined ? { data } : {}) },
  };
}

/**
 * `given` over `base` (the defaults, the shared values) by the params: a value left `undefined` keeps the default, and a
 * group's object is merged into its default the same way, so a default is never lost (commands §4.6). A mapped value
 * takes its name (else the base's) and its params merged over that name's defaults (the base's when it is the same name).
 */
export function mergeArgs(params: PD.Params, base: Record<string, unknown>, given: object): Record<string, unknown> {
  const out: Record<string, unknown> = { ...base };
  for (const [key, value] of Object.entries(given)) {
    if (value === undefined) continue;
    const p = params[key];
    const inner = out[key];
    if (p?.type === 'mapped' && isPlain(value)) out[key] = mergeMapped(p, inner, value);
    else out[key] = p?.type === 'group' && isPlain(value) && isPlain(inner) ? mergeArgs(p.params, inner, value) : value;
  }
  return out;
}

function mergeMapped(
  p: PD.Mapped<any>,
  inner: unknown,
  value: Record<string, unknown>,
): { name: string; params: unknown } {
  const base = isPlain(inner) ? inner : undefined;
  const name = (value.name ?? base?.name ?? p.defaultValue.name) as string;
  const sub = p.map(name);
  const defaults = base && base.name === name ? base.params : sub.defaultValue;
  const given = value.params;
  const params =
    given === undefined
      ? defaults
      : sub.type === 'group' && isPlain(given) && isPlain(defaults)
        ? mergeArgs(sub.params, defaults, given)
        : given;
  return { name, params };
}

function isPlain(v: unknown): v is Record<string, unknown> {
  return !!v && typeof v === 'object' && !Array.isArray(v);
}

function notOne(field: string, value: unknown, allowed: readonly string[]): ArgsProblem {
  return {
    field,
    message: `"${field}" cannot be ${JSON.stringify(value)}. Allowed: ${allowed.join(', ')}.`,
    allowed,
  };
}
