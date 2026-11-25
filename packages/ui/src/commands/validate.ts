/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A host's args checked against a command's params (commands §4.6, EC-246): an unknown key or a value out of range is
// `invalid`, naming what is allowed. DOM-free.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';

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
      return value && typeof value === 'object' ? checkArgs(p.params, value, `${field}.`) : undefined;
    default:
      return undefined;
  }
}

/**
 * A `when` or `check` answer as a refusal (commands §4.6): a string is its message; `{ message, code, data? }` also
 * carries `detail`. `true`, `undefined` and an empty string are no refusal.
 */
export function refusalOf(
  answer: true | string | undefined | { message: string; code: string; data?: unknown },
): { message: string; detail?: { code: string; data?: unknown } } | undefined {
  if (answer === true || !answer) return undefined;
  if (typeof answer === 'string') return { message: answer };
  const { message, code, data } = answer;
  return { message, detail: { code, ...(data !== undefined ? { data } : {}) } };
}

/**
 * `given` over `base` (the defaults, the shared values) by the params: a value left `undefined` keeps the default, and a
 * group's object is merged into its default the same way, so a default is never lost (commands §4.6).
 */
export function mergeArgs(params: PD.Params, base: Record<string, unknown>, given: object): Record<string, unknown> {
  const out: Record<string, unknown> = { ...base };
  for (const [key, value] of Object.entries(given)) {
    if (value === undefined) continue;
    const p = params[key];
    const inner = out[key];
    out[key] = p?.type === 'group' && isPlain(value) && isPlain(inner) ? mergeArgs(p.params, inner, value) : value;
  }
  return out;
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
