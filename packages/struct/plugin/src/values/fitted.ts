/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A value a file says, as its param takes it (plugin › Canvas › Look and device, The session; plugin › Session ›
// Opening): the file may be a stranger's, so only the items there are, each of its param's kind and in its range.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';

export type Items = Record<string, unknown>;
export const isRecord = (v: unknown): v is Items => !!v && typeof v === 'object' && !Array.isArray(v);
export const isNumber = (v: unknown): v is number => typeof v === 'number' && Number.isFinite(v);

/** The items of `value` that `params` has, each as it fits. */
export function fittedItems(params: PD.Params, value: Items, most: number): Items {
  const out: Items = {};
  for (const [k, p] of Object.entries(params)) {
    const v = Object.hasOwn(value, k) ? fitted(p, value[k], most) : undefined;
    if (v !== undefined) out[k] = v;
  }
  return out;
}

/**
 * `value` as `param` takes it, a number at its nearest in range, at most `most` items of a list; undefined where it is of
 * another kind.
 */
export function fitted(param: PD.Any, value: unknown, most: number): unknown {
  switch (param.type) {
    case 'number': {
      if (!isNumber(value)) return undefined;
      // (a default may lie outside its own range: the clipping's 100 of 99)
      if (value === param.defaultValue) return value;
      const { min = -Infinity, max = Infinity } = param;
      return Math.min(Math.max(value, min), max);
    }
    case 'boolean':
      return typeof value === 'boolean' ? value : undefined;
    case 'text':
      return typeof value === 'string' ? value : undefined;
    case 'color': {
      if (typeof value === 'string') return /^#[0-9a-f]{6}$/i.test(value) ? Color.fromHexStyle(value) : undefined;
      return Number.isInteger(value) && (value as number) >= 0 && (value as number) <= 0xffffff ? value : undefined;
    }
    case 'select':
      return param.options.some(([v]) => v === value) ? value : undefined;
    case 'vec3':
    case 'interval': {
      const { min = -Infinity, max = Infinity } = param;
      const isOne = Array.isArray(value) && value.length === (param.type === 'vec3' ? 3 : 2) && value.every(isNumber);
      return isOne ? value.map((v) => Math.min(Math.max(v, min), max)) : undefined;
    }
    case 'mat4':
      return Array.isArray(value) && value.length === 16 && value.every(isNumber) ? value : undefined;
    case 'file':
      return value === null || (isRecord(value) && value.kind === 'file') ? value : undefined;
    case 'group':
      return isRecord(value) ? fittedItems(param.params, value, most) : undefined;
    case 'mapped': {
      if (!isRecord(value) || !param.select.options.some(([v]) => v === value.name)) return undefined;
      const choice = param.map(value.name as string);
      return { name: value.name, params: fitted(choice, value.params, most) ?? choice.defaultValue };
    }
    case 'object-list':
      if (!Array.isArray(value)) return undefined;
      return value
        .slice(0, most)
        .filter(isRecord)
        .map((v) => ({ ...PD.getDefaultValues(param.element), ...fittedItems(param.element, v, most) }));
    default:
      return undefined;
  }
}
