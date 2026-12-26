/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A theme's params as a page writes them, read by the theme's own definitions (`_spec` §6): colors by name, a choice by
// its name alone, a color where a choice has one. What is none of it throws, with what the param takes.

import { nearest } from '@molstar/core/util/nearest';
import { decodeColor } from '@molstar/core/util/color/utils';
import { type ColorListName, ColorListNames, getColorListFromName } from '@molstar/core/util/color/lists';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ColorNames } from '@molstar/mvs-builder/color-names';
import { hexOfCssColor } from '@molstar/mvs-builder/css-color';

/** A color a document takes: a CSS name, `#rgb`, `#rrggbb`; `rgb()` and `hsl()` as hex. */
export function readColor(text: string): string | undefined {
  const c = text.trim().toLowerCase();
  if (/^#(?:[0-9a-f]{3}){1,2}$/.test(c) || Object.hasOwn(ColorNames, c)) return c;
  return hexOfCssColor(c);
}

const isObject = (v: unknown): v is Record<string, unknown> => typeof v === 'object' && v !== null && !Array.isArray(v);
/** `v` in a message, short. */
export function shown(v: unknown): string {
  if (typeof v === 'string') return `'${v.slice(0, 40)}'`;
  if (typeof v !== 'object' || v === null) return String(v).slice(0, 40);
  try {
    return JSON.stringify(v).replaceAll('"', "'").slice(0, 60);
  } catch {
    return 'an object';
  }
}

const isFinite = (v: unknown): v is number => typeof v === 'number' && Number.isFinite(v);
const some = (names: readonly string[]) => `${names.slice(0, 12).join(', ')}${names.length > 12 ? ', …' : ''}`;

class Problem extends Error {}
const wrong = (at: string, v: unknown, takes: string): never => {
  throw new Problem(`${at}: ${shown(v)} is none: ${takes}`);
};

const AColor = "a color, 'teal' or '#008080'";
function colorIn(v: unknown): number | undefined {
  if (typeof v === 'string') {
    const c = readColor(v);
    return c === undefined ? undefined : decodeColor(c);
  }
  return Number.isInteger(v) && (v as number) >= 0 && (v as number) <= 0xffffff ? (v as number) : undefined;
}

/** `given` by the definitions of `has`, only what is given; or why it is none. */
export function readParams(has: PD.Params, given: object, of: string): Record<string, unknown> | string {
  try {
    return group(has, given, '', of);
  } catch (e) {
    if (e instanceof Problem) return e.message;
    throw e;
  }
}

function group(has: PD.Params, given: object, at: string, of: string): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  for (const [k, v] of Object.entries(given)) {
    if (!Object.hasOwn(has, k)) {
      const names = Object.keys(has);
      const near = nearest(k, names);
      const there = names.length ? `it has ${names.join(', ')}` : 'it has none';
      throw new Problem(`${of} has no '${at}${k}'${near ? `; did you mean '${near}'?` : `; ${there}`}`);
    }
    if (v !== undefined) out[k] = value(has[k], v, `${at}${k}`, of);
  }
  return out;
}

function value(p: PD.Any, v: unknown, at: string, of: string): unknown {
  switch (p.type) {
    case 'color':
      return colorIn(v) ?? wrong(at, v, AColor);
    case 'boolean':
      return typeof v === 'boolean' ? v : wrong(at, v, 'true or false');
    case 'text':
      return typeof v === 'string' ? v : wrong(at, v, 'a text');
    case 'number': {
      const { min = Number.NEGATIVE_INFINITY, max = Number.POSITIVE_INFINITY } = p;
      const range = Number.isFinite(min) && Number.isFinite(max) ? ` from ${min} to ${max}` : '';
      return isFinite(v) && v >= min && v <= max ? v : wrong(at, v, `a number${range}`);
    }
    case 'interval':
      return numbers(v, 2) ? v : wrong(at, v, 'two numbers, [0, 100]');
    case 'vec3':
      return numbers(v, 3) ? v : wrong(at, v, 'three numbers');
    case 'select': {
      if (p.options.some(([o]) => o === v)) return v;
      const names = p.options.map(([o]) => String(o));
      return wrong(at, v, `one of ${some(names)}`);
    }
    case 'color-list':
      return colorList(p, v, at);
    case 'group':
      return isObject(v) ? group(p.params, v, `${at}.`, of) : wrong(at, v, `{ ${some(Object.keys(p.params))} }`);
    case 'mapped':
      return mapped(p, v, at, of);
    case 'object-list':
      return Array.isArray(v)
        ? v.map((x, i) =>
            isObject(x)
              ? group(p.element, x, `${at}[${i}].`, of)
              : wrong(`${at}[${i}]`, x, `{ ${some(Object.keys(p.element))} }`),
          )
        : wrong(at, v, 'a list');
    default:
      // (what has no more definition than its value is tried with the theme itself)
      return v;
  }
}

const numbers = (v: unknown, n: number) => Array.isArray(v) && v.length === n && v.every(isFinite);

/** `{ name, params }`; a name alone, and a color where one of the choices is one. */
function mapped(p: PD.Mapped<any>, v: unknown, at: string, of: string): unknown {
  const names = p.select.options.map(([o]) => String(o));
  const isAColor = names.includes('uniform');
  const takes = `one of ${some(names)}${isAColor ? `, or ${AColor}` : ''}`;
  if (typeof v === 'string' || typeof v === 'number') {
    if (names.includes(v as string)) return { name: v, params: p.map(v as string).defaultValue };
    const color = isAColor ? colorIn(v) : undefined;
    return color === undefined
      ? wrong(at, v, takes)
      : { name: 'uniform', params: { ...p.map('uniform').defaultValue, value: color } };
  }
  if (!isObject(v) || !names.includes(v.name as string)) return wrong(at, v, takes);
  const inner = p.map(v.name as string);
  if (v.params === undefined) return { name: v.name, params: inner.defaultValue };
  const params = value(inner, v.params, `${at}.params`, of);
  return { name: v.name, params: isObject(params) ? { ...inner.defaultValue, ...params } : params };
}

/** A list's name, the colors alone, or `{ kind, colors }`. */
function colorList(p: PD.ColorList, v: unknown, at: string): unknown {
  const takes = `a list of colors, ['white', 'teal'], or a name, 'viridis'`;
  if (typeof v === 'string') {
    if (!ColorListNames.includes(v as ColorListName)) return wrong(at, v, takes);
    const { list, type } = getColorListFromName(v as ColorListName);
    return { kind: type === 'qualitative' ? 'set' : 'interpolate', colors: list };
  }
  const colors = Array.isArray(v) ? v : isObject(v) && Array.isArray(v.colors) ? v.colors : undefined;
  if (!colors?.length) return wrong(at, v, takes);
  const kind = isObject(v) && v.kind !== undefined ? v.kind : p.presetKind === 'set' ? 'set' : 'interpolate';
  if (kind !== 'set' && kind !== 'interpolate') return wrong(`${at}.kind`, kind, "'interpolate' or 'set'");
  const read = colors.map((c, i) => {
    // (a color, or a color at its place from 0 to 1)
    const isPlaced = Array.isArray(c) && c.length === 2 && isFinite(c[1]);
    const color = colorIn(isPlaced ? c[0] : c) ?? wrong(`${at}[${i}]`, c, AColor);
    return isPlaced ? [color, c[1]] : color;
  });
  return { kind, colors: read };
}
