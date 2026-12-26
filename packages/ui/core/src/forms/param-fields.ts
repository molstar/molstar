/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Core's `ParamDefinition` read as the fields a command takes (params §7, commands §2.7): `readParam: paramField` in a
// command manager, and its commands say what they take in either. What a kind of param is, how it is checked and how a
// program gives it, is said here and nowhere in `commands/`. DOM-free.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  type ArgsProblem,
  type CustomField,
  type Field,
  type FieldOption,
  type Fields,
  isColorValue,
  notOneOf,
} from '../commands/fields.js';

/** A param as a field. What is inside it is read when asked for: a mapped param builds a case's params on demand. */
export function paramField(p: PD.Any): Field {
  const base = {
    defaultValue: p.defaultValue,
    ...(p.label ? { label: p.label } : {}),
    ...(p.description ? { description: p.description } : {}),
    ...(p.isOptional ? { optional: true as const } : {}),
    ...(p.isHidden ? { hidden: true as const } : {}),
    ...(p.isRequired ? { required: true as const } : {}),
    ...(p.hideIf ? { hideIf: p.hideIf } : {}),
    same: (a: unknown, b: unknown) => PD.isParamEqual(p, a, b),
  };
  switch (p.type) {
    case 'text':
    case 'boolean':
    case 'color':
    case 'value':
      return { ...base, kind: p.type };
    case 'number':
      return { ...base, ...rangeOf(p), ...(p.scale === 'log' ? { scale: 'log' as const } : {}), kind: 'number' };
    case 'interval':
    case 'vec3':
      return { ...base, ...rangeOf(p), kind: p.type };
    case 'mat4':
      return { ...base, kind: 'mat4' };
    case 'select':
    case 'multi-select':
      return { ...base, kind: p.type, options: optionsOf(p.options) };
    case 'group':
      return {
        ...base,
        kind: 'group',
        get fields() {
          return paramFields(p.params);
        },
      };
    case 'object-list':
      return {
        ...base,
        kind: 'object-list',
        get fields() {
          return paramFields(p.element);
        },
      };
    case 'mapped':
      return { ...base, kind: 'mapped', options: optionsOf(p.select.options), map: (name) => paramField(p.map(name)) };
    case 'conditioned':
      return {
        ...base,
        kind: 'conditioned',
        options: optionsOf(p.select.options),
        get cases() {
          return paramFields(p.conditionParams as PD.Params);
        },
        caseOf: (v) => String(p.conditionForValue(v)),
      };
    default:
      return { ...base, kind: 'custom', type: p.type, ...customOf(p) };
  }
}

/** Params as fields, by the same names (`checkArgs` and `mergeArgs` of `commands/validate` take these). */
export function paramFields(params: PD.Params): Fields {
  const out: Record<string, Field> = {};
  for (const [name, p] of Object.entries(params)) out[name] = paramField(p);
  return out;
}

/** The range a param or a field says. */
export function rangeOf(p: PD.Range) {
  return {
    ...(p.min !== undefined ? { min: p.min } : {}),
    ...(p.max !== undefined ? { max: p.max } : {}),
    ...(p.step !== undefined ? { step: p.step } : {}),
  };
}

function optionsOf(options: readonly (readonly unknown[])[]): FieldOption[] {
  return options.map(([value, label, group, description]) => ({
    value,
    label: String(label),
    ...(group ? { group: String(group) } : {}),
    ...(description ? { description: String(description) } : {}),
  }));
}

/** The types no field has: how each is checked and given. */
function customOf(p: PD.Any): Pick<CustomField, 'check' | 'describe' | 'like'> {
  switch (p.type) {
    case 'color-list':
      return { check: checkColorList, describe: () => colorListShape(p) };
    case 'converted':
      // a form edits the converted value; a run takes the other, which only the default shows, unless they are one
      return isSame(p)
        ? { like: paramField(p.converted) }
        : { describe: () => ({ note: 'Shaped as its default value; a form edits it in another form.' }) };
    case 'value-ref':
    case 'data-ref':
      return {
        describe: () => ({
          note: 'A reference to a node: an object with its id as `ref`.',
          arguments: [{ name: 'ref', label: 'Ref', kind: 'text', required: true }],
        }),
      };
    case 'script':
      return {
        describe: () => ({
          note: 'An expression: its language and its text.',
          arguments: [
            {
              name: 'language',
              label: 'Language',
              kind: 'select',
              value: p.defaultValue.language,
              options: ['mol-script', 'pymol', 'vmd', 'jmol'].map((value) => ({ value, label: value })),
            },
            { name: 'expression', label: 'Expression', kind: 'text', value: p.defaultValue.expression },
          ],
        }),
      };
    case 'file':
      return { describe: () => ({ note: 'A file: given by code that has it, not as data.' }) };
    case 'file-list':
      return { describe: () => ({ note: 'A list of files: given by code that has them, not as data.' }) };
    default:
      return {};
  }
}

function colorListShape(p: PD.ColorList): ReturnType<NonNullable<CustomField['describe']>> {
  return {
    note: 'An object: how its colors are read, and the colors.',
    arguments: [
      {
        name: 'kind',
        label: 'Kind',
        kind: 'select',
        value: p.defaultValue.kind,
        options: [
          { value: 'interpolate', label: 'Interpolate', description: 'A scale: what is between two is mixed.' },
          { value: 'set', label: 'Set', description: 'Each color as it is.' },
        ],
      },
      {
        name: 'colors',
        label: 'Colors',
        kind: 'colors',
        value: p.defaultValue.colors,
        note: 'A list of colors (numbers, 0x000000–0xFFFFFF), each alone or as [color, offset], the offset from 0 to 1.',
      },
    ],
  };
}

function checkColorList(value: unknown, field: string): ArgsProblem | undefined {
  const kinds = ['interpolate', 'set'];
  const { kind, colors } = (value ?? {}) as { kind?: unknown; colors?: unknown };
  if (!Array.isArray(colors))
    return { field, message: `"${field}" takes { kind, colors }.`, allowed: ['kind', 'colors'] };
  if (!kinds.includes(kind as string)) return notOneOf(`${field}.kind`, kind, kinds);
  const bad = colors.findIndex(
    (c) => !(isColorValue(c) || (Array.isArray(c) && c.length === 2 && isColorValue(c[0]) && Number.isFinite(c[1]))),
  );
  if (bad < 0) return undefined;
  const at = `${field}.colors[${bad}]`;
  return { field: at, message: `"${at}" takes a color or [color, offset].`, allowed: ['color', '[color, offset]'] };
}

/** Whether what a run takes and what a form edits are the same: its default goes through as it is. */
function isSame(p: PD.Converted<any, any>): boolean {
  try {
    // (an empty one says nothing: 0 is 0 in any unit)
    const text = JSON.stringify(p.defaultValue);
    return (
      !['0', '""', 'false', '[]', '{}', undefined].includes(text) &&
      JSON.stringify(p.fromValue(p.defaultValue)) === text
    );
  } catch {
    return false;
  }
}
