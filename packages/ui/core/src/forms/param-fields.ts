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
  type CommandParams,
  type CustomField,
  defaultOf,
  type Field,
  type FieldOption,
  type Fields,
  isColorValue,
  isField,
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

/** A command's params as a form draws them: a field as the param of its kind, a param as it is. */
export function formParams(params: CommandParams): PD.Params {
  const out: PD.Params = {};
  for (const [name, p] of Object.entries(params)) out[name] = isField(p) ? fieldParam(p) : (p as PD.Any);
  return out;
}

/** A field as the param a form draws. A `custom` one is drawn as what it is `like`; without that, no control knows it. */
function fieldParam(f: Field): PD.Any {
  const info: PD.Info = {
    ...(f.label ? { label: f.label } : {}),
    ...(f.description ? { description: f.description } : {}),
    ...(f.hidden ? { isHidden: true } : {}),
  };
  const param = shapedParam(f, info);
  return f.optional ? (PD.Optional(param as PD.Base<unknown>) as PD.Any) : param;
}

function shapedParam(f: Field, info: PD.Info): PD.Any {
  switch (f.kind) {
    case 'text':
      return PD.Text(f.defaultValue, info);
    case 'boolean':
      return PD.Boolean(f.defaultValue, info);
    case 'number':
      return PD.Numeric(f.defaultValue, rangeOf(f), { ...info, ...(f.scale ? { scale: f.scale } : {}) });
    case 'color':
      return PD.Color(f.defaultValue as PD.Color['defaultValue'], info);
    case 'interval':
      return PD.Interval(Array.from(f.defaultValue) as [number, number], rangeOf(f), info);
    case 'vec3':
      return PD.Vec3(Array.from(f.defaultValue) as unknown as PD.Vec3['defaultValue'], rangeOf(f), info);
    case 'mat4':
      return PD.Mat4(Array.from(f.defaultValue) as unknown as PD.Mat4['defaultValue'], info);
    case 'select':
      return PD.Select(f.defaultValue, tuplesOf(f.options), info);
    case 'multi-select':
      return PD.MultiSelect(
        f.defaultValue as string[],
        f.options.map((o) => [o.value as string, o.label] as const),
        info,
      );
    case 'group':
      return PD.Group(formParams(f.fields), { ...info, customDefault: defaultOf(f) }) as PD.Any;
    case 'object-list':
      return PD.ObjectList<object>(formParams(f.fields) as PD.For<object>, itemLabel, {
        ...info,
        defaultValue: [...f.defaultValue],
      }) as PD.Any;
    case 'mapped':
      return {
        ...PD.Mapped(
          f.defaultValue.name,
          f.options.map((o): [string, string] => [String(o.value), o.label]),
          (name) => fieldParam(f.map(name)),
          info,
        ),
        defaultValue: f.defaultValue,
      } as PD.Any;
    case 'conditioned':
      return PD.Conditioned(
        f.defaultValue,
        formParams(f.cases) as Record<string, PD.Base<unknown>>,
        (v) => f.caseOf(v),
        (v, name) => (f.caseOf(v) === name ? v : defaultOf(f.cases[name])),
        info,
      ) as PD.Any;
    case 'custom':
      return f.like ? shapedParam(f.like, info) : PD.Value(f.defaultValue, info);
    case 'value':
      return PD.Value(f.defaultValue, info);
  }
}

function tuplesOf(options: readonly FieldOption[]): PD.SelectOption<unknown>[] {
  return options.map((o) => [o.value, o.label, o.group, o.description]);
}

/** An item of a list by what it says in words. */
function itemLabel(item: object): string {
  const words = Object.values(item).filter((v) => typeof v === 'string' || typeof v === 'number');
  return words.join(', ') || 'Item';
}

function rangeOf(p: PD.Range) {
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
