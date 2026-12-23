/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a form draws of a command's params (params §6): a field as core's param of its kind. Apart from the reader
// (`param-fields.ts`), which a host without a form loads. DOM-free.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type CommandParams, defaultOf, type Field, type FieldOption, isField } from '../commands/fields.js';
import { rangeOf } from './param-fields.js';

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
      // (`PD.Select` puts the first option for a default that is none of them)
      return { ...PD.Select(f.defaultValue, tuplesOf(f.options), info), defaultValue: f.defaultValue };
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
