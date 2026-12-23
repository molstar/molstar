/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Everything a program can run, as data (commands §4.9): what a command is, what it takes and whether it can run now.
// Plain JSON, so an assistant, a script or a page elsewhere reads it. DOM-free.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { nameToLabel } from '../text/labels.js';
import type { CommandArgs, CommandDefinition, CommandEffect } from './types.js';

/** One command, as data. */
export interface CatalogueEntry {
  id: string;
  title: string;
  /** What it does, in a sentence, where the title does not say it. */
  description?: string;
  category: string;
  effect: CommandEffect;
  /** Picked in the menu, it asks for its arguments first (commands §2.1). */
  asks: boolean;
  /** What `run` takes; none for a command that takes nothing, or is `unloaded`. */
  arguments: readonly CatalogueArgument[];
  /**
   * The part it comes from is not loaded and its stub does not say what it takes (commands §4.2.1): `manager.load(id)`,
   * then ask the catalogue again. A run by id works before that too: it loads the part first.
   */
  unloaded?: true;
  /** A toggle's state; absent for a command that has none. */
  on?: boolean;
  /** Why it cannot run now; absent when it can. */
  reason?: string;
  /** Whether the menu lists it; one it does not is still run by id. */
  listed: boolean;
}

/** One argument, as data. */
export interface CatalogueArgument {
  name: string;
  label: string;
  description?: string;
  /**
   * What it takes: `text`; `number`; `boolean`; `select` (one of `options`), `multi-select` (a list of them); `color` (a
   * number, 0x000000–0xFFFFFF); `interval`, `vec3`, `mat4` (a list of 2, 3, 16 numbers); `line-graph` (a list of
   * `[x, y]`); `url`; `group` (an object of its `arguments`); `object-list` (a list of such objects); `mapped`
   * (`{ name, params }`, `variants` by name); `conditioned` (a value of one of its `variants`, as it is). Any other says
   * in `note` how to give it.
   */
  kind: string;
  /** A run without it is refused, now. Not known for one that starts empty and is not refused for it: `note` says so. */
  required?: true;
  /** What `kind` does not say: how to give it, or why it cannot be given as data. */
  note?: string;
  /** What a run left without it uses; absent when there is none, or when it is no plain data. */
  value?: unknown;
  /** It may be left out and then stands for nothing (another argument's value is its default). */
  optional?: true;
  /** Not shown in a form. */
  hidden?: true;
  /** The format its text is read by (commands §2.2): a query, a color's name. */
  format?: string;
  /** What it may be, for a choice (a `mapped` one's names). */
  options?: readonly { value: unknown; label: string; description?: string }[];
  min?: number;
  max?: number;
  step?: number;
  /** A group's own arguments, or one item's of a list. */
  arguments?: readonly CatalogueArgument[];
  /**
   * What each name of a `mapped` one takes as its `params`: an object of these arguments, or, for one that is no list,
   * that value itself. Of a `conditioned` one: the value it takes in each case.
   */
  variants?: Readonly<Record<string, readonly CatalogueArgument[] | CatalogueArgument>>;
}

/** Params as data; `values`: what a run starts with, over their defaults. */
export function describeParams(
  params: PD.Params,
  values: CommandArgs = {},
  fields: CommandDefinition<any>['fields'] = {},
  /** Whether a run without it is refused. */
  isRequired?: (name: string) => boolean,
): CatalogueArgument[] {
  return Object.entries(params).map(([name, p]) => {
    const format = fields?.[name]?.format;
    const starts = name in values ? values[name] : p.isOptional ? undefined : p.defaultValue;
    return describeParam(name, p, starts, {
      ...(isRequired?.(name) ? { required: true as const } : {}),
      ...(format ? { format } : {}),
    });
  });
}

function describeParam(
  name: string,
  p: PD.Any,
  starts: unknown,
  more: Pick<CatalogueArgument, 'format' | 'required'> = {},
): CatalogueArgument {
  const blank = !p.isOptional && !p.isHidden && isBlank(starts);
  const value = more.required ? undefined : plain(starts);
  const { note, ...shape } = shapeOf(p, more.format);
  const notes = [note, blank && !more.required ? StartsEmpty : undefined].filter((x) => x);
  return {
    name,
    label: p.label ?? nameToLabel(name),
    ...(p.description ? { description: p.description } : {}),
    kind: p.type,
    ...(value !== undefined ? { value } : {}),
    ...(p.isOptional ? { optional: true as const } : {}),
    ...(p.isHidden ? { hidden: true as const } : {}),
    ...more,
    ...shape,
    ...(notes.length ? { note: notes.join(' ') } : {}),
  };
}

const StartsEmpty = 'Starts empty: what a run without it does, its description or its command’s says.';

/** Nothing to go on: no value, an empty text, a reference to nothing. */
function isBlank(value: unknown): boolean {
  if (value === undefined || value === null || value === '') return true;
  return typeof value === 'object' && 'getValue' in value && !(value as { ref?: unknown }).ref;
}

const RefShape: Partial<CatalogueArgument> = {
  note: 'A reference to a node: an object with its id as `ref`.',
  arguments: [{ name: 'ref', label: 'Ref', kind: 'text', required: true }],
};

/** What its type adds: the choices, the range, what is inside, how to give what its kind does not say. */
function shapeOf(p: PD.Any, format?: string): Partial<CatalogueArgument> {
  switch (p.type) {
    case 'text':
    case 'boolean':
    case 'mat4':
    case 'line-graph':
    case 'url':
      return {};
    case 'color':
      return { min: 0, max: 0xffffff };
    case 'color-list':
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
            value: plain(p.defaultValue.colors),
            note: 'A list of colors (numbers, 0x000000–0xFFFFFF), each alone or as [color, offset], the offset from 0 to 1.',
          },
        ],
      };
    case 'conditioned': {
      const variants: Record<string, CatalogueArgument> = {};
      for (const [name, inner] of Object.entries(p.conditionParams as Record<string, PD.Any>))
        variants[name] = describeParam(name, inner, inner.defaultValue);
      return { options: optionsOf(p.select.options), variants };
    }
    case 'converted': {
      // a form edits the converted value; a run takes the other, which only the default shows, unless they are one
      const inner = p.converted as PD.Any;
      if (isSame(p)) {
        const { name: _n, label: _l, description: _d, value: _v, ...shown } = describeParam('', inner, 0);
        return shown;
      }
      return { note: 'Shaped as its default value; a form edits it in another form.' };
    }
    case 'value-ref':
    case 'data-ref':
      return RefShape;
    case 'script':
      return {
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
      };
    case 'file':
      return { note: 'A file: given by code that has it, not as data.' };
    case 'file-list':
      return { note: 'A list of files: given by code that has them, not as data.' };
    case 'value':
      return {
        note: format
          ? `A text of its format ("${format}"), or the value that format reads.`
          : 'Any value the command knows: its description says which.',
      };
    case 'select':
    case 'multi-select':
      return { options: optionsOf(p.options) };
    case 'number':
    case 'interval':
    case 'vec3':
      return {
        ...(p.min !== undefined ? { min: p.min } : {}),
        ...(p.max !== undefined ? { max: p.max } : {}),
        ...(p.step !== undefined ? { step: p.step } : {}),
      };
    case 'group':
      return { arguments: describeParams(p.params) };
    case 'object-list':
      return { arguments: describeParams(p.element) };
    case 'mapped': {
      const variants: Record<string, readonly CatalogueArgument[] | CatalogueArgument> = {};
      for (const [name] of p.select.options) {
        const inner = p.map(name);
        variants[name] =
          inner.type === 'group' ? describeParams(inner.params) : describeParam('params', inner, inner.defaultValue);
      }
      return { options: optionsOf(p.select.options), variants };
    }
  }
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

function optionsOf(options: readonly (readonly unknown[])[]): CatalogueArgument['options'] {
  return options.map(([value, label, , description]) => ({
    value: plain(value),
    label: String(label),
    ...(description ? { description: String(description) } : {}),
  }));
}

/** A copy that is JSON (a typed array as a list); none for what is not data (a file, a function). */
function plain(value: unknown): unknown {
  if (value === undefined || value === null) return undefined;
  if (ArrayBuffer.isView(value)) return Array.from(value as unknown as ArrayLike<number>);
  try {
    const text = JSON.stringify(value);
    return text === undefined ? undefined : JSON.parse(text);
  } catch {
    return undefined;
  }
}
