/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Everything a program can run, as data (commands §4.9): what a command is, what it takes and whether it can run now.
// Plain JSON, so an assistant, a script or a page elsewhere reads it. DOM-free.

import { nameToLabel } from '../text/labels.js';
import { defaultOf, type Field, type FieldOption, type Fields } from './fields.js';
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

/** What a command takes as data; `values`: what a run starts with, over the defaults. */
export function describeFields(
  takes: Fields,
  values: CommandArgs = {},
  hints: CommandDefinition<any>['fields'] = {},
  /** Whether a run without it is refused. */
  isRequired?: (name: string) => boolean,
): CatalogueArgument[] {
  return Object.entries(takes).map(([name, f]) => {
    const format = hints?.[name]?.format;
    const starts = name in values ? values[name] : f.optional ? undefined : defaultOf(f);
    return describeField(name, f, starts, {
      ...(isRequired?.(name) ? { required: true as const } : {}),
      ...(format ? { format } : {}),
    });
  });
}

function describeField(
  name: string,
  f: Field,
  starts: unknown,
  more: Pick<CatalogueArgument, 'format' | 'required'> = {},
): CatalogueArgument {
  const blank = !f.optional && !f.hidden && isBlank(starts);
  const value = more.required ? undefined : plain(starts);
  const { note, ...shape } = shapeOf(f, more.format);
  const notes = [note, blank && !more.required ? StartsEmpty : undefined].filter((x) => x);
  return {
    name,
    label: f.label ?? nameToLabel(name),
    ...(f.description ? { description: f.description } : {}),
    kind: f.kind === 'custom' ? f.type : f.kind,
    ...(value !== undefined ? { value } : {}),
    ...(f.optional ? { optional: true as const } : {}),
    ...(f.hidden ? { hidden: true as const } : {}),
    ...more,
    ...shape,
    ...(notes.length ? { note: notes.join(' ') } : {}),
  };
}

const StartsEmpty = 'Starts empty: what a run without it does, its description or its command’s says.';

/** Nothing to go on: no value, an empty text, a reference to nothing. */
export function isBlank(value: unknown): boolean {
  if (value === undefined || value === null || value === '') return true;
  return typeof value === 'object' && 'getValue' in value && !(value as { ref?: unknown }).ref;
}

/** What its kind adds: the choices, the range, what is inside, how to give what its kind does not say. */
function shapeOf(f: Field, format?: string): Partial<CatalogueArgument> {
  switch (f.kind) {
    case 'text':
    case 'boolean':
    case 'mat4':
      return {};
    case 'color':
      return { min: 0, max: 0xffffff };
    case 'conditioned': {
      const variants: Record<string, CatalogueArgument> = {};
      for (const [name, inner] of Object.entries(f.cases))
        variants[name] = describeField(name, inner, defaultOf(inner));
      return { options: optionsOf(f.options), variants };
    }
    case 'custom': {
      if (!f.like) return (plain(f.describe?.()) as Partial<CatalogueArgument> | undefined) ?? {};
      const { name: _n, label: _l, description: _d, value: _v, ...shown } = describeField('', f.like, 0);
      return shown;
    }
    case 'value':
      return {
        note: format
          ? `A text of its format ("${format}"), or the value that format reads.`
          : 'Any value the command knows: its description says which.',
      };
    case 'select':
    case 'multi-select':
      return { options: optionsOf(f.options) };
    case 'number':
    case 'interval':
    case 'vec3':
      return {
        ...(f.min !== undefined ? { min: f.min } : {}),
        ...(f.max !== undefined ? { max: f.max } : {}),
        ...(f.step !== undefined ? { step: f.step } : {}),
      };
    case 'group':
    case 'object-list':
      return { arguments: describeFields(f.fields) };
    case 'mapped': {
      const variants: Record<string, readonly CatalogueArgument[] | CatalogueArgument> = {};
      for (const { value } of f.options) {
        const name = String(value);
        const inner = f.map(name);
        variants[name] =
          inner.kind === 'group' ? describeFields(inner.fields) : describeField('params', inner, defaultOf(inner));
      }
      return { options: optionsOf(f.options), variants };
    }
  }
}

function optionsOf(options: readonly FieldOption[]): CatalogueArgument['options'] {
  return options.map(({ value, label, description }) => ({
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
