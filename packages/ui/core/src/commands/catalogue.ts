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
  /** What `run` takes; none for a command that takes nothing or does not say. */
  arguments: readonly CatalogueArgument[];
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
  /** The param's type: `text`, `number`, `boolean`, `select`, `group`, `mapped`, … */
  kind: string;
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
  /** A `mapped` one's arguments by name (`{ name, params }`). */
  variants?: Readonly<Record<string, readonly CatalogueArgument[]>>;
}

/** Params as data; `values`: what a run starts with, over their defaults. */
export function describeParams(
  params: PD.Params,
  values: CommandArgs = {},
  fields: CommandDefinition<any>['fields'] = {},
): CatalogueArgument[] {
  return Object.entries(params).map(([name, p]) => {
    const format = fields?.[name]?.format;
    const value = plain(name in values ? values[name] : p.isOptional ? undefined : p.defaultValue);
    return {
      name,
      label: p.label ?? nameToLabel(name),
      ...(p.description ? { description: p.description } : {}),
      kind: p.type,
      ...(value !== undefined ? { value } : {}),
      ...(p.isOptional ? { optional: true as const } : {}),
      ...(p.isHidden ? { hidden: true as const } : {}),
      ...(format ? { format } : {}),
      ...shapeOf(p),
    };
  });
}

/** What its type adds: the choices, the range, what is inside. */
function shapeOf(p: PD.Any): Partial<CatalogueArgument> {
  switch (p.type) {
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
      const variants: Record<string, readonly CatalogueArgument[]> = {};
      for (const [name] of p.select.options) {
        const inner = p.map(name);
        if (inner.type === 'group') variants[name] = describeParams(inner.params);
      }
      return { options: optionsOf(p.select.options), variants };
    }
    default:
      return {};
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
