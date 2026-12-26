/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What an invocation shows, computed from its values (commands §3.2–3.4): its params split into the sentence and the
// options, each field as it reads, the active field's choices. Pure functions; the invocation derives its states from
// them.

import { nameToLabel } from '../text/labels.js';
import {
  type CommandParams,
  defaultOf,
  defaultsOf,
  shownFields,
  type Field,
  type Fields,
  fieldsOf,
  isSameValue,
  type ParamReader,
} from './fields.js';
import {
  type FieldKind,
  type FieldValue,
  type FormFieldView,
  fits,
  formFields,
  formOnlyParams,
  readValue,
  valueLabel,
} from './flat-fields.js';
import { rankBy } from '../text/match.js';
import { checkFormat, formatLabel } from './format.js';
import type {
  CommandArgs,
  CommandDefinition,
  CommandFieldHint,
  CommandFormat,
  CommandValues,
  FormatCompletion,
} from './types.js';

/** What the command takes now: built again when a field that reshapes it changes. */
export interface Built {
  takes: Fields;
  /** The same, as the command's `params` gave it. */
  params: CommandParams;
  /** The sentence's fields, in order. */
  fields: readonly FormFieldView[];
  /** The params the sentence does not hold (hidden ones not), in order. */
  formOnly: readonly string[];
  /** Identifies the shape, to tell whether a rebuild changed anything. */
  key: string;
}

export function build<Ctx>(command: CommandDefinition<Ctx>, ctx: Ctx, values: CommandArgs, read?: ParamReader): Built {
  const params = command.params?.(ctx, values as CommandValues);
  return split(command, params, params && fieldsOf(params, read, command));
}

/** What it takes split into the sentence and the options. */
export function split(
  command: CommandDefinition<any>,
  params: CommandParams | undefined,
  takes: Fields | undefined,
): Built {
  if (!params || !takes) throw new Error(`Command "${command.id}" has no params.`);
  const inline = formFields(takes, command.fields);
  // The declared few, and every required one (it must be set); the rest are options (commands §2.2).
  const primary = command.primary;
  const fields = primary ? inline.filter((f) => f.required || f.suggested || primary.includes(f.id)) : inline;
  const formOnly = formOnlyParams(takes, fields);
  return { takes, params, fields, formOnly, key: JSON.stringify([fields, formOnly]) };
}

export function isNumeric(f: FormFieldView): boolean {
  return f.kind === 'number' || f.kind === 'slider';
}

/** Typed text as a number: "0.4", and "60%" as 0.6. */
export function readNumber(text: string): number | undefined {
  const t = text.trim();
  const n = Number(t.replace(/\s*%$/, ''));
  if (!t || !Number.isFinite(n)) return undefined;
  return /%$/.test(t) ? n / 100 : n;
}

function labelOf(takes: Fields, name: string): string {
  return takes[name]?.label || nameToLabel(name);
}

/** Required fields still empty, in order. */
export function missingFields(fields: readonly FormFieldView[], values: CommandValues): string[] {
  const out: string[] = [];
  for (const f of fields) if (f.required && values[f.id] === undefined) out.push(f.id);
  return out;
}

/** The first empty required field (after `after`, wrapping), then one with a suggestion, then an optional one. */
export function nextEmpty(fields: readonly FormFieldView[], values: CommandValues, after?: string): string | undefined {
  const i = after ? fields.findIndex((f) => f.id === after) : -1;
  const n = fields.length;
  let suggested: string | undefined;
  let optional: string | undefined;
  for (let k = 1; k <= n; k++) {
    const f = fields[(i + k) % n] as FormFieldView;
    if (values[f.id] !== undefined || f.id === after) continue;
    if (f.required) return f.id;
    if (f.suggested) suggested ??= f.id;
    else optional ??= f.id;
  }
  return suggested ?? optional;
}

// --- The sentence (commands §3.2) ---------------------------------------------------------------

/** A field of the sentence as the view draws it. */
export interface SentenceField extends FormFieldView {
  /** Its value, if set. */
  value: FieldValue | undefined;
  /** The value as it reads (an option's label, on/off, the number); '' when empty. */
  display: string;
  /** Its param's default (what an empty optional field, or a suggested one, stands for); none for a required text. */
  defaultValue: FieldValue | undefined;
  defaultDisplay: string;
  empty: boolean;
  /** The field being typed into. */
  active: boolean;
  /** The assistant proposed its value and nobody touched it since. */
  proposed: boolean;
  /** Set to something other than its param's default. */
  differs: boolean;
  /** The error is this field's. */
  error?: string;
}

export function sentenceFields(
  takes: Fields,
  fields: readonly FormFieldView[],
  values: CommandValues,
  active: string | undefined,
  proposed: readonly string[],
  error: { field?: string; message: string } | undefined,
  /** How a format's value reads (its `label`, commands §2.2); none: the value. */
  labelOf?: (f: FormFieldView, value: string) => string | undefined,
): SentenceField[] {
  const shown = (f: FormFieldView, v: FieldValue | undefined) =>
    (labelOf && f.format && typeof v === 'string' && v ? labelOf(f, v) : undefined) ?? valueLabel(f, v);
  return fields.map((f) => {
    const value = values[f.id];
    const field = takes[f.id] as Field | undefined;
    const defaultValue = field ? readValue(f, defaultOf(field) as FieldValue) : undefined;
    const differs =
      value !== undefined && (defaultValue === undefined || !isSameValue(field as Field, value, defaultValue));
    return {
      ...f,
      value,
      display: shown(f, value),
      defaultValue,
      defaultDisplay: shown(f, defaultValue),
      empty: value === undefined,
      active: f.id === active,
      proposed: proposed.includes(f.id),
      differs,
      ...(error?.field === f.id ? { error: error.message } : {}),
    };
  });
}

// --- The options (commands §3.4) ----------------------------------------------------------------

export interface ChangedOption {
  name: string;
  label: string;
  value: unknown;
}

/** The params the sentence does not hold, for a params form (the menu's Options fold). */
export interface InvocationOptions {
  /** Their values now: those set over the defaults. */
  values: Record<string, unknown>;
  /** Those that differ from their default, in order: the fold's summary. */
  changed: readonly ChangedOption[];
}

export function optionsOf(
  takes: Fields,
  formOnly: readonly string[],
  set: Readonly<Record<string, unknown>>,
  /** The sentence's values: what an option's `hideIf` reads beside the options. */
  inline: CommandValues = {},
): InvocationOptions {
  const defaults = defaultsOf(Object.fromEntries(formOnly.map((name) => [name, takes[name]])));
  const values: Record<string, unknown> = { ...defaults };
  const changed: ChangedOption[] = [];
  const shown = new Set(shownFields(takes, formOnly, { ...defaultsOf(takes), ...inline, ...set }));
  for (const name of formOnly) {
    if (!(name in set)) continue;
    const value = set[name];
    values[name] = value;
    if (shown.has(name) && !isSameValue(takes[name], value, defaults[name]))
      changed.push({ name, label: labelOf(takes, name), value });
  }
  return { values, changed };
}

// --- The active field's choices (commands §3.3) ------------------------------------------------------

export interface FieldChoice extends FormatCompletion {
  /** It is the field's value now. */
  current: boolean;
}

/** What the active field takes, for the view to list: always the active field's, filtered by what is typed. */
export interface FieldChoices {
  field: string;
  kind: FieldKind;
  /** What is typed into the field. */
  text: string;
  /**
   * A select's options (an exact name first, then by match), a boolean's two values, a format's completions (what the
   * text reads as first), a number's presets.
   */
  items: readonly FieldChoice[];
  /** A format's hint: what can be typed. */
  hint?: string;
  /** A number's bounds, for a slider. */
  range?: { min?: number; max?: number; step?: number };
}

/** A slider field's bounds: what a view draws a range from (`InvocationModel.range`). */
export interface FieldRange {
  field: string;
  min: number;
  max: number;
  step?: number;
  /** `log`: the track spread over orders of magnitude (`NumberField.scale`) */
  scale?: 'log';
}

/** The field's range when it is a slider with both bounds; none otherwise. */
export function fieldRange(f: FormFieldView | undefined): FieldRange | undefined {
  if (!f || f.kind !== 'slider' || f.min === undefined || f.max === undefined) return undefined;
  return {
    field: f.id,
    min: f.min,
    max: f.max,
    ...(f.step !== undefined ? { step: f.step } : {}),
    ...(f.scale ? { scale: f.scale } : {}),
  };
}

/** Options first that the text names exactly, by value or label. */
function exactFirst(all: readonly FormatCompletion[], ranked: FormatCompletion[], text: string): FormatCompletion[] {
  const w = text.trim().toLowerCase();
  if (!w) return ranked;
  const exact = all.find((o) => o.value.toLowerCase() === w || o.label.toLowerCase() === w);
  return exact ? [exact, ...ranked.filter((o) => o.value !== exact.value)] : ranked;
}

function formatCompletions<Ctx>(format: CommandFormat<Ctx>, text: string, ctx: Ctx): FormatCompletion[] {
  let listed: FormatCompletion[];
  try {
    listed = format.complete(text, ctx);
  } catch {
    listed = [];
  }
  const completions = exactFirst(listed, listed, text);
  // Text that reads as a value comes first, as read ("A 120-133, 155" → "A:120-133, A:155"), so Enter takes what was
  // typed rather than a name that happens to match.
  const typed = text.trim() ? checkFormat(format, text, ctx) : undefined;
  if (typed?.ok && !completions.some((c) => c.value === typed.value))
    return [
      { value: typed.value, label: formatLabel(format, typed.value, ctx) ?? typed.value, detail: 'as typed' },
      ...completions,
    ];
  return completions;
}

export function listChoices<Ctx>(
  f: FormFieldView,
  text: string,
  value: FieldValue | undefined,
  hint: CommandFieldHint | undefined,
  format: CommandFormat<Ctx> | undefined,
  ctx: Ctx,
): FieldChoices {
  const base: FieldChoices = { field: f.id, kind: f.kind, text, items: [] };
  const mark = (items: readonly FormatCompletion[], same: (c: FormatCompletion) => boolean) =>
    items.map((c) => ({ ...c, current: value !== undefined && same(c) }));
  // Options match by what they read as (their values may be opaque ids).
  if (f.options) {
    const all = f.options.map((o) => ({ value: o.value, label: o.label }));
    const items = exactFirst(
      all,
      rankBy(all, text, (o) => o.label),
      text,
    );
    return { ...base, items: mark(items, (c) => c.value === String(value)) };
  }
  if (isNumeric(f)) {
    const presets: FormatCompletion[] = [];
    for (const p of hint?.presets ?? []) {
      const [v, label] = typeof p === 'number' ? [p, String(p)] : p;
      if (fits(f, v)) presets.push({ value: String(v), label });
    }
    const range = {
      ...(f.min !== undefined ? { min: f.min } : {}),
      ...(f.max !== undefined ? { max: f.max } : {}),
      ...(f.step !== undefined ? { step: f.step } : {}),
    };
    return {
      ...base,
      items: mark(
        rankBy(presets, text, (p) => p.label),
        (c) => Number(c.value) === value,
      ),
      ...(f.kind === 'slider' ? { range } : {}),
    };
  }
  if (!format) return base;
  let formatHint: string | undefined;
  try {
    formatHint = format.hint?.(ctx);
  } catch {
    formatHint = undefined;
  }
  return {
    ...base,
    items: mark(formatCompletions(format, text, ctx), (c) => c.value === value),
    ...(formatHint ? { hint: formatHint } : {}),
  };
}

/** Would the text read as a value of this field (then there is nothing for the assistant)? */
export function isReadable<Ctx>(
  f: FormFieldView,
  text: string,
  format: CommandFormat<Ctx> | undefined,
  ctx: Ctx,
): boolean {
  if (!text.trim()) return true;
  if (isNumeric(f)) return readNumber(text) !== undefined;
  if (f.options) return false;
  if (!format) return true;
  const r = checkFormat(format, text, ctx);
  return r.ok || !r.unreadable;
}
