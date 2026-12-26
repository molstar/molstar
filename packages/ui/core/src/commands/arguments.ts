/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a run gets (commands §2.5), built in one place for every way in: the menu, a key, a button, a host, a script, a
// dry run, a preview. `startArgs` is what a command starts with, `completeArgs` what its run gets of it; a form edits
// between the two. DOM-free.

import { type CommandParams, defaultsOf, type Fields, fieldsOf, type ParamReader } from './fields.js';
import { checkFormat } from './format.js';
import type { CommandArgs, CommandDefinition, CommandFormats, CommandValues, FormatCheck } from './types.js';
import { type ArgsProblem, checkArgs, mergeArgs } from './validate.js';

/** Whether picking it runs it, with no form first (commands §2.1): it takes nothing, or says `ask: false`. */
export function runsAtOnce(command: Pick<CommandDefinition<any>, 'params' | 'ask'>): boolean {
  return !command.params || command.ask === false;
}

export interface StartSource<Ctx> {
  ctx: Ctx;
  /** Values a command gets where it takes them: its groups' shared ones, the menu's (commands §2.3, §5.1). */
  offered?: CommandArgs;
  /** Values meant for this command: a preset's, a button's, a host's. */
  given?: object;
  /** Reads what the command's `params` gives that is no field (§2.7). */
  read?: ParamReader;
}

export interface ArgsStart {
  /** What it takes, as these values make it; none for a command that declares none. */
  takes?: Fields;
  /** The same, as its `params` gave it. */
  params?: CommandParams;
  /** The values that fit, over nothing: the fields' defaults are not in it. */
  values: Record<string, unknown>;
  /** The first given value that does not fit. A form leaves it out and asks; any other way in refuses the run. */
  problem?: ArgsProblem;
}

/**
 * What a command starts with: its `defaults`, then what is offered, then what is given; a value left `undefined` is not
 * given. A default or an offered value that does not fit is left out, as nobody asked for it by name. Without params
 * there is nothing to check by: the values are taken as they are (the manager offers it its groups' only, §2.5).
 */
export function startArgs<Ctx>(command: CommandDefinition<Ctx>, source: StartSource<Ctx>): ArgsStart {
  const set = (values: object | undefined) => Object.entries(values ?? {}).filter(([, v]) => v !== undefined);
  const own = [...set(command.defaults?.(source.ctx)), ...set(source.offered)];
  const given = set(source.given);
  const all: Record<string, unknown> = Object.fromEntries([...own, ...given]);
  const params = command.params?.(source.ctx, all as CommandValues);
  if (!params) return { values: all };
  const takes = fieldsOf(params, source.read, command);
  let values: Record<string, unknown> = {};
  for (const [k, v] of own) if (Object.hasOwn(takes, k) && !checkArgs(takes, { [k]: v })) values[k] = v;
  let problem: ArgsProblem | undefined;
  for (const [k, v] of given) {
    const wrong = checkArgs(takes, { [k]: v });
    if (wrong) problem ??= wrong;
    else values = mergeArgs(takes, values, { [k]: v });
  }
  return { takes, params, values, ...(problem ? { problem } : {}) };
}

/** The first `required` field that `values` (what a run starts with, before any default) does not have. */
export function missingArg(takes: Fields | undefined, values: CommandArgs): ArgsProblem | undefined {
  for (const [field, f] of Object.entries(takes ?? {})) {
    if (!f.required || values[field] !== undefined) continue;
    const what = f.description ?? (f.label && f.label.toLowerCase() !== field.toLowerCase() ? f.label : undefined);
    return { field, message: `"${field}" is required${what ? `: ${what}` : '.'}`, allowed: [] };
  }
  return undefined;
}

/** What a run gets of the values set: the fields' defaults under them (an optional one left out is absent). */
export function completeArgs(takes: Fields | undefined, values: CommandArgs): Record<string, unknown> {
  return takes ? mergeArgs(takes, defaultsOf(takes), values) : { ...values };
}

/**
 * The values of fields with a format as the format reads them (an item's name as its ref, commands §2.2), set in `args`;
 * the first it refuses, if any, is left as it is and returned.
 */
export function readFormats<Ctx>(
  command: CommandDefinition<Ctx>,
  formats: CommandFormats<Ctx>,
  args: Record<string, unknown>,
  ctx: Ctx,
): { field: string; refused: Extract<FormatCheck, { ok: false }> } | undefined {
  let first: ReturnType<typeof readFormats> | undefined;
  for (const [field, hint] of Object.entries(command.fields ?? {})) {
    const v = args[field];
    const format = hint.format && typeof v === 'string' ? formats.get(hint.format) : undefined;
    if (!format) continue;
    const r = checkFormat(format, v as string, ctx);
    if (r.ok) args[field] = r.value;
    else first ??= { field, refused: r };
  }
  return first;
}
