/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The registration adapter (plugin › Commands): a `StructCommand` as ui's `CommandDefinition`. Its `needs` folded into
// `when` (`struct.command.needs-missing`), its `run` through the runner (the effect's path, the guards), its typed args
// narrowed; the plugin-only fields stay on the Struct* definition, which `definitionOf` finds again.

import { type Field, fieldsOf } from '@molstar/ui/commands/fields';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import { paramField } from '@molstar/ui/forms/param-fields';
import { codeMessage } from '../reporting/codes.js';
import { soleStructure } from './structure-format.js';
import type { CommandRunner } from './runner.js';
import type { StructCommand, StructCommandContext, StructRunOptions } from './types.js';

const Source = new WeakMap<CommandDefinition<StructCommandContext>, StructCommand>();

/** The Struct* definition a registered ui definition was made from (the conformance suite reads the effect, `safe`). */
export function definitionOf(def: CommandDefinition<StructCommandContext>): StructCommand | undefined {
  return Source.get(def);
}

/** One of what a command's `params` says without a context, as its field; none when it has none or needs a context. */
function fieldOf(params: NonNullable<StructCommand['params']>, name: string): Field | undefined {
  try {
    const param = params(undefined as never, {})[name];
    return param && fieldsOf({ [name]: param }, paramField)[name];
  } catch {
    return undefined;
  }
}

/**
 * The params' conventions as formats unless the command says otherwise (plugin › Commands, The adapter): a param named
 * `target` that is a free value (a `TargetInput`) reads as the `target` format, the sentence's field completed and
 * checked by the target reader; one named `structure` that is text (a structure's ref) as the `structure` format, a
 * loaded structure by its name.
 */
function conventionFields(def: Omit<StructCommand, 'run'>): CommandDefinition<StructCommandContext>['fields'] {
  if ((def.fields?.target && def.fields?.structure) || !def.params) return def.fields;
  const target = !def.fields?.target && fieldOf(def.params, 'target')?.kind === 'value';
  const structure = !def.fields?.structure && fieldOf(def.params, 'structure')?.kind === 'text';
  if (!target && !structure) return def.fields;
  return {
    ...def.fields,
    ...(target ? { target: { format: 'target' } } : {}),
    ...(structure ? { structure: { format: 'structure' } } : {}),
  };
}

/** Whether a command's param may be left out; what its `params` cannot say without a context counts as needed. */
function isOptional(params: NonNullable<StructCommand['params']>, name: string): boolean {
  return !!fieldOf(params, name)?.optional;
}

/** The need of a command that acts on a loaded structure (plugin › Commands, The adapter): read at run time. */
export const LoadedStructure = 'loaded-structure';
/**
 * The need of a command that acts on anything loaded (a structure, a volume, a shape, a list: plugin › Selection › A
 * selection of any kind): read at run time.
 */
export const LoadedAnything = 'loaded';

/** The scene's roots (plugin › Commands, The adapter): none without the scene feature. */
function rootsOf(ctx: StructCommandContext): readonly { kind: string }[] | undefined {
  return (ctx.models as { scene?: { roots: { value: readonly { kind: string }[] } } }).scene?.roots.value;
}

/**
 * A command's `priority` that is `priority` while nothing is loaded and 0 after (plugin › Commands, Priority): the
 * loads first in an empty viewer's command menu.
 */
export function whileNothingLoaded(priority: number): (ctx: StructCommandContext) => number {
  return (ctx) => (rootsOf(ctx)?.length ? 0 : priority);
}

/**
 * A command that needs a loaded structure (`needs: ['loaded-structure']`) cannot run while none is (EC-6): "Nothing is
 * loaded.", or "No structure is loaded." beside a volume; then its own `when`.
 */
function structureLoaded(
  when: StructCommand['when'],
  any = false,
): NonNullable<CommandDefinition<StructCommandContext>['when']> {
  const code = 'struct.command.nothing-loaded';
  return (ctx, given) => {
    const roots = rootsOf(ctx);
    if (roots && !roots.some((n) => any || n.kind === 'structure'))
      return { message: roots.length ? 'No structure is loaded.' : codeMessage(code), code };
    return when ? when(ctx, given) : true;
  };
}

/** `def` as ui's definition; `composed(id)` says whether a feature or an extension is composed. */
export function toDefinition(
  def: StructCommand,
  runner: CommandRunner,
  composed: (id: string) => boolean,
): CommandDefinition<StructCommandContext> {
  const {
    run: _run,
    dryRun,
    needs,
    safe: _safe,
    cancellable: _cancellable,
    reshapesScene: _reshapesScene,
    view: _view,
    coalesce: _coalesce,
    record: _record,
    queues: _queues,
    replacesData: _replacesData,
    ...base
  } = def;
  const missing = needs?.filter((n) => n !== LoadedStructure && n !== LoadedAnything && !composed(n)) ?? [];
  const code = 'struct.command.needs-missing';
  // read once, when first wanted (an open, a row): building every command's params at registration costs creation
  let fields: CommandDefinition<StructCommandContext>['fields'] | null | undefined;
  const fieldsOf = () => (fields === undefined ? (fields = conventionFields(base) ?? null) : fields) ?? undefined;
  const out: CommandDefinition<StructCommandContext> = {
    ...base,
    ...(missing.length
      ? {
          when: () => ({
            message: codeMessage(code, { id: def.id, needs: missing.join(', ') }),
            code,
            data: { needs: missing },
          }),
        }
      : needs?.includes(LoadedStructure)
        ? { when: structureLoaded(base.when) }
        : needs?.includes(LoadedAnything)
          ? { when: structureLoaded(base.when, true) }
          : {}),
    run: runner.wrap(def),
    ...(dryRun
      ? { dryRun: (args, ctx, signal, options) => dryRun(args, ctx, signal, options as StructRunOptions) }
      : {}),
  };
  if (base.params) {
    Object.defineProperty(out, 'fields', { get: fieldsOf, enumerable: true });
    // a command that needs a `structure` starts at the one loaded, when one is, however it is started (ui's commands §2.5);
    // where it may be left out, the command's own rule says which (the current ones, the one shown)
    const own = base.defaults;
    let needed: boolean | undefined;
    const needsStructure = () =>
      (needed ??= fieldsOf()?.structure?.format === 'structure' && !isOptional(base.params!, 'structure'));
    out.defaults = (ctx) => {
      const values = own?.(ctx) ?? {};
      if (values.structure !== undefined || !needsStructure()) return values;
      const sole = soleStructure(ctx);
      return sole === undefined ? values : { ...values, structure: sole };
    };
  }
  // a picture read when drawn (a lazily painted thumbnail) stays a getter
  const thumbnail = Object.getOwnPropertyDescriptor(def, 'thumbnail');
  if (thumbnail?.get) Object.defineProperty(out, 'thumbnail', { get: thumbnail.get, enumerable: true });
  Source.set(out, def);
  return out;
}
