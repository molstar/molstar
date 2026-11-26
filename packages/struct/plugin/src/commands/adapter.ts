/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The registration adapter (plugin › Commands): a `StructCommand` as ui's `CommandDefinition`. Its `needs` folded into
// `when` (`struct.command.needs-missing`), its `run` through the runner (the effect's path, the guards), its typed args
// narrowed; the plugin-only fields stay on the Struct* definition, which `definitionOf` finds again.

import type { CommandDefinition } from '@molstar/ui/commands/types';
import { codeMessage } from '../reporting/codes.js';
import type { CommandRunner } from './runner.js';
import type { StructCommand, StructCommandContext, StructRunOptions } from './types.js';

const Source = new WeakMap<CommandDefinition<StructCommandContext>, StructCommand>();

/** The Struct* definition a registered ui definition was made from (the conformance suite reads the effect, `safe`). */
export function definitionOf(def: CommandDefinition<StructCommandContext>): StructCommand | undefined {
  return Source.get(def);
}

/** `def` as ui's definition; `composed(id)` says whether a feature or an extension is composed. */
/**
 * A param named `target` that is a free value (a `TargetInput`) reads as the `target` format unless the command says
 * otherwise (plugin › Commands, The adapter): the sentence's field, completed and checked by the target reader.
 */
function targetFields(def: Omit<StructCommand, 'run'>): CommandDefinition<StructCommandContext>['fields'] {
  if (def.fields?.target || !def.params) return def.fields;
  let target: { type: string } | undefined;
  try {
    target = def.params(undefined as never, {}).target as { type: string } | undefined;
  } catch {
    return def.fields;
  }
  return target?.type === 'value' ? { ...def.fields, target: { format: 'target' } } : def.fields;
}

/**
 * A command whose `target` the adapter reads (a `TargetInput`) cannot run while nothing is loaded (EC-6); then its own
 * `when`. One that declares its target field itself says its own `when`.
 */
function nothingLoaded(
  when: StructCommand['when'],
  targeted: () => boolean,
): NonNullable<CommandDefinition<StructCommandContext>['when']> {
  const code = 'struct.command.nothing-loaded';
  return (ctx) => {
    const scene = (ctx.models as { scene?: { roots: { value: readonly unknown[] } } }).scene;
    if (scene && scene.roots.value.length === 0 && targeted()) return { message: codeMessage(code), code };
    return when ? when(ctx) : true;
  };
}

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
  const missing = needs?.filter((n) => !composed(n)) ?? [];
  const code = 'struct.command.needs-missing';
  // read once, when first wanted (an open, a row): building every command's params at registration costs creation
  let fields: CommandDefinition<StructCommandContext>['fields'] | null | undefined;
  const fieldsOf = () => (fields === undefined ? (fields = targetFields(base) ?? null) : fields) ?? undefined;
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
      : base.params
        ? { when: nothingLoaded(base.when, () => !base.fields?.target && fieldsOf()?.target?.format === 'target') }
        : {}),
    run: runner.wrap(def),
    ...(dryRun
      ? { dryRun: (args, ctx, signal, options) => dryRun(args, ctx, signal, options as StructRunOptions) }
      : {}),
  };
  if (base.params) Object.defineProperty(out, 'fields', { get: fieldsOf, enumerable: true });
  Source.set(out, def);
  return out;
}
