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
      : {}),
    run: runner.wrap(def),
    ...(dryRun
      ? { dryRun: (args, ctx, signal, options) => dryRun(args, ctx, signal, options as StructRunOptions) }
      : {}),
  };
  Source.set(out, def);
  return out;
}
