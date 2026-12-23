/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The tools' runs (plugin › Tools › Tool mode), a chunk of their own: `tool.set`, `tool.clear`, `tool.pick` are stubs in
// the tools feature (`tool.ts`), their code loaded with the first run (plugin › Commands › Lazy).

import type { CommandRuns } from '../../commands/lazy.js';
import type { StructCommandManager } from '../../commands/table.js';
import type { StructCommand, StructRunOptions } from '../../commands/types.js';
import { Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { ToolModel, ToolRun } from './tool.js';

type Run<A extends object> = StructCommand<A>['run'];

/** Each runs the tool's own command as this run is (its origin, its signal: a group's joins it). */
export function toolRuns(model: ToolModel, commands: StructCommandManager): CommandRuns {
  /** The tool's own command; its failure the run's, with its code, else `struct.tool.failed`. */
  const runOf = async (r: ToolRun | undefined, signal: AbortSignal, options: StructRunOptions | undefined) => {
    if (!r) return undefined;
    const o = await commands.run(r.command, r.args ?? {}, {
      signal: options?.signal ?? signal,
      ...(options?.origin ? { origin: options.origin } : {}),
    });
    if (!o.ok) throw codedError(o.detail?.code ?? 'struct.tool.failed', o.message);
    return o;
  };

  const set: Run<{ tool?: string; args?: Record<string, unknown> }> = async (given, ctx, signal, options) => {
    const d = model.defaults(given.tool || undefined);
    const tool = d.tool ?? '';
    const args = given.args ?? d.args;
    const t = model.get(tool);
    if (!t)
      throw codedError('struct.tool.unknown', `No tool "${tool}"`, undefined, undefined, { tool, tools: model.ids });
    const was = model.state.value;
    // on already as asked: nothing to do (the M key again)
    if (was?.id === t.id && JSON.stringify(was.args) === JSON.stringify(args)) return Unchanged(`${t.title} is on`);
    model.remember(t.id, args);
    const again = was?.id === t.id;
    if (was) await runOf(model.get(was.id)?.end?.(was.args, ctx.models, again), signal, options);
    const hint = t.hint(args, ctx.models);
    const status = t.status?.(args, ctx.models);
    model.state.set({
      id: t.id,
      title: t.title,
      hint,
      ...(t.granularity ? { granularity: t.granularity } : {}),
      args,
      ...(status ? { status } : {}),
      ...(t.modes ? { modes: t.modes } : {}),
    });
    try {
      await runOf(t.start?.(args, ctx.models), signal, options);
    } catch (e) {
      // a start that fails leaves no tool on (its state was set for the start to read)
      if (model.state.value?.id === t.id) model.state.set(undefined);
      // what its last mode had begun, which it left to the start that failed: without the run's signal, as a stop is one
      // of the ways to fail; the failure told is the start's
      if (again)
        await runOf(t.end?.(was.args, ctx.models), new AbortController().signal, {
          ...options,
          signal: undefined,
        }).catch(() => undefined);
      throw e;
    }
    const ended = was && was.id !== t.id ? ` (${was.title} ended)` : '';
    return { changed: true, message: `${t.title}: ${hint}${ended}` };
  };

  const clear: Run<object> = async (_args, ctx, signal, options) => {
    const was = model.state.value;
    if (!was) return Unchanged('No tool is on');
    model.state.set(undefined);
    await runOf(model.get(was.id)?.end?.(was.args, ctx.models), signal, options);
    return { changed: true, message: `${was.title} ended` };
  };

  const pick: Run<{ target: TargetInput }> = async ({ target }, ctx, signal, options) => {
    const on = model.state.value;
    if (!on) return Unchanged('No tool is on');
    const o = await runOf(model.get(on.id)?.pick(target, on.args, ctx.models), signal, options);
    if (!o) return Unchanged(`${on.title}: nothing to pick here`);
    return { changed: true, message: o.message, ...(o.value !== undefined ? { data: o.value } : {}) };
  };

  /** Escape: what the tool is doing cancelled first (its `escape`: a drag in progress); nothing to cancel, it ends. */
  const escape: Run<object> = async (args, ctx, signal, options) => {
    const on = model.state.value;
    if (!on) return Unchanged('No tool is on');
    const first = await runOf(model.get(on.id)?.escape?.(on.args, ctx.models), signal, options);
    if (first) return { changed: true, message: `${on.title}: cancelled` };
    return clear(args, ctx, signal, options);
  };

  return { 'tool.set': set, 'tool.clear': clear, 'tool.pick': pick, 'tool.escape': escape } as unknown as CommandRuns;
}
