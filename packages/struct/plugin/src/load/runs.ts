/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What each `data.load-*` command runs (plugin › Loading), loaded at the first load: the load as one step (a group
// joined by the run's own signal, so what it composes is one step), its result, and `loaded` once the step is
// recorded.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructGroupScope } from '../commands/table.js';
import type { StructCommandReturn, StructRunOptions } from '../commands/types.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructFeatureContext } from '../spec.js';
import { cellRefs, loadEvent, madeSince, sceneEmpty } from './made.js';
import { entryIds, entryUrl, type LoadContext, loadedUrl, loadSource, loadTrajectory } from './pipeline.js';
import type { FormatRegistry } from './registry.js';
import type {
  LoadDataArgs,
  LoadEntryArgs,
  LoadFilesArgs,
  LoadFilesResult,
  LoadResult,
  LoadTrajectoryArgs,
  LoadUrlArgs,
} from './types.js';

/** What a run needs from its feature: the context and the format registry. */
export interface LoadHost {
  readonly ctx: StructFeatureContext;
  readonly formats: FormatRegistry;
}

type Return<R> = Promise<StructCommandReturn<R>>;

const Empty: LoadResult = { made: [], structures: [], skipped: [], issues: [] };

function loadContext(h: LoadHost, signal: AbortSignal, options: StructRunOptions): LoadContext {
  const { ctx } = h;
  return {
    engine: ctx.engine,
    config: ctx.config,
    formats: h.formats,
    commands: ctx.commands,
    scene: ctx.models.scene,
    signal,
    options,
  };
}

/** A load's message: what it made, a partial success with its count and first issue, what it skipped. */
function messageOf(r: LoadResult, what: string): string {
  const n = r.structures.length || r.made.length;
  if (!r.made.length && r.skipped.length) return `${r.skipped[0].what} is loaded already: Load a copy`;
  const first = r.issues.find((i) => i.severity !== 'info');
  if (first) return `Loaded ${what} with ${r.issues.length} issue${r.issues.length === 1 ? '' : 's'}: ${first.message}`;
  return n > 1 ? `Loaded ${what} (${n})` : `Loaded ${what}`;
}

/** Nothing loaded (all of it loaded already, EC-50): said, no step. */
function nothing(skipped: LoadResult['skipped'], what: string): StructCommandReturn<LoadResult> {
  const r = { ...Empty, skipped };
  return { data: r, changed: false, message: messageOf(r, what) };
}

/**
 * A load as one step: `work` in a group joined by the run's own signal (so what it composes is one step), then
 * `loaded` with what it made, which goes out once the step is recorded.
 */
async function asStep<R extends LoadResult>(
  h: LoadHost,
  label: string,
  signal: AbortSignal,
  options: StructRunOptions,
  work: (scope: StructGroupScope) => Promise<R>,
  camera = false,
): Return<R> {
  const { ctx } = h;
  const first = sceneEmpty(ctx.engine);
  const r = await ctx.commands.group(label, work, undefined, { signal: options.signal ?? signal });
  if (!r.ok) {
    const detail = (r as { detail?: { code?: string; data?: unknown } }).detail;
    throw codedError(detail?.code ?? 'struct.data.load-failed', r.message, undefined, undefined, detail?.data);
  }
  const result = r.value!;
  for (const i of result.issues) ctx.report(i);
  if (result.made.length && ctx.events.wants('loaded')) {
    const origin = options.scope?.origin ?? options.origin ?? 'person';
    ctx.events.emit('loaded', loadEvent(result, { origin, first, camera }));
  }
  return { data: result, changed: result.made.length > 0, message: messageOf(result, label), label };
}

function merge<R extends LoadResult>(base: R, more: LoadResult): R {
  return {
    ...base,
    made: [...base.made, ...more.made],
    structures: [...base.structures, ...more.structures],
    skipped: [...base.skipped, ...more.skipped],
    issues: [...base.issues, ...more.issues],
  };
}

/** `data.load-entry`: each id by its database's template; one loaded already is skipped unless a copy (EC-50, EC-53). */
export async function runEntry(h: LoadHost, args: LoadEntryArgs, signal: AbortSignal, options: StructRunOptions) {
  const { config, engine } = h.ctx;
  const source = config.data.entries[args.source ?? 'pdb'];
  const provider = args.provider || config.data.providers.pdb;
  const template = typeof source.url === 'string' ? source.url : (source.url[provider] ?? Object.values(source.url)[0]);
  const { ids, dropped } = entryIds(args.ids, config.data.minIdLength);
  const skipped = dropped.map((what) => ({ what, reason: `shorter than ${config.data.minIdLength} characters` }));
  const todo: { id: string; url: string }[] = [];
  for (const id of ids) {
    const url = entryUrl(template, id);
    if (!args.copy && loadedUrl(engine, url)) skipped.push({ what: id, reason: 'loaded already' });
    else todo.push({ id, url });
  }
  if (!todo.length) {
    if (!skipped.length)
      throw codedError('struct.data.source', codeMessage('struct.data.source', { problem: 'no ids' }));
    return nothing(skipped, ids.join(', '));
  }
  const label = todo.map((t) => t.id.toUpperCase()).join(', ');
  return asStep(h, label, signal, options, async (scope) => {
    let out: LoadResult = { ...Empty, skipped };
    for (const t of todo) {
      const o = { ...args, format: source.format, label: args.label || t.id.toUpperCase() };
      out = merge(
        out,
        await loadSource(loadContext(h, signal, options), scope, { url: t.url, binary: source.binary }, o),
      );
    }
    return out;
  });
}

/** `data.load-url`: a URL loaded already is skipped unless a copy (EC-50). */
export async function runUrl(h: LoadHost, args: LoadUrlArgs, signal: AbortSignal, options: StructRunOptions) {
  if (!args.copy && loadedUrl(h.ctx.engine, args.url)) {
    return nothing([{ what: args.url, reason: 'loaded already' }], args.url);
  }
  const name = args.label || args.url.split(/[?#]/)[0].split('/').pop() || args.url;
  return asStep(h, name, signal, options, (scope) =>
    loadSource(loadContext(h, signal, options), scope, { url: args.url, binary: args.binary ?? 'auto' }, args),
  );
}

export function runData(h: LoadHost, args: LoadDataArgs, signal: AbortSignal, options: StructRunOptions) {
  const source = { data: args.data, ...(args.binary !== undefined ? { binary: args.binary } : {}) };
  return asStep(h, args.label || 'data', signal, options, (scope) =>
    loadSource(loadContext(h, signal, options), scope, source, args),
  );
}

/** The one files dispatcher: sorted first, then run in one step; a session sets the camera itself. */
export async function runFiles(
  h: LoadHost,
  args: LoadFilesArgs,
  signal: AbortSignal,
  options: StructRunOptions,
): Return<LoadFilesResult> {
  const { ctx } = h;
  const files = await import('./files.js');
  const has = (id: string) => ctx.commands.commands.value.some((c) => c.id === id);
  const plan = await files.planFiles(h.formats, args.files, args.format, ctx.config.files.mvsMultiple, has);
  const label = args.files.length === 1 ? args.files[0].name : `${args.files.length} files`;
  const work = (scope: StructGroupScope) => files.runFiles(loadContext(h, signal, options), scope, plan, args);
  return asStep(h, label, signal, options, work, plan.session !== undefined);
}

export function runTrajectory(h: LoadHost, args: LoadTrajectoryArgs, signal: AbortSignal, options: StructRunOptions) {
  return asStep(h, args.label || 'Trajectory', signal, options, (scope) =>
    loadTrajectory(loadContext(h, signal, options), scope, args),
  );
}

/** `data.run-action`: an engine action of the tree's root, by its id or name, with its defaults under `params`. */
export function runAction(
  h: LoadHost,
  args: { action: string; params?: object },
  signal: AbortSignal,
  options: StructRunOptions,
) {
  const { engine } = h.ctx;
  const state = engine.state.data;
  const actions = state.actions.fromCell(state.cells.get(state.tree.root.ref)!, engine);
  const action = actions.find((a) => a.id === args.action || a.definition.display.name === args.action);
  if (!action) {
    const code = 'struct.data.unknown-action';
    const known = actions.map((a) => a.definition.display.name);
    const message = codeMessage(code, { action: args.action, known: known.join(', ') });
    throw codedError(code, message, undefined, undefined, { allowed: known });
  }
  const defaults = PD.getDefaultValues(action.definition.params?.(undefined as never, engine) ?? {});
  const params = { ...defaults, ...args.params };
  return asStep(h, action.definition.display.name, signal, options, async () => {
    const before = cellRefs(engine);
    await engine.runTask(state.applyAction(action, params));
    return { ...madeSince(engine, before), skipped: [], issues: [] };
  });
}
