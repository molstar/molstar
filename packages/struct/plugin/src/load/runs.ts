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
import type { StructIssue } from '../reporting/log.js';
import type { StructFeatureContext } from '../spec.js';
import { cellRefs, loadEvent, madeSince, sceneEmpty } from './made.js';
import { type EntryLocation, entryLocation } from './entries.js';
import {
  archiveFiles,
  downloadCell,
  entryIds,
  indexedUrl,
  type LoadContext,
  loadAsTrajectory,
  loadedUrl,
  loadSource,
  addTrajectory,
  loadTrajectory,
} from './pipeline.js';
import type { FormatRegistry } from './registry.js';
import type {
  DownloadArgs,
  DownloadResult,
  LoadDataArgs,
  LoadEntryArgs,
  LoadFilesArgs,
  LoadFilesResult,
  LoadResult,
  AddTrajectoryArgs,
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
    announced: new Set(),
    engine: ctx.engine,
    config: ctx.config,
    formats: h.formats,
    commands: ctx.commands,
    scene: ctx.models.scene,
    signal,
    options,
    extensions: ctx.extensions,
    // the look's catalog when composed: a load naming an extension's hierarchy preset runs it
    ...(ctx.models.presets ? { presets: ctx.models.presets } : {}),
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
export async function asStep<R extends LoadResult>(
  h: LoadHost,
  label: string,
  signal: AbortSignal,
  options: StructRunOptions,
  work: (scope: StructGroupScope, lc: LoadContext) => Promise<R>,
  camera = false,
): Return<R> {
  const { ctx } = h;
  const first = sceneEmpty(ctx.engine);
  const lc = loadContext(h, signal, options);
  const r = await ctx.commands.group(label, (scope) => work(scope, lc), undefined, {
    signal: options.signal ?? signal,
  });
  if (!r.ok) {
    const detail = (r as { detail?: { code?: string; data?: unknown } }).detail;
    // what a lower layer said (a reader's reason) stays the Log entry's detail, behind Show
    const reason = (detail?.data as { reason?: unknown } | undefined)?.reason;
    throw codedError(
      detail?.code ?? 'struct.data.load-failed',
      r.message,
      typeof reason === 'string' ? reason : undefined,
      undefined,
      detail?.data,
    );
  }
  const result = r.value!;
  for (const i of result.issues) ctx.report(i);
  // what a composed command made it announced itself (a session's open, a MolViewSpec's): left out here
  const own = lc.announced.size
    ? {
        ...result,
        made: result.made.filter((m) => !lc.announced.has(m.ref)),
        structures: result.structures.filter((s) => !lc.announced.has(s)),
      }
    : result;
  if (own.made.length && ctx.events.wants('loaded')) {
    const origin = options.scope?.origin ?? options.origin ?? 'person';
    ctx.events.emit('loaded', loadEvent(own, { origin, first, camera }));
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

/**
 * `data.load-entry`: each id by its source's server and file (plugin › Loading › Entries); one loaded already is skipped
 * unless a copy (EC-50, EC-53). An index's id (AlphaFold DB) is read in the step, its file's address checked then.
 */
export async function runEntry(h: LoadHost, args: LoadEntryArgs, signal: AbortSignal, options: StructRunOptions) {
  const { config, engine } = h.ctx;
  const source = config.data.entries[args.source ?? 'pdb'];
  const { ids, dropped } = entryIds(args.ids, config.data.minIdLength);
  const skipped = dropped.map((what) => ({ what, reason: `shorter than ${config.data.minIdLength} characters` }));
  const todo: EntryLocation[] = [];
  for (const id of ids) {
    // the check refused a server or a file the source lacks
    const at = entryLocation(source, id, args, config.data.providers.pdb)!;
    if (!args.copy && !at.index && loadedUrl(engine, at.url)) skipped.push({ what: id, reason: 'loaded already' });
    else todo.push(at);
  }
  if (!todo.length) {
    if (!skipped.length)
      throw codedError('struct.data.source', codeMessage('struct.data.source', { problem: 'no ids' }));
    return nothing(skipped, ids.join(', '));
  }
  const label = todo.map((t) => t.id.toUpperCase()).join(', ');
  return asStep(h, label, signal, options, async (scope, lc) => {
    const already = [...skipped];
    const files: { id: string; url: string; binary: boolean; label: string }[] = [];
    for (const t of todo) {
      const url = t.index ? await indexedUrl(lc, t.url, t.index, t.id) : t.url;
      if (t.index && !args.copy && loadedUrl(engine, url)) already.push({ what: t.id, reason: 'loaded already' });
      else files.push({ id: t.id, url, binary: t.binary, label: t.label });
    }
    let out: LoadResult = { ...Empty, skipped: already };
    // v5's `asTrajectory`: one trajectory of every entry, read by the mmCIF reader; another source's entries load one
    // by one, said (never silently ignored)
    if (args.asTrajectory && files.length && source.format === 'mmcif') {
      return merge(out, await loadAsTrajectory(lc, scope, files, { ...args, label: args.label || label }));
    }
    if (args.asTrajectory && files.length) {
      const code = 'struct.data.no-trajectory';
      const issue: StructIssue = { code, severity: 'warning', message: codeMessage(code, { source: source.label }) };
      out = { ...out, issues: [...out.issues, issue] };
    }
    for (const f of files) {
      // v5's name of the download ("PDBe: 1tqn (updated cif)")
      const o = { ...args, format: source.format, label: args.label || f.label };
      out = merge(out, await loadSource(lc, scope, { url: f.url, binary: f.binary }, o));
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
  if (args.format === 'zip' || args.format === 'gzip') {
    // v5's `DownloadFile` archives: the files read, then the files dispatcher opens each (its formats detected)
    const kind = args.format;
    const has = (id: string) => h.ctx.commands.commands.value.some((c) => c.id === id);
    return asStep(h, name, signal, options, async (scope, lc) => {
      const files = await archiveFiles(lc, args.url, kind);
      const dispatcher = await import('./files.js');
      const plan = await dispatcher.planFiles(h.formats, files, undefined, h.ctx.config, has);
      const { format: _format, ...rest } = args;
      return dispatcher.runFiles(lc, scope, plan, rest);
    });
  }
  return asStep(h, name, signal, options, (scope, lc) =>
    loadSource(lc, scope, { url: args.url, binary: args.binary ?? 'auto' }, args),
  );
}

export function runData(h: LoadHost, args: LoadDataArgs, signal: AbortSignal, options: StructRunOptions) {
  const source = { data: args.data, ...(args.binary !== undefined ? { binary: args.binary } : {}) };
  return asStep(h, args.label || 'data', signal, options, (scope, lc) => loadSource(lc, scope, source, args));
}

/**
 * `data.download`: v5's `Download`, one step making the data node and nothing read from it (no scene node, no
 * `loaded`): the step is the node, so it is a change.
 */
export async function runDownload(
  h: LoadHost,
  args: DownloadArgs,
  signal: AbortSignal,
  options: StructRunOptions,
): Return<DownloadResult> {
  // named as `data.load-url` names its step: the file's name, never the query
  const label = args.label || args.url.split(/[?#]/)[0].split('/').pop() || args.url;
  let ref = '';
  const r = await asStep(h, label, signal, options, async (_scope, lc) => {
    ref = (await downloadCell(lc, args)).ref;
    return Empty;
  });
  return { ...r, data: { ...Empty, ...r.data, ref }, changed: true, message: `Downloaded ${label}` };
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
  const plan = await files.planFiles(h.formats, args.files, args.format, ctx.config, has);
  const label = args.files.length === 1 ? args.files[0].name : `${args.files.length} files`;
  // a session or a MolViewSpec announces itself (its own camera); the data files' event is the dispatcher's
  const work = (scope: StructGroupScope, lc: LoadContext) => files.runFiles(lc, scope, plan, args);
  const r = await asStep(h, label, signal, options, work);
  // a SeqViewSpec opened changes the document even when it made no scene node: one step
  return plan.svs?.length ? { ...r, changed: true } : r;
}

export function runAddTrajectory(h: LoadHost, args: AddTrajectoryArgs, signal: AbortSignal, options: StructRunOptions) {
  return asStep(h, args.label || 'Trajectory', signal, options, (scope, lc) => addTrajectory(lc, scope, args));
}

export function runTrajectory(h: LoadHost, args: LoadTrajectoryArgs, signal: AbortSignal, options: StructRunOptions) {
  return asStep(h, args.label || 'Trajectory', signal, options, (scope, lc) => loadTrajectory(lc, scope, args));
}

/** `data.run-action`: an engine action of the tree's root, by its id or name, with its defaults under `params`. */
export function runAction(
  h: LoadHost,
  args: { action: string; params?: object },
  signal: AbortSignal,
  options: StructRunOptions,
) {
  const { engine } = h.ctx;
  const origin = options.scope?.origin ?? options.origin ?? 'person';
  if (origin !== 'person' && origin !== 'host' && origin !== 'script') {
    // an engine action may read around the asset manager (plugin › Security › Origins): never a file's or a link's
    const code = 'struct.data.origin-refused';
    throw codedError(code, codeMessage(code, { origin }), undefined, undefined, { origin });
  }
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
