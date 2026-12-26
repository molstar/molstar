/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What each `data.load-*` command runs (plugin › Loading), loaded at the first load: the load as one step (a group
// joined by the run's own signal, so what it composes is one step), its result, and `loaded` once the step is
// recorded.

import { nameInWords, oneLine } from '../security/text.js';
import { addressName } from '../features/security/index.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { notRestoredWords } from '../commands/checkpoint.js';
import type { StructGroupScope } from '../commands/table.js';
import type { StructCommandReturn, StructRunOptions } from '../commands/types.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError, isCodedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import type { StructFeatureContext } from '../spec.js';
import { cellRefs, loadEvent, madeSince, sceneEmpty } from './made.js';
import { isOutOfView } from './out-of-view.js';
import { cameraMoves } from '../features/camera/moves.js';
import { pdbId } from '@molstar/core/util/pdb-id';
import { type EntryLocation, entryLocation, entryNotFound } from './entries.js';
import {
  archiveFiles,
  downloadCell,
  entryIds,
  indexedUrl,
  type LoadContext,
  loadAsTrajectory,
  ofUrl,
  loadSource,
  addTrajectory,
  loadTrajectory,
} from './pipeline.js';
import { DefaultDataFormat, type FormatRegistry, withBringer } from './registry.js';
import type {
  DownloadArgs,
  DownloadResult,
  LoadDataArgs,
  LoadEntryArgs,
  LoadEvent,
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

export function loadContext(h: LoadHost, signal: AbortSignal, options: StructRunOptions): LoadContext {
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

/** The longest name that a message says. */
const LongName = 80;
const MaxNames = 24;

/** A load's message: what it made, a partial success with its count and first issue, what it skipped. */
function messageOf(r: LoadResult, label: string): string {
  // (several ids are a list: each by itself)
  const what = label
    .split(', ')
    .slice(0, MaxNames)
    .map((name) => nameInWords(name, LongName))
    .join(', ');
  const n = r.structures.length || r.made.length;
  // (an entry named twice is loaded once: nothing to say)
  const already = r.skipped.find((s) => s.reason === 'loaded already');
  const left = already ?? r.skipped.find((s) => s.reason.startsWith('shorter than'));
  if (!r.made.length && already) return `${nameInWords(already.what, LongName)} is loaded already: Load a copy`;
  if (!r.made.length && left) return `Nothing loaded: '${oneLine(left.what, LongName)}' is ${left.reason}`;
  if (r.missing) return `Opened ${what} without ${notRestoredWords(r.missing)}`;
  const first = r.issues.find((i) => i.severity !== 'info');
  if (first) return `Loaded ${what} with ${r.issues.length} issue${r.issues.length === 1 ? '' : 's'}: ${first.message}`;
  const rest = left ? `; '${oneLine(left.what, LongName)}' left out: ${left.reason}` : '';
  return n > 1 ? `Loaded ${what} (${n})${rest}` : `Loaded ${what}${rest}`;
}

/** Nothing loaded (all of it loaded already, EC-50): said, no step. */
function nothing(skipped: LoadResult['skipped'], what: string): StructCommandReturn<LoadResult> {
  const r = { ...Empty, skipped };
  return { data: r, changed: false, message: messageOf(r, what) };
}

/**
 * A load as one step: `work` in a group joined by the run's own signal (so what it composes is one step), then
 * `loaded` with what it made, which goes out once the step is recorded. `camera`: whether it set the camera itself, a
 * function when only the work knows.
 */
export async function asStep<R extends LoadResult>(
  h: LoadHost,
  label: string,
  signal: AbortSignal,
  options: StructRunOptions,
  work: (scope: StructGroupScope, lc: LoadContext) => Promise<R>,
  camera: boolean | (() => boolean) = false,
  /** Whether an issue goes to the Log: one the answer repeats does not (a file that failed before). */
  isNew: (issue: StructIssue) => boolean = () => true,
): Return<R> {
  const { ctx } = h;
  const first = sceneEmpty(ctx.engine);
  const placements = options.prepared?.placements ?? ctx.engine.canvas3d?.camera.placements;
  const cameraMoved = cameraMoves(ctx).loading();
  const lc = loadContext(h, signal, options);
  const r = await ctx.commands.group(label, (scope) => work(scope, lc), undefined, {
    signal: options.signal ?? signal,
  });
  if (!r.ok) {
    const detail = (r as { detail?: { code?: string; data?: unknown } }).detail;
    // what a lower layer said (a reader's reason) stays the Log entry's detail, behind Show
    const reason = (detail?.data as { reason?: unknown } | undefined)?.reason;
    throw await withBringer(
      codedError(
        detail?.code ?? 'struct.data.load-failed',
        r.message,
        typeof reason === 'string' ? reason : undefined,
        undefined,
        detail?.data,
      ),
    );
  }
  const result = r.value!;
  for (const i of result.issues) if (isNew(i)) ctx.report(i);
  // what a composed command made it announced itself (a session's open, a MolViewSpec's): left out here
  const own = lc.announced.size
    ? {
        ...result,
        made: result.made.filter((m) => !lc.announced.has(m.ref)),
        structures: result.structures.filter((s) => !lc.announced.has(s)),
      }
    : result;
  const origin = options.scope?.origin ?? options.origin ?? 'person';
  const setsCamera = options.setsCamera || (typeof camera === 'function' ? camera() : camera);
  let outOfView: LoadEvent['outOfView'];
  const frames = ctx.models.behaviors.value.find((b) => b.id === 'camera.behavior.frame-on-load');
  const isEvery = (frames?.params as { when?: string } | undefined)?.when === 'every-load' && frames?.state === 'on';
  if (own.made.length && !first && !setsCamera && isOutOfView(ctx.engine, own.made)) {
    // a person who asked for it means to see it, unless they moved the camera since
    const isAsked = origin === 'person' && !!options.pressed && ctx.engine.canvas3d?.camera.placements === placements;
    outOfView = frames?.state === 'on' && (isAsked || isEvery) ? 'shown' : 'left';
  }
  if (own.made.length && !first && !setsCamera) cameraMoved(outOfView === 'shown' || isEvery);
  if (own.made.length && ctx.events.wants('loaded')) {
    ctx.events.emit(
      'loaded',
      loadEvent(own, { origin, first, camera: setsCamera, ...(outOfView ? { outOfView } : {}) }),
    );
  }
  const without = result.missing ? { leftOut: notRestoredWords(result.missing) } : {};
  const changed = result.made.length > 0 || !!lc.changed;
  const isLeft = outOfView === 'left';
  const message = `${messageOf(result, label)}${isLeft ? '; out of view' : ''}`;
  return { data: isLeft ? { ...result, outOfView: true } : result, changed, message, label, ...without };
}

function merge<R extends LoadResult>(base: R, more: LoadResult): R {
  return {
    ...base,
    made: [...base.made, ...more.made],
    structures: [...base.structures, ...more.structures],
    skipped: [...base.skipped, ...more.skipped],
    issues: [...base.issues, ...more.issues],
    ...(base.missing || more.missing ? { missing: [...(base.missing ?? []), ...(more.missing ?? [])] } : {}),
  };
}

/** Of what is loaded already, the nodes nobody sees: all of it is hidden. */
function unseen({ ctx }: LoadHost, refs: readonly string[]): readonly string[] {
  const { cells } = ctx.engine.state.data;
  return refs.every((ref) => cells.get(ref)?.state.isHidden) ? refs : [];
}

/** Loaded already and hidden: shown again, in the run's step (EC-50). */
async function showAgain(scope: StructGroupScope, refs: readonly string[]) {
  for (const node of refs) {
    const r = await scope.run('scene.set-visibility', { node, visible: true });
    if (!r.ok) throw codedError(r.detail?.code ?? 'struct.data.load-failed', r.message);
  }
}

/** Nothing to load, all of it there: what is hidden is shown, a step of it; else only said. */
async function already(
  { ctx }: LoadHost,
  refs: readonly string[],
  skipped: LoadResult['skipped'],
  what: string,
  signal: AbortSignal,
  options: StructRunOptions,
): Return<LoadResult> {
  if (!refs.length) return nothing(skipped, what);
  const label = `Show ${what}`;
  const r = await ctx.commands.group(label, (scope) => showAgain(scope, refs), undefined, {
    signal: options.signal ?? signal,
  });
  if (!r.ok) throw codedError(r.detail?.code ?? 'struct.data.load-failed', r.message);
  const message = `${what} is loaded already and was hidden: shown again`;
  return { data: { ...Empty, skipped }, changed: true, message, label };
}

/** What an entry load reads: the ids left once those too short, named twice or loaded already are said (`skipped`). */
export function planEntry(h: LoadHost, args: LoadEntryArgs) {
  const { ctx } = h;
  const { config, engine } = ctx;
  const source = config.data.entries[args.source ?? 'pdb'];
  const { ids, dropped } = entryIds(args.ids, config.data.minIdLength);
  const skipped: LoadResult['skipped'][number][] = dropped.map((what) => ({
    what,
    reason: `shorter than ${config.data.minIdLength} characters`,
  }));
  const todo: EntryLocation[] = [];
  const hidden: string[] = [];
  for (const id of ids) {
    // the check refused a server or a file the source lacks
    const at = entryLocation(source, id, args, config.data.providers.pdb)!;
    const same = todo.find((t) => t.url === at.url);
    if (same) skipped.push({ what: id, reason: `the same entry as ${same.id}` });
    else {
      const seen = args.copy || at.index ? [] : (ofUrl(engine, at.url)?.seen ?? []);
      if (seen.length) {
        skipped.push({ what: id, reason: 'loaded already', refs: seen });
        hidden.push(...unseen(h, seen));
      } else todo.push(at);
    }
  }
  // named as the scene names the structure: `pdb_00001cbs` is 1CBS
  const label = (todo.length ? todo.map((t) => t.id) : ids).map((id) => (source.idOf?.(id) ?? id).toUpperCase());
  /** A PDB entry its server does not have: said so, with where else to look; any other failure as it is. */
  const failure = (e: unknown, id: string) => {
    const status = isCodedError(e) ? (e.data as { status?: number } | undefined)?.status : undefined;
    const pdb = (args.source ?? 'pdb') === 'pdb' ? pdbId(id) : undefined;
    if (status !== 404 || !pdb) return e;
    // the other source's own server and file; of several entries none is loaded, so one alone is no answer
    const { provider: _p, variant: _v, encoding: _e, ...rest } = args;
    const params = { ...rest, source: 'pdb-ihm', ids: [pdb] };
    const action = todo.length === 1 ? { label: 'Load from PDB-IHM', command: 'data.load-entry', params } : undefined;
    return entryNotFound(config.data.entries, pdb, args, config.data.providers.pdb, action);
  };
  return { source, ids, skipped, hidden, todo, label: label.join(', '), failure };
}

/**
 * `data.load-entry`: each id by its source's server and file (plugin › Loading › Entries); one loaded already is skipped
 * unless a copy (EC-50, EC-53), as is one named twice (`1cbs, pdb_00001cbs`). An index's id (AlphaFold DB) is read in the step, its file's address checked then.
 */
export async function runEntry(h: LoadHost, args: LoadEntryArgs, signal: AbortSignal, options: StructRunOptions) {
  const { engine } = h.ctx;
  const { source, ids, skipped, hidden, todo, label, failure } = planEntry(h, args);
  if (!todo.length) {
    if (!skipped.length)
      throw codedError('struct.data.source', codeMessage('struct.data.source', { problem: 'no ids' }));
    return already(h, hidden, skipped, ids.join(', '), signal, options);
  }
  return asStep(h, label, signal, options, async (scope, lc) => {
    const there = [...skipped];
    const unshown = [...hidden];
    const files: { id: string; url: string; binary: boolean; label: string }[] = [];
    for (const t of todo) {
      const url = t.index ? await indexedUrl(lc, t.url, t.index, t.id) : t.url;
      const seen = t.index && !args.copy ? (ofUrl(engine, url)?.seen ?? []) : [];
      if (seen.length) {
        there.push({ what: t.id, reason: 'loaded already', refs: seen });
        unshown.push(...unseen(h, seen));
      } else if (files.some((f) => f.url === url)) there.push({ what: t.id, reason: 'named twice' });
      else files.push({ id: t.id, url, binary: t.binary, label: t.label });
    }
    await showAgain(scope, unshown);
    if (unshown.length) lc.changed = true;
    let out: LoadResult = { ...Empty, skipped: there };
    // v5's `asTrajectory`: one trajectory of every entry, read by the mmCIF reader; another source's entries load one
    // by one, said (never silently ignored)
    if (args.asTrajectory && files.length && source.format === 'mmcif') {
      const read = loadAsTrajectory(lc, scope, files, { ...args, label: args.label || label });
      return merge(
        out,
        await read.catch((e) => {
          throw files.length === 1 ? failure(e, files[0].id) : e;
        }),
      );
    }
    if (args.asTrajectory && files.length) {
      const code = 'struct.data.no-trajectory';
      const issue: StructIssue = { code, severity: 'warning', message: codeMessage(code, { source: source.label }) };
      out = { ...out, issues: [...out.issues, issue] };
    }
    for (const f of files) {
      // v5's name of the download ("PDBe: 1tqn (updated cif)")
      const o = { ...args, format: source.format, label: args.label || f.label };
      const read = loadSource(lc, scope, { url: f.url, binary: f.binary }, o);
      out = merge(
        out,
        await read.catch((e) => {
          throw failure(e, f.id);
        }),
      );
    }
    return out;
  });
}

/** `data.load-url`: a URL loaded already is skipped unless a copy (EC-50). */
export async function runUrl(h: LoadHost, args: LoadUrlArgs, signal: AbortSignal, options: StructRunOptions) {
  const seen = args.copy ? [] : (ofUrl(h.ctx.engine, args.url)?.seen ?? []);
  if (seen.length) {
    const what = addressName(h.ctx.config, args.url);
    return already(h, unseen(h, seen), [{ what, reason: 'loaded already', refs: seen }], what, signal, options);
  }
  const name = args.label || addressName(h.ctx.config, args.url);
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

export async function runData(
  h: LoadHost,
  args: LoadDataArgs,
  signal: AbortSignal,
  options: StructRunOptions,
): Return<LoadResult> {
  const read = { ...args, format: args.format ?? DefaultDataFormat };
  const source = { data: args.data, ...(args.binary !== undefined ? { binary: args.binary } : {}) };
  try {
    return await asStep(h, args.label || 'data', signal, options, (scope, lc) => loadSource(lc, scope, source, read));
  } catch (e) {
    // what was not asked for is said to be so
    if (!isCodedError(e) || e.code !== 'struct.data.unreadable' || args.format !== undefined) throw e;
    const formats = h.formats.formats.value.filter((f) => f.category === 'structure').map((f) => f.id);
    const message = `${e.message.replace(/\.?$/, '.')} mmCIF is what data is read as when no format is given: give format, one of ${formats.join(', ')}.`;
    throw codedError(e.code, message, e.detail, e, e.data);
  }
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
  const label = args.label || addressName(h.ctx.config, args.url);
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
  return asStep(h, label, signal, options, work);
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
