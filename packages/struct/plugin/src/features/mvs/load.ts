/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `data.load-mvs`'s run (plugin › Loading › MolViewSpec), a chunk of its own: the source read through the run's own
// assets, an `.mvsx` unzipped with its entries held as `arcp:` assets (the read policy reads only an archive the
// plugin opened), every location the document reads asked once as a file's (`fileScope`), then the runtime's
// `loadMVS` under the file's scope (`runs.narrow`): it validates every snapshot before anything changes (EC-58), fills
// the engine's snapshot list (the story follows it) and shows the chosen step. One step; `loaded` says whether it set
// the camera. An app's document (`document`) goes to `loadMVSDocument` instead: it updates its own cells, no story, and
// is read, with its files, before the run waits for the lane (`beforeMvs`), where a newer update may overtake it.

import { locationName } from '@molstar/core/util/location-name';
import { Color } from '@molstar/core/util/color';
import type { StateObjectCell } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { MVSData } from '@molstar/mvs';
import { loadMVSX } from '@molstar/mvs/components/formats';
import { loadMVS } from '@molstar/mvs/load';
import {
  applyDueMVSDocuments,
  checkMVSDocument,
  loadMVSDocument,
  type MVSDocumentTree,
  mvsDocumentPrefix,
  shownMVSDocument,
} from '@molstar/mvs/load-document';
import { mvsTransformers } from '@molstar/mvs/components/transformers';
import { recordRef } from '@molstar/mvs/document/record';
import { isTooMuchTogether } from '@molstar/model/model/structure';
import { type SelectorIssue, selectorIssueText } from '@molstar/mvs/selectors';
import { mapCustomUrls } from '@molstar/mvs/tree/molstar/custom-urls';
import type { PluginContext } from '@molstar/engine/context';
import type { PreparedRun, RunScope, StructCommandReturn, StructRunOptions } from '../../commands/types.js';
import { lazyEnginePart } from '../../extensions/lazy-part.js';
import { cellRefs, cellVersions, madeSince } from '../../load/made.js';
import { checkFileSize, fileBytes } from '../../load/pipeline.js';
import { asStep } from '../../load/runs.js';
import type { LoadMvsArgs, LoadMvsResult } from '../../load/types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructIssue } from '../../reporting/log.js';
import { redactLocation, redactText } from '../../security/text.js';
import { stepKeys } from '../../session/meta.js';
import type { ComingStory } from '../snapshots/model.js';
import type { StructFeatureContext } from '../../spec.js';
import { mvsRuntimePart } from './runtime-part.js';
import { formatsOf } from '../data-loads/index.js';
import { ensureLookNames } from '../look/index.js';
import { addressName, readScopeOf, securityPartOf } from '../security/index.js';
import { archivesOf } from './archives.js';
import { checkReadAs, type MvsRuntimeSlot } from './index.js';
import { refsOf, themeNamesOf } from './names.js';
import { type HeldFiles, holdFiles } from '../../load/hold.js';
import type { Turn } from './updates.js';

const decoder = new TextDecoder();

/**
 * What the runtime needs on the engine, at the first load: the representations and themes a document names by
 * (`runtime-part.ts`; the ones the plugin has are the same providers, so no conflict) and its engine behavior (its own themes, label representations, ref resolvers), one lazy
 * engine part (plugin › Engine › Lazy parts). Without the registry a document's sizes fall back and its surfaces are
 * not drawn.
 */
export async function ensureRuntime(engine: PluginContext, slot: MvsRuntimeSlot) {
  slot.part ??= lazyEnginePart(engine, async () => mvsRuntimePart(engine));
  await slot.part.ensure();
  slot.transformers ??= mvsTransformers();
}

/** The source's bytes: a URL through the run's own assets (judged by its scope), a file or data its size checked. */
async function bytesOf(
  ctx: StructFeatureContext,
  args: LoadMvsArgs,
  assets: AssetManager | undefined,
  signal: AbortSignal,
) {
  const max = ctx.config.security.bounds.dataFileBytes;
  if (args.url) {
    const w = await ctx.engine.runTask(
      (assets ?? ctx.engine.managers.asset).resolve(Asset.Url(args.url), 'binary', { signal }),
    );
    const bytes = w.data;
    w.dispose();
    checkFileSize(locationName(args.url), bytes.length, max);
    return { bytes, name: args.url };
  }
  if (args.file) return fileBytes(args.file, max);
  const data = args.data!;
  checkFileSize('data', data.length, max);
  return { bytes: typeof data === 'string' ? new TextEncoder().encode(data) : data, name: undefined };
}

const isZip = (b: Uint8Array) => b[0] === 0x50 && b[1] === 0x4b && b[2] === 0x03 && b[3] === 0x04;

/** Every location a document's nodes read (`url` params, Mol*'s in `custom`), resolved against its source; an archive's own left out. */
function locationsOf(data: MVSData, sourceUrl: string | undefined): string[] {
  const out = new Set<string>();
  const add = (v: unknown) => {
    if (typeof v !== 'string') return undefined;
    let at: string;
    try {
      at = new URL(v, sourceUrl).href;
    } catch {
      at = v;
    }
    if (!at.startsWith('arcp:')) out.add(at);
    return v;
  };
  type Node = { params?: Record<string, unknown>; custom?: Record<string, unknown>; children?: unknown[] };
  const visit = (node: Node | undefined) => {
    if (!node) return;
    for (const key of ['url', 'uri']) add(node.params?.[key]);
    // (a background's images, Mol*'s own)
    mapCustomUrls(node.custom, add);
    for (const c of node.children ?? []) visit(c as typeof node);
  };
  const states = data.kind === 'multiple' ? data.snapshots : [data];
  for (const s of states) visit(s.root as never);
  return [...out];
}

/** The step shown first: a snapshot's key or index; default the first. */
function firstIndex(data: MVSData, first: string | number | undefined): number | undefined {
  if (first === undefined) return undefined;
  if (typeof first === 'number') return first;
  const i = keysOf(data).indexOf(first);
  return i < 0 ? undefined : i;
}

/** The steps' keys as the story will have them: one without its own is `step-<n>`. */
const keysOf = (data: MVSData) =>
  stepKeys((data.kind === 'multiple' ? data.snapshots : [data]).map((s) => s.metadata as { key?: string }));

interface RunOf {
  readonly signal: AbortSignal;
  readonly options: StructRunOptions;
  readonly assets?: AssetManager;
}

/** A source read and parsed, with whose reads its addresses are. */
interface ReadMvs {
  readonly data: MVSData;
  /** As it came, to be kept by whoever asked for it. */
  readonly file: () => File;
  readonly sourceUrl?: string;
  readonly scope: RunScope;
  /** Of an app's document: checked and converted, and what it was read from, when that is all of it. */
  readonly checked?: MVSDocumentTree;
  readonly source?: string | Uint8Array;
  /** Its archive's files are the scene's from now on, or go. */
  close(): void;
}

/** The source read, parsed, and its locations judged once for all of it: nothing changes. */
async function readMvs(
  ctx: StructFeatureContext,
  args: LoadMvsArgs,
  runtime: MvsRuntimeSlot,
  run: RunOf,
): Promise<ReadMvs> {
  const { engine, config } = ctx;
  const { document, readAs } = args;
  checkReadAs(args, run.options);
  // (what is kept of the bytes, for a document and a Download, which the app may write over later: as they are now)
  const source = args.data instanceof Uint8Array ? args.data.slice() : args.data;
  const { bytes, name } = await bytesOf(
    ctx,
    source ? ({ ...args, data: source } as LoadMvsArgs) : args,
    run.assets,
    run.signal,
  );
  await ensureRuntime(engine, runtime);
  const security = securityPartOf(config);
  let data: MVSData;
  let sourceUrl = args.url;
  let close = () => {};
  if (isZip(bytes)) {
    const read = await engine.runTask(
      Task.create('Read MVSX', (rt) =>
        // (`MvsxArchives` lets go of the files of those before)
        loadMVSX(engine, rt, bytes as Uint8Array<ArrayBuffer>, { doNotClearAssets: true, addressByFile: !!document }),
      ),
    );
    data = read.mvsData;
    sourceUrl = read.sourceUrl;
    // the archive's own entries read as the file's: this archive only, never another `arcp:`
    close = archivesOf(ctx, runtime).opened([read.sourceUrl, ...read.urls]);
  } else {
    try {
      const text = decoder.decode(bytes);
      // (one an app writes itself may leave its version out: nothing to print)
      const own = document ? (JSON.parse(text) as MVSData) : undefined;
      data = own && !own.metadata?.version ? own : MVSData.fromMVSJ(text);
      const states = data?.kind === 'multiple' ? data.snapshots : [data];
      if (!Array.isArray(states) || !states.length || states.some((s) => !s?.root))
        throw new Error('there is no scene in it. A scene has a `root`, a story a `root` in each of its `snapshots`');
    } catch (e) {
      throw codedError('struct.mvs.invalid', `Not a MolViewSpec: ${(e as Error).message}`);
    }
  }
  try {
    if (document && data.kind === 'multiple') {
      const code = 'struct.mvs.document-story';
      const count = data.snapshots.length;
      throw codedError(code, codeMessage(code, { count: String(count) }), undefined, undefined, { count });
    }
    const checked = document ? checkedDocument(engine, data, sourceUrl, readAs === 'host') : undefined;
    // every location asked once for the whole file, before anything changes (plugin › Security › Files); an app's own
    // document read as its caller says has no file to ask for
    let scope: RunScope = readAs ? { origin: readAs } : { origin: 'file' };
    const locations = readAs ? [] : locationsOf(data, sourceUrl);
    if (security && locations.length) {
      scope = await security.fileScope(
        locations.map((location) => ({ location, what: 'MolViewSpec' })),
        { ...(name ? { file: name } : {}), signal: run.signal },
      );
    }
    return {
      data,
      file: () => fileOf(bytes, name),
      ...(sourceUrl ? { sourceUrl } : {}),
      scope,
      close,
      ...(checked ? { checked } : {}),
      // (an archive's files, an address's text may be others the next time)
      ...(args.data && !isZip(bytes) ? { source } : {}),
    };
  } catch (e) {
    close();
    throw e;
  }
}

/** A document as it came: named by its own name where that says what it is. */
function fileOf(bytes: Uint8Array, name: string | undefined): File {
  const kind = isZip(bytes) ? 'mvsx' : 'mvsj';
  const own = name ? locationName(name) : '';
  const type = kind === 'mvsx' ? 'application/zip' : 'application/json';
  return new File([bytes as BlobPart], own.toLowerCase().endsWith(`.${kind}`) ? own : `story.${kind}`, { type });
}

function checkedDocument(
  engine: PluginContext,
  data: MVSData,
  sourceUrl: string | undefined,
  isOwn: boolean,
): MVSDocumentTree {
  try {
    return checkMVSDocument(engine, data, sourceUrl, isOwn);
  } catch (e) {
    const code = 'struct.mvs.invalid';
    throw codedError(code, codeMessage(code, { message: redactText((e as Error).message) }));
  }
}

/** The addresses of the files a document (of a story, its step `first`) reads by its `download`s, as the engine's cells name them. */
function filesOf(read: ReadMvs, first = 0): Set<string> {
  const out = new Set<string>();
  const visit = (node: { kind?: string; params?: { url?: unknown }; children?: unknown[] }) => {
    const url = node.params?.url;
    if (node.kind === 'download' && typeof url === 'string') {
      let at = url;
      try {
        at = read.sourceUrl ? new URL(url, read.sourceUrl).href : url;
      } catch {
        // (as written: the read says what is wrong with it)
      }
      if (!at.startsWith('arcp:')) out.add(at);
    }
    for (const c of node.children ?? []) visit(c as typeof node);
  };
  if (read.data.kind !== 'multiple') visit(read.data.root as never);
  else visit(read.data.snapshots[first]?.root as never);
  return out;
}

/** The files the document's cells have, or tried to read (`retry`: those that failed are read again). */
function filesThere(engine: PluginContext, document: string, retry: boolean): Set<string> {
  const out = new Set<string>();
  const prefix = mvsDocumentPrefix(document);
  for (const [ref, cell] of engine.state.data.cells) {
    if (!ref.startsWith(prefix) || (retry && cell.status === 'error')) continue;
    const url = (cell.transform.params as { url?: string | Asset.Url } | undefined)?.url;
    if (url) out.add(Asset.getUrl(url));
  }
  return out;
}

/** The camera a document names, with what it is under. */
function cameraOf(data: MVSData): string {
  const out: unknown[] = [];
  type AnyNode = { kind?: string; params?: object; custom?: object; ref?: string; children?: AnyNode[] };
  const visit = (node: AnyNode, above: readonly unknown[]) => {
    const { kind, params, custom, ref } = node;
    const path = [...above, [kind, params ?? null, custom ?? null, ref ?? null]];
    if (kind === 'camera' || kind === 'focus') out.push(path);
    for (const c of node.children ?? []) visit(c, path);
  };
  if (data.kind !== 'multiple') visit(data.root as AnyNode, []);
  return out.length ? JSON.stringify(out) : '';
}

/** An update of a document, read; its files held and its turn come, or gone. */
class PreparedDocument implements PreparedRun {
  /** It wrote what it says; its run may still fail. */
  hasWritten = false;
  /** Its run left the lane to a newer one, whose fate is not known. */
  madeWay = false;
  files: HeldFiles | undefined;
  constructor(
    readonly read: ReadMvs,
    readonly turn: Turn,
    /** Its files, read for `retry` or not. */
    private readonly hold: (retry: boolean) => HeldFiles,
  ) {}

  /** Until its files are there and no newer one stands for it, or one was applied. */
  async wait(signal: AbortSignal): Promise<void> {
    const { turn } = this;
    try {
      while (!turn.isOvertaken) {
        signal.throwIfAborted();
        const { newer } = turn;
        if (newer) {
          const { files } = this;
          files?.drop(newer.files);
          await turn.change(signal);
          // (what was stopped is read again if it goes on)
          if (files?.isPartial && !turn.isOvertaken && !turn.newer) this.letGo();
          continue;
        }
        this.files ??= this.hold(!!turn.wishes.retry);
        const { files } = this;
        const others = new AbortController();
        await Promise.race([files.done, turn.change(AbortSignal.any([signal, others.signal]))]);
        others.abort();
        if (files.isDone && !turn.newer) break;
      }
      signal.throwIfAborted();
    } catch (e) {
      this.files?.drop(new Set());
      throw e;
    }
  }

  async again(signal: AbortSignal): Promise<boolean> {
    if (!this.madeWay) return false;
    this.madeWay = false;
    await this.wait(signal);
    return !this.turn.isOvertaken;
  }

  private letGo() {
    this.files?.dispose();
    this.files = undefined;
  }

  dispose(ok = false) {
    this.letGo();
    this.turn.end(ok && this.hasWritten);
    this.read.close();
  }
}

/**
 * What an update of a document does before it waits for the lane (plugin › Loading › MolViewSpec › A document of an
 * app): it is read and checked, and its files are read, unless a newer one stands for it. The lane is then short.
 */
export async function beforeMvs(
  ctx: StructFeatureContext,
  args: LoadMvsArgs,
  runtime: MvsRuntimeSlot,
  run: RunOf,
  turn: Turn,
): Promise<PreparedRun> {
  const read = await readMvs(ctx, args, runtime, run);
  const all = filesOf(read);
  const assets = securityPartOf(ctx.config)?.assets?.forScope(readScopeOf(read.scope)!) ?? ctx.engine.managers.asset;
  const prepared = new PreparedDocument(read, turn, (retry) => {
    const there = filesThere(ctx.engine, args.document!, retry);
    return holdFiles(ctx.engine, assets, new Set([...all].filter((url) => !there.has(url))));
  });
  try {
    run.signal.throwIfAborted();
    turn.ready({ files: all, camera: cameraOf(read.data) });
    await prepared.wait(run.signal);
    return prepared;
  } catch (e) {
    prepared.dispose();
    throw e;
  }
}

/** A MolViewSpec that is no document of an app, read with the files of the step it shows (plugin › Loading). */
class PreparedScene implements PreparedRun {
  constructor(
    readonly read: ReadMvs,
    readonly files: HeldFiles,
    /** It is told no more as what comes. */
    private readonly told?: () => void,
  ) {}
  dispose() {
    this.told?.();
    this.files.dispose();
    this.read.close();
  }
}

/** What a document tells, before its scene. */
function comingOf({ data, sourceUrl }: ReadMvs, first: number): ComingStory {
  const states = data.kind === 'multiple' ? data.snapshots : [data];
  const keys = keysOf(data);
  const steps = states.map(({ metadata }, i) => {
    const { title, description } = metadata as { title?: string; description?: string };
    return { key: keys[i], title: title ?? '', description: description ?? '' };
  });
  return {
    ...(data.metadata.title ? { title: data.metadata.title } : {}),
    steps,
    first,
    ...(sourceUrl ? { sourceUrl } : {}),
  };
}

export async function beforeScene(
  ctx: StructFeatureContext,
  args: LoadMvsArgs,
  runtime: MvsRuntimeSlot,
  run: RunOf,
): Promise<PreparedRun> {
  const read = await readMvs(ctx, args, runtime, run);
  const assets = securityPartOf(ctx.config)?.assets?.forScope(readScopeOf(read.scope)!) ?? ctx.engine.managers.asset;
  const first = firstIndex(read.data, args.firstSnapshot) ?? 0;
  const files = holdFiles(ctx.engine, assets, filesOf(read, first));
  const story = ctx.models.snapshots as StructFeatureContext['models']['snapshots'] | undefined;
  // (added to a story, it is not what is told next)
  const told = args.snapshots === 'append' ? undefined : story?.comes(comingOf(read, first));
  const prepared = new PreparedScene(read, files, told);
  const stop = () => files.drop(new Set());
  run.signal.addEventListener('abort', stop, { once: true });
  if (run.signal.aborted) stop();
  await files.done;
  run.signal.removeEventListener('abort', stop);
  if (!run.signal.aborted) return prepared;
  prepared.dispose();
  throw run.signal.reason;
}

/** What each document said last, to answer the same again at once (plugin › Loading › MolViewSpec › The same again). */
interface Shown {
  readonly source: string | Uint8Array;
  readonly options: string;
  /** Whether the plugin still shows it, with nothing failed or due. */
  isShown(): boolean;
}
const optionsOf = (a: LoadMvsArgs) => JSON.stringify([a.readAs ?? null, a.extensions ?? null]);

function isSame(a: string | Uint8Array, b: string | Uint8Array | undefined): boolean {
  if (typeof a === 'string' || typeof b !== 'object') return a === b;
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}

const AllShown = new WeakMap<MvsRuntimeSlot, Map<string, Shown>>();

function rememberShown(
  engine: PluginContext,
  slot: MvsRuntimeSlot,
  args: LoadMvsArgs,
  read: ReadMvs,
  isWhole: boolean,
) {
  let all = AllShown.get(slot);
  if (!all) {
    const map = (all = new Map<string, Shown>());
    AllShown.set(slot, map);
    slot.forget = (ref) => {
      for (const document of map.keys()) if (recordRef(mvsDocumentPrefix(document)) === ref) map.delete(document);
    };
    slot.shown = (a) => {
      const last = map.get(a.document!);
      if (!last || a.retry || a.camera || slot.updates.isBusy(a.document!)) return undefined;
      if (!isSame(last.source, a.data) || last.options !== optionsOf(a) || !last.isShown()) return undefined;
      return { changed: false, data: Nothing, message: 'MolViewSpec: no change' };
    };
  }
  const document = args.document!;
  const isShown = isWhole && read.source ? shownMVSDocument(engine, document) : undefined;
  if (isShown) all.set(document, { source: read.source!, options: optionsOf(args), isShown });
  else all.delete(document);
}

/** What the documents say of a canvas that came after them. */
export const applyDue = applyDueMVSDocuments;

/** The look's own background, where another is shown over it (a page's). */
export function backgroundBehind({ models }: StructFeatureContext): number | undefined {
  const canvas = models.canvas as StructFeatureContext['models']['canvas'] | undefined;
  return canvas?.shownBackground().value === undefined ? undefined : canvas.committedLook().value.background.color;
}

/** Whom each document was read as last. */
const ReadLast = new WeakMap<MvsRuntimeSlot, Map<string, string>>();

/**
 * A document's cells that are not its own under `scope` (plugin › Loading › A document of an app, Whose reads): what an
 * update before read by a wider right is read again, so refused; what was refused then is asked again.
 */
function readAgain(ctx: StructFeatureContext, slot: MvsRuntimeSlot, document: string, scope: RunScope) {
  let last = ReadLast.get(slot);
  if (!last) ReadLast.set(slot, (last = new Map()));
  const isSame = (last.get(document) ?? scope.origin) === scope.origin;
  last.set(document, scope.origin);
  const security = securityPartOf(ctx.config);
  if (isSame || !security) return undefined;
  return (cell: StateObjectCell) =>
    cell.status === 'error' ? !!cell.errorText?.startsWith('SecurityRefusal') : !security.mayRead(cell, scope);
}

/** Why a node failed, with the address it reads. */
function whyFailed(engine: PluginContext, ref: string, error: string): string {
  const message = redactText(error.replace(/^(?:\w*(?:Error|Refusal): )+/, ''));
  const url = (engine.state.data.cells.get(ref)?.transform.params as { url?: string | Asset.Url } | undefined)?.url;
  const at = url ? redactLocation(Asset.getUrl(url)) : '';
  return !at || at === 'data:…' || message.includes(at) ? message : `${at}: ${message}`;
}

/** Why a file's address is refused here, and what the page that wrote it says. */
function readsAsFile(engine: PluginContext, ref: string): string {
  const url = (engine.state.data.cells.get(ref)?.transform.params as { url?: string | Asset.Url } | undefined)?.url;
  let isHere = false;
  try {
    const page = globalThis.document?.baseURI;
    isHere = !!page && !!url && new URL(Asset.getUrl(url), page).origin === new URL(page).origin;
  } catch {
    // (no address at all: the message says so)
  }
  const why = isHere ? "This one is on the page's server, but outside the page's folder. " : '';
  return `${why}A document reads as a file: what is in the page's own folder, and public https: addresses. If the page wrote it, say so: { readAs: 'host' }`;
}

function selectorIssue(issue: SelectorIssue): StructIssue {
  const code = 'struct.mvs.selector-field';
  const message = codeMessage(code, { problem: redactText(selectorIssueText(issue)) });
  // (`at` is beside `component` in the same event)
  const hint = "A pick's `component` is a selector as it is: `selector: e.component`";
  return { code, severity: 'warning', message, ...(issue.isPlace ? { hint } : {}) };
}

/**
 * What failed in the scene there is, removed: a node of the next one that says the same (its version is its params') would
 * be taken over as it is, failed, and a story opened again for a file it missed would not ask for it.
 */
async function letGoOfFailed({ state }: PluginContext) {
  const { cells } = state.data;
  const failed = [...cells.values()].filter(
    (c) => c.status === 'error' && cells.get(c.transform.parent)?.status !== 'error',
  );
  if (!failed.length) return;
  const update = state.data.build();
  for (const c of failed) update.delete(c.transform.ref);
  await update.commit({ doNotLogTiming: true });
}

const Nothing: LoadMvsResult = { made: [], structures: [], skipped: [], issues: [] };

/** What the values in a document name that is not there, or cannot be read (plugin › Loading › Refs that find nothing). */
function unresolvedRefs(engine: PluginContext, data: unknown): StructIssue[] {
  const unresolved = engine.state.data.unresolvedNames();
  if (!unresolved.length) return [];
  const refs = refsOf(data);
  const code = 'struct.mvs.ref-unresolved';
  // (a ref nothing has, once for all that name it)
  const seen = new Set<string>();
  return unresolved
    .filter((n) => refs.has(n.name) && !(n.why === 'none' && seen.size === seen.add(n.name).size))
    .map((n) => ({
      code,
      severity: 'warning',
      message: codeMessage(code, { problem: redactText(n.message) }),
      source: n.ref,
    }));
}

export async function loadMvs(
  ctx: StructFeatureContext,
  args: LoadMvsArgs,
  runtime: MvsRuntimeSlot,
  run: RunOf,
): Promise<StructCommandReturn<LoadMvsResult>> {
  const { engine, config } = ctx;
  const formats = formatsOf(config)!;
  const { document } = args;
  const label = (args.url ? addressName(config, args.url) : args.file?.name) || 'MolViewSpec';
  const prepared = run.options.prepared instanceof PreparedDocument ? run.options.prepared : undefined;
  if (prepared && (prepared.turn.isOvertaken || prepared.turn.newer)) {
    // (for now, if the newer one's fate is not known: `again`)
    prepared.madeWay = !prepared.turn.isOvertaken;
    return {
      data: { ...Nothing, overtaken: true },
      changed: false,
      message: `${label}: a newer update took its place`,
    };
  }
  const scene = run.options.prepared instanceof PreparedScene ? run.options.prepared : undefined;
  /** Of an app's document: what the update did, known once it ran. */
  let updated = { changed: false, camera: false };
  /** Its issues that are not news: what failed before and does still. */
  const known = new Set<StructIssue>();
  const { signal } = run;
  const result = await asStep(
    { ctx, formats },
    label,
    signal,
    run.options,
    async (): Promise<LoadMvsResult> => {
      const read = (prepared ?? scene)?.read ?? (await readMvs(ctx, args, runtime, run));
      try {
        const { data, sourceUrl, scope } = read;
        // the themes it names by `molstar_color_theme_name`, which the runtime leaves to the app: registered through the
        // look before its snapshots are made (plugin › Themes › On demand), else the registry's default draws them
        const missing = await ensureLookNames(config, themeNamesOf(data));
        // its camera and what it draws with are the canvas's: one being made is waited for, the file read meanwhile
        await ctx.canvasMade(signal);
        // a name it could not register is drawn with the registry's default: said on the load
        const code = 'struct.mvs.names-missing' as const;
        const issues: StructIssue[] = missing.length
          ? [{ code, severity: 'warning', message: codeMessage(code, { names: missing.join(', ') }) }]
          : [];
        if (document) {
          const refs = cellRefs(engine);
          const { retry, camera } = prepared?.turn.wishes ?? args;
          const security = securityPartOf(config);
          const assets = security?.assets;
          const again = readAgain(ctx, runtime, document, scope);
          const work = () =>
            ctx.runs.narrow(scope, () =>
              loadMVSDocument(engine, data, {
                document,
                signal,
                ...(camera ? { camera } : {}),
                ...((args.extensions ?? config.mvs.extensions) ? {} : { extensions: [] }),
                ...(sourceUrl ? { sourceUrl } : {}),
                ...(retry ? { retry: true } : {}),
                ...(again ? { again } : {}),
                isOwn: args.readAs === 'host',
                ...(args.structuresApart ? { structuresApart: true } : {}),
                ...(read.checked ? { checked: read.checked } : {}),
                ...(assets ? { reading: assets.whileSaid } : {}),
                ...(security ? { owners: security.canvas } : {}),
                background: () => backgroundBehind(ctx),
              }),
            );
          const unresolvedBefore = new Set(unresolvedRefs(engine, data).map((i) => i.message));
          const r = await (prepared?.files && assets ? assets.withFailed(prepared.files.failed, work) : work());
          updated = r;
          // (the queries left out for the others of the load are said once)
          const together = r.failed.filter((f) => isTooMuchTogether(f.message));
          for (const f of r.failed) {
            if (together.indexOf(f) > 0) continue;
            const failed = 'struct.mvs.node-failed';
            const others = together[0] === f && together.length > 1 ? `${together.length} nodes: ` : '';
            const message = codeMessage(failed, { message: others + whyFailed(engine, f.ref, f.message) });
            // the one refusal its app can answer: whose word the document is
            const isRefused =
              !args.readAs && f.message.startsWith('SecurityRefusal') && !/the scheme (?!http:)/.test(f.message);
            const issue: StructIssue = {
              code: failed,
              severity: 'warning',
              message,
              ...(isRefused ? { hint: readsAsFile(engine, f.ref) } : {}),
              source: f.ref,
            };
            issues.push(issue);
            if (!f.isNew) known.add(issue);
          }
          for (const issue of unresolvedRefs(engine, data)) {
            issues.push(issue);
            if (unresolvedBefore.has(issue.message)) known.add(issue);
          }
          issues.push(...r.selectors.map(selectorIssue));
          for (const selector of r.empty) {
            const nothing = 'struct.mvs.selects-nothing';
            const message = codeMessage(nothing, { selector: redactText(selector) });
            // (one of MolViewSpec's own words has no numbers to be wrong)
            const hint = selector.endsWith("'")
              ? 'The structure has none'
              : "Look at the chain and the numbers: `auth_` fields are the author's, `label_` ones the file's. A click tells both";
            issues.push({ code: nothing, severity: 'warning', message, hint });
          }
          for (const g of r.guesses) {
            const twins = 'struct.mvs.document-twins';
            const from = g.url ? ` from ${addressName(config, g.url)}` : '';
            const message = codeMessage(twins, { what: `${g.kind.replaceAll('_', ' ')} nodes${from}` });
            issues.push({ code: twins, severity: 'warning', message });
          }
          rememberShown(engine, runtime, args, read, !issues.length && !r.due);
          // (a node that failed made nothing, nor what is below it)
          const isThere = (ref: string) => !!engine.state.data.cells.get(ref)?.obj;
          const { made, structures } = madeSince(engine, refs);
          return {
            made: made.filter((m) => isThere(m.ref)),
            structures: structures.filter(isThere),
            skipped: [],
            issues,
          };
        }
        const before = cellVersions(engine);
        const index = firstIndex(data, args.firstSnapshot);
        const extensions = args.extensions ?? config.mvs.extensions;
        const policy = securityPartOf(config)?.assets;
        // (what a reader has over the look is no part of the document's steps)
        const canvasProps = (ctx.models.canvas as typeof ctx.models.canvas | undefined)?.lookProps();
        const show = () =>
          loadMVS(engine, data, {
            ...(canvasProps ? { canvasProps } : {}),
            appendSnapshots: args.snapshots === 'append',
            keepCamera: args.camera === 'keep',
            keepCameraOrientation: args.camera === 'orientation',
            ...(extensions ? {} : { extensions: [] }),
            ...(sourceUrl ? { sourceUrl } : {}),
            ...(index !== undefined ? { defaultSnapshotIndex: index } : {}),
            doNotReportErrors: true,
            ...(args.background !== undefined ? { defaultBackground: Color(args.background) } : {}),
            ...(args.partial ? { keepErrors: true } : {}),
            isOwn: args.readAs === 'host',
            onSelectorIssue: (i) => void issues.push(selectorIssue(i)),
          });
        // (what could not be read ahead is not asked for again)
        await ctx.runs.narrow(scope, async () => {
          await ctx.runs.replacing();
          await letGoOfFailed(engine);
          await (scene && policy ? policy.withFailed(scene.files.failed, show) : show());
        });
        // a cell the runtime could not make (a read the policy refused, a file that does not parse) fails the load:
        // nothing half-built (EC-51), unless the caller takes what there is
        const { cells } = engine.state.data;
        for (const [ref, cell] of cells) {
          if (before.get(ref) === cell.transform.version || cell.status !== 'error') continue;
          if (args.partial) {
            // (what is below it failed with it: said once)
            if (cells.get(cell.transform.parent)?.status === 'error') continue;
            const failed = 'struct.mvs.node-failed' as const;
            const message = codeMessage(failed, { message: whyFailed(engine, ref, cell.errorText ?? 'a cell failed') });
            issues.push({ code: failed, severity: 'warning', message, source: ref });
            continue;
          }
          const code = 'struct.data.load-failed';
          throw codedError(code, codeMessage(code, { message: redactText(cell.errorText ?? 'a cell failed') }));
        }
        issues.push(...unresolvedRefs(engine, data));
        const story = ctx.models.snapshots as StructFeatureContext['models']['snapshots'] | undefined;
        story?.brought(data.metadata?.title, args.snapshots === 'append', args.partial);
        // the step shown is the whole scene (its refs are the document's, rebuilt in place): all of it is what it made
        const { made, structures } = madeSince(engine, new Set());
        const isThere = (ref: string) => !!cells.get(ref)?.obj;
        return {
          made: args.partial ? made.filter((m) => isThere(m.ref)) : made,
          structures: args.partial ? structures.filter(isThere) : structures,
          skipped: [],
          issues,
          file: read.file,
        };
      } finally {
        if (!prepared && !scene) read.close();
      }
    },
    document ? () => updated.camera : (args.camera ?? 'apply') !== 'keep',
    (issue) => !known.has(issue),
  );
  if (prepared) prepared.hasWritten = true;
  // an update that only recolors makes nothing new, and is a change; one shown whole always is (it may show nothing)
  return { ...result, changed: document ? updated.changed : true };
}
