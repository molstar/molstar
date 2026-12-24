/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The load pipeline (plugin › Loading): a source read into the engine's tree through its asset manager (the read
// policy judges each read by the lane run's scope, plugin › Security › Origins), its format detected, then built in the
// run's one step: a structure with its hierarchy and representation preset, anything else with its reader's visuals. A
// format another command opens (a session, MolViewSpec) goes to that command. Loaded at the first load: a plugin that
// never loads carries none of it.

import type { StateBuilder, StateObject, StateObjectSelector, StateTransformer } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { Asset } from '@molstar/core/util/assets';
import { Sniffable } from '@molstar/core/util/sniffable';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { Download, DownloadBlob } from '@molstar/engine/state/transforms/data/fetch';
import type { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import {
  CustomModelProperties,
  CustomStructureProperties,
  ModelFromTrajectory,
  StructureFromModel,
  TrajectoryFromModelAndCoordinates,
} from '@molstar/engine/state/transforms/structure/hierarchy';
import { ModelSymmetry } from '@molstar/model/formats/structure/property/symmetry';
import type { Model } from '@molstar/model/model/structure';
import type { StructCommandManager, StructGroupScope } from '../commands/table.js';
import type { StructRunOptions } from '../commands/types.js';
import type { StructPluginConfig } from '../config.js';
import { engineMessage } from '../engine/errors.js';
import type { StructSceneModel } from '../models/scene.js';
import type { Ref } from '../models/scene-types.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError, isCodedError } from '../reporting/errors.js';
import { checkBound } from '../security/bounds.js';
import type { StructIssue } from '../reporting/log.js';
import { securityPartOf } from '../features/security/index.js';
import { redactLocation, redactText } from '../security/text.js';
import { cellRefs, madeSince } from './made.js';
import type { FormatRegistry } from './registry.js';
import type { ExtensionsPort } from '../extensions/types.js';
import type { StructPreset } from '../features/look/presets.js';
import { HierarchyPresets } from './types.js';
import type {
  LoadFile,
  LoadResult,
  PresetChoice,
  RegisteredFormat,
  StructureLoadOptions,
  TrajectorySource,
} from './types.js';

/** What one load runs on: the engine, the registry, the commands (to compose others in its group), its run. */
export interface LoadContext {
  readonly engine: PluginContext;
  readonly config: StructPluginConfig;
  readonly formats: FormatRegistry;
  readonly commands: StructCommandManager;
  /** The scene: what a load built, derived before the preset reads it. */
  readonly scene?: StructSceneModel;
  readonly signal: AbortSignal;
  readonly options: StructRunOptions;
  /**
   * The cells a command the load composed made (a session's open, a MolViewSpec's): that command emitted its own
   * `loaded`, so the load's leaves them out of its own.
   */
  readonly announced: Set<Ref>;
  /** The extension host: a file of a lazy owner's format loads that owner first (EC-54). */
  readonly extensions?: Pick<ExtensionsPort, 'load'>;
  /** The preset catalog (the look's): an extension's hierarchy preset a load names (plugin › Loading › Hierarchy). */
  readonly presets?: { get(id: string): StructPreset | undefined };
}

/** A source, one of three (EC-244). */
export type Source =
  | { readonly url: string; readonly binary?: boolean | 'auto' }
  | { readonly data: string | Uint8Array; readonly binary?: boolean; readonly name?: string }
  | { readonly file: LoadFile };

const DownloadId = 'ms-plugin.download';

/** A file's size, before anything of it is read. */
const sizeOf = (file: LoadFile) => (file.bytes instanceof Uint8Array ? file.bytes.length : (file as File).size);

/** `size` past `config.security.bounds.dataFileBytes`: refused before anything is allocated (plugin › Security › Bounds). */
export function checkFileSize(what: string, size: number, maxBytes: number) {
  const refused = checkBound(what, size, maxBytes);
  if (refused) throw refused;
}

/**
 * A file's name and bytes, its size checked first; a DOM `File` read once. A DOM `File` has a `bytes()` method of its
 * own: told apart by the bytes being there.
 */
export async function fileBytes(file: LoadFile, maxBytes: number): Promise<{ name: string; bytes: Uint8Array }> {
  checkFileSize(file.name, sizeOf(file), maxBytes);
  if (file.bytes instanceof Uint8Array) return { name: file.name, bytes: file.bytes };
  return { name: file.name, bytes: new Uint8Array(await (file as File).arrayBuffer()) };
}

/** A file's first `n` bytes only (what detection sniffs), its size checked first. */
export async function fileHead(file: LoadFile, n: number, maxBytes: number): Promise<Uint8Array> {
  checkFileSize(file.name, sizeOf(file), maxBytes);
  if (file.bytes instanceof Uint8Array) return file.bytes.subarray(0, n);
  return new Uint8Array(await (file as File).slice(0, n).arrayBuffer());
}

/** The name detection reads: a URL's path, a file's name, data's given name. */
export function nameOf(source: Source): string | undefined {
  if ('url' in source) return source.url.split(/[?#]/)[0];
  if ('file' in source) return source.file.name;
  return source.name;
}

/** Base64 text to bytes (`data.load-data` with `binary: true`), its decoded size checked before decoding. */
export function fromBase64(text: string, maxBytes: number): Uint8Array {
  checkFileSize('base64 data', Math.floor((text.length * 3) / 4), maxBytes);
  const bin = atob(text.replace(/\s+/g, ''));
  const out = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
  return out;
}

/**
 * A URL a `download` cell reads already and something was made of (EC-50): its ref, else none. A bare data node
 * (`data.download`'s, nothing read from it) is not a load of it.
 */
export function loadedUrl(engine: PluginContext, url: string): Ref | undefined {
  const { tree } = engine.state.data;
  for (const [ref, cell] of engine.state.data.cells) {
    if (cell.transform.transformer.id !== DownloadId || !tree.children.get(ref)?.size) continue;
    const p = (cell.transform.params as { url?: string | Asset.Url }).url;
    if ((typeof p === 'string' ? p : p?.url) === url) return ref;
  }
  return undefined;
}

/** The read policy's answer for a URL by the run's origin, before reading (plugin › Security › Policy). */
function refusalOf(ctx: LoadContext, url: string) {
  return readRefusal(ctx.config, ctx.options, url);
}

/**
 * The read policy's refusal of a URL by a run's origin, its own code and reason (undefined: allowed): what a load and
 * any command that reads a URL it was given (a particle target's) ask before reading.
 */
export function readRefusal(config: StructPluginConfig, options: StructRunOptions, url: string) {
  const policy = securityPartOf(config)?.assets;
  if (!policy) return undefined;
  const origin = options.scope?.origin ?? options.origin ?? 'person';
  const j = policy.check(url, origin === 'script' ? 'person' : origin);
  if (j.allowed) return undefined;
  return codedError(j.code, `${redactLocation(url)}: ${j.reason}`, undefined, undefined, { reason: j.reason });
}

/** `struct.data.load-failed` with what was read and why it failed (addresses redacted). */
function loadFailed(what: string | undefined, why: string) {
  const code = 'struct.data.load-failed';
  return codedError(code, codeMessage(code, { message: redactText(what ? `${what}: ${why}` : why) }));
}

/** A read outside a cell that failed, as the load's: a refusal keeps its code, a cancel is no failure. */
const readFailed = (ctx: LoadContext, what: string) => (e: unknown) => {
  throw isCodedError(e) || Task.isAbort(e) || ctx.signal.aborted ? e : loadFailed(what, engineMessage(e));
};

/** What a read is called in its failure: its label, else its file's name, never the query. */
const calledOf = (url: string, label?: string) => label || nameOf({ url })?.split('/').pop() || url;

/**
 * A cell that reads (a download) committed: the engine takes back one that fails, and why with it, so the reason is
 * heard as the cell fails. A failure is the load's, naming what was read; a read stopped at the policy's bound says the
 * bound's reason, as the policy worded it.
 */
async function read<T extends StateObject>(
  ctx: LoadContext,
  cell: StateBuilder.To<T, any>,
  what: string,
  url?: string,
): Promise<StateObjectSelector<T>> {
  let why: string | undefined;
  const heard = ctx.engine.state.data.events.cell.stateUpdated.subscribe((e) => {
    if (e.ref === cell.ref && e.cell.status === 'error') why = e.cell.errorText;
  });
  let s: StateObjectSelector<T>;
  try {
    s = await cell.commit({ revertOnError: true });
  } finally {
    heard.unsubscribe();
  }
  if (s?.cell && s.cell.status !== 'error' && s.cell.obj) return s;
  const stopped = url !== undefined ? securityPartOf(ctx.config)?.assets?.refusalOf(url) : undefined;
  if (stopped) throw codedError(stopped.code, redactText(stopped.message));
  // the engine's text of an error carries its class ("HttpStatusError: Download failed …")
  throw loadFailed(what, why?.replace(/^(?:\w*Error: )+/, '') || 'nothing was read');
}

/** The engine's download as the tree's root child (its data builder's), read as above. */
const download = (ctx: LoadContext, params: StateTransformer.Params<Download>, url: string) =>
  read<SO.Data.Binary | SO.Data.String | SO.Data.Response>(
    ctx,
    ctx.engine.state.data.build().toRoot().apply(Download, params),
    calledOf(url, params.label),
    url,
  );

const maxBytesOf = (ctx: LoadContext) => ctx.config.security.bounds.dataFileBytes;

/** Data as given, its size checked: base64 decoded once (`binary: true`). */
function dataOf(ctx: LoadContext, source: { data: string | Uint8Array; binary?: boolean }): string | Uint8Array {
  if (typeof source.data === 'string' && source.binary) return fromBase64(source.data, maxBytesOf(ctx));
  checkFileSize('data', source.data.length, maxBytesOf(ctx));
  return source.data;
}

/**
 * Text given for a binary format (a pasted map without Base64): refused in words before any reader sees it, as its
 * reader would fail on the tree's text node with the engine's words (plugin › Loading › Formats).
 */
export function refuseTextForBinary(source: Source, format: RegisteredFormat): void {
  if (!('data' in source) || typeof source.data !== 'string' || source.binary || !format.binary) return;
  const code = 'struct.data.text-for-binary';
  throw codedError(code, codeMessage(code, { format: format.label }), undefined, undefined, { format: format.id });
}

/** The data cell of a source, read through the engine (its asset manager, judged by the lane run's scope). */
export async function dataCell(
  ctx: LoadContext,
  source: Source,
  format: RegisteredFormat | undefined,
  label: string | undefined,
): Promise<StateObjectSelector<SO.Data.Binary | SO.Data.String | SO.Data.Response>> {
  const { engine } = ctx;
  if ('url' in source) {
    // judged before the read by the run's own origin, so a refusal is the load's result with its code; the read
    // itself is judged again (the engine's manager, the lane run's scope)
    const refused = refusalOf(ctx, source.url);
    if (refused) throw refused;
    const isBinary = source.binary === true || ((source.binary ?? 'auto') === 'auto' && !!format?.binary);
    return download(
      ctx,
      { url: Asset.Url(source.url), isBinary, ...(label !== undefined ? { label } : {}) },
      source.url,
    );
  }
  if ('file' in source) {
    const { name, bytes } = await fileBytes(source.file, maxBytesOf(ctx));
    return engine.builders.data.rawData({ data: bytes as Uint8Array<ArrayBuffer>, label: label ?? name });
  }
  if (format) refuseTextForBinary(source, format);
  const data = dataOf(ctx, source);
  return engine.builders.data.rawData({
    data: data as string | Uint8Array<ArrayBuffer>,
    ...(label !== undefined || source.name ? { label: label ?? source.name } : {}),
  });
}

/**
 * v5's `Download` at the tree's root (`data.download`): judged by the read policy by the run's origin first, then read
 * through the engine's manager as v5's transformer reads it (text, bytes or a response; gzip inflated unless `none`).
 */
export async function downloadCell(
  ctx: LoadContext,
  args: { url: string; label?: string; isBinary?: boolean; asResponse?: boolean; decompress?: 'auto' | 'none' },
): Promise<StateObjectSelector<SO.Data.Binary | SO.Data.String | SO.Data.Response>> {
  const refused = refusalOf(ctx, args.url);
  if (refused) throw refused;
  return download(
    ctx,
    {
      url: Asset.Url(args.url),
      ...(args.label ? { label: args.label } : {}),
      ...(args.isBinary !== undefined ? { isBinary: args.isBinary } : {}),
      ...(args.asResponse !== undefined ? { asResponse: args.asResponse } : {}),
      ...(args.decompress !== undefined ? { decompress: args.decompress } : {}),
    },
    args.url,
  );
}

/**
 * A URL's data cell with its read bounded by `maxBytes` (a map's `config.data.volume.maxBytes`, EC-352): read once
 * through the engine's manager with the bound, so a larger body stops at it (the policy's `bound-exceeded`), held,
 * then the engine's download cell of the same asset reads the held bytes (a session keeps the URL, not the bytes).
 */
export async function boundedUrlCell(
  ctx: LoadContext,
  url: string,
  maxBytes: number,
  label: string | undefined,
): Promise<StateObjectSelector<SO.Data.Binary | SO.Data.String | SO.Data.Response>> {
  const refused = refusalOf(ctx, url);
  if (refused) throw refused;
  const asset = Asset.Url(url);
  const held = await ctx.engine
    .runTask(ctx.engine.managers.asset.resolve(asset, 'binary', { maxBytes }))
    .catch(readFailed(ctx, calledOf(url, label)));
  try {
    return await download(ctx, { url: asset, isBinary: true, ...(label !== undefined ? { label } : {}) }, url);
  } finally {
    held.dispose();
  }
}

/** The first bytes of what a data cell holds (detection's sniff). */
export function headOf(cell: StateObjectSelector<SO.Data.Binary | SO.Data.String | SO.Data.Response>): Uint8Array {
  const data = cell.cell?.obj?.data;
  return data === undefined ? new Uint8Array(0) : Sniffable.of(data as Sniffable).header;
}

/** The whole of a data cell as text or bytes (a format that another command opens). */
function bytesOf(cell: StateObjectSelector<SO.Data.Binary | SO.Data.String | SO.Data.Response>): string | Uint8Array {
  const data = cell.cell?.obj?.data;
  if (data instanceof SO.Data.ResponseBody) return data.bytes;
  return data as string | Uint8Array;
}

/**
 * A lazy owner's format: the owner loaded first (the extension host, EC-54, F-LOAD-10), the format read again; its
 * failure is the load's. Any other format as it is.
 */
export async function loadedFormat(ctx: LoadContext, format: RegisteredFormat): Promise<RegisteredFormat> {
  if (format.state !== 'lazy' || !ctx.extensions) return format;
  const r = await ctx.extensions.load(format.owner);
  if (!r.ok) {
    const code = 'struct.data.lazy-format';
    const message = codeMessage(code, { format: format.label, owner: format.owner, why: r.message });
    throw codedError(code, message, r.message, undefined, { format: format.id, owner: format.owner, cause: r.code });
  }
  return ctx.formats.get(format.id) ?? format;
}

/** The engine reader of a registered format, or why there is none (a lazy owner's: the extension host, EC-54). */
export function readerOf(ctx: LoadContext, format: RegisteredFormat): DataFormatProvider {
  if (format.state === 'lazy') {
    const code = 'struct.data.lazy-format';
    throw codedError(
      code,
      codeMessage(code, { format: format.label, owner: format.owner, why: 'not loaded' }),
      undefined,
      undefined,
      {
        format: format.id,
        owner: format.owner,
      },
    );
  }
  if (!ctx.engine.dataFormats.has(format.id)) throw ctx.formats.unknown(`format "${format.id}"`);
  return ctx.engine.dataFormats.get(format.id)!;
}

/**
 * A format another command opens: its source passed on (a file read, base64 decoded), the command run in the load's
 * group. What it made it announced itself (`announced`); its issues it reported itself. `copy` only to a command that
 * takes it (a session open replaces the scene: nothing to copy).
 */
export async function openWith(
  ctx: LoadContext,
  scope: StructGroupScope,
  format: RegisteredFormat,
  source: Source,
  copy: boolean | undefined,
  extra?: object,
): Promise<LoadResult> {
  const passed =
    'url' in source
      ? { url: source.url }
      : 'file' in source
        ? { file: await fileBytes(source.file, maxBytesOf(ctx)) }
        : { data: dataOf(ctx, source) };
  const before = cellRefs(ctx.engine);
  const copied = copy && format.category !== 'session' ? { copy } : {};
  const r = await scope.run(commandOf(ctx, format)!, { ...passed, ...copied, ...extra });
  if (!r.ok)
    throw codedError(r.detail?.code ?? 'struct.data.load-failed', r.message, undefined, undefined, r.detail?.data);
  const made = madeSince(ctx.engine, before);
  for (const m of made.made) ctx.announced.add(m.ref);
  return { ...made, skipped: (r.value as Partial<LoadResult> | undefined)?.skipped ?? [], issues: [] };
}

/**
 * The command a format opens through: its own (`session.open`, `data.load-mvs`), or a map's `data.load-volume` when the
 * volume feature is composed (its iso level and size bound, plugin › Volumes).
 */
function commandOf(ctx: LoadContext, format: RegisteredFormat): string | undefined {
  if (format.command) return format.command;
  if (format.category !== 'volume') return undefined;
  return ctx.commands.commands.value.some((c) => c.id === 'data.load-volume') ? 'data.load-volume' : undefined;
}

function presetId(choice: PresetChoice | undefined): { id: string; params?: object } | undefined {
  if (choice === undefined) return undefined;
  return typeof choice === 'string' ? { id: choice } : choice;
}

/**
 * A trajectory's structures by its hierarchy preset (plugin › Loading): `default` the first assembly (or `assembly`),
 * else the model; `model` the first model; `all-models` (or `models: 'structures'`) one structure per model. A load
 * that names none takes `config.presets.defaultHierarchy`.
 */
async function buildHierarchy(
  ctx: LoadContext,
  trajectory: StateObjectSelector<SO.Molecule.Trajectory> | StateObjectSelector<SO.Molecule.Model>,
  options: StructureLoadOptions,
  isModel = false,
): Promise<Ref[]> {
  const { engine } = ctx;
  const hierarchy =
    presetId(options.hierarchy)?.id ??
    (options.models === 'structures' ? 'all-models' : ctx.config.presets.defaultHierarchy);
  if (!(HierarchyPresets as readonly string[]).includes(hierarchy)) {
    const code = 'struct.data.no-hierarchy';
    throw codedError(
      code,
      codeMessage(code, { id: hierarchy, ids: HierarchyPresets.join(', ') }),
      undefined,
      undefined,
      {
        allowed: HierarchyPresets,
      },
    );
  }
  // v5's structure type (model, assembly, symmetry, …) wins over `assembly` and the hierarchy's own
  const type = options.type && options.type.name !== 'auto' ? options.type : undefined;
  const structureParams = type
    ? ({ name: type.name, params: type.params ?? {} } as { name: 'model'; params: {} })
    : options.assembly
      ? { name: 'assembly' as const, params: { id: options.assembly } }
      : hierarchy === 'model'
        ? { name: 'model' as const, params: {} }
        : undefined;
  // v5's hierarchy, one engine build and one commit for all its models (its builder helpers commit each cell): each
  // model, its properties node, its structure, the structure's properties node (v5's hierarchy presets' params; a
  // property set is a param update of them, its undo one too, plugin › Loading › Hierarchy)
  const b = engine.build();
  const out: Ref[] = [];
  const chain = (model: ReturnType<typeof b.to>, collapsed: boolean, type: object) => {
    const props = model.apply(
      CustomModelProperties,
      undefined,
      collapsed ? { state: { isCollapsed: true } } : undefined,
    );
    const s = props.apply(StructureFromModel, { type } as never);
    s.apply(CustomStructureProperties);
    out.push(s.ref);
  };
  if (isModel) {
    const model = trajectory as StateObjectSelector<SO.Molecule.Model>;
    chain(b.to(model.ref) as never, false, structureParams ?? defaultType(model.cell?.obj?.data));
  } else {
    const traj = trajectory as StateObjectSelector<SO.Molecule.Trajectory>;
    const data = traj.cell?.obj?.data;
    const all = hierarchy === 'all-models';
    const count = all ? (data?.frameCount ?? 1) : 1;
    for (let i = 0; i < count; i++) {
      const model = b.to(traj.ref).apply(ModelFromTrajectory, { modelIndex: i });
      // all-models collapses each model's properties node (v5's)
      const type =
        all && !options.type ? { name: 'model', params: {} } : (structureParams ?? defaultType(data?.representative));
      chain(model as never, all, type);
    }
  }
  await b.commit({ revertOnError: true });
  return out;
}

/**
 * v5's `createStructure` without a type: the model's first assembly, or the model when it lists none (read here, from
 * the trajectory's representative, as the build makes the model and its structure in one commit).
 */
function defaultType(model: Model | undefined): object {
  const symmetry = model ? ModelSymmetry.Provider.get(model) : undefined;
  return !symmetry || symmetry.assemblies.length === 0
    ? { name: 'model', params: {} }
    : { name: 'assembly', params: {} };
}

/**
 * A trajectory's structures and their look by an extension's hierarchy preset (plugin › Loading › Hierarchy): a
 * hierarchy-kind preset of the catalog with a `command`, run in the load's group with the trajectory, the preset's
 * params and whether to draw (`visuals`); its structures' look is its own. None: not an extension's (a built-in id,
 * or unknown: `buildHierarchy` says so).
 */
async function extensionHierarchy(
  ctx: LoadContext,
  scope: StructGroupScope,
  trajectory: StateObjectSelector<SO.Molecule.Trajectory>,
  options: StructureLoadOptions,
): Promise<Ref[] | undefined> {
  const choice = presetId(options.hierarchy);
  if (!choice || (HierarchyPresets as readonly string[]).includes(choice.id)) return undefined;
  const preset = ctx.presets?.get(choice.id);
  if (preset?.kind !== 'hierarchy' || !preset.command) return undefined;
  const r = await scope.run(preset.command, {
    trajectory: trajectory.ref,
    ...(choice.params ? { params: choice.params } : {}),
    visuals: options.visuals !== false,
  });
  if (!r.ok) throw codedError(r.detail?.code ?? 'struct.data.load-failed', r.message);
  return ((r.value as { structures?: readonly Ref[] } | undefined)?.structures ?? []).slice();
}

/** A trajectory's structures and their look: an extension's hierarchy (its own look), else the built-in one and the preset. */
async function structuresOf(
  ctx: LoadContext,
  scope: StructGroupScope,
  trajectory: StateObjectSelector<SO.Molecule.Trajectory>,
  options: StructureLoadOptions,
): Promise<Ref[]> {
  const own = await extensionHierarchy(ctx, scope, trajectory, options);
  if (own) return own;
  const structures = await buildHierarchy(ctx, trajectory, options);
  if (options.visuals !== false) await applyPreset(ctx, scope, structures, options.preset);
  return structures;
}

/** The representation preset on what a load made, through `structure.apply-preset` when the look is composed. */
async function applyPreset(
  ctx: LoadContext,
  scope: StructGroupScope,
  structures: readonly Ref[],
  choice?: PresetChoice,
) {
  if (!structures.length || !ctx.commands.commands.value.some((c) => c.id === 'structure.apply-preset')) return;
  const preset = presetId(choice) ?? { id: ctx.config.presets.defaultRepresentation };
  // the run's engine updates reach the scene at its end: the preset reads these now
  ctx.scene?.deriveNow(structures);
  const r = await scope.run('structure.apply-preset', {
    target: { structures, select: { all: true } },
    preset: preset.id,
    ...(preset.params ? { params: preset.params } : {}),
    mode: 'replace',
  });
  if (!r.ok) throw codedError(r.detail?.code ?? 'struct.data.load-failed', r.message);
}

/**
 * One source loaded in the load's group (`scope`): read, detected, built. A format another command opens goes to it;
 * a structure gets its hierarchy and representation preset; anything else its reader's visuals.
 */
export async function loadSource(
  ctx: LoadContext,
  scope: StructGroupScope,
  source: Source,
  options: StructureLoadOptions & { readonly format?: string; readonly params?: object },
): Promise<LoadResult> {
  const name = nameOf(source);
  // the format given, or told by the name (no read yet): a session or a MolViewSpec URL goes to its command whole
  // several readers of the name's extension (mmCIF and CIF core): the first bytes choose, as v5's (plugin › Loading › Formats)
  let format: RegisteredFormat | undefined = ctx.formats.detectBeforeRead({
    ...(options.format ? { format: options.format } : {}),
    ...(name ? { name } : {}),
  });
  if (format && commandOf(ctx, format)) return openWith(ctx, scope, format, source, options.copy, extraOf(format));
  const before = cellRefs(ctx.engine);
  const data = await dataCell(ctx, source, format, options.label);
  if (!format) format = ctx.formats.detect({ ...(name ? { name } : {}), head: headOf(data) });
  refuseTextForBinary(source, format);
  format = await loadedFormat(ctx, format);
  if (commandOf(ctx, format)) {
    // sniffed as a format another command opens: its bytes go there, the cell read for it goes
    const bytes = bytesOf(data);
    await ctx.engine.build().delete(data.ref).commit();
    return openWith(ctx, scope, format, { data: bytes }, options.copy, extraOf(format));
  }
  const reader = readerOf(ctx, format);
  const issues: StructIssue[] = [];
  if (format.category === 'structure') {
    const parsed = (await parsedBy(ctx, format, reader, data)) as {
      trajectory?: StateObjectSelector<SO.Molecule.Trajectory>;
    };
    if (!parsed?.trajectory?.cell?.obj) {
      if (ctx.signal.aborted) throw new Error('aborted');
      throw unreadable(format, 'nothing was read');
    }
    await structuresOf(ctx, scope, parsed.trajectory, options);
  } else {
    const parsed = await parsedBy(ctx, format, reader, data);
    // a particle list's read params (its source form, plugin › Particles): on the list before anything draws it
    if (options.params && format.category === 'particles') await withSourceParams(ctx, parsed, options.params);
    if (options.visuals !== false) await reader.visuals?.(ctx.engine, parsed);
  }
  return { ...madeSince(ctx.engine, before), skipped: [], issues };
}

/** A format's reader run on a data cell: what it throws is the data not being that format (`struct.data.unreadable`). */
export async function parsedBy(
  ctx: LoadContext,
  format: RegisteredFormat,
  reader: DataFormatProvider,
  data: Parameters<DataFormatProvider['parse']>[1],
  params?: Parameters<DataFormatProvider['parse']>[2],
) {
  try {
    return await reader.parse(ctx.engine, data, params);
  } catch (e) {
    // a cancel (or a coded refusal) is not the data being unreadable
    if (isCodedError(e) || ctx.signal.aborted) throw e;
    throw unreadable(format, redactText(String((e as Error)?.message ?? e)), e);
  }
}

/** `struct.data.unreadable`: the data is not the format (the reader's words, or what it lacked, are the detail). */
export function unreadable(format: RegisteredFormat, reason: string, cause?: unknown) {
  const code = 'struct.data.unreadable';
  return codedError(code, codeMessage(code, { format: format.label }), reason, cause, { format: format.id, reason });
}

/** What a routed format's command is told beside its source: the format, so it is not detected again. */
function extraOf(format: RegisteredFormat): object | undefined {
  return format.command ? undefined : { format: format.id };
}

/** A parsed particle list's cell given the read params over its own (`params`: the format's, the source form). */
async function withSourceParams(ctx: LoadContext, parsed: unknown, params: object) {
  const list = (parsed as { list?: StateObjectSelector }).list;
  const cell = list && ctx.engine.state.data.cells.get(list.ref);
  if (!cell) return;
  await ctx.engine
    .build()
    .to(list.ref)
    .update({ ...(cell.transform.params as object), ...params })
    .commit();
}

/** The ids of one text or a list (EC-53): commas or white space; shorter than `minLength` dropped unless numeric. */
export function entryIds(ids: string | readonly string[], minLength: number): { ids: string[]; dropped: string[] } {
  const all = (typeof ids === 'string' ? [ids] : ids).flatMap((s) => s.split(/[\s,;]+/)).filter(Boolean);
  const out: string[] = [];
  const dropped: string[] = [];
  for (const id of all) {
    if (id.length < minLength && !/^\d+$/.test(id)) dropped.push(id);
    else if (!out.includes(id)) out.push(id);
  }
  return { ids: out, dropped };
}

export { badId, EntryId, entryUrl } from './entries.js';
export { HierarchyPresets };

/**
 * An index's file (AlphaFold DB's prediction API, plugin › Loading › Entries): the index read as JSON through the read
 * policy, the address in its first item's `field`; none is `struct.data.load-failed` naming the id.
 */
export async function indexedUrl(ctx: LoadContext, url: string, field: string, id: string): Promise<string> {
  const refused = refusalOf(ctx, url);
  if (refused) throw refused;
  const held = await ctx.engine
    .runTask(ctx.engine.managers.asset.resolve(Asset.Url(url), 'json'))
    .catch(readFailed(ctx, id));
  try {
    const info = held.data as unknown;
    const found = Array.isArray(info) ? (info[0] as Record<string, unknown> | undefined)?.[field] : undefined;
    if (typeof found === 'string' && found) return found;
  } finally {
    held.dispose();
  }
  throw loadFailed(undefined, `no entry '${id}'`);
}

/**
 * An archive at a URL as files (v5's `DownloadFile` `zip` and `gzip`): judged by the read policy, read once through
 * the engine's manager: a zip's entries (empty ones left out), or a gzip inflated, named without its `.gz`.
 */
export async function archiveFiles(
  ctx: LoadContext,
  url: string,
  kind: 'zip' | 'gzip',
): Promise<{ name: string; bytes: Uint8Array }[]> {
  const refused = refusalOf(ctx, url);
  if (refused) throw refused;
  const asset = Asset.Url(url);
  const manager = ctx.engine.managers.asset;
  if (kind === 'zip') {
    const held = await ctx.engine.runTask(manager.resolve(asset, 'zip'));
    try {
      return Object.entries(held.data)
        .filter(([, b]) => b instanceof Uint8Array && b.length > 0)
        .map(([name, bytes]) => ({ name, bytes }));
    } finally {
      held.dispose();
    }
  }
  const held = await ctx.engine.runTask(manager.resolve(asset, 'binary', { decompress: true }));
  try {
    const name = (url.split(/[?#]/)[0].split('/').pop() || 'file').replace(/\.gz$/i, '');
    return [{ name, bytes: held.data.slice() }];
  } finally {
    held.dispose();
  }
}

/**
 * Several mmCIF entries as one trajectory, each a frame (v5's `asTrajectory`): every URL judged first, then one blob
 * read, parsed by the mmCIF reader, its hierarchy and preset as any structure load's.
 */
export async function loadAsTrajectory(
  ctx: LoadContext,
  scope: StructGroupScope,
  files: readonly { readonly url: string; readonly binary: boolean; readonly label?: string }[],
  options: StructureLoadOptions,
): Promise<LoadResult> {
  for (const f of files) {
    const refused = refusalOf(ctx, f.url);
    if (refused) throw refused;
  }
  const { engine } = ctx;
  const before = cellRefs(engine);
  const blob = await read(
    ctx,
    engine.state.data
      .build()
      .toRoot()
      .apply(DownloadBlob, {
        sources: files.map((f, i) => ({ id: `${i}`, url: Asset.Url(f.url), isBinary: f.binary })),
        maxConcurrency: 6,
      }),
    files.map((f) => calledOf(f.url, f.label)).join(', '),
  );
  const trajectory = await engine.builders.structure.parseTrajectory(blob, {
    formats: files.map((_, i) => ({ id: `${i}`, format: 'cif' as const })),
  });
  await structuresOf(ctx, scope, trajectory, options);
  return { ...madeSince(engine, before), skipped: [], issues: [] };
}

/** One part of a trajectory: its data cell, detected (a model or topology, coordinates, boxes) and parsed. */
async function trajectoryPart(ctx: LoadContext, part: TrajectorySource) {
  const source: Source =
    part.url !== undefined
      ? { url: part.url, ...(part.binary !== undefined ? { binary: part.binary } : {}) }
      : { file: part.file! };
  const name = nameOf(source);
  let format = ctx.formats.detectBeforeRead({
    ...(part.format ? { format: part.format } : {}),
    ...(name ? { name } : {}),
  });
  const data = await dataCell(ctx, source, format, undefined);
  format ??= ctx.formats.detect({ ...(name ? { name } : {}), head: headOf(data) });
  format = await loadedFormat(ctx, format);
  return {
    format,
    parsed: (await readerOf(ctx, format).parse(ctx.engine, data)) as Record<string, StateObjectSelector>,
  };
}

/**
 * A trajectory from a model (or a topology) and coordinates, with periodic boxes when given (F-LOAD-5): one step. The
 * model's first model (or the topology) and the coordinates build `TrajectoryFromModelAndCoordinates`, then its
 * structure and the representation preset.
 */
export async function loadTrajectory(
  ctx: LoadContext,
  scope: StructGroupScope,
  args: {
    model: TrajectorySource;
    coordinates: TrajectorySource;
    box?: TrajectorySource;
    preset?: PresetChoice;
  },
): Promise<LoadResult> {
  const { engine } = ctx;
  const before = cellRefs(engine);
  const model = await trajectoryPart(ctx, args.model);
  let modelRef: Ref;
  if (model.parsed.trajectory) {
    const m = await engine.builders.structure.createModel(model.parsed.trajectory, { modelIndex: 0 });
    modelRef = m.ref;
  } else if (model.parsed.topology) modelRef = model.parsed.topology.ref;
  else {
    const code = 'struct.data.not-a-model';
    throw codedError(code, codeMessage(code, { format: model.format.label }));
  }
  const coordinates = await trajectoryPart(ctx, args.coordinates);
  const coordinatesRef = (coordinates.parsed as unknown as StateObjectSelector).ref;
  if (coordinates.format.category !== 'coordinates' || !coordinatesRef) {
    const code = 'struct.data.not-coordinates';
    throw codedError(code, codeMessage(code, { format: coordinates.format.label }));
  }
  const traj = engine
    .build()
    .toRoot()
    .apply(TrajectoryFromModelAndCoordinates, { modelRef, coordinatesRef }, { dependsOn: [modelRef, coordinatesRef] });
  const trajectory = await traj.commit({ revertOnError: true });
  if (args.box) {
    const box = await trajectoryPart(ctx, args.box);
    const ref = (box.parsed as unknown as StateObjectSelector).ref;
    const { attachPeriodicBoxes } = await import('@molstar/engine/state/formats/coordinates/xsc');
    if (ref) await attachPeriodicBoxes(engine, ref);
  }
  const structures = await buildHierarchy(ctx, trajectory as StateObjectSelector<SO.Molecule.Trajectory>, {
    hierarchy: 'model',
  });
  await applyPreset(ctx, scope, structures, args.preset);
  return { ...madeSince(engine, before), skipped: [], issues: [] };
}

/**
 * v5's `AddTrajectory`: a trajectory from a model (or topology) and coordinates the tree has already, one step: its
 * first model's structure with v5's properties nodes (as every load makes them) and the representation preset.
 */
export async function addTrajectory(
  ctx: LoadContext,
  scope: StructGroupScope,
  args: { model: string; coordinates: string; preset?: PresetChoice },
): Promise<LoadResult> {
  const { engine } = ctx;
  const before = cellRefs(engine);
  const trajectory = await engine
    .build()
    .toRoot()
    .apply(
      TrajectoryFromModelAndCoordinates,
      { modelRef: args.model, coordinatesRef: args.coordinates },
      { dependsOn: [args.model, args.coordinates] },
    )
    .commit({ revertOnError: true });
  const structures = await buildHierarchy(ctx, trajectory as StateObjectSelector<SO.Molecule.Trajectory>, {
    hierarchy: 'model',
  });
  await applyPreset(ctx, scope, structures, args.preset);
  return { ...madeSince(engine, before), skipped: [], issues: [] };
}

export { cellRefs, madeSince };
