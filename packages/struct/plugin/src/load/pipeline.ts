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

import type { StateObjectSelector } from '@molstar/core/state';
import { Asset } from '@molstar/core/util/assets';
import { Sniffable } from '@molstar/core/util/sniffable';
import type { PluginContext } from '@molstar/plugin/context';
import { PluginStateObject as SO } from '@molstar/plugin/state/objects';
import type { DataFormatProvider } from '@molstar/plugin/state/formats/provider';
import { TrajectoryFromModelAndCoordinates } from '@molstar/plugin/state/transforms/structure/hierarchy';
import type { StructCommandManager, StructGroupScope } from '../commands/table.js';
import type { StructRunOptions } from '../commands/types.js';
import type { StructPluginConfig } from '../config.js';
import type { StructSceneModel } from '../models/scene.js';
import type { Ref } from '../models/scene-types.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import { securityPartOf } from '../features/security/index.js';
import { redactLocation, redactText } from '../security/text.js';
import { cellRefs, madeSince } from './made.js';
import type { FormatRegistry } from './registry.js';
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
}

/** A source, one of three (EC-244). */
export type Source =
  | { readonly url: string; readonly binary?: boolean | 'auto' }
  | { readonly data: string | Uint8Array; readonly binary?: boolean; readonly name?: string }
  | { readonly file: LoadFile };

const DownloadId = 'ms-plugin.download';

/** A file's name and bytes, a DOM `File` read once. */
export async function fileBytes(file: LoadFile): Promise<{ name: string; bytes: Uint8Array }> {
  // a DOM `File` has a `bytes()` method of its own: told apart by the bytes being there
  if (file.bytes instanceof Uint8Array) return { name: file.name, bytes: file.bytes };
  return { name: file.name, bytes: new Uint8Array(await (file as File).arrayBuffer()) };
}

/** The name detection reads: a URL's path, a file's name, data's given name. */
function nameOf(source: Source): string | undefined {
  if ('url' in source) return source.url.split(/[?#]/)[0];
  if ('file' in source) return source.file.name;
  return source.name;
}

/** Base64 text to bytes (`data.load-data` with `binary: true`). */
function fromBase64(text: string): Uint8Array {
  const bin = atob(text.replace(/\s+/g, ''));
  const out = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
  return out;
}

/** A URL a `download` cell reads already (EC-50): its ref, else none. */
export function loadedUrl(engine: PluginContext, url: string): Ref | undefined {
  for (const [ref, cell] of engine.state.data.cells) {
    if (cell.transform.transformer.id !== DownloadId) continue;
    const p = (cell.transform.params as { url?: string | Asset.Url }).url;
    if ((typeof p === 'string' ? p : p?.url) === url) return ref;
  }
  return undefined;
}

/** The read policy's answer for a URL by the run's origin, before reading (plugin › Security › Policy). */
function refusalOf(ctx: LoadContext, url: string) {
  const policy = securityPartOf(ctx.config)?.assets;
  if (!policy) return undefined;
  const origin = ctx.options.scope?.origin ?? ctx.options.origin ?? 'person';
  const j = policy.check(url, origin === 'script' ? 'person' : origin);
  if (j.allowed) return undefined;
  return codedError(j.code, `${redactLocation(url)}: ${j.reason}`, undefined, undefined, { reason: j.reason });
}

/** A cell the engine could not make (a read that failed): the load fails with what the engine said. */
function checked<S extends StateObjectSelector>(s: S | undefined): S {
  const cell = s?.cell;
  if (s && cell && cell.status !== 'error' && cell.obj) return s;
  const code = 'struct.data.load-failed';
  throw codedError(code, codeMessage(code, { message: redactText(cell?.errorText ?? 'nothing was read') }));
}

/** The data cell of a source, read through the engine (its asset manager, judged by the lane run's scope). */
async function dataCell(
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
    return checked(
      await engine.builders.data.download({
        url: Asset.Url(source.url),
        isBinary,
        ...(label !== undefined ? { label } : {}),
      }),
    );
  }
  if ('file' in source) {
    const { name, bytes } = await fileBytes(source.file);
    return engine.builders.data.rawData({ data: bytes as Uint8Array<ArrayBuffer>, label: label ?? name });
  }
  const data = typeof source.data === 'string' && source.binary ? fromBase64(source.data) : source.data;
  return engine.builders.data.rawData({
    data: data as string | Uint8Array<ArrayBuffer>,
    ...(label !== undefined || source.name ? { label: label ?? source.name } : {}),
  });
}

/** The first bytes of what a data cell holds (detection's sniff). */
function headOf(cell: StateObjectSelector<SO.Data.Binary | SO.Data.String | SO.Data.Response>): Uint8Array {
  const data = cell.cell?.obj?.data;
  return data === undefined ? new Uint8Array(0) : Sniffable.of(data as Sniffable).header;
}

/** The whole of a data cell as text or bytes (a format that another command opens). */
function bytesOf(cell: StateObjectSelector<SO.Data.Binary | SO.Data.String | SO.Data.Response>): string | Uint8Array {
  const data = cell.cell?.obj?.data;
  if (data instanceof SO.Data.ResponseBody) return data.bytes;
  return data as string | Uint8Array;
}

/** The engine reader of a registered format, or why there is none (a lazy owner's: the extension host, EC-54). */
function readerOf(ctx: LoadContext, format: RegisteredFormat): DataFormatProvider {
  if (format.state === 'lazy') {
    const code = 'struct.data.lazy-format';
    throw codedError(code, codeMessage(code, { format: format.label, owner: format.owner }), undefined, undefined, {
      format: format.id,
      owner: format.owner,
    });
  }
  if (!ctx.engine.dataFormats.has(format.id)) throw ctx.formats.unknown(`format "${format.id}"`);
  return ctx.engine.dataFormats.get(format.id)!;
}

/** A format another command opens: its source passed on, the command run in the load's group. */
async function openWith(
  scope: StructGroupScope,
  format: RegisteredFormat,
  source: { url: string } | { data: string | Uint8Array } | { file: LoadFile },
  copy: boolean | undefined,
): Promise<LoadResult> {
  const r = await scope.run(format.command!, { ...source, ...(copy ? { copy } : {}) });
  if (!r.ok) throw codedError(r.detail?.code ?? 'struct.data.load-failed', r.message);
  return asLoadResult(r.value);
}

/** Another command's result read as a load's (a session's report has no `made`); its issues it reported itself. */
function asLoadResult(value: unknown): LoadResult {
  const v = (value ?? {}) as Partial<LoadResult>;
  return { made: v.made ?? [], structures: v.structures ?? [], skipped: v.skipped ?? [], issues: [] };
}

function presetId(choice: PresetChoice | undefined): { id: string; params?: object } | undefined {
  if (choice === undefined) return undefined;
  return typeof choice === 'string' ? { id: choice } : choice;
}

/** The hierarchy presets a load builds itself (plugin › Loading): the first assembly else the model, a model, all. */
export const HierarchyPresets = ['default', 'model', 'all-models'] as const;

/**
 * A trajectory's structures by its hierarchy preset (plugin › Loading): `default` the first assembly (or `assembly`),
 * else the model; `model` the first model; `all-models` (or `models: 'structures'`) one structure per model.
 */
async function buildHierarchy(
  ctx: LoadContext,
  trajectory: StateObjectSelector<SO.Molecule.Trajectory> | StateObjectSelector<SO.Molecule.Model>,
  options: StructureLoadOptions,
  isModel = false,
): Promise<Ref[]> {
  const { engine } = ctx;
  const builder = engine.builders.structure;
  const hierarchy = presetId(options.hierarchy)?.id ?? (options.models === 'structures' ? 'all-models' : 'default');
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
  const structureParams = options.assembly
    ? { name: 'assembly' as const, params: { id: options.assembly } }
    : hierarchy === 'model'
      ? { name: 'model' as const, params: {} }
      : undefined;
  if (isModel) {
    const s = await builder.createStructure(trajectory as StateObjectSelector<SO.Molecule.Model>, structureParams);
    return [s.ref];
  }
  const traj = trajectory as StateObjectSelector<SO.Molecule.Trajectory>;
  const count = hierarchy === 'all-models' ? (traj.cell?.obj?.data.frameCount ?? 1) : 1;
  const out: Ref[] = [];
  for (let i = 0; i < count; i++) {
    const model = await builder.createModel(traj, { modelIndex: i });
    const s = await builder.createStructure(
      model,
      hierarchy === 'all-models' ? { name: 'model', params: {} } : structureParams,
    );
    out.push(s.ref);
  }
  return out;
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
  options: StructureLoadOptions & { readonly format?: string },
): Promise<LoadResult> {
  const name = nameOf(source);
  // the format given, or told by the name (no read yet): a session or a MolViewSpec URL goes to its command whole
  let format: RegisteredFormat | undefined;
  try {
    format = ctx.formats.detect({ ...(options.format ? { format: options.format } : {}), ...(name ? { name } : {}) });
  } catch (e) {
    if (options.format && options.format !== 'auto') throw e;
  }
  if (format?.command) {
    const passed =
      'url' in source ? { url: source.url } : 'file' in source ? { file: source.file } : { data: source.data };
    return openWith(scope, format, passed, options.copy);
  }
  const before = cellRefs(ctx.engine);
  const data = await dataCell(ctx, source, format, options.label);
  if (!format) format = ctx.formats.detect({ head: headOf(data) });
  if (format.command) {
    // sniffed as a format another command opens: its bytes go there, the cell read for it goes
    const bytes = bytesOf(data);
    await ctx.engine.build().delete(data.ref).commit();
    return openWith(scope, format, { data: bytes }, options.copy);
  }
  const reader = readerOf(ctx, format);
  const issues: StructIssue[] = [];
  if (format.category === 'structure') {
    const parsed = (await reader.parse(ctx.engine, data)) as {
      trajectory: StateObjectSelector<SO.Molecule.Trajectory>;
    };
    const structures = await buildHierarchy(ctx, parsed.trajectory, options);
    await applyPreset(ctx, scope, structures, options.preset);
  } else {
    const parsed = await reader.parse(ctx.engine, data);
    await reader.visuals?.(ctx.engine, parsed);
  }
  return { ...madeSince(ctx.engine, before), skipped: [], issues };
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

/** An entry's URL by its source's template: `{id}` as given, `{ID}` upper case, `{id_lower}` lower case. */
export function entryUrl(template: string, id: string): string {
  return template
    .replaceAll('{ID}', id.toUpperCase())
    .replaceAll('{id_lower}', id.toLowerCase())
    .replaceAll('{id}', id);
}

/** One part of a trajectory: its data cell, detected (a model or topology, coordinates, boxes) and parsed. */
async function trajectoryPart(ctx: LoadContext, part: TrajectorySource) {
  const source: Source = part.url !== undefined ? { url: part.url } : { file: part.file! };
  const name = nameOf(source);
  let format: RegisteredFormat | undefined;
  try {
    format = ctx.formats.detect({ ...(part.format ? { format: part.format } : {}), ...(name ? { name } : {}) });
  } catch (e) {
    if (part.format) throw e;
  }
  const data = await dataCell(ctx, source, format, undefined);
  format ??= ctx.formats.detect({ head: headOf(data) });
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
    const { attachPeriodicBoxes } = await import('@molstar/plugin/state/formats/coordinates/xsc');
    if (ref) await attachPeriodicBoxes(engine, ref);
  }
  const structures = await buildHierarchy(ctx, trajectory as StateObjectSelector<SO.Molecule.Trajectory>, {
    hierarchy: 'model',
  });
  await applyPreset(ctx, scope, structures, args.preset);
  return { ...madeSince(engine, before), skipped: [], issues: [] };
}

export { cellRefs, madeSince };
