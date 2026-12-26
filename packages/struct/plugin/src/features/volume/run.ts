/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the `volume` commands run (plugin › Volumes), loaded at the first run: a map's load as one step with its iso
// level, the representations' edits as desired state (the same write twice changes nothing, EC-9), color from another
// volume, a transform, and density streaming on a structure through the engine's streaming behavior.

import { Task } from '@molstar/core/task';
import type { AssetManager } from '@molstar/core/util/assets';
import type { StateObjectCell, StateObjectSelector } from '@molstar/core/state';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Box3D } from '@molstar/core/math/geometry';
import { calculateHistogram } from '@molstar/core/math/histogram';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Volume as EngineVolume } from '@molstar/model/model/volume';
import type { PluginContext } from '@molstar/engine/context';
import { VolumeStreaming } from '@molstar/engine/behavior/dynamic/volume-streaming/behavior';
import {
  InitVolumeStreaming,
  readVolumeStreamingSource,
  type VolumeStreamingSource,
} from '@molstar/engine/behavior/dynamic/volume-streaming/transformers';
import { createVolumeRepresentationParams } from '@molstar/engine/state/helpers/volume-representation-params';
import { VolumeRepresentation3D } from '@molstar/engine/state/transforms/volume/representation';
import type { PreparedRun, StructCommandReturn, StructRunOptions } from '../../commands/types.js';
import { entryLocation } from '../../load/entries.js';
import { volumeSourceId } from './config.js';
import { PlacedVolume } from './placed.js';
import { setPlacement } from '../../engine/decorators.js';
import type { AheadRun } from '../../load/ahead.js';
import { asStep } from '../../load/runs.js';
import { cellRefs, madeSince } from '../../load/made.js';
import {
  boundedUrlCell,
  dataCell,
  headOf,
  type LoadContext,
  type ParseFailure,
  isLoaded,
  nameOf,
  loadedFormat,
  parsedBy,
  readerOf,
  refuseTextForBinary,
  type Source,
  unreadable,
} from '../../load/pipeline.js';
import type { LoadResult } from '../../load/types.js';
import {
  currentDefinition,
  Changed,
  cellOf,
  nodeOf,
  removeCell,
  sameValue,
  setCellVisible,
  Unchanged,
  commitChecked,
  updateCellParams,
} from '../../models/scene-edit.js';
import { ownChain, tipOf } from '../../models/scene-cells.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError, isCodedError } from '../../reporting/errors.js';
import { fetchThrough } from '../../security/engine-fetch.js';
import { stoppedBy } from '../../security/stopped-by.js';
import { redactText } from '../../security/text.js';
import type { StructFeatureContext } from '../../spec.js';
import { streamedFor } from './streamed.js';
import { formatsOf } from '../data-loads/index.js';
import { addressName, readScopeOf } from '../security/index.js';
import { urlCombine } from '@molstar/core/util/url';
import type { IsoLevel } from './config.js';
import {
  EngineReprTypes,
  type LoadVolumeArgs,
  type SetStreamingArgs,
  type SetVolumeRepresentationArgs,
  type StreamingChannel,
  type StreamingState,
  densityOf,
  streamsOf,
  type VolumeReprType,
} from './index.js';
import { setPath } from '../representation/index.js';
import { ChannelLabels, StreamingTransformers } from './kinds.js';
import { decoratedParent } from '../../engine/decorators.js';
import { engineViewDefaults, type StreamingView, streamingParams, ViewNames, viewState } from './streaming-view.js';

type Return<R = unknown> = Promise<StructCommandReturn<R>>;
type ReprParams = {
  type: { name: string; params: Record<string, unknown> };
  colorTheme: { name: string; params: Record<string, unknown> };
  sizeTheme: { name: string; params: Record<string, unknown> };
};

const isoOf = (level: IsoLevel): EngineVolume.IsoValue =>
  level.unit === 'sigma' ? EngineVolume.IsoValue.relative(level.value) : EngineVolume.IsoValue.absolute(level.value);

const sizeOf = (file: { name: string; bytes?: Uint8Array; size?: number }) =>
  file.bytes instanceof Uint8Array ? file.bytes.length : (file.size ?? 0);

/** The source of a load: an entry's map by its source's template, a URL, a file or data. */
function sourceOf(ctx: StructFeatureContext, args: LoadVolumeArgs): { source: Source; format?: string; label: string } {
  const { config } = ctx;
  if (args.id !== undefined) {
    const entry = config.data.volume.sources[volumeSourceId(args.source ?? 'pdb-xray')];
    // the check refused a server the source lacks (plugin › Loading › Entries)
    const at = entryLocation(entry, args.id, args, config.data.providers.pdb, { detail: args.detail ?? 3 })!;
    return {
      source: { url: at.url, binary: at.binary },
      format: args.format && args.format !== 'auto' ? args.format : entry.format,
      // v5's name of the download ("PDBe X-ray map: 1tqn")
      label: args.label || at.label,
    };
  }
  const format = args.format && args.format !== 'auto' ? args.format : undefined;
  if (args.url !== undefined) {
    const label = args.label || addressName(config, args.url);
    return { source: { url: args.url, binary: args.binary ?? 'auto' }, ...(format ? { format } : {}), label };
  }
  if (args.file !== undefined)
    return { source: { file: args.file }, ...(format ? { format } : {}), label: args.label || args.file.name };
  const binary = args.binary === true;
  return { source: { data: args.data!, binary }, ...(format ? { format } : {}), label: args.label || 'density' };
}

/** `struct.volume.too-large` (EC-352): a map past `config.data.volume.maxBytes`, never loaded whole silently. */
function tooLarge(label: string, size: number | undefined, max: number) {
  const code = 'struct.volume.too-large';
  const mb = (n: number) => `${Math.round(n / 1e6)} MB`;
  return codedError(
    code,
    codeMessage(code, { label: `'${label}'`, size: size === undefined ? 'larger' : mb(size), max: mb(max) }),
    "Stream the structure's density (volume.set-streaming), or load it whole (mode: 'whole')",
    undefined,
    { size, max },
  );
}

/** Text's size in UTF-8 bytes, counted without encoding it. */
function utf8Bytes(text: string): number {
  let n = 0;
  for (let i = 0; i < text.length; i++) {
    const c = text.charCodeAt(i);
    if (c < 0x80) n += 1;
    else if (c < 0x800) n += 2;
    else if (c >= 0xd800 && c < 0xdc00 && i + 1 < text.length) {
      n += 4;
      i++;
    } else n += 3;
  }
  return n;
}

/** Data's size in bytes, before anything is decoded: bytes, text as UTF-8, base64 as what it decodes to. */
function dataBytes(data: string | Uint8Array, base64: boolean): number {
  if (typeof data !== 'string') return data.byteLength;
  return base64 ? Math.floor((data.replace(/\s+/g, '').length * 3) / 4) : utf8Bytes(data);
}

/** The volumes a format's parse made: `{ volume }` or `{ volumes }`. */
function volumesOf(parsed: unknown): StateObjectSelector[] {
  const p = parsed as { volume?: StateObjectSelector; volumes?: StateObjectSelector[] };
  return p.volumes ?? (p.volume ? [p.volume] : []);
}

/** A map's volume (its tip's: what its representations draw). */
const volumeData = (engine: PluginContext, ref: Ref) =>
  cellOf(engine, tipOf(engine, ref)).obj?.data as EngineVolume | undefined;

/** An isosurface at `level` on the map `ref` (its tip). */
function isoParams(engine: PluginContext, volume: EngineVolume | undefined, level: IsoLevel) {
  return createVolumeRepresentationParams(engine, volume, {
    type: 'isosurface',
    typeParams: { isoValue: isoOf(level) },
  });
}

/** What a map's load reads before the lane (plugin › Loading › A load under way), within its bound. */
export async function beforeLoad(
  ctx: StructFeatureContext,
  args: LoadVolumeArgs,
  run: AheadRun,
): Promise<PreparedRun | undefined> {
  const formats = formatsOf(ctx.config);
  const { source, label } = sourceOf(ctx, args);
  if (!formats || !('url' in source) || (!args.copy && isLoaded(ctx.engine, source.url))) return undefined;
  const maxBytes = args.mode === 'whole' ? undefined : ctx.config.data.volume.maxBytes;
  const { urlsAhead } = await import('../../load/ahead.js');
  const file = { url: source.url, what: label, ...(maxBytes === undefined ? {} : { maxBytes }) };
  return urlsAhead({ ctx, formats }, [file], run).catch((e: unknown) => {
    const isOver = maxBytes !== undefined && isCodedError(e) && e.code === 'struct.security.bound-exceeded';
    throw isOver ? tooLarge(label, undefined, maxBytes) : e;
  });
}

/** `data.load-volume`: read, the volumes of the file (or `entry`'s) each with an isosurface at its level, one step. */
export async function loadVolume(
  ctx: StructFeatureContext,
  args: LoadVolumeArgs,
  signal: AbortSignal,
  options: StructRunOptions,
): Return<LoadResult> {
  const { engine, config } = ctx;
  const formats = formatsOf(ctx.config);
  if (!formats)
    throw codedError(
      'struct.data.load-failed',
      codeMessage('struct.data.load-failed', { message: 'no loads composed' }),
    );
  const { source, format: given, label } = sourceOf(ctx, args);
  const max = config.data.volume.maxBytes;
  // a file's or data's size is known before anything is read (EC-352); a URL's read stops at the bound
  if (args.mode !== 'whole') {
    if ('file' in source && sizeOf(source.file as never) > max)
      throw tooLarge(label, sizeOf(source.file as never), max);
    if ('data' in source && dataBytes(source.data, !!source.binary) > max)
      throw tooLarge(label, dataBytes(source.data, !!source.binary), max);
  }
  if ('url' in source && !args.copy && isLoaded(engine, source.url)) {
    const skipped = [{ what: source.url, reason: 'loaded already' }];
    return {
      data: { made: [], structures: [], skipped, issues: [] },
      changed: false,
      message: `${label} is loaded already: Load a copy`,
    };
  }
  const level = args.isoLevel ?? config.data.volume.isoLevel;
  return asStep({ ctx, formats }, label, signal, options, async (_scope, lc: LoadContext) => {
    const before = cellRefs(engine);
    const name = nameOf(source);
    let format = formats.detectBeforeRead({ ...(given ? { format: given } : {}), ...(name ? { name } : {}) });
    const data =
      'url' in source && args.mode !== 'whole'
        ? await boundedUrlCell(lc, source.url, max, label).catch((e: unknown) => {
            throw isCodedError(e) && e.code === 'struct.security.bound-exceeded' ? tooLarge(label, undefined, max) : e;
          })
        : await dataCell(lc, source, format, label);
    format ??= formats.detect({ ...(name ? { name } : {}), head: headOf(data) });
    refuseTextForBinary(source, format);
    // a lazy owner's volume format: its owner loads first (EC-54)
    format = await loadedFormat(lc, format);
    if (format.category !== 'volume') {
      const code = 'struct.volume.not-a-volume';
      throw codedError(code, codeMessage(code, { label: `'${label}'`, format: format.label }));
    }
    const failed: ParseFailure = {};
    const parsed = await parsedBy(lc, format, readerOf(lc, format), data, { entryId: args.id }, failed);
    let volumes = volumesOf(parsed);
    // a reader whose commit reverted on an error returns refs to cells it never made: the data is not the format
    if (!volumes.length || volumes.some((v) => !v.cell?.obj)) {
      if (signal.aborted) throw new Error('aborted');
      throw unreadable(format, data, failed.why);
    }
    if (args.entry !== undefined) {
      if (args.entry >= volumes.length) {
        const code = 'struct.volume.no-entry';
        throw codedError(code, codeMessage(code, { label: `'${label}'`, entry: args.entry, count: volumes.length }));
      }
      // only the volume asked for stays: the others' cells go in this step
      const drop = volumes.filter((_, i) => i !== args.entry);
      if (drop.length) {
        const b = engine.build();
        for (const v of drop) b.delete(v.ref);
        await b.commit();
      }
      volumes = [volumes[args.entry]];
    }
    const b = engine.build();
    for (const v of volumes) {
      const volume = v.cell?.obj?.data as EngineVolume | undefined;
      b.to(v.ref).apply(VolumeRepresentation3D, isoParams(engine, volume, level));
    }
    await b.commit();
    return { ...madeSince(engine, before), skipped: [], issues: [] };
  });
}

const volumeNode = (ctx: StructFeatureContext, ref: Ref) => nodeOf(ctx.models.scene, ref, ['volume'], 'volume');
const reprNode = (ctx: StructFeatureContext, ref: Ref) =>
  nodeOf(ctx.models.scene, ref, ['volume-representation'], 'volume representation');
const nodeOrRepr = (ctx: StructFeatureContext, ref: Ref) =>
  nodeOf(ctx.models.scene, ref, ['volume', 'volume-representation'], 'volume or volume representation');

/** The representations under a volume node, through its decorators. */
function representationsOf(ctx: StructFeatureContext, ref: Ref): Ref[] {
  return ctx.models.volumes.value.find((v) => v.ref === ref)?.representations.slice() ?? [];
}

function engineType(type: VolumeReprType | undefined): string | undefined {
  if (type === undefined) return undefined;
  // the type param is a select of these (an unknown one is `invalid` before the run)
  return EngineReprTypes[type];
}

/** `params` split into the type's and the themes (`colorTheme`, `sizeTheme`: `{ name, params }`). */
function splitParams(params: object | undefined) {
  const { colorTheme, sizeTheme, ...type } = (params ?? {}) as Record<string, unknown> & {
    colorTheme?: { name: string; params?: object };
    sizeTheme?: { name: string; params?: object };
  };
  return { type, colorTheme, sizeTheme };
}

export async function addRepresentation(
  ctx: StructFeatureContext,
  args: { volume: Ref; type: VolumeReprType; params?: object },
): Return<{ ref: Ref }> {
  const { engine } = ctx;
  const node = volumeNode(ctx, args.volume);
  const type = engineType(args.type)!;
  const volume = volumeData(engine, node.id);
  const { type: typeParams, colorTheme, sizeTheme } = splitParams(args.params);
  const params = createVolumeRepresentationParams(engine, volume, {
    type: type as never,
    typeParams: typeParams as never,
    ...(colorTheme ? { color: colorTheme.name as never, colorParams: colorTheme.params as never } : {}),
    ...(sizeTheme ? { size: sizeTheme.name as never, sizeParams: sizeTheme.params as never } : {}),
  });
  const s = engine.build().to(tipOf(engine, node.id)).apply(VolumeRepresentation3D, params);
  await commitChecked(engine, s, { created: [s.ref] });
  return { data: { ref: s.ref }, changed: true, undoable: true, message: `'${node.label}': ${args.type} added` };
}

export async function setRepresentation(ctx: StructFeatureContext, args: SetVolumeRepresentationArgs): Return {
  const { engine } = ctx;
  const node = reprNode(ctx, args.ref);
  const cell = cellOf(engine, node.id);
  const current = cell.transform.params as ReprParams;
  if (args.path) {
    // one param by its path, as `representation.update` (an inspector's form; a type's name resets its params)
    const next = setPath(current, currentDefinition(engine, node.id), args.path, args.value);
    if (!(await updateCellParams(engine, node.id, next))) return Unchanged(`'${node.label}' is so already`);
    return Changed(`'${node.label}' set`);
  }
  const type = engineType(args.type) ?? current.type.name;
  const { type: typeParams, colorTheme, sizeTheme } = splitParams(args.params);
  let next: ReprParams;
  if (type !== current.type.name) {
    // a type change keeps what carries over: the params both types have, the themes
    const volume = cell.transform.parent
      ? (cellOf(engine, cell.transform.parent).obj?.data as EngineVolume)
      : undefined;
    const made = createVolumeRepresentationParams(engine, volume, { type: type as never }) as unknown as ReprParams;
    const kept = Object.fromEntries(
      Object.entries(current.type.params).filter(([k]) => Object.hasOwn(made.type.params, k)),
    );
    next = {
      ...current,
      type: { name: type, params: { ...made.type.params, ...kept, ...typeParams } },
    };
  } else {
    next = { ...current, type: { name: type, params: { ...current.type.params, ...typeParams } } };
  }
  if (colorTheme) next.colorTheme = { name: colorTheme.name, params: { ...(colorTheme.params ?? {}) } as never };
  if (sizeTheme) next.sizeTheme = { name: sizeTheme.name, params: { ...(sizeTheme.params ?? {}) } as never };
  if (!(await updateCellParams(engine, node.id, next))) return Unchanged(`'${node.label}' is so already`);
  return Changed(`'${node.label}' set`);
}

export async function setIsoValue(
  ctx: StructFeatureContext,
  args: { ref: Ref; value: number; unit: 'sigma' | 'absolute' },
): Return {
  const { engine } = ctx;
  const node = nodeOrRepr(ctx, args.ref);
  const reprs = node.kind === 'volume' ? representationsOf(ctx, node.id) : [node.id];
  const iso = isoOf({ value: args.value, unit: args.unit });
  const b = engine.build();
  const changed: Ref[] = [];
  for (const ref of reprs) {
    const p = cellOf(engine, ref).transform.params as ReprParams;
    // only the representations with a level (an isosurface; a slice or dots have none)
    if (!('isoValue' in p.type.params) || sameValue(p.type.params.isoValue, iso)) continue;
    b.to(ref).update({ ...p, type: { ...p.type, params: { ...p.type.params, isoValue: iso } } });
    changed.push(ref);
  }
  const level = `${args.value}${args.unit === 'sigma' ? ' σ' : ''}`;
  if (!changed.length) return Unchanged(`'${node.label}' is at ${level} already`);
  await commitChecked(engine, b, { updated: changed });
  return Changed(`'${node.label}' at ${level}`);
}

export async function setVisibility(ctx: StructFeatureContext, args: { ref: Ref; visible: boolean }): Return {
  const node = nodeOrRepr(ctx, args.ref);
  if (!setCellVisible(ctx.engine, node.id, args.visible))
    return Unchanged(`'${node.label}' is ${args.visible ? 'shown' : 'hidden'} already`);
  return Changed(`'${node.label}' ${args.visible ? 'shown' : 'hidden'}`);
}

export async function remove(ctx: StructFeatureContext, args: { ref: Ref }): Return {
  const node = nodeOrRepr(ctx, args.ref);
  await removeCell(ctx.engine, node.kind === 'volume' ? ownChain(ctx.engine, node.id) : node.id);
  return Changed(`'${node.label}' removed`);
}

/** The external-volume color theme over `source`, by value (`PD.ValueRef`'s `{ ref }`), or the uniform one. */
function colorThemeFrom(engine: PluginContext, source: Ref | null, volume: EngineVolume | undefined) {
  const params = createVolumeRepresentationParams(engine, volume, {
    type: 'isosurface',
    color: (source ? 'external-volume' : 'uniform') as never,
  }) as unknown as ReprParams;
  const colorTheme = params.colorTheme;
  if (source) colorTheme.params = { ...colorTheme.params, volume: { ref: source } };
  return colorTheme;
}

export async function colorFrom(ctx: StructFeatureContext, args: { ref: Ref; source: Ref | null }): Return {
  const { engine } = ctx;
  const node = volumeNode(ctx, args.ref);
  if (args.source !== null) {
    const source = volumeNode(ctx, args.source);
    if (source.id === node.id) {
      const code = 'struct.volume.color-self';
      throw codedError(code, codeMessage(code, { label: `'${node.label}'` }));
    }
  }
  const volume = volumeData(engine, node.id);
  const theme = colorThemeFrom(engine, args.source, volume);
  const b = engine.build();
  const changed: Ref[] = [];
  for (const ref of representationsOf(ctx, node.id)) {
    const p = cellOf(engine, ref).transform.params as ReprParams;
    const now =
      p.colorTheme.name === 'external-volume' ? ((p.colorTheme.params.volume as { ref?: string })?.ref ?? null) : null;
    if (now === args.source && (args.source !== null || p.colorTheme.name === 'uniform')) continue;
    b.to(ref).update({ ...p, colorTheme: theme });
    changed.push(ref);
  }
  if (!changed.length) return Unchanged(`'${node.label}' is colored so already`);
  await commitChecked(engine, b, { updated: changed });
  return Changed(args.source ? `'${node.label}' colored from another volume` : `'${node.label}' colored by its own`);
}

export async function transform(ctx: StructFeatureContext, args: { ref: Ref; matrix: readonly number[] }): Return {
  const { engine } = ctx;
  const node = volumeNode(ctx, args.ref);
  const structure = streamedFor(engine, node.id);
  if (structure) {
    // streamed density is fetched for the structure in its frame: it moves with it (plugin › Volumes)
    const code = 'struct.volume.streamed';
    const name = ctx.models.scene.get(structure)?.label ?? structure;
    throw codedError(
      code,
      codeMessage(code, { label: `'${node.label}'`, structure: `'${name}'` }),
      undefined,
      undefined,
      {
        structure,
      },
    );
  }
  if (args.matrix.length !== 16 || args.matrix.some((v) => !Number.isFinite(v))) {
    const code = 'struct.volume.bad-matrix';
    throw codedError(code, codeMessage(code, { count: args.matrix.length }), undefined, undefined, { field: 'matrix' });
  }
  const matrix = Mat4.fromArray(Mat4(), args.matrix as number[], 0);
  if (!(await setPlacement(engine, node.id, matrix, PlacedVolume)))
    return Unchanged(`'${node.label}' is placed so already`);
  return Changed(`'${node.label}' transformed`);
}

// Density streaming (plugin › Volumes › Streaming): the engine's streaming behavior on a structure, its reads through
// the asset manager (the header by the engine's `fetch`, routed; the data by `managers.asset`), counted as `streaming`
// pending work until its last queued query has run, which `settle` waits for.

const InfoTransformer = StreamingTransformers.info;
const BehaviorTransformer = StreamingTransformers.behavior;

function childOf(engine: PluginContext, ref: Ref, transformer: string): StateObjectCell | undefined {
  const { tree, cells } = engine.state.data;
  let out: StateObjectCell | undefined;
  tree.children.get(ref)?.forEach((c) => {
    const cell = cells.get(c);
    if (!out && cell?.transform.transformer.id === transformer) out = cell;
  });
  return out;
}

/** What `InitVolumeStreaming` starts a structure's streaming with; refused where there is none. */
function streamingStart(ctx: StructFeatureContext, args: SetStreamingArgs) {
  const { engine, config } = ctx;
  const structure = nodeOf(ctx.models.scene, args.structure, ['structure'], 'structure');
  const server = config.volume.streaming.server;
  if (!server) {
    const code = 'struct.volume.no-server';
    throw codedError(code, codeMessage(code), 'Set config.volume.streaming.server');
  }
  const cell = cellOf(engine, structure.id);
  // the engine's own judgement: one model whose entry the server can have a map of (`probablyHasDensityMap`)
  const applies = InitVolumeStreaming.definition.isApplicable?.(cell.obj as never, cell.transform as never, engine);
  const defaults = PD.getDefaultValues(InitVolumeStreaming.definition.params!(cell.obj as never, engine));
  if (applies === false || !defaults.entries.length || !defaults.entries[0].id) {
    const code = 'struct.volume.no-density';
    throw codedError(code, codeMessage(code, { label: `'${structure.label}'` }));
  }
  const channelParams = Object.fromEntries(
    Object.entries(config.volume.streaming.levels)
      .filter(([, v]) => typeof v === 'number')
      .map(([k, v]) => [k, { isoValue: EngineVolume.IsoValue.relative(v as number) }]),
  );
  return {
    ...defaults,
    defaultView: ViewNames[args.view ?? 'auto'],
    options: { ...defaults.options, serverUrl: server, channelParams, beside: true },
  };
}

/** Whether a run turns the streaming on: there is none, or one that failed is made again. */
function isTurnOn(ctx: StructFeatureContext, args: SetStreamingArgs): boolean {
  if (args.on === false || ctx.models.scene.get(args.structure)?.kind !== 'structure') return false;
  const { info, broken } = streamOf(ctx.engine, args.structure);
  return !info || (!!args.retry && broken !== undefined);
}

/** A structure's stream: its cells, its behavior, and why it has none (its header or its first region failed). */
function streamOf(engine: PluginContext, structure: Ref) {
  const info = childOf(engine, decoratedParent(engine, structure), InfoTransformer);
  const cell = info && childOf(engine, info.transform.ref, BehaviorTransformer);
  const behavior = cell?.obj?.data as VolumeStreaming.Behavior | undefined;
  const failed = [info, cell].find((c) => c?.status === 'error');
  const broken =
    failed || (info && !behavior)
      ? (failed?.errorText ?? 'no streaming behavior').replace(/^(Error: )+/, '')
      : undefined;
  return { info, cell, behavior, broken };
}

const streamFailed = (label: string, e: unknown) => {
  const code = 'struct.volume.stream-failed';
  const message = redactText((e instanceof Error ? e.message : String(e)).replace(/^Error: /, ''));
  return codedError(code, codeMessage(code, { label: `'${label}'`, message }), 'Retry');
};

/** A run's reads beside the lane (plugin › Volumes › Streaming, Beside the lane): the headers before it, a region after. */
class PreparedStream implements PreparedRun {
  source: VolumeStreamingSource | undefined;
  /** The stream the run left, whose region is read; `made`: it turned it on. */
  behavior: VolumeStreaming.Behavior | undefined;
  made = false;
  /** It changed the document: its step is the last when it ends. */
  changed = false;
  /** The regions asked for before it. */
  asked = 0;

  constructor(
    private readonly ctx: StructFeatureContext,
    private readonly args: SetStreamingArgs,
    private readonly options: StructRunOptions,
  ) {}

  /** The answer waits for the region; stopped then, what the run did is taken back. */
  async again(signal: AbortSignal): Promise<boolean> {
    const { behavior, ctx, args } = this;
    // (a drag's values: each is drawn as it is read)
    if (!behavior || (!this.made && this.options.gesture !== undefined)) return false;
    const step = ctx.models.history.steps.value[0];
    const label = ctx.models.scene.get(args.structure)?.label ?? args.structure;
    try {
      await untilStopped(behavior.whenRead(this.asked), signal);
      return false;
    } catch (e) {
      if (!signal.aborted) throw streamFailed(label, e);
      if (this.changed) await this.#takeBack(step);
      throw e;
    } finally {
      if (ctx.models.scene.get(args.structure)) commitStreaming(ctx, args.structure);
    }
  }

  async #takeBack(step: object | undefined) {
    const { ctx, args, options } = this;
    const run = ctx.commands.run as unknown as (id: string, args: object, o: object) => Promise<unknown>;
    const own = { origin: 'host', quiet: true } as const;
    // in its gesture the step is the gesture's, dropped as it is put back; else it is the last one, or others are over it
    if (options.gesture === undefined && step && ctx.models.history.steps.value[0] === step)
      await run.call(ctx.commands, 'history.undo', {}, own);
    else if (this.made)
      await run.call(
        ctx.commands,
        'volume.set-streaming',
        { structure: args.structure, on: false },
        { ...own, ...(options.gesture !== undefined ? { gesture: options.gesture } : {}) },
      );
  }

  dispose() {}
}

/** `work`, or the abort of `signal` as soon as it comes. */
async function untilStopped(work: Promise<void>, signal: AbortSignal): Promise<void> {
  let stop = () => {};
  try {
    await Promise.race([
      work,
      new Promise<never>((_, reject) => {
        stop = () => reject(signal.reason ?? new Error('Aborted'));
        if (signal.aborted) stop();
        else signal.addEventListener('abort', stop, { once: true });
      }),
    ]);
  } finally {
    signal.removeEventListener('abort', stop);
  }
}

/** Before the lane: what a turn-on makes its nodes from, read by the run's own assets. */
export async function beforeStreaming(
  ctx: StructFeatureContext,
  args: SetStreamingArgs,
  assets: AssetManager | undefined,
  signal: AbortSignal,
  options: StructRunOptions,
): Promise<PreparedRun | undefined> {
  if (args.on === false) return undefined;
  const prepared = new PreparedStream(ctx, args, options);
  if (!isTurnOn(ctx, args)) return prepared;
  const { engine } = ctx;
  const params = streamingStart(ctx, args);
  const reads = stoppedBy(assets ?? engine.managers.asset, signal);
  const reader = { config: engine.config, fetch: fetchThrough(() => reads) as PluginContext['fetch'] };
  try {
    prepared.source = await engine.runTask(
      Task.create('Density streaming', (ctx) => readVolumeStreamingSource(reader, params, ctx)),
    );
  } catch (e) {
    signal.throwIfAborted();
    throw streamFailed(ctx.models.scene.get(args.structure)?.label ?? args.structure, e);
  }
  return prepared;
}

export async function setStreaming(
  ctx: StructFeatureContext,
  args: SetStreamingArgs,
  signal: AbortSignal,
  options: StructRunOptions,
): Return {
  try {
    return await setStreamingNow(ctx, args, signal, options);
  } finally {
    // what it made committed to `models.density` before the run ends: a transaction settles on it
    if (!signal.aborted && ctx.models.scene.get(args.structure)) {
      try {
        commitStreaming(ctx, args.structure);
      } catch {
        // a structure gone or unreadable: its read model keeps its last read
      }
    }
  }
}

async function setStreamingNow(
  ctx: StructFeatureContext,
  args: SetStreamingArgs,
  signal: AbortSignal,
  options: StructRunOptions,
): Return {
  const { engine, config } = ctx;
  const prepared = options.prepared as PreparedStream | undefined;
  // who the stream reads as from now on: this run's origin (plugin › Volumes › Streaming)
  const scope = readScopeOf(options.scope ?? { origin: options.origin ?? 'person' })!;
  const structure = nodeOf(ctx.models.scene, args.structure, ['structure'], 'structure');
  let { info, broken } = streamOf(engine, structure.id);
  if (args.on === false) {
    if (!info) return Unchanged(`'${structure.label}' streams no density`);
    // its reads no longer bound
    streamsOf(ctx.config)?.end(info.transform.ref);
    await removeCell(engine, info.transform.ref);
    return Changed(`'${structure.label}': density off`);
  }
  if (!config.volume.streaming.server) streamingStart(ctx, args);
  // cells that failed are made again by `retry`; a stream that is there reads its region again
  if (info && broken !== undefined) {
    if (!args.retry) throw streamFailed(structure.label, broken);
    streamsOf(ctx.config)?.end(info.transform.ref);
    await removeCell(engine, info.transform.ref);
    info = undefined;
  }
  let made = false;
  if (!info) {
    const start = streamingStart(ctx, args);
    const params = { ...start, options: { ...start.options, source: prepared?.source } };
    let failure: string | undefined;
    try {
      // under a moved structure's conformation transform: it moves with it, and is found there
      const task = engine.state.data.applyAction(InitVolumeStreaming, params, decoratedParent(engine, structure.id));
      const stop = () => engine.managers.task.requestAbort(task.id, 'Cancelled');
      signal.addEventListener('abort', stop, { once: true });
      try {
        await engine.runTask(task);
      } finally {
        signal.removeEventListener('abort', stop);
      }
    } catch (e) {
      failure = e instanceof Error ? e.message : String(e);
    }
    info = childOf(engine, decoratedParent(engine, structure.id), InfoTransformer);
    if ((failure !== undefined || signal.aborted) && info) {
      // nothing half-built: the info that failed, or was stopped, goes with the run
      await removeCell(engine, info.transform.ref);
      info = undefined;
    }
    signal.throwIfAborted();
    if (!info || info.status === 'error')
      throw streamFailed(structure.label, failure ?? info?.errorText ?? 'no header');
    const data = info.obj?.data as { serverUrl: string; entries: { kind: string; dataId: string }[] } | undefined;
    const prefixes = (data?.entries ?? []).map((e) =>
      urlCombine(data!.serverUrl, `${e.kind}/${e.dataId.toLowerCase()}`),
    );
    streamsOf(ctx.config)?.adopt(info.transform.ref, prefixes, scope);
    made = true;
  }
  const behavior = childOf(engine, info.transform.ref, BehaviorTransformer);
  const stream = behavior?.obj?.data as VolumeStreaming.Behavior | undefined;
  if (!behavior || !stream) throw streamFailed(structure.label, 'no streaming behavior');
  const streams = streamsOf(ctx.config);
  // one nobody set up (a session's, a document's) read in the state's updates until now; the region this run asks for is
  // its own, whoever reads the next
  const isOwned = !!streams?.scopeOf(info.transform.ref);
  if (!made) stream.readsBeside({ held: !isOwned });
  // whose failure is this run's: a new stream's region, else one asked for from now on
  const asked = made ? -1 : stream.regionsAsked;
  // an edit of a channel asks for no region: it waits for none, and none that failed is read again for it
  const asksRegion = made || Object.keys(args).some((k) => k !== 'structure' && k !== 'channels');
  const current = behavior.transform.params as VolumeStreaming.Params;
  const infoData = info.obj?.data as { entries?: unknown[] } | undefined;
  const engineView = engineViewDefaults(ctx, infoData?.entries?.[0], cellOf(engine, structure.id).obj?.data);
  const next = streamingParams(
    ctx,
    current,
    made
      ? {
          ...args,
          // the selection's radius (Å) by default; around the camera v5's own (relative to the field of view)
          radius: args.radius ?? (args.view === 'camera-target' ? undefined : config.volume.streaming.radius),
          detail: args.detail ?? config.volume.streaming.detail,
        }
      : args,
    engineView,
  );
  let updated = false;
  let again = false;
  try {
    updated = await updateCellParams(engine, behavior.transform.ref, next);
    again = !made && asksRegion && stream.retry();
    if (!isOwned && stream.region) {
      const off = streams?.bind([stream.region], scope) ?? (() => {});
      void stream.whenRead().then(off, off);
    }
  } finally {
    // its region read from here on: as who set it up, and only the one these params say
    if (made || !isOwned) stream.start();
  }
  streams?.record(info.transform.ref);
  // a channel's eye: its visual cell's
  let shown = false;
  for (const [name, c] of Object.entries(args.channels ?? {})) {
    engine.state.data.tree.children.get(behavior.transform.ref)?.forEach((ref) => {
      const cell = engine.state.data.cells.get(ref);
      if (cell?.transform.tags?.includes(name) && setCellVisible(engine, ref, c.on)) shown = true;
    });
  }
  const changed = made || updated || shown;
  if (!changed && !again) return Unchanged(`'${structure.label}' streams so already`);
  if (prepared) {
    if (asksRegion) Object.assign(prepared, { behavior: stream, made, changed, asked });
  } else if (asksRegion) {
    // in another run or a group, which has the lane: it waits there
    try {
      await untilStopped(stream.whenRead(asked), signal);
    } catch (e) {
      signal.throwIfAborted();
      throw streamFailed(structure.label, e);
    }
  }
  if (!changed) return Unchanged(`'${structure.label}': density read again`);
  return Changed(`'${structure.label}': density ${made ? 'on' : 'set'}`);
}

/**
 * v5's Boxify (`BoxifyVolumeStreaming`): the box the selection view holds now, grown by its radius, becomes the view
 * (`box`): the density stays where it is while the focus moves. Refused unless the stream is around a selection that
 * has made a box.
 */
export async function boxifyStreaming(ctx: StructFeatureContext, args: { structure: Ref }): Return {
  const { engine } = ctx;
  const structure = nodeOf(ctx.models.scene, args.structure, ['structure'], 'structure');
  const label = `'${structure.label}'`;
  const refuse = (message: string) =>
    codedError('struct.volume.not-boxable', codeMessage('struct.volume.not-boxable', { label, message }));
  const info = childOf(engine, decoratedParent(engine, structure.id), InfoTransformer);
  const behavior = info && childOf(engine, info.transform.ref, BehaviorTransformer);
  if (!behavior) throw refuse('its density is not streamed');
  // the behavior's own params: the box follows the focus there, the cell's keep what was set
  const live = (behavior.obj?.data as VolumeStreaming.Behavior | undefined)?.params ?? behavior.transform.params;
  const view = (live as VolumeStreaming.Params).entry.params.view;
  if (view.name !== 'selection-box') throw refuse('its density is not streamed around a selection');
  const { bottomLeft, topRight, radius } = view.params;
  if (Vec3.exactEquals(bottomLeft, topRight)) throw refuse('nothing is selected yet');
  const box = Box3D.create(Vec3.clone(bottomLeft), Vec3.clone(topRight));
  Box3D.expand(box, box, Vec3.create(radius, radius, radius));
  const next = VolumeStreaming.copyParams(behavior.transform.params as VolumeStreaming.Params);
  next.entry.params.view = { name: 'box', params: { bottomLeft: box.min, topRight: box.max } } as never;
  await updateCellParams(engine, behavior.transform.ref, next);
  return Changed(`${label}: the density box is permanent`);
}

type InfoData = {
  serverUrl: string;
  entries: {
    kind: string;
    dataId: string;
    header: {
      availablePrecisions: { maxVoxels: number }[];
      sampling: { valuesInfo: { min: number; max: number; mean: number; sigma: number }[] }[];
    };
  }[];
};

/** A streamed region's histogram, by the region's map object: computed once a region (one pass over its values). */
const RegionHistograms = new WeakMap<object, readonly number[]>();

/**
 * The region's values in `bins` bins over the header's range (its axis: the whole map's statistics), so a histogram is
 * drawn on the same axis as the levels; none before the first region, or for the engine's one-value stand-in.
 */
function withHistogram(
  data: EngineVolume | undefined,
  stats: { readonly min: number; readonly max: number } | undefined,
  bins: number,
): { histogram?: readonly number[] } {
  const values = data?.grid.cells.data;
  if (!data || !stats || !values || values.length < 2 || !(stats.max > stats.min)) return {};
  let h = RegionHistograms.get(data);
  if (!h) {
    h = Array.from(calculateHistogram(values, bins, { min: stats.min, max: stats.max }).counts);
    RegionHistograms.set(data, h);
  }
  return { histogram: h };
}

/**
 * `volume.get-streaming`: the structure's streaming as its Density row and form show it (plugin › Volumes › Streaming):
 * read from the engine, committed to `models.density`, and returned as it composes (committed ⊕ pending).
 */
export async function getStreaming(ctx: StructFeatureContext, args: { structure: Ref }): Return<StreamingState> {
  const state = commitStreaming(ctx, args.structure);
  const density = densityOf(ctx.config);
  return { changed: false, data: density?.stream(state.structure).value ?? state };
}

/** The engine's streaming of a structure, committed to `models.density` (its reader set for Undo's reads). */
function commitStreaming(ctx: StructFeatureContext, structure: Ref): StreamingState {
  const state = readStreaming(ctx, structure);
  const density = densityOf(ctx.config);
  if (density) {
    density.reader ??= async (s) => {
      try {
        return readStreaming(ctx, s);
      } catch {
        return undefined;
      }
    };
    density._commit(state.structure, state);
  }
  return state;
}

function readStreaming(ctx: StructFeatureContext, ref: Ref): StreamingState {
  const args = { structure: ref };
  const { engine, config } = ctx;
  const structure = nodeOf(ctx.models.scene, args.structure, ['structure'], 'structure');
  const cell = cellOf(engine, structure.id);
  const server = config.volume.streaming.server ?? undefined;
  let offered = false;
  if (server && cell.obj) {
    // the engine's own judgement, as `set-streaming`'s: one model whose entry the server can have a map of
    const applies = InitVolumeStreaming.definition.isApplicable?.(cell.obj as never, cell.transform as never, engine);
    const defaults = PD.getDefaultValues(InitVolumeStreaming.definition.params!(cell.obj as never, engine));
    offered = applies !== false && !!defaults.entries[0]?.id;
  }
  const { info, cell: behavior, behavior: stream, broken } = streamOf(engine, structure.id);
  const off = (state: StreamingState['state'], message?: string): StreamingState => ({
    structure: structure.id,
    offered,
    on: false,
    state,
    ...(message ? { message } : {}),
    ...(server ? { server } : {}),
    details: [],
    channels: [],
  });
  if (!info) return off('off');
  if (broken !== undefined) return { ...off('failed', redactText(broken)), ref: info.transform.ref };
  const data = info.obj?.data as InfoData | undefined;
  const entry = data?.entries[0];
  // its first region not read: the eye is off, Retry reads again
  if (stream?.failed !== undefined && !stream.isDrawn)
    return { ...off('failed', redactText(stream.failed)), ref: info.transform.ref };
  const params = behavior?.transform.params as VolumeStreaming.Params | undefined;
  const e = params?.entry.params;
  const view = e?.view as StreamingView | undefined;
  const sampling = entry?.header.sampling[0];
  const visuals = new Map<string, Ref>();
  if (behavior)
    engine.state.data.tree.children.get(behavior.transform.ref)?.forEach((ref) => {
      const c = engine.state.data.cells.get(ref);
      const name = (c?.transform.params as { channel?: string } | undefined)?.channel;
      if (name) visuals.set(name, ref);
    });
  // the region read now: its values by channel (Fo-Fc's two levels share one map)
  const region = stream?.channels;
  const channels: StreamingChannel[] = Object.entries(
    (e?.channels ?? {}) as Record<string, VolumeStreaming.ChannelParams>,
  ).map(([name, c]) => {
    const stats = sampling?.valuesInfo[name.startsWith('fo-fc') ? 1 : 0];
    const iso = c.isoValue;
    const level =
      iso.kind === 'relative' ? iso.relativeValue : stats ? (iso.absoluteValue - stats.mean) / (stats.sigma || 1) : 0;
    const ref = visuals.get(name);
    return {
      name,
      label: ChannelLabels[name] ?? name,
      ...(ref ? { ref } : {}),
      on: ref ? !engine.state.data.cells.get(ref)!.state.isHidden : false,
      level,
      color: c.color as number,
      opacity: c.opacity,
      wireframe: c.wireframe,
      ...(stats ? { stats: { min: stats.min, max: stats.max, mean: stats.mean, sigma: stats.sigma } } : {}),
      ...withHistogram(region?.[name as VolumeStreaming.ChannelType]?.data, stats, config.volume.histogramBins),
    };
  });
  const arrived = !stream?.isWaiting && Object.keys(stream?.channels ?? {}).length > 0;
  const state: StreamingState = {
    structure: structure.id,
    offered: true,
    ref: info.transform.ref,
    on: true,
    state: arrived ? 'on' : 'waiting',
    ...(stream?.isReading && !arrived ? { reading: true as const } : {}),
    ...(stream?.failed !== undefined ? { message: redactText(stream.failed) } : {}),
    ...(entry ? { kind: entry.kind, entry: entry.dataId } : {}),
    ...(data ? { server: data.serverUrl } : server ? { server } : {}),
    ...(view ? viewState(view) : {}),
    ...(e ? { detail: e.detailLevel } : {}),
    details: (entry?.header.availablePrecisions ?? []).map((p, i) => `${i + 1} · ${Math.cbrt(p.maxVoxels) | 0}³ cells`),
    channels,
  };
  return state;
}
