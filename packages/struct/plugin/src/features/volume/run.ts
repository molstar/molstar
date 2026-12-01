/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the `volume` commands run (plugin › Volumes), loaded at the first run: a map's load as one step with its iso
// level, the representations' edits as desired state (the same write twice changes nothing, EC-9), color from another
// volume, a transform, and density streaming on a structure through the engine's streaming behavior.

import type { StateObjectCell, StateObjectSelector } from '@molstar/core/state';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Box3D } from '@molstar/core/math/geometry';
import { calculateHistogram } from '@molstar/core/math/histogram';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Volume as EngineVolume } from '@molstar/model/model/volume';
import type { PluginContext } from '@molstar/plugin/context';
import { VolumeStreaming } from '@molstar/plugin/behavior/dynamic/volume-streaming/behavior';
import { InitVolumeStreaming } from '@molstar/plugin/behavior/dynamic/volume-streaming/transformers';
import { createVolumeRepresentationParams } from '@molstar/plugin/state/helpers/volume-representation-params';
import { VolumeTransform } from '@molstar/plugin/state/transforms/volume/ops';
import { VolumeRepresentation3D } from '@molstar/plugin/state/transforms/volume/representation';
import type { StructCommandReturn, StructRunOptions } from '../../commands/types.js';
import { entryLocation } from '../../load/entries.js';
import { volumeSourceId } from './config.js';
import { asStep } from '../../load/runs.js';
import { cellRefs, madeSince } from '../../load/made.js';
import {
  boundedUrlCell,
  dataCell,
  headOf,
  type LoadContext,
  loadedUrl,
  nameOf,
  loadedFormat,
  readerOf,
  type Source,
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
  updateCellParams,
} from '../../models/scene-edit.js';
import { decoratorOf, ownChain, tipOf } from '../../models/scene-cells.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError, isCodedError } from '../../reporting/errors.js';
import { redactText } from '../../security/text.js';
import type { StructFeatureContext } from '../../spec.js';
import { streamedFor } from './streamed.js';
import { formatsOf } from '../data-loads/index.js';
import { readScopeOf } from '../security/index.js';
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
import { Color } from '@molstar/core/util/color';
import { decoratedParent } from '../../engine/decorators.js';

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
    const label = args.label || args.url.split(/[?#]/)[0].split('/').pop() || args.url;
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
  if ('url' in source && !args.copy && loadedUrl(engine, source.url)) {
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
    // a lazy owner's volume format: its owner loads first (EC-54)
    format = await loadedFormat(lc, format);
    if (format.category !== 'volume') {
      const code = 'struct.volume.not-a-volume';
      throw codedError(code, codeMessage(code, { label: `'${label}'`, format: format.label }));
    }
    const parsed = await readerOf(lc, format).parse(engine, data, { entryId: args.id });
    let volumes = volumesOf(parsed);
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
  await s.commit();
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
  let changed = 0;
  for (const ref of reprs) {
    const p = cellOf(engine, ref).transform.params as ReprParams;
    // only the representations with a level (an isosurface; a slice or dots have none)
    if (!('isoValue' in p.type.params) || sameValue(p.type.params.isoValue, iso)) continue;
    b.to(ref).update({ ...p, type: { ...p.type, params: { ...p.type.params, isoValue: iso } } });
    changed++;
  }
  const level = `${args.value}${args.unit === 'sigma' ? ' σ' : ''}`;
  if (!changed) return Unchanged(`'${node.label}' is at ${level} already`);
  await b.commit();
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
  let changed = 0;
  for (const ref of representationsOf(ctx, node.id)) {
    const p = cellOf(engine, ref).transform.params as ReprParams;
    const now =
      p.colorTheme.name === 'external-volume' ? ((p.colorTheme.params.volume as { ref?: string })?.ref ?? null) : null;
    if (now === args.source && (args.source !== null || p.colorTheme.name === 'uniform')) continue;
    b.to(ref).update({ ...p, colorTheme: theme });
    changed++;
  }
  if (!changed) return Unchanged(`'${node.label}' is colored so already`);
  await b.commit();
  return Changed(args.source ? `'${node.label}' colored from another volume` : `'${node.label}' colored by its own`);
}

export async function transform(ctx: StructFeatureContext, args: { ref: Ref; matrix: readonly number[] }): Return {
  const { engine } = ctx;
  const node = volumeNode(ctx, args.ref);
  const structure = streamedFor(engine, node.id);
  if (structure) {
    // streamed density is fetched for the structure in its frame: it moves with it (plugin › Volumes › Transform)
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
  const params = {
    transform: {
      name: 'matrix' as const,
      params: { data: Mat4.fromArray(Mat4(), args.matrix as number[], 0), transpose: false },
    },
  };
  const existing = decoratorOf(engine, node.id, `ms-plugin.${VolumeTransform.definition.name}`);
  if (existing) {
    if (!(await updateCellParams(engine, existing, params))) return Unchanged(`'${node.label}' is placed so already`);
  } else {
    await engine.build().to(node.id).apply(VolumeTransform, params).commit();
  }
  return Changed(`'${node.label}' transformed`);
}

// Density streaming (plugin › Volumes › Streaming): the engine's streaming behavior on a structure, its reads through
// the asset manager (the header by the engine's `fetch`, routed; the data by `managers.asset`), counted as `streaming`
// pending work until its last queued query has run, which `settle` waits for.

const InfoTransformer = StreamingTransformers.info;
const BehaviorTransformer = StreamingTransformers.behavior;

const ViewNames: Readonly<Record<NonNullable<SetStreamingArgs['view']>, VolumeStreaming.ViewTypes>> = {
  auto: 'auto',
  box: 'box',
  selection: 'selection-box',
  'camera-target': 'camera-target',
  cell: 'cell',
};

function childOf(engine: PluginContext, ref: Ref, transformer: string): StateObjectCell | undefined {
  const { tree, cells } = engine.state.data;
  let out: StateObjectCell | undefined;
  tree.children.get(ref)?.forEach((c) => {
    const cell = cells.get(c);
    if (!out && cell?.transform.transformer.id === transformer) out = cell;
  });
  return out;
}

/** The streaming behavior's params with what the command asks over them. */
function streamingParams(
  ctx: StructFeatureContext,
  current: VolumeStreaming.Params,
  args: SetStreamingArgs,
  engineView: (name: VolumeStreaming.ViewTypes) => object,
): VolumeStreaming.Params {
  const s = ctx.config.volume.streaming;
  const p = VolumeStreaming.copyParams(current);
  const entry = p.entry.params;
  // corners given are v5's static box (`box`)
  const viewArg = args.view ?? (args.box ? 'box' : undefined);
  if (viewArg !== undefined) {
    const name = ViewNames[viewArg];
    if (entry.view.name !== name) entry.view = { name, params: { ...engineView(name) } } as never;
  }
  const view = entry.view as { name: string; params: Record<string, unknown> & { radius?: number } };
  if ((view.name === 'auto' || view.name === 'selection-box') && 'radius' in view.params)
    view.params.radius = args.radius ?? view.params.radius ?? s.radius;
  // around the camera: v5's radius, relative to the field of view (0 to 1), and the least detail inside it
  if (view.name === 'camera-target') {
    if (args.radius !== undefined) view.params.radius = args.radius;
    if (args.dynamicDetail !== undefined) view.params.dynamicDetailLevel = args.dynamicDetail;
  }
  if (view.name === 'auto' && args.selectionDetail !== undefined)
    view.params.selectionDetailLevel = args.selectionDetail;
  if (view.name === 'box' && args.box) {
    view.params.bottomLeft = Vec3.create(args.box.min[0], args.box.min[1], args.box.min[2]);
    view.params.topRight = Vec3.create(args.box.max[0], args.box.max[1], args.box.max[2]);
  }
  if (args.detail !== undefined) entry.detailLevel = args.detail;
  if (args.channels) {
    const channels = { ...entry.channels } as Record<string, VolumeStreaming.ChannelParams>;
    for (const [name, c] of Object.entries(args.channels)) {
      if (!channels[name]) continue;
      // a level in σ, and v5's channel params (plugin › Volumes › Streaming)
      channels[name] = {
        ...channels[name],
        ...(c.level !== undefined ? { isoValue: EngineVolume.IsoValue.relative(c.level) } : {}),
        ...(c.color !== undefined ? { color: Color(c.color) } : {}),
        ...(c.opacity !== undefined ? { opacity: c.opacity } : {}),
        ...(c.wireframe !== undefined ? { wireframe: c.wireframe } : {}),
      };
    }
    entry.channels = channels as never;
  }
  return p;
}

/**
 * A view's params at v5's defaults (a view switched to): the engine's own (`VolumeStreaming.createEntryParams` for the
 * entry and the structure: the static box the structure's bounds, the details clamped to the server's), the radius
 * around a selection `config.volume.streaming.radius`.
 */
function engineViewDefaults(ctx: StructFeatureContext, entryData: unknown, structure: unknown) {
  return (name: VolumeStreaming.ViewTypes): object => {
    const all = PD.getDefaultValues(
      VolumeStreaming.createEntryParams({
        entryData: entryData as never,
        defaultView: name,
        structure: structure as never,
      }),
    );
    const params = { ...(all.view.params as Record<string, unknown>) };
    if ((name === 'auto' || name === 'selection-box') && 'radius' in params)
      params.radius = ctx.config.volume.streaming.radius;
    return params;
  };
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
  // who the stream reads as from now on: this run's origin (plugin › Volumes › Streaming)
  const scope = readScopeOf(options.scope ?? { origin: options.origin ?? 'person' })!;
  const structure = nodeOf(ctx.models.scene, args.structure, ['structure'], 'structure');
  const server = config.volume.streaming.server;
  let info = childOf(engine, decoratedParent(engine, structure.id), InfoTransformer);
  if (args.on === false) {
    if (!info) return Unchanged(`'${structure.label}' streams no density`);
    // its reads no longer bound (a query in flight ends as the engine's: dropping it is the engine's, plugin › Volumes)
    streamsOf(ctx.config)?.end(info.transform.ref);
    await removeCell(engine, info.transform.ref);
    return Changed(`'${structure.label}': density off`);
  }
  if (!server) {
    const code = 'struct.volume.no-server';
    throw codedError(code, codeMessage(code), 'Set config.volume.streaming.server');
  }
  // a failed info (the header unread) is made again by `retry`
  if (info && (args.retry || info.status === 'error')) {
    if (!args.retry) {
      const code = 'struct.volume.stream-failed';
      throw codedError(
        code,
        codeMessage(code, { label: `'${structure.label}'`, message: info.errorText ?? '' }),
        'Retry',
      );
    }
    streamsOf(ctx.config)?.end(info.transform.ref);
    await removeCell(engine, info.transform.ref);
    info = undefined;
  }
  let made = false;
  if (!info) {
    const cell = cellOf(engine, structure.id);
    // the engine's own judgement: one model whose entry the server can have a map of (`probablyHasDensityMap`)
    const applies = InitVolumeStreaming.definition.isApplicable?.(cell.obj as never, cell.transform as never, engine);
    const defaults = PD.getDefaultValues(InitVolumeStreaming.definition.params!(cell.obj as never, engine));
    if (applies === false || !defaults.entries.length || !defaults.entries[0].id) {
      const code = 'struct.volume.no-density';
      throw codedError(code, codeMessage(code, { label: `'${structure.label}'` }));
    }
    const levels = config.volume.streaming.levels;
    const channelParams = Object.fromEntries(
      Object.entries(levels)
        .filter(([, v]) => typeof v === 'number')
        .map(([k, v]) => [k, { isoValue: EngineVolume.IsoValue.relative(v as number) }]),
    );
    const params = {
      ...defaults,
      defaultView: ViewNames[args.view ?? 'auto'],
      options: { ...defaults.options, serverUrl: server, channelParams },
    };
    let failure: string | undefined;
    try {
      // under a moved structure's conformation transform: it moves with it, and is found there
      const at = decoratedParent(engine, structure.id);
      await engine.runTask(engine.state.data.applyAction(InitVolumeStreaming, params, at));
    } catch (e) {
      failure = e instanceof Error ? e.message : String(e);
    }
    signal.throwIfAborted();
    info = childOf(engine, decoratedParent(engine, structure.id), InfoTransformer);
    if (failure !== undefined && info) {
      // nothing half-built: the info that failed goes with the run
      await removeCell(engine, info.transform.ref);
      info = undefined;
    }
    if (!info || info.status === 'error') {
      const code = 'struct.volume.stream-failed';
      throw codedError(
        code,
        codeMessage(code, {
          label: `'${structure.label}'`,
          message: redactText(failure ?? info?.errorText ?? 'no header'),
        }),
        'Retry',
      );
    }
    const data = info.obj?.data as { serverUrl: string; entries: { kind: string; dataId: string }[] } | undefined;
    const prefixes = (data?.entries ?? []).map((e) =>
      urlCombine(data!.serverUrl, `${e.kind}/${e.dataId.toLowerCase()}`),
    );
    streamsOf(ctx.config)?.adopt(info.transform.ref, prefixes, scope);
    made = true;
  }
  const behavior = childOf(engine, info.transform.ref, BehaviorTransformer);
  if (!behavior) {
    const code = 'struct.volume.stream-failed';
    throw codedError(
      code,
      codeMessage(code, { label: `'${structure.label}'`, message: 'no streaming behavior' }),
      'Retry',
    );
  }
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
  const updated = await updateCellParams(engine, behavior.transform.ref, next);
  // a channel's eye: its visual cell's
  let shown = false;
  for (const [name, c] of Object.entries(args.channels ?? {})) {
    engine.state.data.tree.children.get(behavior.transform.ref)?.forEach((ref) => {
      const cell = engine.state.data.cells.get(ref);
      if (cell?.transform.tags?.includes(name) && setCellVisible(engine, ref, c.on)) shown = true;
    });
  }
  if (!made && !updated && !shown) return Unchanged(`'${structure.label}' streams so already`);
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

/** The engine's view names in the command's words (`selection-box` is `selection`). */
const ViewWords: Readonly<Record<string, StreamingState['view']>> = {
  auto: 'auto',
  'selection-box': 'selection',
  'camera-target': 'camera-target',
  cell: 'cell',
  off: 'off',
  box: 'box',
};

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
  const info = childOf(engine, decoratedParent(engine, structure.id), InfoTransformer);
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
  if (info.status === 'error') return { ...off('failed', info.errorText), ref: info.transform.ref };
  const data = info.obj?.data as InfoData | undefined;
  const entry = data?.entries[0];
  const behavior = childOf(engine, info.transform.ref, BehaviorTransformer);
  const params = behavior?.transform.params as VolumeStreaming.Params | undefined;
  const e = params?.entry.params;
  const view = e?.view as
    | {
        name: string;
        params: {
          radius?: number;
          bottomLeft?: Vec3;
          topRight?: Vec3;
          dynamicDetailLevel?: number;
          selectionDetailLevel?: number;
        };
      }
    | undefined;
  const sampling = entry?.header.sampling[0];
  const visuals = new Map<string, Ref>();
  if (behavior)
    engine.state.data.tree.children.get(behavior.transform.ref)?.forEach((ref) => {
      const c = engine.state.data.cells.get(ref);
      const name = (c?.transform.params as { channel?: string } | undefined)?.channel;
      if (name) visuals.set(name, ref);
    });
  // the region read now: its values by channel (Fo-Fc's two levels share one map)
  const region = (behavior?.obj?.data as VolumeStreaming.Behavior | undefined)?.channels;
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
  const arrived = Object.keys((behavior?.obj?.data as { channels?: object } | undefined)?.channels ?? {}).length > 0;
  const state: StreamingState = {
    structure: structure.id,
    offered: true,
    ref: info.transform.ref,
    on: true,
    state: arrived ? 'on' : 'waiting',
    ...(entry ? { kind: entry.kind, entry: entry.dataId } : {}),
    ...(data ? { server: data.serverUrl } : server ? { server } : {}),
    ...(view
      ? {
          view: ViewWords[view.name] ?? 'auto',
          ...(view.params.radius !== undefined ? { radius: view.params.radius } : {}),
          ...(view.name === 'box' && view.params.bottomLeft && view.params.topRight
            ? { box: { min: [...view.params.bottomLeft], max: [...view.params.topRight] } }
            : {}),
          ...(view.params.dynamicDetailLevel !== undefined ? { dynamicDetail: view.params.dynamicDetailLevel } : {}),
          ...(view.params.selectionDetailLevel !== undefined
            ? { selectionDetail: view.params.selectionDetailLevel }
            : {}),
        }
      : {}),
    ...(e ? { detail: e.detailLevel } : {}),
    details: (entry?.header.availablePrecisions ?? []).map(
      (p, i) => `${i + 1} [ ${Math.cbrt(p.maxVoxels) | 0}³ cells ]`,
    ),
    channels,
  };
  return state;
}
