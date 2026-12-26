/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Snapshots as steps over the levels (plugin › Session › Snapshots): each of the engine's snapshot entries (the list
// is the engine's for now, plugin › Session › Runtime) one `step` node: its key, title, description, duration, the
// levels it includes, and its content as a patch over the session's `data` level (`config.session.stepForm`, a full
// state past `fullRatio` of the base) or a full state; the rest of the engine's snapshot (camera, options, its
// canvas as a look, never the engine's props: they hold the device's settings) as its `engine` record; transitions' frames with their data as data levels.

import { applyPatch, diff, patchFromNode, patchToNode } from '@molstar/core/repr/patch';
import { type Node, type Value, visitTree } from '@molstar/core/repr/tree';
import { StateTransform } from '@molstar/core/state';
import { UUID } from '@molstar/core/util/uuid';
import type { PluginState } from '@molstar/engine/state';
import type { PluginStateSnapshotManager } from '@molstar/engine/state/manager/snapshots';
import type { SessionLanguage } from './language.js';
import { readCells, type SessionReader } from './read.js';
import { refToId } from './ref-id.js';
import type { SessionConfig, SessionLevel } from './types.js';
import { componentsOf, interactivityOf } from './options.js';
import { kindOfTransformer } from './kinds.js';
import { decodeValue, encodeValue, isAsset } from './values.js';
import { isRecord, type Items } from '../values/fitted.js';
import { type CellIn, dataLevel, type SessionWriter } from './write.js';
import { stepMeta } from './meta.js';

export { type StepMeta, stepMeta } from './meta.js';

/** The engine snapshot's fields a step keeps in its `engine` record (focus and selection are not saved: transient). */
const EngineFields = [
  'camera',
  'interactivity',
  'structureComponentManager',
  'animation',
  'startAnimation',
  'custom',
  'onLoadMarkdownCommands',
] as const;

const TransitionFields = ['autoplay', 'loop'] as const;
const FrameFields = ['durationInMs', 'camera', 'canvas3d'] as const;

/** Of a value a file says, the fields read. */
function pickRecord<K extends string>(value: unknown, fields: readonly K[]): { [k in K]?: any } {
  const out: { [k in K]?: unknown } = {};
  if (value && typeof value === 'object')
    for (const f of fields) if (Object.hasOwn(value, f)) out[f] = (value as Record<string, unknown>)[f];
  return out;
}

const count = (n: Node) => {
  let c = 0;
  visitTree(n, () => {
    c++;
  });
  return c;
};

function cellsOf(snapshot: { tree: { transforms: readonly StateTransform.Serialized[] } }): CellIn[] {
  return snapshot.tree.transforms.map((t) => ({
    ref: t.ref,
    parent: t.parent,
    transformer: t.transformer,
    params: t.params,
    ...(t.state ? { state: t.state } : {}),
    ...(t.tags ? { tags: t.tags } : {}),
    ...(t.dependsOn ? { dependsOn: t.dependsOn } : {}),
  }));
}

/** What the engine reads into without asking, by field: of another shape it fails there, with nothing to say. */
const Shapes: { readonly [f in (typeof EngineFields)[number]]: (v: unknown) => boolean } = {
  camera: (v) => isRecord(v) && [v.current, v.focus].every((c) => c == null || isRecord(c)),
  interactivity: isRecord,
  structureComponentManager: isRecord,
  animation: (v) =>
    isRecord(v) &&
    isRecord(v.state) &&
    isRecord(v.state.params) &&
    typeof v.state.params.current === 'string' &&
    (v.state.animationState === 'stopped' || v.state.animationState === 'playing') &&
    (v.current == null || isRecord(v.current)),
  startAnimation: (v) => typeof v === 'boolean',
  custom: isRecord,
  onLoadMarkdownCommands: isRecord,
};

/**
 * How many characters the frames of the transitions are written as, nearly, without writing them: each is a whole scene
 * there, though in memory they share nearly all of it.
 */
export function framesSize(entries: Iterable<PluginStateSnapshotManager.Entry>): number {
  const sizes = new Map<object, number>();
  const sizeOf = (v: unknown): number => {
    // (the quotes; what is escaped in a text is few)
    if (typeof v === 'string') return v.length + 2;
    if (typeof v === 'number') return String(v).length;
    if (typeof v !== 'object' || v === null) return v === false ? 5 : 4;
    if (ArrayBuffer.isView(v)) return v.byteLength;
    if (isAsset(v)) return 15;
    let n = sizes.get(v);
    if (n !== undefined) return n;
    n = 1;
    if (Array.isArray(v)) for (const x of v) n += sizeOf(x) + 1;
    else
      for (const k of Object.keys(v)) {
        const x = (v as Items)[k];
        if (x !== undefined && typeof x !== 'function') n += k.length + 4 + sizeOf(x);
      }
    n = Math.max(n, 2);
    sizes.set(v, n);
    return n;
  };
  const cells = new Map<object, number>();
  /** A cell as `cellNode` writes it: its kind, its id and its params, its state and tags among them. */
  const cellSize = (t: StateTransform.Serialized): number => {
    let n = cells.get(t);
    if (n !== undefined) return n;
    const { isHidden, isCollapsed, isLocked, isGhost, hiddenParts } = t.state ?? {};
    const own = {
      ...(isHidden ? { 'cell:hidden': true } : {}),
      ...(isCollapsed ? { 'cell:collapsed': true } : {}),
      ...(isLocked ? { 'cell:locked': true } : {}),
      ...(isGhost ? { 'cell:ghost': true } : {}),
      ...(hiddenParts?.length ? { 'cell:hidden-parts': hiddenParts } : {}),
      ...(t.tags?.length ? { 'cell:tags': t.tags } : {}),
      ...(t.dependsOn?.length ? { 'cell:depends-on': t.dependsOn.map(refToId) } : {}),
    };
    const params = (t.params ? sizeOf(t.params) - 2 : 0) + sizeOf(own) - 2;
    n = '{"kind":"","id":""},'.length + (kindOfTransformer(t.transformer)?.length ?? 0) + refToId(t.ref).length;
    if (params > 0) n += '"params":{},'.length + params;
    cells.set(t, n);
    return n;
  };
  let all = 0;
  for (const { snapshot } of entries)
    for (const { data, ...rest } of snapshot.transition?.frames ?? []) {
      all += sizeOf(rest) + '"data":{"kind":"data"},'.length;
      const parents = new Set<string>();
      for (const t of data.tree.transforms) {
        if (t.ref === StateTransform.RootRef) continue;
        all += cellSize(t);
        parents.add(t.parent);
      }
      all += parents.size * ',"children":[]'.length;
    }
  return all;
}

/** One entry as a `step` node; `base` the session's data level a patch is over. */
export function stepNode(
  e: PluginStateSnapshotManager.Entry,
  key: string,
  base: Node | undefined,
  w: SessionWriter,
  config: SessionConfig['session'],
  make?: Parameters<typeof dataLevel>[3],
  /** The step's own state with its canvas as a look (`SessionLooks.ofStep`). */
  custom = e.snapshot.custom,
): Node {
  const s = e.snapshot;
  const meta = stepMeta(e);
  const params: Record<string, Value> = { title: e.name ?? '', include: [...meta.include] };
  if (meta.numbers)
    params.numbers = Object.fromEntries(Object.entries(meta.numbers).map(([ref, n]) => [refToId(ref), n]));
  if (e.description) params.description = e.description;
  if (e.descriptionFormat) params['description-format'] = e.descriptionFormat;
  if (s.durationInMs !== undefined) params['duration-ms'] = s.durationInMs;
  if (e.image) params.image = w.engineAsset(e.image);
  if (e.sourceUrl) params.source = e.sourceUrl;
  const ctx = { asset: (a: Parameters<SessionWriter['engineAsset']>[0]) => w.engineAsset(a), dropped: () => {} };
  const engine: Record<string, Value> = {};
  for (const f of EngineFields) {
    const v = encodeValue(f === 'custom' ? custom : s[f], ctx);
    if (v !== undefined) engine[f] = v;
  }
  if (Object.keys(engine).length) params.engine = engine;
  if (s.transition) {
    // a frame's data is a data level (a node), written beside its other fields
    const frames = s.transition.frames.map(({ data, ...rest }) => ({
      ...((encodeValue(rest, ctx) ?? {}) as Record<string, Value>),
      data: dataLevel(cellsOf(data), w, [], make),
    }));
    const { frames: _, ...rest } = s.transition;
    params.transition = { ...((encodeValue(rest, ctx) ?? {}) as Record<string, Value>), frames };
  }
  const children: Node[] = [];
  if (s.data) {
    const data = dataLevel(cellsOf(s.data), w, [], make);
    const patch = base && config.stepForm === 'patch' ? patchToNode(diff(base, data)) : undefined;
    if (patch && count(patch) <= config.fullRatio * count(base!)) {
      params.form = 'patch';
      params.patch = patch;
    } else {
      params.form = 'full';
      children.push(data);
    }
  }
  return { kind: 'step', id: refToId(key), params, ...(children.length ? { children } : {}) };
}

/** A step's data level: its full state, or its patch applied to the base; `stale` when the patch no longer applies. */
export function stepData(step: Node, base: Node | undefined): { data?: Node; stale?: boolean } {
  const full = step.children?.find((c) => c.kind === 'data');
  if (full) return { data: full };
  const p = step.params?.patch;
  if (!p || typeof p !== 'object') return {};
  const read = patchFromNode(p as Node);
  if (!read.patch || !base) return { stale: true };
  const r = applyPatch(base, read.patch);
  return r.ok ? { data: r.root } : { stale: true };
}

/** A step node as an engine entry (its data's cells through the reader; what the composition lacks left out). */
export function stepEntry(
  step: Node,
  base: Node | undefined,
  lang: SessionLanguage,
  reader: SessionReader,
  root: StateTransform.Serialized,
): { entry: PluginStateSnapshotManager.Entry; key: string; stale: boolean; leftOut: readonly string[] } {
  const p = step.params ?? {};
  const ctx = { asset: (id: string) => reader.asset(id), ref: (id: string) => reader.ref(id) };
  // (a file may say anything there: a step's canvas, its context and the behaviors are the device's and the host's)
  const engine = pickRecord(p.engine ? decodeValue(p.engine, ctx) : undefined, EngineFields);
  const leftOut = EngineFields.filter((f) => engine[f] != null && !Shapes[f](engine[f]));
  for (const f of leftOut) delete engine[f];
  // (none that fits: the options stay)
  const options = componentsOf(engine.structureComponentManager?.options);
  const props = interactivityOf(engine.interactivity?.props);
  engine.structureComponentManager = options && { options };
  engine.interactivity = props && { props };
  const { data, stale } = stepData(step, base);
  const snapshot: PluginState.Snapshot = { ...engine, id: UUID.create22() };
  if (data) snapshot.data = { tree: { transforms: readCells(data, lang, reader, root).transforms } };
  if (typeof p['duration-ms'] === 'number') snapshot.durationInMs = p['duration-ms'];
  if (p.transition && typeof p.transition === 'object') {
    const { frames, ...rest } = p.transition as { frames?: readonly Record<string, Value>[] };
    snapshot.transition = {
      ...pickRecord(decodeValue(rest as Value, ctx), TransitionFields),
      frames: (frames ?? []).map(({ data, ...f }) => ({
        ...(pickRecord(decodeValue(f, ctx), FrameFields) as { durationInMs: number }),
        data: { tree: { transforms: readCells(data as Node, lang, reader, root).transforms } },
      })),
    };
  }
  const image = typeof p.image === 'string' ? reader.asset(p.image) : undefined;
  // (what is no number is read as none, where they are given)
  const numbers =
    p.numbers && typeof p.numbers === 'object' && !Array.isArray(p.numbers)
      ? Object.fromEntries(Object.entries(p.numbers).map(([id, n]) => [reader.ref(id), n as number | string]))
      : undefined;
  const include = (Array.isArray(p.include) ? p.include : []) as SessionLevel[];
  const entry: PluginStateSnapshotManager.Entry = {
    timestamp: Date.now(),
    snapshot,
    key: reader.stepKey(step.id ?? ''),
    ...(typeof p.title === 'string' && p.title ? { name: p.title } : {}),
    ...(typeof p.description === 'string' ? { description: p.description } : {}),
    ...(p['description-format'] === 'plaintext' || p['description-format'] === 'markdown'
      ? { descriptionFormat: p['description-format'] }
      : {}),
    ...(image && typeof image === 'object' && 'kind' in image ? { image: image as never } : {}),
    ...(typeof p.source === 'string' && URL.canParse(p.source) ? { sourceUrl: reader.source(p.source) } : {}),
    _transientData: {
      step: {
        include,
        ...(p.form === 'patch' || p.form === 'full' ? { form: p.form } : {}),
        ...(numbers ? { numbers } : {}),
      },
    },
  };
  return { entry, key: entry.key!, stale: !!stale, leftOut };
}
