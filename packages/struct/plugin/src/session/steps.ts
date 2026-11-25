/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Snapshots as steps over the levels (plugin › Session › Snapshots): each of the engine's snapshot entries (the list
// is the engine's for now, plugin › Session › Runtime) one `step` node: its key, title, description, duration, the
// levels it includes, and its content as a patch over the session's `data` level (`config.session.stepForm`, a full
// state past `fullRatio` of the base) or a full state; the rest of the engine's snapshot (camera, canvas, options) as
// its `engine` record; transitions' frames with their data as data levels.

import { applyPatch, diff, patchFromNode, patchToNode } from '@molstar/core/repr/patch';
import { type Node, type Value, visitTree } from '@molstar/core/repr/tree';
import type { StateTransform } from '@molstar/core/state';
import { UUID } from '@molstar/core/util/uuid';
import type { PluginState } from '@molstar/plugin/state';
import type { PluginStateSnapshotManager } from '@molstar/plugin/state/manager/snapshots';
import type { SessionLanguage } from './language.js';
import { readCells, type SessionReader } from './read.js';
import { refToId } from './ref-id.js';
import type { SessionConfig, SessionLevel } from './types.js';
import { decodeValue, encodeValue } from './values.js';
import { type CellIn, dataLevel, type SessionWriter } from './write.js';

/** What the plugin keeps beside an engine entry (its `_transientData`): the levels it includes and its form. */
export interface StepMeta {
  readonly include: readonly SessionLevel[];
  readonly form?: 'patch' | 'full';
}

export function stepMeta(e: PluginStateSnapshotManager.Entry): StepMeta {
  const meta = (e._transientData as { step?: StepMeta } | undefined)?.step;
  if (meta) return meta;
  const s = e.snapshot;
  const include: SessionLevel[] = [];
  if (s.data) include.push('data');
  if (s.canvas3d || s.structureComponentManager || s.interactivity) include.push('scene');
  if (s.behaviour) include.push('behaviors');
  if (s.camera) include.push('camera');
  return { include };
}

/** The engine snapshot's fields a step keeps in its `engine` record (focus and selection are not saved: transient). */
const EngineFields = [
  'camera',
  'canvas3d',
  'canvas3dContext',
  'interactivity',
  'structureComponentManager',
  'animation',
  'startAnimation',
  'custom',
  'onLoadMarkdownCommands',
] as const;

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

/** One entry as a `step` node; `base` the session's data level a patch is over. */
export function stepNode(
  e: PluginStateSnapshotManager.Entry,
  key: string,
  base: Node | undefined,
  w: SessionWriter,
  config: SessionConfig['session'],
  make?: Parameters<typeof dataLevel>[3],
): Node {
  const s = e.snapshot;
  const meta = stepMeta(e);
  const params: Record<string, Value> = { title: e.name ?? '', include: [...meta.include] };
  if (e.description) params.description = e.description;
  if (e.descriptionFormat) params['description-format'] = e.descriptionFormat;
  if (s.durationInMs !== undefined) params['duration-ms'] = s.durationInMs;
  if (e.image) params.image = w.engineAsset(e.image);
  const ctx = { asset: (a: Parameters<SessionWriter['engineAsset']>[0]) => w.engineAsset(a), dropped: () => {} };
  const engine: Record<string, Value> = {};
  for (const f of EngineFields) {
    const v = encodeValue(s[f], ctx);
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
): { entry: PluginStateSnapshotManager.Entry; key: string; stale: boolean } {
  const p = step.params ?? {};
  const ctx = { asset: (id: string) => reader.asset(id), ref: (id: string) => reader.ref(id) };
  const engine = (p.engine ? decodeValue(p.engine, ctx) : {}) as Partial<PluginState.Snapshot>;
  const { data, stale } = stepData(step, base);
  const snapshot: PluginState.Snapshot = { ...engine, id: UUID.create22() };
  if (data) snapshot.data = { tree: { transforms: readCells(data, lang, reader, root).transforms } };
  if (typeof p['duration-ms'] === 'number') snapshot.durationInMs = p['duration-ms'];
  if (p.transition && typeof p.transition === 'object') {
    const { frames, ...rest } = p.transition as { frames?: readonly Record<string, Value>[] };
    snapshot.transition = {
      ...(decodeValue(rest as Value, ctx) as Omit<PluginState.StateTransition, 'frames'>),
      frames: (frames ?? []).map(({ data, ...f }) => ({
        ...(decodeValue(f, ctx) as Omit<PluginState.StateTransition['frames'][number], 'data'>),
        data: { tree: { transforms: readCells(data as Node, lang, reader, root).transforms } },
      })),
    };
  }
  const image = typeof p.image === 'string' ? reader.asset(p.image) : undefined;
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
    _transientData: { step: { include, ...(p.form === 'patch' || p.form === 'full' ? { form: p.form } : {}) } },
  };
  return { entry, key: entry.key!, stale: !!stale };
}
