/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The v5 translator (plugin › Session › v5): a Mol* 5 session (`.molj`, `.molx`) as a session tree, pure and
// headless; it never writes v5. The base entry (the current one, else the first) is the `data` level; every entry is
// a step, a patch over it where small; the camera, the look and the options of the base entry are the view and the
// scene; the behavior tree's settings are the behaviors. Dropped, each said once: focus, selection bundles, custom
// state, transformer ids neither the composition nor a translator knows (the cell and its subtree, with counts).

import type { Node, Value } from '@molstar/core/repr/tree';
import { type StateTransform, StateTransformer } from '@molstar/core/state';
import { Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { readLinkEvents } from '../features/snapshots/links.js';
import type { PluginState } from '@molstar/plugin/state';
import type { PluginStateSnapshotManager } from '@molstar/plugin/state/manager/snapshots';
import type { StructIssue } from '../reporting/log.js';
import { MainView, stepKeys } from './document.js';
import { kindOfTransformer, SessionVersion } from './language.js';
import { refToId } from './ref-id.js';
import { stepNode } from './steps.js';
import { SessionConfigDefaults, type SessionConfig, type V5Translator } from './types.js';
import { encodeValue } from './values.js';
import { type CellIn, cellNode, dataLevel, RootTransformer, SessionWriter } from './write.js';

export interface TranslateV5Options {
  /** Extensions' translators, by v5 transformer id. */
  readonly translators?: readonly V5Translator[];
  /** The transformer ids the composition builds; a cell of another id (and no translator) is dropped. All when absent. */
  readonly transformers?: ReadonlySet<string>;
  /** The registered command ids: a link or an on-load command running none of them is said. */
  readonly commands?: ReadonlySet<string>;
  /** A `.molx`'s held files by v5 asset id. */
  readonly files?: ReadonlyMap<string, Uint8Array>;
  readonly config?: SessionConfig['session'];
}

export interface TranslatedV5 {
  readonly session: Node;
  readonly issues: readonly StructIssue[];
  /** The held files' bytes by session asset id (the archive's `assets/<id>`). */
  readonly held: ReadonlyMap<string, Uint8Array>;
}

type V5Entry = PluginStateSnapshotManager.Entry;

/** Whether a parsed JSON value is a v5 session: a list of entries, or one plugin snapshot. */
export function isV5(file: unknown): boolean {
  if (!file || typeof file !== 'object' || Array.isArray(file)) return false;
  const f = file as Record<string, unknown>;
  if (Array.isArray(f.entries)) return true;
  return 'kind' in f
    ? false
    : typeof f.data === 'object' || typeof f.behaviour === 'object' || typeof f.camera === 'object';
}

function entriesOf(file: Record<string, unknown>): {
  entries: V5Entry[];
  current?: string;
  delay?: number;
  play?: boolean;
} {
  if (Array.isArray(file.entries)) {
    const playback = file.playback as { nextSnapshotDelayInMs?: number; isPlaying?: boolean } | undefined;
    return {
      entries: file.entries as V5Entry[],
      ...(typeof file.current === 'string' ? { current: file.current } : {}),
      ...(typeof playback?.nextSnapshotDelayInMs === 'number' ? { delay: playback.nextSnapshotDelayInMs } : {}),
      // v5's play on load: a state uploaded with it plays when it is loaded
      ...(playback?.isPlaying === true ? { play: true } : {}),
    };
  }
  return { entries: [{ timestamp: 0, snapshot: file as unknown as PluginState.Snapshot }] };
}

/** The transformer ids a v5 file's cells use, every entry's: what its lazy owners are found by (EC-140). */
export function v5TransformerIds(file: unknown): Set<string> {
  const ids = new Set<string>();
  if (!isV5(file)) return ids;
  for (const e of entriesOf(file as Record<string, unknown>).entries)
    for (const t of e.snapshot?.data?.tree.transforms ?? []) ids.add((t as StateTransform.Serialized).transformer);
  return ids;
}

const ReadsData = ['ms-plugin.download', 'ms-plugin.read-file'];

const CameraFields = ['mode', 'fov', 'position', 'up', 'target', 'radius'] as const;

/** A v5 session as a session tree; `issues` say what could not be translated. */
export function translateV5(file: unknown, options: TranslateV5Options = {}): TranslatedV5 {
  const config = options.config ?? SessionConfigDefaults().session;
  const w = new SessionWriter(config, options.files);
  const issues: StructIssue[] = [];
  const say = (code: string, message: string, source = 'v5') =>
    issues.push({ code: code as StructIssue['code'], severity: 'warning', message, source });
  if (!isV5(file)) {
    return {
      session: { kind: 'session', params: { version: SessionVersion } },
      issues: [
        { code: 'struct.session.not-a-session', severity: 'error', message: 'Not a Mol* 5 session', source: 'v5' },
      ],
      held: new Map(),
    };
  }
  const { entries, current, delay, play } = entriesOf(file as Record<string, unknown>);
  const base = entries.find((e) => e.snapshot?.id === current) ?? entries[0];
  const translators = new Map((options.translators ?? []).map((t) => [t.v5, t]));
  const dropped = new Map<string, number>();
  const make = (cell: CellIn): Node | null | undefined => {
    const t = translators.get(cell.transformer);
    if (t) {
      const node = t.to(
        {
          transformer: cell.transformer,
          ref: cell.ref,
          params: (encodeValue(cell.params, { asset: (a) => w.engineAsset(a), dropped: () => {} }) ?? {}) as never,
        },
        {
          node: (kind, params) => ({ kind, ...(params ? { params } : {}) }),
          issue: (i) => issues.push(i),
        },
      );
      return node ? { ...node, id: refToId(cell.ref) } : null;
    }
    const known = options.transformers
      ? options.transformers.has(cell.transformer)
      : !!kindOfTransformer(cell.transformer);
    if (known) {
      // a v5 read gave the data itself, not a response: written explicitly so the cell reads as it did
      const p = cell.params as Record<string, unknown> | undefined;
      if (ReadsData.includes(cell.transformer) && p && p.asResponse === undefined)
        return cellNode({ ...cell, params: { ...p, asResponse: false } }, w) ?? null;
      return undefined;
    }
    dropped.set(cell.transformer, (dropped.get(cell.transformer) ?? 0) + 1);
    return null;
  };
  const cells = (s: PluginState.Snapshot | undefined): CellIn[] =>
    (s?.data?.tree.transforms ?? []).map((t: StateTransform.Serialized) => ({
      ref: t.ref,
      parent: t.parent,
      transformer: t.transformer,
      params: t.params,
      ...(t.state ? { state: t.state } : {}),
      ...(t.tags ? { tags: t.tags } : {}),
      ...(t.dependsOn ? { dependsOn: t.dependsOn } : {}),
    }));

  const children: Node[] = [];
  const s = base?.snapshot;
  const data = dataLevel(cells(s), w, [], make);
  children.push(data);

  const ctx = { asset: (a: Parameters<SessionWriter['engineAsset']>[0]) => w.engineAsset(a), dropped: () => {} };
  const sceneParams: Record<string, Value> = {};
  const components = encodeValue(s?.structureComponentManager?.options, ctx);
  if (components !== undefined) sceneParams.components = components;
  const interactivity = encodeValue(s?.interactivity?.props, ctx);
  if (interactivity !== undefined) sceneParams.interactivity = interactivity;
  const look = encodeValue(s?.canvas3d?.props, ctx);
  children.push({
    kind: 'scene',
    params: sceneParams,
    ...(look !== undefined ? { children: [{ kind: 'look', id: MainView, params: { props: look } }] } : {}),
  });

  // the behavior tree: the settings of behaviors this process knows that differ from their defaults
  const behaviors: Node[] = [];
  const unknownBehaviors = new Set<string>();
  for (const t of s?.behaviour?.tree.transforms ?? []) {
    if (t.transformer === RootTransformer || t.params === undefined) continue;
    if (!StateTransformer.has(t.transformer)) {
      unknownBehaviors.add(t.transformer);
      continue;
    }
    const params = encodeValue(t.params, ctx);
    let defaults: Value | undefined;
    try {
      defaults = encodeValue(
        StateTransformer.get(t.transformer).createDefaultParams(undefined as never, undefined),
        ctx,
      );
    } catch {
      defaults = undefined;
    }
    if (params === undefined || JSON.stringify(params) === JSON.stringify(defaults)) continue;
    behaviors.push({ kind: 'behavior', id: refToId(t.ref), params: { params } });
  }
  if (unknownBehaviors.size)
    say(
      'struct.session.v5.unknown-behavior',
      `Settings of behaviors this viewer lacks were dropped: ${[...unknownBehaviors].join(', ')}`,
    );
  if (behaviors.length) children.push({ kind: 'behaviors', children: behaviors });

  const keys = stepKeys(entries);
  const view: Node[] = [];
  const camera = s?.camera?.current;
  if (camera) {
    const missing = CameraFields.filter((f) => camera[f] === undefined);
    if (missing.length)
      say('struct.session.v5.partial-camera', `The camera lacks ${missing.join(', ')}: the defaults used`);
    const snapshot = encodeValue(camera, ctx);
    if (snapshot !== undefined) view.push({ kind: 'camera', id: MainView, params: { snapshot } });
  }
  const at = entries.indexOf(base!);
  children.push({
    kind: 'view',
    ...(entries.length > 1 && at >= 0 ? { params: { current: keys[at] } } : {}),
    ...(view.length ? { children: view } : {}),
  });
  if (entries.length > 1) {
    children.push({
      kind: 'snapshots',
      ...(delay !== undefined || play
        ? {
            params: {
              ...(delay !== undefined ? { 'delay-ms': delay } : {}),
              ...(play ? { 'play-on-load': true } : {}),
            },
          }
        : {}),
      children: entries.map((e, i) => stepNode(e, keys[i], data, w, config, make)),
    });
  }
  const assets = [...w.assets.values()].map((a) => ({ kind: 'asset', id: a.id, params: a.params }));
  if (assets.length) children.push({ kind: 'assets', children: assets });

  if (s?.canvas3dContext) say('struct.session.v5.dropped', "The device settings are not kept: they are the viewer's");
  const props = s?.canvas3d?.props as Record<string, unknown> | undefined;
  const strange = props ? Object.keys(props).filter((k) => !(k in Canvas3DParams)) : [];
  if (strange.length)
    say('struct.session.v5.dropped', `Look settings this viewer lacks are dropped: ${strange.join(', ')}`);
  if (entries.length === 1 && (s?.animation || s?.startAnimation))
    say('struct.session.v5.dropped', 'The animation is not kept: a session of one entry has no step to keep it in');
  if (options.commands) {
    const missing = new Set<string>();
    for (const e of entries) {
      const hrefs = [...(e.description ?? '').matchAll(/\]\((![^)\s]*)\)/g)].map((m) => m[1]);
      const onLoad = e.snapshot?.onLoadMarkdownCommands;
      if (onLoad && Object.keys(onLoad).length)
        hrefs.push(
          `!${Object.entries(onLoad)
            .map(([k, v]) => `${encodeURIComponent(k)}=${encodeURIComponent(v === true ? '' : String(v))}`)
            .join('&')}`,
        );
      for (const href of hrefs) {
        const r = readLinkEvents(href);
        if (r.kind === 'unknown') missing.add(r.key);
        if (r.kind !== 'command') continue;
        for (const list of Object.values(r.events))
          for (const c of list ?? []) if (!options.commands.has(c.id)) missing.add(c.id);
      }
    }
    if (missing.size)
      say(
        'struct.session.v5.unknown-link',
        `Links and on-load commands this viewer cannot run stay text: ${[...missing].join(', ')}`,
      );
  }
  if (s?.structureFocus) say('struct.session.v5.dropped', 'The focus is not kept: it is transient');
  if (s?.structureSelection) say('struct.session.v5.dropped', 'The selection is not kept: name it to keep it');
  if (s?.custom && Object.keys(s.custom).length)
    say('struct.session.v5.dropped', 'Host state no translator reads is dropped');
  if (dropped.size) {
    const list = [...dropped].map(([id, n]) => `${id} (${n})`).join(', ');
    say('struct.session.v5.unknown-transformer', `Cells of transformers this composition lacks were dropped: ${list}`);
  }
  for (const a of w.assets.values()) {
    if (a.params.held === false && a.params.source === 'file')
      say(
        'struct.session.v5.missing-asset',
        `The file "${String(a.params.name ?? a.id)}" is not in this session: re-supply it`,
        a.id,
      );
  }
  const held = new Map<string, Uint8Array>();
  for (const a of w.assets.values()) if (a.bytes) held.set(a.id, a.bytes);
  return {
    session: { kind: 'session', params: { version: SessionVersion }, children },
    issues: [...issues, ...w.issues.filter((i) => i.code !== 'struct.session.unsaved-input')],
    held,
  };
}
