/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The session tree of a running plugin and back (plugin › Session): `writeSession` serializes the engine's tree and
// the plugin's levels at save; `applySession` replaces them on open, in the fixed order (scene and component options
// first, their effect baked into the cells; behaviors; data; the story; the view).

import type { Node, Value } from '@molstar/core/repr/tree';
import { StateTransform } from '@molstar/core/state';
import type { PluginContext } from '@molstar/plugin/context';
import type { StructIssue } from '../reporting/log.js';
import type { SessionLanguage } from './language.js';
import { SessionVersion } from './language.js';
import { type Placeholder, readCells, type SessionReader } from './read.js';
import { refToId } from './ref-id.js';
import { stepKeys } from './meta.js';
import { stepEntry, stepNode } from './steps.js';
import { looksOf } from './looks.js';
import { sessionLevelsOf } from './levels.js';

export { stepKeys } from './meta.js';
import type { SessionConfig, SessionLevel } from './types.js';
import { decodeValue, encodeValue } from './values.js';
import { dataLevel, liveCells, type SessionWriter } from './write.js';

/** The view a camera is kept for when none is named (one view in v6). */
export const MainView = 'main';

const child = (root: Node, kind: string) => root.children?.find((c) => c.kind === kind);

/** Behavior cells whose params differ from their defaults, by ref. */
function behaviorsLevel(engine: PluginContext, w: SessionWriter): Node {
  const state = engine.state.behaviors;
  const children: Node[] = [];
  const ctx = { asset: (a: Parameters<SessionWriter['engineAsset']>[0]) => w.engineAsset(a), dropped: () => {} };
  for (const cell of state.cells.values()) {
    const t = cell.transform;
    if (t.ref === StateTransform.RootRef || !t.params) continue;
    let defaults: unknown;
    try {
      defaults = t.transformer.createDefaultParams(
        (cell.sourceRef ? state.cells.get(cell.sourceRef)?.obj : undefined) as never,
        engine,
      );
    } catch {
      defaults = undefined;
    }
    const params = encodeValue(t.params, ctx);
    if (params === undefined || JSON.stringify(params) === JSON.stringify(encodeValue(defaults, ctx))) continue;
    children.push({ kind: 'behavior', id: refToId(t.ref), params: { params } });
  }
  return { kind: 'behaviors', ...(children.length ? { children } : {}) };
}

function sceneLevel(engine: PluginContext, w: SessionWriter): Node {
  const ctx = { asset: (a: Parameters<SessionWriter['engineAsset']>[0]) => w.engineAsset(a), dropped: () => {} };
  const params: Record<string, Value> = {};
  const components = encodeValue(engine.managers.structure.component.state.options, ctx);
  if (components !== undefined) params.components = components;
  const interactivity = encodeValue(engine.managers.interactivity.props, ctx);
  if (interactivity !== undefined) params.interactivity = interactivity;
  const looks: Node[] = [];
  // the look per view, never the device's settings
  for (const [id, look] of Object.entries(looksOf(engine)?.read() ?? {})) {
    const props = encodeValue(look, ctx);
    if (props !== undefined) looks.push({ kind: 'look', id, params: { props } });
  }
  return { kind: 'scene', params, ...(looks.length ? { children: looks } : {}) };
}

export interface WriteOptions {
  readonly include: readonly SessionLevel[];
  readonly title?: string;
  readonly placeholders: readonly Placeholder[];
  readonly config: SessionConfig['session'];
}

/** The plugin's state as one session tree (its assets in the writer). */
export function writeSession(engine: PluginContext, w: SessionWriter, o: WriteOptions): Node {
  const has = (l: SessionLevel) => o.include.includes(l);
  const children: Node[] = [];
  const data = dataLevel(liveCells(engine.state.data.tree), w, o.placeholders);
  if (has('data')) children.push(data);
  if (has('scene')) children.push(sceneLevel(engine, w));
  if (has('behaviors')) children.push(behaviorsLevel(engine, w));
  // the features' own levels (the named views, the sequence bands): document state beside the engine's
  const enc = { asset: (a: Parameters<SessionWriter['engineAsset']>[0]) => w.engineAsset(a), dropped: () => {} };
  for (const part of sessionLevelsOf(engine)) {
    if (!has(part.include)) continue;
    const items = part.read();
    if (!items.length) continue;
    children.push({
      kind: part.kind,
      children: items.map((i) => ({
        kind: part.item,
        id: part.refs ? refToId(i.id) : i.id,
        params: { [part.param]: encodeValue(i.value, enc) ?? null },
      })),
    });
  }
  const manager = engine.managers.snapshot;
  const entries = manager.state.entries.toArray();
  const keys = stepKeys(entries);
  const view: Node[] = [];
  const camera =
    has('camera') && engine.canvas3d
      ? encodeValue(engine.canvas3d.camera.getSnapshot(), { asset: (a) => w.engineAsset(a), dropped: () => {} })
      : undefined;
  if (camera !== undefined) view.push({ kind: 'camera', id: MainView, params: { snapshot: camera } });
  const current = entries.findIndex((e) => e.snapshot.id === manager.state.current);
  children.push({
    kind: 'view',
    ...(current >= 0 ? { params: { current: keys[current] } } : {}),
    ...(view.length ? { children: view } : {}),
  });
  if (entries.length) {
    const base = has('data') ? data : undefined;
    children.push({
      kind: 'snapshots',
      params: { 'delay-ms': manager.state.nextSnapshotDelayInMs },
      children: entries.map((e, i) => stepNode(e, keys[i], base, w, o.config)),
    });
  }
  const assets = [...w.assets.values()].map((a) => ({ kind: 'asset', id: a.id, params: a.params }));
  if (assets.length) children.push({ kind: 'assets', children: assets });
  return {
    kind: 'session',
    params: { version: SessionVersion, ...(o.title ? { title: o.title } : {}) },
    children,
  };
}

export interface ApplyResult {
  readonly cells: number;
  readonly placeholders: Placeholder[];
  readonly stale: number;
}

/**
 * Replaces the plugin's state with a session's levels, in the fixed order. Runs inside the open's commit (one engine
 * transaction with a checkpoint): undoing it restores the scene before it. The story and the view are viewing, not
 * undone.
 */
export async function applySession(
  engine: PluginContext,
  root: Node,
  lang: SessionLanguage,
  reader: SessionReader,
  report: (issue: StructIssue) => void,
): Promise<ApplyResult> {
  const ctx = { asset: (id: string) => reader.asset(id), ref: (id: string) => reader.ref(id) };
  const scene = child(root, 'scene');
  if (scene?.params?.components) {
    engine.managers.structure.component._setSnapshotState(decodeValue(scene.params.components, ctx) as never);
  }
  if (scene?.params?.interactivity)
    engine.managers.interactivity.setProps(decodeValue(scene.params.interactivity, ctx) as never);
  const looks = looksOf(engine);
  for (const look of scene?.children ?? []) {
    if (look.kind !== 'look' || !look.params?.props) continue;
    await looks?.apply(look.id ?? MainView, decodeValue(look.params.props, ctx));
  }

  const behaviors = child(root, 'behaviors');
  if (behaviors?.children?.length) {
    const b = engine.state.behaviors.build();
    for (const n of behaviors.children) {
      const ref = reader.ref(n.id ?? '');
      if (!engine.state.behaviors.cells.has(ref)) {
        report({
          code: 'struct.session.unknown-behavior',
          severity: 'warning',
          message: 'A behavior this session sets is not in this composition: its settings dropped',
          source: n.id ?? 'behavior',
        });
        continue;
      }
      b.to(ref).update(decodeValue(n.params?.params ?? {}, ctx) as never);
    }
    await engine.runTask(engine.state.behaviors.updateTree(b));
  }

  const rootTransform = StateTransform.toJSON(engine.state.data.tree.root);
  const data = child(root, 'data');
  let cells = 0;
  const placeholders: Placeholder[] = [];
  if (data) {
    const read = readCells(data, lang, reader, rootTransform);
    placeholders.push(...read.placeholders);
    const state = engine.state.data;
    // the engine's transaction reverts on any failed cell (its private flag); what an earlier failure in an enclosing
    // group set stays set: only this open's own failed cells are accepted (an engine TODO: a public "accept partial")
    const flag = state as unknown as { inTransactionError: boolean };
    const before = flag.inTransactionError;
    await engine.runTask(state.setSnapshot({ tree: { transforms: read.transforms } }));
    // a cell that failed to build leaves its subtree as placeholders; the open goes on (plugin › Session › Opening)
    const failed = read.transforms.filter((t) => {
      if (state.cells.get(t.ref)?.status !== 'error') return false;
      return state.cells.get(t.parent)?.status !== 'error';
    });
    if (failed.length) {
      const b = state.build();
      for (const t of failed) {
        const cell = state.cells.get(t.ref)!;
        const at = read.nodes.get(t.ref)!;
        placeholders.push({ parent: at.parent, node: at.node, reason: cell.errorText ?? 'it failed' });
        report({
          code: 'struct.session.cell-failed',
          severity: 'warning',
          message:
            `'${cell.transform.transformer.definition.display.name}' could not be made: ${cell.errorText ?? ''}`.trim(),
          source: refToId(t.ref),
        });
        b.delete(t.ref);
      }
      await engine.runTask(state.updateTree(b));
      flag.inTransactionError = before;
    }
    cells = state.cells.size - 1;
  }

  const snapshots = child(root, 'snapshots');
  const manager = engine.managers.snapshot;
  manager.clear();
  let stale = 0;
  const keys = new Map<string, string>();
  for (const step of snapshots?.children ?? []) {
    const made = stepEntry(step, data, lang, reader, rootTransform);
    if (made.stale) {
      stale++;
      report({
        code: 'struct.session.stale-step',
        severity: 'warning',
        message: `The step "${made.key}" no longer applies to its base: retake it`,
        source: made.key,
      });
    }
    manager.add(made.entry);
    keys.set(made.key, made.entry.snapshot.id);
  }
  const delay = snapshots?.params?.['delay-ms'];
  // the engine's list has no setter for its delay yet (its own TODO): its state written as the manager does
  if (typeof delay === 'number')
    (manager as unknown as { updateState(s: object): void }).updateState({ nextSnapshotDelayInMs: delay });
  // the features' own levels: an open replaces them (a level the session lacks is emptied)
  for (const part of sessionLevelsOf(engine)) {
    const level = child(root, part.kind);
    part.apply(
      (level?.children ?? [])
        .filter((n) => n.kind === part.item && n.id !== undefined)
        .map((n) => ({
          id: part.refs ? reader.ref(n.id!) : n.id!,
          value: decodeValue(n.params?.[part.param] ?? null, ctx),
        })),
    );
  }
  const view = child(root, 'view');
  const current = view?.params?.current;
  if (typeof current === 'string' && keys.has(reader.stepKey(current)))
    manager.setCurrent(keys.get(reader.stepKey(current))!);
  else manager.clearCurrent();
  const camera = view?.children?.find((c) => c.kind === 'camera' && c.id === MainView);
  if (camera?.params?.snapshot && engine.canvas3d) {
    engine.canvas3d.camera.setState(decodeValue(camera.params.snapshot, ctx) as never);
  }
  return { cells, placeholders, stale };
}
