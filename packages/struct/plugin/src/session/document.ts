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
import { locationName } from '@molstar/core/util/location-name';
import type { PluginContext } from '@molstar/engine/context';
import type { PluginState } from '@molstar/engine/state';
import { plainUrls } from './addresses.js';
import { withoutClass } from '../engine/errors.js';
import { putCamera } from '../features/camera/moves.js';
import { isTooMuchTogether } from '@molstar/model/model/structure';
import { codeMessage } from '../reporting/codes.js';
import { nameInWords, redactText } from '../security/text.js';
import type { StructIssue } from '../reporting/log.js';
import type { SessionLanguage } from './language.js';
import { SessionVersion } from './language.js';
import { type Placeholder, readCells, type SessionReader } from './read.js';
import { idToRef, refToId } from './ref-id.js';
import { stepKeys } from './meta.js';
import { componentsOf, interactivityOf } from './options.js';
import { stepEntry, stepNode } from './steps.js';
import { looksOf } from './looks.js';
import type { CheckpointLevel, CheckpointSession } from '../commands/checkpoint.js';

export { stepKeys } from './meta.js';
import type { MissingPart, SessionConfig, SessionLevel } from './types.js';
import { decodeValue, encodeValue } from './values.js';
import { dataLevel, liveCells, type SessionWriter } from './write.js';
import { transientCells } from '../engine/transient-cells.js';

/** The session's own levels: any other root child is a feature's level (owned, or kept opaque). */
const CoreLevels = new Set(['data', 'scene', 'behaviors', 'sequences', 'view', 'snapshots', 'assets']);

/** The view a camera is kept for when none is named (one view in v6). */
export const MainView = 'main';

const andOthers = (n: number) => (n ? ` and ${n} ${n === 1 ? 'other' : 'others'}` : '');
const child = (root: Node, kind: string) => root.children?.find((c) => c.kind === kind);

/** Behavior cells whose params differ from their defaults, by ref. */
function behaviorsLevel(engine: PluginContext, w: SessionWriter): Node {
  const state = engine.state.behaviors;
  const children: Node[] = [];
  const ctx = { asset: (a: Parameters<SessionWriter['engineAsset']>[0]) => w.engineAsset(a), dropped: () => {} };
  for (const cell of state.cells.values()) {
    const t = cell.transform;
    if (t.ref === StateTransform.RootRef || !t.params) continue;
    // a drawing's behaviors (transient, plugin › Engine › Transient cells)
    if (transientCells(state)?.isTransient(t)) continue;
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

/** A step where nothing keeps what a file says of the canvas (no canvas feature): its frames say nothing of it. */
function withoutCanvas(s: PluginState.Snapshot): PluginState.Snapshot {
  if (!s.transition?.frames.some((f) => f.canvas3d)) return s;
  const frames = s.transition.frames.map(({ canvas3d: _, ...f }) => f);
  return { ...s, transition: { ...s.transition, frames } };
}

export interface WriteOptions {
  readonly include: readonly SessionLevel[];
  readonly title?: string;
  /** A PNG data URL (v5's image). */
  readonly thumbnail?: string;
  /** v5's durationInMs. */
  readonly durationMs?: number;
  /** The story plays when the session is opened (v5's playOnLoad). */
  readonly playOnLoad?: boolean;
  readonly placeholders: readonly Placeholder[];
  readonly config: SessionConfig['session'];
  /** The checkpoint levels: those with a `session` are written. */
  readonly levels?: readonly CheckpointLevel[];
  /** Levels of an opened session whose feature is absent: written back unchanged. */
  readonly passthrough?: readonly Node[];
}

/** The plugin's state as one session tree (its assets in the writer). */
export function writeSession(engine: PluginContext, w: SessionWriter, o: WriteOptions): Node {
  const has = (l: SessionLevel) => o.include.includes(l);
  const children: Node[] = [];
  // the document only: transient cells (a drawing) are never saved (plugin › Engine › Transient cells)
  const live = engine.state.data;
  const tree = transientCells(live)?.withoutTransient(live.tree) ?? live.tree;
  const data = dataLevel(liveCells(tree), w, o.placeholders);
  if (has('data')) children.push(data);
  if (has('scene')) children.push(sceneLevel(engine, w));
  if (has('behaviors')) children.push(behaviorsLevel(engine, w));
  // the checkpoint levels a session keeps (the named views, the sequence bands): document state beside the engine's
  const enc = { asset: (a: Parameters<SessionWriter['engineAsset']>[0]) => w.engineAsset(a), dropped: () => {} };
  const kept: Node[] = [];
  for (const level of o.levels ?? []) {
    const d = level.session;
    if (!d || !has(d.include)) continue;
    const items = d.items(level.checkpoint());
    // none: said by an empty level when its include leaves no other sign of itself in the session (the bands), so an
    // open takes away what the plugin has
    if (!items.length) {
      if (d.absent && !children.some((n) => n.kind === d.include)) kept.push({ kind: d.kind });
      continue;
    }
    kept.push({
      kind: d.kind,
      children: items.map((i) => ({
        kind: d.item,
        // (a view's name may be any text)
        id: refToId(i.id),
        params: { [d.param]: encodeValue(i.value, enc) ?? null },
      })),
    });
  }
  // an opened session's levels this composition lacks, saved back as they were (EC-141)
  for (const n of o.passthrough ?? []) if (!kept.some((k) => k.kind === n.kind)) kept.push(n);
  // in one order whichever of them the composition has: one saved again elsewhere is the same document
  children.push(...kept.sort((a, b) => (a.kind < b.kind ? -1 : a.kind > b.kind ? 1 : 0)));
  const manager = engine.managers.snapshot;
  const entries = manager.state.entries.toArray();
  const keys = stepKeys(entries);
  const view: Node[] = [];
  const camera =
    has('camera') && engine.canvas3d
      ? encodeValue(engine.canvas3d.camera.getSettledSnapshot(), { asset: (a) => w.engineAsset(a), dropped: () => {} })
      : undefined;
  // (nobody chose it: opened again, it is the canvas's own)
  const fits: { fits?: true } = engine.canvas3d?.isCameraPlaced === false ? { fits: true } : {};
  if (camera !== undefined) view.push({ kind: 'camera', id: MainView, params: { snapshot: camera, ...fits } });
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
      params: {
        'delay-ms': manager.state.nextSnapshotDelayInMs,
        ...(o.playOnLoad ? { 'play-on-load': true } : {}),
      },
      children: entries.map((e, i) =>
        stepNode(e, keys[i], base, w, o.config, undefined, looksOf(engine)?.ofStep(e.snapshot)),
      ),
    });
  }
  w.archives(engine.managers.asset, [...entries.map((e) => e.sourceUrl), ...children.flatMap(plainUrls)]);
  const assets = [...w.assets.values()].map((a) => ({ kind: 'asset', id: a.id, params: a.params }));
  if (assets.length) children.push({ kind: 'assets', children: assets });
  return {
    kind: 'session',
    params: {
      version: SessionVersion,
      ...(o.title ? { title: o.title } : {}),
      ...(o.thumbnail ? { thumbnail: o.thumbnail } : {}),
      ...(o.durationMs !== undefined ? { 'duration-ms': o.durationMs } : {}),
    },
    children,
  };
}

export interface ApplyResult {
  readonly cells: number;
  /** Whether it had cells, and none is there to see. */
  readonly isNothingMade: boolean;
  readonly placeholders: Placeholder[];
  /** What is not made, placeholders and failures, named. */
  readonly missing: readonly MissingPart[];
  /** What failed and stays, a document's to try again. */
  readonly failed: number;
  readonly stale: number;
  /** The levels this composition lacks, kept opaque. */
  readonly passthrough: readonly Node[];
  /** The story is to play now it is open (v5's playOnLoad). */
  readonly playOnLoad: boolean;
  /** The session's title: its story's name. */
  readonly title?: string;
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
  levels: readonly CheckpointLevel[] = [],
  keepsFailed: (ref: string) => boolean = () => false,
): Promise<ApplyResult> {
  const ctx = { asset: (id: string) => reader.asset(id), ref: (id: string) => reader.ref(id) };
  const scene = child(root, 'scene');
  const components = scene?.params?.components && componentsOf(decodeValue(scene.params.components, ctx));
  if (components) engine.managers.structure.component._setSnapshotState(components);
  const interactivity = scene?.params?.interactivity && interactivityOf(decodeValue(scene.params.interactivity, ctx));
  if (interactivity) engine.managers.interactivity.setProps(interactivity);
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
  let isNothingMade = false;
  let kept = 0;
  const placeholders: Placeholder[] = [];
  const missing: MissingPart[] = [];
  /** A level's items there, those of the session's scene by the refs they get here. */
  const itemsOf = (d: CheckpointSession, node: Node) =>
    (node.children ?? [])
      .filter((n) => n.kind === d.item && n.id !== undefined)
      .map((n) => ({
        id: d.refs ? reader.ref(n.id!) : (idToRef(n.id!) ?? n.id!),
        value: decodeValue(n.params?.[d.param] ?? null, ctx),
      }));
  if (data) {
    const read = readCells(data, lang, reader, rootTransform);
    for (const { session: d } of levels) {
      if (!d?.before) continue;
      const node = child(root, d.kind);
      d.before(node ? itemsOf(d, node) : [], read.transforms);
    }
    placeholders.push(...read.placeholders);
    for (const { node, reason } of read.placeholders) {
      const label = (node.params as { label?: unknown } | undefined)?.label;
      const name = typeof label === 'string' && label ? label : node.kind.replaceAll('-', ' ');
      missing.push({
        what: nameInWords(name),
        why: lang.transformers.get(node.kind) ? reason : 'nothing here makes it',
      });
    }
    const state = engine.state.data;
    // what of it fails is no reason to take the open back (an earlier failure of an enclosing group's is one still)
    const partial = { keepErrors: true };
    await engine.runTask(state.setSnapshot({ tree: { transforms: read.transforms } }, partial));
    // a cell that failed to build leaves its subtree as placeholders; the open goes on (plugin › Session › Opening)
    const failed = read.transforms.filter((t) => {
      if (state.cells.get(t.ref)?.status !== 'error') return false;
      return state.cells.get(t.parent)?.status !== 'error';
    });
    if (failed.length) {
      // (the queries left out for the others of the load are said once)
      const together = failed.filter((t) => isTooMuchTogether(state.cells.get(t.ref)!.errorText));
      const b = state.build();
      for (const t of failed) {
        const cell = state.cells.get(t.ref)!;
        const at = read.nodes.get(t.ref)!;
        // (what was left out for the others can be run alone: it stays for an edit or Retry)
        const stays = keepsFailed(t.ref) || together.includes(t);
        const { label, url } = (t.params ?? {}) as { label?: unknown; url?: string | { url?: string } };
        const address = typeof url === 'string' ? url : url?.url;
        const said = typeof label === 'string' && label ? label : address && locationName(address);
        const name = said || cell.transform.transformer.definition.display.name;
        if (stays) kept++;
        else placeholders.push({ parent: at.parent, node: at.node, reason: cell.errorText ?? 'it failed' });
        // (what the policy refused, it refuses again)
        const isRead = !!address && !/^(?:\w*Error: )*SecurityRefusal/.test(cell.errorText ?? '');
        const why = redactText(withoutClass(cell.errorText ?? ''));
        missing.push({ what: nameInWords(name), why, ...(isRead ? { isRead } : {}) });
        if (together.indexOf(t) <= 0)
          report({
            code: 'struct.session.cell-failed',
            severity: 'warning',
            message:
              `'${nameInWords(name)}'${together[0] === t ? andOthers(together.length - 1) : ''} could not be made: ${cell.errorText ?? ''}`.trim(),
            source: refToId(t.ref),
          });
        if (!stays) b.delete(t.ref);
      }
      await engine.runTask(state.updateTree(b, partial));
    }
    cells = state.cells.size - 1;
    // (a hidden record, a failed cell that stays are nothing to see)
    isNothingMade =
      placeholders.length + failed.length > 0 &&
      ![...state.cells].some(
        ([ref, c]) => ref !== StateTransform.RootRef && c.status === 'ok' && !c.transform.state.isGhost,
      );
  }

  const snapshots = child(root, 'snapshots');
  const manager = engine.managers.snapshot;
  manager.clear();
  let stale = 0;
  const keys = new Map<string, string>();
  for (const step of snapshots?.children ?? []) {
    const made = stepEntry(step, data, lang, reader, rootTransform);
    const { snapshot } = made.entry;
    const entry = { ...made.entry, snapshot: looks ? await looks.checked(snapshot) : withoutCanvas(snapshot) };
    for (const part of made.leftOut) {
      report({
        code: 'struct.session.step-part',
        severity: 'warning',
        message: codeMessage('struct.session.step-part', { part, step: entry.name || made.key }),
        source: made.key,
      });
    }
    if (made.stale) {
      stale++;
      report({
        code: 'struct.session.stale-step',
        severity: 'warning',
        message: `The step "${made.key}" no longer applies to its base: retake it`,
        source: made.key,
      });
    }
    manager.add(entry);
    keys.set(made.key, entry.snapshot.id);
  }
  const delay = snapshots?.params?.['delay-ms'];
  // the engine's list has no setter for its delay yet (its own TODO): its state written as the manager does
  if (typeof delay === 'number')
    (manager as unknown as { updateState(s: object): void }).updateState({ nextSnapshotDelayInMs: delay });
  // the checkpoint levels a session keeps: an open replaces those it has, a level it lacks stays as it is (as the
  // core's do); a level whose feature this composition lacks is kept opaque and saved back (EC-141), said once
  const owned = new Set<string>();
  for (const level of levels) {
    const d = level.session;
    if (!d) continue;
    owned.add(d.kind);
    const node = child(root, d.kind);
    if (!node) {
      // a session that holds the level's include and not the level (v5's, an older save): its `absent` value; one
      // saved without the include leaves it as it is
      if (d.absent && child(root, d.include)) await level.restore(d.absent());
      continue;
    }
    await level.restore(d.value(itemsOf(d, node)));
  }
  const passthrough: Node[] = [];
  for (const n of root.children ?? []) {
    if (CoreLevels.has(n.kind) || owned.has(n.kind)) continue;
    passthrough.push(n);
    // an empty one only says that there was none: nothing is missed
    if (!n.children?.length && !n.params) continue;
    report({
      code: 'struct.session.unknown-kind',
      severity: 'warning',
      message: codeMessage('struct.session.unknown-kind', { kind: n.kind }),
      source: n.kind,
    });
  }
  const view = child(root, 'view');
  const current = view?.params?.current;
  if (typeof current === 'string' && keys.has(reader.stepKey(current)))
    manager.setCurrent(keys.get(reader.stepKey(current))!);
  else manager.clearCurrent();
  const camera = view?.children?.find((c) => c.kind === 'camera' && c.id === MainView);
  if (camera?.params?.snapshot && engine.canvas3d) {
    // a move asked while the tree was made (a focus's structure changed in place: the engine frames it again) waits for
    // a frame: made now, so the session's view is the last
    engine.canvas3d.commit(true);
    putCamera(engine.canvas3d, decodeValue(camera.params.snapshot, ctx) as never, camera.params.fits === true);
  }
  return {
    cells,
    isNothingMade,
    placeholders,
    missing,
    failed: kept,
    stale,
    passthrough,
    playOnLoad: snapshots?.params?.['play-on-load'] === true,
    ...(typeof root.params?.title === 'string' ? { title: root.params.title } : {}),
  };
}
