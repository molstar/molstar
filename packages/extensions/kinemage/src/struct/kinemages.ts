/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The loaded kinemages read from the engine and written back (the package's `_spec`, Commands): each kinemage's state is
// its visibility controller's params (groups, subgroups, masters shown; the frame of each sequence), so a write is one
// update of that node, a step the history restores. Its shapes follow: their providers read the controller's data and
// are made again as it changes, their nodes (and the scene's rows) kept. Ported from v5's `setKinemageVisibility` and
// `animateKinemage` without their rebuild (they deleted the shapes and made new ones: new nodes at every toggle).

import { codedError } from '@molstar/struct-plugin';
import type { StructEngineContext } from '@molstar/struct-plugin/extensions/types';
import { updateCellParamsChecked } from '@molstar/struct-plugin/models/scene-edit';
import { getLoadedKinemages, type LoadedKinemage } from '../model.js';
import type { Kinemage } from '../reader/schema.js';
import type {
  FrameSequence,
  KinemageFramesInfo,
  KinemageGroupInfo,
  KinemageInfo,
  KinemageMasterInfo,
  KinemageSubgroupInfo,
  KinemageViewInfo,
} from './types.js';

/** The visibility controller's params (`KinemageVisibilityController`): what is shown, the frames. */
interface ControllerParams {
  readonly groupVisibility: Readonly<Record<string, boolean>>;
  readonly subgroupVisibility: Readonly<Record<string, boolean>>;
  readonly masterVisibility: Readonly<Record<string, boolean>>;
  readonly activeAnimateGroup: number;
  readonly activeAnimateGroup2: number;
}

/** The engine, as the hook gives it (plugin › Extensions › Engine hook). */
export type Engine = StructEngineContext['engine'];

const paramsOf = (engine: Engine, ref: string) =>
  engine.state.data.cells.get(ref)?.transform.params as ControllerParams | undefined;

/** v5's panel title, longer: `@pdbfile`, else the caption's first line (60 characters), else "Kinemage". */
export const titleOf = (k: Kinemage) =>
  k.pdbfile || (k.caption ? k.caption.trim().split('\n')[0].slice(0, 60) : '') || 'Kinemage';

/** A view's name as v5's button said it (its `@viewid`, else "View <n>"). */
const viewsOf = (k: Kinemage): KinemageViewInfo[] =>
  Object.entries(k.viewDict ?? {}).map(([key, v]) => ({ key, name: v.name || `View ${key}` }));

/**
 * The masters something uses (v5's `getUsedMasters`): those named by a list or a point, every pointmaster, every
 * group's and subgroup's; v5's panel lists only these.
 */
const Used = new WeakMap<Kinemage, ReadonlySet<string>>();
function usedMasters(k: Kinemage): ReadonlySet<string> {
  let kept = Used.get(k);
  if (!kept) Used.set(k, (kept = scanMasters(k)));
  return kept;
}

/** Every list and point once: what `usedMasters` keeps per kinemage (its data never changes). */
function scanMasters(k: Kinemage): Set<string> {
  scans++;
  const used = new Set<string>();
  for (const m of Object.values(k.pointmasterDict ?? {})) if (m) used.add(m);
  for (const m of k.groupMasters ?? []) if (m) used.add(m);
  for (const list of [
    ...(k.dotLists ?? []),
    ...(k.vectorLists ?? []),
    ...(k.ballLists ?? []),
    ...(k.ribbonLists ?? []),
  ]) {
    for (const m of list.masterArray ?? []) if (m) used.add(String(m));
    for (const ms of list.pointmasterArray ?? []) for (const m of ms ?? []) if (m) used.add(m);
  }
  return used;
}

/** One kinemage as `kinemage.list` says it: a missing entry in the params is shown (v5's `isKinemageVisible`). */
function describe(engine: Engine, k: LoadedKinemage, index: number): KinemageInfo {
  const d = k.kinData;
  const p = paramsOf(engine, k.ref);
  const shown = (map: Readonly<Record<string, boolean>> | undefined, key: string) => map?.[key] !== false;
  const subgroupEntries = Object.entries(d.subgroupDict ?? {});
  const subgroup = (
    key: string,
    name: string,
    info: { nobutton?: boolean },
    listed: boolean,
  ): KinemageSubgroupInfo => ({
    key,
    name,
    visible: shown(p?.subgroupVisibility, key),
    listed: listed && !info?.nobutton,
  });
  const groups: KinemageGroupInfo[] = Object.entries(d.groupDict ?? {}).map(([name, info]) => {
    const frames: FrameSequence | undefined = d.groupsAnimate?.includes(name)
      ? 'animate'
      : d.groupsAnimate2?.includes(name)
        ? '2animate'
        : undefined;
    return {
      key: name,
      name,
      visible: shown(p?.groupVisibility, name),
      listed: !info.nobutton,
      ...(frames ? { frames } : {}),
      // a dominant group's subgroups are one with it (v5's panel lists them not)
      subgroups: subgroupEntries
        .filter(([key]) => key.startsWith(`${name}:`))
        .map(([key, s]) => subgroup(key, key.slice(name.length + 1), s, !info.dominant)),
    };
  });
  const used = usedMasters(d);
  const masters: KinemageMasterInfo[] = Object.entries(d.masterDict ?? {}).map(([name, m]) => ({
    name,
    on: shown(p?.masterVisibility, name),
    listed: used.has(name),
    indent: !!m.indent,
  }));
  const frames: KinemageFramesInfo[] = [];
  if (d.groupsAnimate?.length)
    frames.push({ sequence: 'animate', groups: d.groupsAnimate, current: p?.activeAnimateGroup ?? 0 });
  if (d.groupsAnimate2?.length)
    frames.push({ sequence: '2animate', groups: d.groupsAnimate2, current: p?.activeAnimateGroup2 ?? 0 });
  return {
    ref: k.ref,
    index,
    title: titleOf(d),
    views: viewsOf(d),
    frames,
    masters,
    groups,
    subgroups: subgroupEntries.filter(([key]) => !key.includes(':')).map(([key, s]) => subgroup(key, key, s, true)),
  };
}

/** The loaded kinemages, in load order. */
/** How many kinemages' lists were scanned for their masters (the tests': a change elsewhere scans none). */
export let scans = 0;

/** A kinemage's listing, kept while its controller's params and place are the same (a change elsewhere reads none). */
const Described = new WeakMap<Kinemage, { params: unknown; ref: string; index: number; info: KinemageInfo }>();

/** The loaded kinemages, in load order. */
export function readKinemages(engine: Engine): KinemageInfo[] {
  return getLoadedKinemages(engine).map((k, i) => {
    const params = paramsOf(engine, k.ref);
    const kept = Described.get(k.kinData);
    if (kept && kept.params === params && kept.ref === k.ref && kept.index === i + 1) return kept.info;
    const info = describe(engine, k, i + 1);
    Described.set(k.kinData, { params, ref: k.ref, index: i + 1, info });
    return info;
  });
}

/** Whether any kinemage is loaded: the first controller found (the commands' `when`), no listing. */
export function anyKinemage(engine: Engine): boolean {
  for (const c of engine.state.data.cells.values()) {
    const d = c.obj?.data as { kinData?: unknown; visibilityState?: unknown } | undefined;
    if (d?.kinData && d.visibilityState) return true;
  }
  return false;
}

const notFound = (what: string, ref: string, message: string) =>
  codedError('struct.scene.not-found', message, undefined, undefined, { what, ref });

/** The kinemage an arg names: its ref, number (from 1), then title (any case); absent or empty, the first. */
export function resolveKinemage(engine: Engine, name: string | undefined): LoadedKinemage & KinemageInfo {
  const all = getLoadedKinemages(engine);
  if (!all.length) throw notFound('kinemage', name ?? '', 'No kinemage is loaded');
  const text = (name ?? '').trim();
  let i = text ? all.findIndex((k) => k.ref === text) : 0;
  if (i < 0 && /^\d+$/.test(text) && +text >= 1 && +text <= all.length) i = +text - 1;
  if (i < 0) i = all.findIndex((k) => titleOf(k.kinData).toLowerCase() === text.toLowerCase());
  if (i < 0) {
    throw notFound(
      'kinemage',
      text,
      `No kinemage "${text}": ${all.map((k, j) => `${j + 1}. ${titleOf(k.kinData)}`).join('; ')}`,
    );
  }
  return { ...all[i], ...describe(engine, all[i], i + 1) };
}

/** A view by key, name (any case) or number (from 1). */
export function resolveView(k: KinemageInfo, view: string): KinemageViewInfo {
  const text = view.trim();
  if (!k.views.length) throw notFound('view', text, `"${k.title}" has no views`);
  const lower = text.toLowerCase();
  const found =
    k.views.find((v) => v.key === text) ??
    k.views.find((v) => v.name.toLowerCase() === lower) ??
    (/^\d+$/.test(text) ? k.views[+text - 1] : undefined);
  if (!found) {
    throw notFound('view', text, `"${k.title}" has no view "${text}": ${k.views.map((v) => v.name).join(', ')}`);
  }
  return found;
}

/** The camera of a kinemage's view (the parse's snapshot: orthographic, at its center, span and orientation). */
export function viewCamera(k: Kinemage, key: string) {
  // the parse's snapshot (`Camera.Snapshot`, the fields read here)
  type Snapshot = {
    position: ArrayLike<number>;
    target: ArrayLike<number>;
    up: ArrayLike<number>;
    fov: number;
    mode: 'perspective' | 'orthographic';
    radius: number;
  };
  const s = (k.viewSnapshots as Record<string, Snapshot> | undefined)?.[key];
  if (!s) return undefined;
  const v = (x: ArrayLike<number>) => [x[0], x[1], x[2]] as [number, number, number];
  return {
    position: v(s.position),
    target: v(s.target),
    up: v(s.up),
    fov: (s.fov * 180) / Math.PI,
    projection: s.mode,
    radius: s.radius,
  };
}

/**
 * The clipping's radius factor that keeps a scene of `sphere` unclipped from a view at `target` (v5's
 * `applyViewSnapshot`): the scene's radius plus the target's offset from its center, over its radius, rounded up to a
 * hundredth; none for an empty scene.
 */
export function clipRadiusFactor(
  sphere: { readonly center: ArrayLike<number>; readonly radius: number },
  target: ArrayLike<number>,
): number | undefined {
  if (!(sphere.radius > 0)) return undefined;
  const d = Math.hypot(target[0] - sphere.center[0], target[1] - sphere.center[1], target[2] - sphere.center[2]);
  return Math.ceil(((sphere.radius + d) / sphere.radius) * 100) / 100;
}

/** A sequence's frames, or `not-found` when the kinemage has none of it. */
export function framesOf(k: KinemageInfo, sequence: FrameSequence): KinemageFramesInfo {
  const f = k.frames.find((x) => x.sequence === sequence);
  if (!f) throw notFound('frames', sequence, `"${k.title}" has no ${sequence} frames`);
  return f;
}

/** A frame by its group's name (any case) or its number (from 1); its index from 0. */
export function resolveFrame(k: KinemageInfo, f: KinemageFramesInfo, frame: string): number {
  const text = frame.trim();
  const byName = f.groups.findIndex((g) => g.toLowerCase() === text.toLowerCase());
  const i = byName >= 0 ? byName : /^\d+$/.test(text) ? +text - 1 : -1;
  if (i < 0 || i >= f.groups.length) {
    throw notFound('frame', text, `"${k.title}" has no frame "${text}": ${f.groups.join(', ')}`);
  }
  return i;
}

/**
 * Shows frame `index` of a sequence and hides its other frames (v5's `animateKinemage`); returns whether anything
 * changed.
 */
export async function setFrame(engine: Engine, ref: string, f: KinemageFramesInfo, index: number) {
  const p = paramsOf(engine, ref);
  if (!p) throw notFound('kinemage', ref, `No kinemage "${ref}"`);
  const groupVisibility = { ...p.groupVisibility };
  for (let i = 0; i < f.groups.length; i++) groupVisibility[f.groups[i]] = i === index;
  const active = f.sequence === 'animate' ? { activeAnimateGroup: index } : { activeAnimateGroup2: index };
  return updateCellParamsChecked(engine, ref, { ...p, groupVisibility, ...active }, 'Kinemage frame');
}

export type VisibilityKind = 'group' | 'subgroup' | 'master';

/** Shows or hides a group, subgroup or master by its key; returns whether anything changed. */
export async function setShown(engine: Engine, ref: string, kind: VisibilityKind, key: string, on: boolean) {
  const p = paramsOf(engine, ref);
  if (!p) throw notFound('kinemage', ref, `No kinemage "${ref}"`);
  const field = kind === 'group' ? 'groupVisibility' : kind === 'subgroup' ? 'subgroupVisibility' : 'masterVisibility';
  if ((p[field][key] !== false) === on) return false;
  return updateCellParamsChecked(engine, ref, { ...p, [field]: { ...p[field], [key]: on } }, 'Kinemage visibility');
}
