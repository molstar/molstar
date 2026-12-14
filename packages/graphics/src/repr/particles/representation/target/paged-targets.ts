/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { getMergeLodKey } from '@molstar/graphics/gl/renderable/merge-lod-key';
import { getArenaKey } from '@molstar/graphics/gl/renderable/merge-key';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ParticleTarget, ParticleList } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import {
  createParticleTargetPropsProvider,
  getTargetGeometryChoice,
  type ParticleTargetProps,
  type ParticleTargetRepresentationProps,
} from './common.js';

// The targets a page store draws (`paged.ts`): whether a list with templates is its, and whether a list's targets are
// those it drew (its members kept) or map ids it did not.

/** The geometry a slot object's targets are drawn with */
export const SlotsGeometry = 'structure-spheres';

/**
 * Whether a list with templates is drawn by a store's object (`addNested`): every leaf target of it (its own and its
 * templates', in the flattened list's ids) drawn as the store draws (`SlotsGeometry`); else flattened (a target the
 * store does not draw would be left out)
 */
export function isNestedPagedDrawable(
  list: ParticleList,
  props: ParticleTargetRepresentationProps,
  graphics: GraphicsContext | undefined,
) {
  if (!ParticleNesting.hasTemplates(list)) return false;
  const targetProps = createParticleTargetPropsProvider(props);
  for (const target of ParticleNesting.getIdSpace(list).targetMapping.values()) {
    if (getTargetGeometryChoice(target, targetProps(target), graphics) !== SlotsGeometry) return false;
  }
  return true;
}

/**
 * Whether every target of `list` is drawn as spheres (`SlotsGeometry`): a list read whole is then a store's (its
 * tiles its pages). One of another (a cartoon, a surface) is drawn by its targets' visuals instead: their surfaces
 * made on the GPU and their finer levels of the copies near a view, which a store's members (made on the CPU, at
 * every level) have not
 */
export function isPagedDrawable(
  list: ParticleList,
  props: ParticleTargetRepresentationProps,
  graphics: GraphicsContext | undefined,
) {
  if (!list.targetMapping) return true;
  const targetProps = createParticleTargetPropsProvider(props);
  for (const target of list.targetMapping.values()) {
    if (getTargetGeometryChoice(target, targetProps(target), graphics) !== SlotsGeometry) return false;
  }
  return true;
}

/** What an object of a store draws: its members are of one kind (a merged object's pool) */
export type StoreKind = 'spheres' | 'mesh' | 'tubes' | 'texture-mesh';

/**
 * Whether a store's member of `targetProps` is made on the GPU where its type is (a surface in the vertex arena; with
 * levels of detail a surface a level, `paged-surface-levels.ts`)
 */
export function isStoreMemberGpu(targetProps: ParticleTargetProps) {
  return !!(targetProps as { tryUseGpu?: boolean }).tryUseGpu;
}

/**
 * The kind a store draws `target` as by its props (`targetProps`: the target's own), none where it does not (left out
 * of its runs): its spheres, a mesh made on the CPU (a surface, a trace's mesh), a surface made on the GPU into the
 * vertex arena (`isStoreMemberGpu`), a shape's mesh, a trace's tube. A store of targets of several kinds draws
 * each by an object of its kind (`getStoreObjectKey`)
 */
export function getStoreKind(
  target: ParticleTarget,
  targetProps: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
): StoreKind | undefined {
  // a shape of a mesh (a host's own geometry): as it is, at its finest level
  if (target.kind === 'shape')
    return (target.shape.geometry as { kind?: string } | undefined)?.kind === 'mesh' ? 'mesh' : undefined;
  if (target.kind !== 'structure' && target.kind !== 'sites') return undefined;
  const tryUseGpu = isStoreMemberGpu(targetProps);
  switch (getTargetGeometryChoice(target, { ...targetProps, tryUseGpu } as ParticleTargetProps, graphics)) {
    case 'gaussian-surface-gpu':
    case 'molecular-surface-gpu':
      return 'texture-mesh';
    case 'structure-spheres':
      return 'spheres';
    case 'structure-mesh':
    case 'blob-surface':
    case 'gaussian-surface':
    case 'molecular-surface':
    case 'cartoon-mesh':
      return 'mesh';
    // a trace's tube: one geometry, of any count of points
    case 'cartoon':
      return 'tubes';
    default:
      return undefined;
  }
}

/**
 * The objects of one type a store has at most (an object a culler, its instances composed again: particle-store.md
 * §2). A member of a further merge joins the type's first of levels (a mesh: at its finest in that one's ranges,
 * `setStoreMemberLevels`; a tube: from that one's grid on)
 */
export const MaxStoreTypeObjects = 4;

/**
 * The merge of a store's member of `type` and `values` (its render object's): the members a store draws as one object
 * are those of one key. Spheres one; a mesh by its levels' ranges (`getMergeLodKey`: an object is of one set of
 * ranges); a tube by its finest grid (`itemLevel`: an object's lists are of one grid each)
 */
/** A member's cells a surface in the vertex arena writes after it is made (its count read back, its table moved) */
export const StoreArenaMemberKeys: readonly string[] = ['uIsoTableBase', 'uIsoVertexCapacity', 'drawIndirect', 'meta'];
/** An object's cells of its arena's buffers (others once the arena grew) and what its arena is read by */
export const StoreArenaSharedKeys: readonly string[] = [
  'sIsoTable',
  'sIsoVertices',
  'sIsoPageIndex',
  'isoIndices',
  'meta',
];

export function getStoreObjectKey(
  type: string,
  values: { itemLevel?: ValueCell<number>; lodLevels?: ValueCell<unknown> },
) {
  if (type === 'mesh') return `mesh|${getMergeLodKey(values.lodLevels)}`;
  if (type === 'tubes') return `tubes|il:${values.itemLevel?.ref.value ?? 0}`;
  // surfaces in the vertex arena: an object draws from one arena's buffers
  // and of one set of ranges (its levels' the same of every target of a tolerance, `paged-surface-levels.ts`)
  if (type === 'texture-mesh') {
    const levels = values.lodLevels?.ref.value as LodLevelsValue | undefined;
    const ranges = levels?.ranges ? `${levels.length}:${levels.pixelSize}` : '';
    return `texture-mesh|a:${getArenaKey(values as never)}|l:${ranges}`;
  }
  return type;
}

/** Whether the levels are the same ranges of the same surfaces (a store's member's of surfaces in the arena) */
export function isSameSurfaceLevels(a: LodLevelsValue | undefined, b: LodLevelsValue) {
  if (!a || a.length !== b.length || a.pixelSize !== b.pixelSize || !a.isoBases || !b.isoBases) return false;
  for (let j = 0; j < a.length; ++j) {
    if (a[j][0] !== b[j][0] || a[j][1] !== b[j][1] || a[j][2] !== b[j][2] || a[j][5] !== b[j][5]) return false;
    if (a.isoBases[j] !== b.isoBases[j]) return false;
  }
  return true;
}

/** No levels of detail: an object's of none (its first mesh member's) */
export const NoStoreLevels = [] as unknown as LodLevelsValue;

/**
 * A mesh member's levels of detail (`values`': ranges of its indices) as a store's object draws them: an object is of
 * one set of ranges, its members' all (`getMergeLodKey`: the culls read any member's). `store`: the object's levels,
 * its first member's (none yet: `values`' become them, returned; `NoStoreLevels` where that one has none). A member
 * of other ranges or of none (one past the objects a type has, `MaxStoreTypeObjects`) is drawn at its finest in every
 * range of the object's; an object of none: as it is
 */
export function setStoreMemberLevels(
  values: { drawCount: ValueCell<number>; lodLevels?: ValueCell<unknown> },
  store: LodLevelsValue | undefined,
): LodLevelsValue {
  const cell = values.lodLevels as ValueCell<LodLevelsValue> | undefined;
  const own = cell?.ref.value;
  const ranged = !!own && own.length > 0 && !!own.ranges;
  if (!cell) return store ?? NoStoreLevels;
  if (!store) return ranged ? own : NoStoreLevels;
  if (store.length > 0 && ranged && getMergeLodKey(cell) === getMergeLodKey(ValueCell.create(store))) return store;
  // its finest: the first of its indices, the whole draw without levels
  const count = ranged ? own[0][2] : values.drawCount.ref.value;
  if (store.length === 0) return store;
  const flat = ranged ? own[0][3] : 1;
  const levels = store.map((l): LodLevelsValue[0] => [l[0], l[1], count, flat, 1, 0]);
  ValueCell.update(
    cell,
    Object.assign(levels, { pixelSize: store.pixelSize, ranges: true, fade: store.fade }) as LodLevelsValue,
  );
  return store;
}

/** the ids `a` and `b` both map, `b` to another target (`ParticleTarget`) */
export function getChangedTargets(a: ReadonlyMap<number, ParticleTarget>, b: ReadonlyMap<number, ParticleTarget>) {
  const changed: number[] = [];
  if (a === b) return changed;
  for (const [k, v] of b) {
    const before = a.get(k);
    if (before !== undefined && before !== v) changed.push(k);
  }
  return changed;
}

/** Whether `b` maps an id `a` does not: a particle of it skipped where `a` was written (`accepts`), drawn now */
export function hasNewTargets(a: ReadonlyMap<number, ParticleTarget>, b: ReadonlyMap<number, ParticleTarget>) {
  if (a === b) return false;
  for (const k of b.keys()) if (!a.has(k)) return true;
  return false;
}
