/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { ValueCell } from '@molstar/core/util';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { getArenaKey, getDoubleSided } from '@molstar/graphics/gl/renderable/merge-key';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ParticleTarget, ParticleList } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import {
  createParticleTargetPropsProvider,
  type ParticleTargetProps,
  type ParticleTargetRepresentationProps,
} from './common.js';
import { getTargetGeometryChoice } from './geometry.js';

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
  // one object of one size factor and range: not where some targets are ball & stick and others, beads, are not
  let sizeFactor: number | undefined;
  let range: Vec3 | undefined;
  for (const target of ParticleNesting.getIdSpace(list).targetMapping.values()) {
    const own = targetProps(target);
    if (getTargetGeometryChoice(target, own, graphics) !== SlotsGeometry) return false;
    const factor = (own as { sizeFactor?: number }).sizeFactor;
    if (sizeFactor !== undefined && factor !== sizeFactor) return false;
    sizeFactor = factor;
    if (range && !Vec3.exactEquals(range, own.lod)) return false;
    range = own.lod;
  }
  return true;
}

/**
 * Whether a list read whole is a store's (its tiles its pages): by default (`pageStore` auto) where every target is
 * drawn as spheres (`SlotsGeometry`), one of another kind (a cartoon, a surface) drawn by its targets' visuals, merged
 * off the store; with `pageStore` on where the store draws every target (`getStoreKind`: its surfaces, traces and
 * meshes too, their levels picked by copy on the GPU). Why both: off the store a frame is faster where nothing changes,
 * on it a view's moves rebuild and upload nothing (a level's copies merged anew on the CPU off it)
 */
export function isPagedDrawable(
  list: ParticleList,
  props: ParticleTargetRepresentationProps,
  graphics: GraphicsContext | undefined,
) {
  if (!list.targetMapping) return true;
  const targetProps = createParticleTargetPropsProvider(props);
  const every = props.pageStore === 'on';
  for (const target of list.targetMapping.values()) {
    const own = targetProps(target);
    if (every ? !getStoreKind(target, own, graphics) : getTargetGeometryChoice(target, own, graphics) !== SlotsGeometry)
      return false;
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
  if (target.kind !== 'structure' && target.kind !== 'sites' && target.kind !== 'volume') return undefined;
  // a copy's size by its particle's radius is not the store's
  if (target.kind === 'volume' && targetProps.scaleByRadius) return undefined;
  const tryUseGpu = isStoreMemberGpu(targetProps);
  switch (getTargetGeometryChoice(target, { ...targetProps, tryUseGpu } as ParticleTargetProps, graphics)) {
    case 'blob-surface-gpu':
    case 'gaussian-surface-gpu':
    case 'molecular-surface-gpu':
    case 'volume-isosurface-gpu':
      return 'texture-mesh';
    case 'structure-spheres':
    case 'volume-dot-spheres':
      return 'spheres';
    case 'structure-mesh':
    case 'blob-surface':
    case 'gaussian-surface':
    case 'molecular-surface':
    case 'cartoon-mesh':
    case 'volume-isosurface':
    case 'volume-dot-mesh':
      return 'mesh';
    // a trace's tube: one geometry, of any count of points
    case 'cartoon':
      return 'tubes';
    default:
      return undefined;
  }
}

/**
 * The objects of one type and sides drawn a store has at most (an object a culler, its instances composed again:
 * particle-store.md §2), of one range each. A member of a further merge joins the first of those of its range (a tube:
 * from that one's grid on); a surface in the vertex arena has an object of its arena whatever the limit
 */
export const MaxStoreTypeObjects = 4;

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

/**
 * The merge of a store's member of `type` and `values` (its render object's): the members a store draws as one object
 * are those of one key. Of one material density (what stands in for a cartoon or a ball & stick has another). Spheres of
 * one size factor (beads beside ball & stick have another), of quantized sites or not (`dSites`: their sizes and colors
 * by type), and meshes one, whatever their levels (a member's stages its own, its row's in the cull: `paged-stages.ts`);
 * a tube by its finest grid (`itemLevel`: an object's lists are of one grid each); a surface in the vertex arena by its
 * arena (an object draws from one arena's buffers); each by the sides drawn too, a target's by its quality, and by the
 * range it is drawn in: a layer's fallbacks have another than its others (`fallbackLod`), and an object one
 */
export function getStoreObjectKey(
  type: string,
  values: {
    itemLevel?: ValueCell<number>;
    uDoubleSided?: ValueCell<boolean>;
    uSizeFactor?: ValueCell<number>;
    uDensity?: ValueCell<number>;
    dSites?: ValueCell<boolean>;
    uLod?: ValueCell<ArrayLike<number>>;
  },
) {
  const sides = `ds:${!!getDoubleSided(values)}|lod:${getStoreObjectRange(values)}|d:${values.uDensity?.ref.value}`;
  if (type === 'tubes') return `tubes|${sides}|il:${values.itemLevel?.ref.value ?? 0}`;
  if (type === 'texture-mesh') return `texture-mesh|${sides}|a:${getArenaKey(values as never)}`;
  if (type === 'spheres')
    return `spheres|${sides}|sf:${values.uSizeFactor?.ref.value ?? 1}|q:${!!values.dSites?.ref.value}`;
  return `${type}|${sides}`;
}

/** The range a store's member is drawn in (its `uLod`: min, max, overlap), to compare */
export function getStoreObjectRange(values: { uLod?: ValueCell<ArrayLike<number>> }) {
  const lod = values.uLod?.ref.value;
  return lod ? `${lod[0]},${lod[1]},${lod[2]}` : '';
}

/** Whether the levels are the same ranges of the same surfaces (a store's member's of surfaces in the arena) */
export function isSameSurfaceLevels(a: LodLevelsValue | undefined, b: LodLevelsValue) {
  if (!a || a.length !== b.length || a.pixelSize !== b.pixelSize || !a.isoBases || !b.isoBases) return false;
  if (a.classTriangles !== b.classTriangles) return false;
  for (let j = 0; j < a.length; ++j) {
    if (a[j][0] !== b[j][0] || a[j][1] !== b[j][1] || a[j][2] !== b[j][2] || a[j][5] !== b[j][5]) return false;
    if ((a[j][7] ?? 0) !== (b[j][7] ?? 0)) return false;
    if (a.isoBases[j] !== b.isoBases[j]) return false;
  }
  return true;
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
