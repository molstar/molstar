/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  type GraphicsRenderObject,
  type MergedGraphicsRenderObject,
  canMergeRenderObjects,
  createMergedRenderObject,
  hasForeignResources,
} from '@molstar/graphics/gl/render-object';
import { getCulledDrawCount, type GpuCullingValue, resolveGpuCulling } from '@molstar/graphics/geo/geometry/base';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import {
  getDoubleSided,
  getItemLevel,
  getMergeArena,
  getMergeLodKey,
  type MergeRecord,
} from '@molstar/graphics/gl/renderable/merged';
import type { MergedWants } from '@molstar/graphics/gl/renderable/merged-wants';
import { type Loci, EmptyLoci } from '@molstar/model/model/loci';
import type { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Visual } from './visual.js';

/**
 * What `canMergeRenderObjects` reads of a member (its defines, the color/size/layer types, instance granularity and
 * LOD), as the cells and their versions when it last passed. A group of the same members with none of them changed
 * was mergeable then and is now: the check (a sorted key string per member) is skipped (perf-audit-2 07/P17).
 * `uLod` and `lodLevels` are kept by value, as `getMergeKey` reads them: `BaseGeometry.updateValues` sets `uLod` on
 * every update, and a structure update `lodLevels`, with the same values (perf-audit-3 07/P17).
 */
type MergeFingerprint = { cells: ValueCell<any>[]; versions: number[]; lod: number[]; color: number[] | undefined };
const mergeFingerprints = new WeakMap<GraphicsRenderObject, MergeFingerprint>();

/** The `*Type` cells `canMergeValues` reads (not `markerType` and the index types, set on updates it doesn't read) */
const MergeTypeKeys = new Set([
  'colorType',
  'sizeType',
  'overpaintType',
  'transparencyType',
  'emissiveType',
  'substanceType',
  'clippingType',
  'wiggleType',
]);

function isMergeRelevantKey(k: string) {
  return (
    (k.length > 1 && k[0] === 'd' && k[1] >= 'A' && k[1] <= 'Z') ||
    MergeTypeKeys.has(k) ||
    k === 'uInstanceGranularity' ||
    k === 'itemLevel' ||
    k === 'uDoubleSided'
  );
}

/** `uLod` and `lodLevels` as `getMergeKey` reads them, as numbers (NaN marks a missing `uLod`) */
function lodOf(values: { [k: string]: ValueCell<any> }) {
  const lod = values.uLod?.ref.value as ArrayLike<number> | undefined;
  const levels = values.lodLevels?.ref.value as ArrayLike<number>[] | undefined;
  const out = lod ? [lod[0], lod[1], lod[2], lod[3]] : [Number.NaN, Number.NaN, Number.NaN, Number.NaN];
  if (levels) for (const l of levels) out.push(l[0], l[1]);
  return out;
}

/** Whether `values`' `uLod` and `lodLevels` are `lod` (`lodOf`), compared in place: checked every update, per member */
function isLodOf(values: { [k: string]: ValueCell<any> }, lod: readonly number[]) {
  const u = values.uLod?.ref.value as ArrayLike<number> | undefined;
  const levels = values.lodLevels?.ref.value as ArrayLike<number>[] | undefined;
  if (lod.length !== 4 + (levels ? levels.length * 2 : 0)) return false;
  if (u) {
    if (u[0] !== lod[0] || u[1] !== lod[1] || u[2] !== lod[2] || u[3] !== lod[3]) return false;
  } else if (!Number.isNaN(lod[0])) return false;
  if (levels) {
    for (let i = 0, o = 4, il = levels.length; i < il; ++i, o += 2) {
      const l = levels[i];
      if (l[0] !== lod[o] || l[1] !== lod[o + 1]) return false;
    }
  }
  return true;
}

/** `uColor` of a uniform color type as numbers, as `getMergeKey` reads it; none of another type */
function uniformColorOf(values: { [k: string]: ValueCell<any> }) {
  if (values.colorType?.ref.value !== 'uniform' || !values.uColor) return undefined;
  const c = values.uColor.ref.value as ArrayLike<number>;
  return [c[0], c[1], c[2]];
}

function recordMergeFingerprint(ro: GraphicsRenderObject) {
  const values = ro.values as unknown as { [k: string]: ValueCell<any> };
  const keys = Object.keys(values);
  const cells: ValueCell<any>[] = [];
  const versions: number[] = [];
  for (const k of keys) {
    if (!isMergeRelevantKey(k) || !values[k]?.ref) continue;
    cells.push(values[k]);
    versions.push(values[k].ref.version);
  }
  mergeFingerprints.set(ro, { cells, versions, lod: lodOf(values), color: uniformColorOf(values) });
}

function isMergeFingerprintUnchanged(ro: GraphicsRenderObject) {
  const f = mergeFingerprints.get(ro);
  if (!f) return false;
  // no key count: a render object's values keep their keys (made with it; none merge-relevant is added later), and
  // listing them per member every update was the check's largest cost (a clip object dragged over a mesoscale model)
  const values = ro.values as unknown as { [k: string]: ValueCell<any> };
  for (let i = 0, il = f.cells.length; i < il; ++i) {
    if (f.cells[i].ref.version !== f.versions[i]) return false;
  }
  if (!isLodOf(values, f.lod)) return false;
  // the one color of a uniform color type (`getMergeKey`), by its components: set in place, and set again unchanged
  const color = uniformColorOf(values);
  return (
    color === f.color || (color !== undefined && f.color !== undefined && color.every((c, i) => c === f.color![i]))
  );
}

/**
 * Whether members `records` of `type` merge (two or more, or `merged`: the caller merges them whatever, a units
 * visual's) and are culled on the GPU (`gpuCulling`: where many instances per draw, `getCulledDrawCount`; then merged
 * for it, also one alone), and for the sphere raster alone (`rasterOnly`: the renderer culls them on the CPU where the
 * raster does not take them). Spheres merged anyway, with `auto`, are culled for the raster alone at any count where the
 * device has it: the raster takes merged objects culled on the GPU only, and `'on'` and `'only'` take all of them
 * (`'auto'` from `AutoGpuCullingMinRasterSpheres`, `getRasterSpheresMin`), as it does an object not merged. `gpuSupported`:
 * the device culls on the GPU (`canCullOnGpu`)
 */
export function resolveMergedCulling(
  type: string,
  records: readonly MergeRecord[],
  gpuCulling: GpuCullingValue,
  gpuSupported: boolean,
  graphics?: GraphicsContext,
  merged = false,
) {
  let instances = 0;
  for (const r of records) instances += r.instanceCount.ref.value;
  const levels = records[0]?.lodLevels as { ref: { value: unknown[] } } | undefined;
  const draws = getCulledDrawCount(type, records.length, levels?.ref.value.length ?? 0);
  let rasterSpheres = 0;
  if (type === 'spheres' && graphics?.capabilities.atomicMinMax64) {
    for (const r of records) rasterSpheres += r.instanceCount.ref.value * r.uVertexCount.ref.value;
  }
  const byInstances = resolveGpuCulling(gpuCulling, instances, draws);
  const byRaster =
    resolveGpuCulling(gpuCulling, instances, draws, rasterSpheres) ||
    ((merged || records.length >= 2) && gpuCulling === 'auto' && rasterSpheres > 0);
  const gpu = gpuSupported && (byInstances || byRaster);
  const rasterOnly = gpu && !byInstances;
  const merge = gpu || records.length >= 2;
  return { merge, gpu, rasterOnly };
}

/**
 * One visual and its renderObject, ready to be grouped/merged by `mergeRenderObjectsByType`; `group`: merged with the
 * ones of the same group alone (a level of detail that is an object of its own: its range another); `gpuCulling`: its
 * group's own in place of the representation's, the same for all of a group
 */
export type MergeableEntry<V> = {
  visual: V;
  renderObject: GraphicsRenderObject;
  group?: string;
  gpuCulling?: GpuCullingValue;
};

/**
 * A currently-merged group of render objects, keyed by their shared geometry type (and vertex arena): the visuals and their objects' ids,
 * in the merged object's records' order
 */
export type MergedEntry<V> = { object: MergedGraphicsRenderObject; visuals: V[]; ids: number[]; key: string };

/**
 * Groups `entries` by `renderObject.type` and merges each group of >= 2 mergeable render objects (or one culled on the
 * GPU) into one shared render item. Reuses `prevMergedByType`'s entry for a group whose member ids are unchanged,
 * instead of rebuilding a merged render object every update.
 *
 * Clears and refills `renderObjects` with the merged and any left-over unmerged
 * render objects. Returns the new by-type map, to pass as `prevMergedByType` next time.
 *
 * The transient transform (`previewTransform`) is set on the objects drawn, so a group formed or left during a drag
 * keeps it: a merged object moves as one (its own `uObjectTransform`), its members' are not read while merged.
 */
export function mergeRenderObjectsByType<V>(
  entries: readonly MergeableEntry<V>[],
  prevMergedByType: ReadonlyMap<string, MergedEntry<V>>,
  renderObjects: GraphicsRenderObject[],
  /** culled on the GPU (`BaseGeometry.Params.gpuCulling`): a merged object of the other kind is a new one */
  gpuCulling: GpuCullingValue = false,
  /** whether the device culls on the GPU (`canCullOnGpu`): else no group is merged for it */
  gpuSupported = false,
  /** the current context: a merged object holding resources of another is not reused (its own cells stay foreign) */
  graphics?: GraphicsContext,
  /** the representation's transient transform (`Representation.State.previewTransform`), set on what is drawn */
  previewTransform?: Mat4,
  /**
   * a group's members whose finer levels of detail are made as a view wants them (`MergedWants`), by the group's key
   * (its type, arena and `MergeableEntry.group`): the same object over the updates the merged object is kept
   */
  getWants?: (key: string, entries: readonly MergeableEntry<V>[]) => MergedWants | undefined,
): Map<string, MergedEntry<V>> {
  renderObjects.length = 0;
  const nextMerged = new Map<string, MergedEntry<V>>();
  const consumed = new Set<GraphicsRenderObject>();

  const byType = new Map<string, MergeableEntry<V>[]>();
  for (const e of entries) {
    // surfaces in the vertex arena merge by arena (`canMergeValues`): a group an arena, not one of them all unmerged
    const arena = getMergeArena(e.renderObject.values as unknown as MergeRecord);
    let typeKey = arena < 0 ? e.renderObject.type : `${e.renderObject.type}|${arena}`;
    // levels that are ranges of a member's indices merge by their ranges (`getMergeLodKey`: an object is of one set):
    // a group a set of ranges, not one of them all unmerged (targets of two qualities: two finest grids)
    const lodLevels = (e.renderObject.values as { lodLevels?: ValueCell<LodLevelsValue | undefined> }).lodLevels;
    if (lodLevels?.ref.value?.ranges) typeKey += `|${getMergeLodKey(lodLevels)}`;
    // items with levels by patterns merge by their finest grid (`getMergeKey`): members of two qualities two groups
    const itemLevel = getItemLevel(e.renderObject.values);
    if (itemLevel !== undefined) typeKey += `|il:${itemLevel}`;
    // as do the sides drawn, by a member's quality too
    typeKey += `|ds:${getDoubleSided(e.renderObject.values)}`;
    const groupKey = e.group === undefined ? typeKey : `${typeKey}|${e.group}`;
    const group = byType.get(groupKey);
    if (group) group.push(e);
    else byType.set(groupKey, [e]);
  }
  byType.forEach((group, groupKey) => {
    const { type } = group[0].renderObject;
    const leveled = group[0].group !== undefined;
    const { merge, gpu, rasterOnly } = resolveMergedCulling(
      type,
      group.map((e) => e.renderObject.values as unknown as MergeRecord),
      group[0].gpuCulling ?? gpuCulling,
      gpuSupported,
      graphics,
      leveled,
    );
    // a level's members merged whatever their count: told their levels by the merged object's cull
    if (!merge && !leveled) return;

    const key = `${group.map((e) => e.renderObject.id).join(',')}|${gpu}|${rasterOnly}`;
    const prev = prevMergedByType.get(groupKey);
    const wants = leveled ? getWants?.(groupKey, group) : undefined;
    const same =
      !!prev &&
      prev.key === key &&
      prev.object.merged.wants === wants &&
      !(graphics && hasForeignResources(prev.object, graphics));
    // the members checked again only where one of them changed what merging reads (the key: the same members, the
    // same culling and so the same least count)
    if (!same || !group.every((e) => isMergeFingerprintUnchanged(e.renderObject))) {
      if (
        !canMergeRenderObjects(
          group.map((e) => e.renderObject),
          gpu || leveled ? 1 : 2,
        )
      )
        return;
      for (const e of group) recordMergeFingerprint(e.renderObject);
    }

    const entry = same
      ? prev!
      : {
          object: createMergedRenderObject(
            group.map((e) => e.renderObject),
            { gpuCulling: gpu, rasterOnly, wants },
          ),
          visuals: group.map((e) => e.visual),
          ids: group.map((e) => e.renderObject.id),
          key,
        };
    nextMerged.set(groupKey, entry);
    renderObjects.push(entry.object);
    for (const e of group) consumed.add(e.renderObject);
  });

  for (const e of entries) {
    if (!consumed.has(e.renderObject)) renderObjects.push(e.renderObject);
  }
  if (previewTransform) {
    for (const ro of renderObjects) Visual.setPreviewTransform(ro, previewTransform);
  }

  return nextMerged;
}

/**
 * Resolves a `pickingId` that may target a merged render object: finds the
 * `MergedEntry` whose object id matches, translates the global instance id to
 * the owning member's index and local instance id, and delegates to `resolve`.
 * Returns undefined when `pickingId` does not target any currently merged
 * object, letting the caller fall back to per-visual picking.
 */
export function pickMergedLoci<V>(
  mergedByType: ReadonlyMap<string, MergedEntry<V>>,
  pickingId: PickingId,
  /** `objectId`: the visual's object's id, the member's */
  resolve: (visual: V, index: number, localInstanceId: number, objectId: number) => Loci,
): Loci | undefined {
  let loci: Loci | undefined;
  mergedByType.forEach(({ object, visuals, ids }) => {
    if (loci !== undefined || pickingId.objectId !== object.id) return;
    const { segments } = object.merged;
    const { instanceId } = pickingId;
    for (let i = 0, il = segments.count; i < il; ++i) {
      const base = segments.instanceBases[i];
      if (instanceId >= base && instanceId < base + segments.instanceCounts[i]) {
        loci = resolve(visuals[i], i, instanceId - base, ids[i]);
        return;
      }
    }
    loci = EmptyLoci;
  });
  return loci;
}
