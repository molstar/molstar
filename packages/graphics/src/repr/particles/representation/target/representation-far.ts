/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { OrderedSet } from '@molstar/core/data/int';
import type { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import type { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { type RuntimeContext, Task } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { LodView } from '@molstar/graphics/gl/renderable';
import { MergedWantsTimes } from '@molstar/graphics/gl/renderable/merged-wants';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { DefaultMeshLodLevels } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { Loci as ModelLoci } from '@molstar/model/model/loci';
import { LevelsOnDemandTimes } from '../../../levels-on-demand.js';
import type { MarkHistory } from '../../../mark-history.js';
import type { MergeableEntry, MergedEntry } from '../../../merged.js';
import type { Representation } from '../../../representation.js';
import { adjustBlobSurfaceResolution } from '../../../structure/visual/util/blob-surface.js';
import { getSurfaceBytes, SurfaceLevelError } from '../../../structure/visual/util/surface-levels.js';
import { BlobSurfaceTargetLevelGrids } from './blob-surface.js';
import {
  createTargetVisual,
  type ParticleTargetProps,
  type ParticleTargetRepresentationProps,
  type TargetVisual,
} from './common.js';
import { TargetFarOnly } from './geometry.js';
import type { TargetLayers } from './layers.js';
import { GaussianSurfaceTargetLevelGrids } from './gaussian-surface.js';
import { MolecularSurfaceTargetLevelGrids } from './molecular-surface.js';
import {
  getNearIndices,
  getNearRegion,
  isNearWithin,
  NearEnd,
  NearFresh,
  type NearRegion,
  NearRemakeMs,
  setNearCorners,
} from './near-copies.js';
import {
  applyState,
  getStateLayers,
  type LevelWants,
  type TargetEntry,
  type TargetUpdateQueue,
} from './representation-entries.js';
import { setTargetFarStandIn } from './surface-levels.js';

/** the merged group of targets drawn as their far octahedron alone (`farOnly`) */
export const FarGroup = 'far';
/** the merged group of far-only targets' surfaces once made (`farOnly`) */
const NearGroup = 'near';
/**
 * the far-only targets' surfaces merged by this many a group (`NearGroup` and a chunk): a target made, or let go,
 * merges its chunk again alone, not every surface made (a cell's thousands, their copies millions)
 */
const NearChunkTargets = 64;
/** a far-only bucket's region made again where its radius is past the view's by this much (`tellFarView`) */
const NearShrink = 2;
/** a near copy's bytes counted against `lodNearMemory` with its surface's (its transform and its instance's data) */
const NearCopyBytes = 80;
export const isNearGroup = (group: string | undefined) => group !== undefined && group.startsWith(NearGroup);
/** how far before its far level's start a far-only target's surface is made: times that start */
export const FarMakeAhead = 2;
/** how long a batch of far-only targets' surfaces is made before what is made is drawn (ms) */
const FarCommitMs = 250;

/** what the far stage reads of the representation's state, and what it calls back into */
export interface TargetFarStageHost {
  readonly materialId: number;
  readonly targetVisuals: Map<number, TargetVisual>;
  readonly levelWants: Map<string, LevelWants>;
  readonly levelMarks: MarkHistory;
  getGraphics(): GraphicsContext | undefined;
  getTheme(): Theme;
  getProps(): ParticleTargetRepresentationProps;
  getState(): Representation.State;
  /** what the visuals draw */
  getDrawn(): ParticleList | undefined;
  isDestroyed(): boolean;
  getLevelCount(): number;
  /** what the list's update draws but the finer levels' visuals */
  getBaseEntries(): TargetEntry[];
  setBaseEntries(entries: TargetEntry[]): void;
  getMergedByType(): ReadonlyMap<string, MergedEntry<TargetVisual>>;
  /** what is drawn told of the levels' visuals */
  commitLevels(): void;
  told(): void;
  serialize: TargetUpdateQueue;
  /** a level's props with the clip of now */
  withClip(props: ParticleTargetProps): ParticleTargetProps;
  /** a copy's extent about its position */
  nearPad(id: number): number;
  /** the layers a visual of the drawn list takes of the state's */
  toVisualLayers(layers: TargetLayers): TargetLayers;
}

export type TargetFarStage = ReturnType<typeof createTargetFarStage>;

export function createTargetFarStage(host: TargetFarStageHost) {
  const { materialId, targetVisuals, levelWants, levelMarks } = host;
  const { commitLevels, told, serialize, withClip, nearPad, toVisualLayers } = host;

  /**
   * A flat list's targets whose surfaces are made on the CPU (levels in one mesh, `setTargetSurfaceLevels`): each drawn
   * by its far octahedron (`TargetFarOnly`, merged in `FarGroup`: an object of every target, never laid out again for
   * one), standing in before its far level's start till its surface is made: once a view draws a copy of it within
   * `FarMakeAhead` times that start (its own, `getTargetFarStart`), as a visual of its own (`nearKey`, merged in
   * `NearGroup`) without the octahedron. Kept within the memory of `lodNearMemory`; over it the ones no view drew near
   * for `LevelsOnDemandTimes.letGoCooldownMs` let go, the longest ago first, their octahedra standing in again
   * (`letGoFar`). Why: a list of many targets far away (a cell) makes no surface it does not draw, nor keeps all it
   * drew on the way
   */
  const farOnly = new Map<
    number,
    { target: ParticleTarget; indices: OrderedSet<number>; props: ParticleTargetProps }
  >();
  /** the targets of `farOnly` a view drew near, their surfaces made (kept over updates of the same mapping) */
  const farMade = new Set<number>();
  /** when a view last drew a copy of a made target near (`farMade`), by the time it told (`farTold`) */
  const farSeen = new Map<number, number>();
  let farTold = 0;
  let farLetGoTimer: ReturnType<typeof setTimeout> | undefined;
  let farLetGoSoon: ReturnType<typeof setTimeout> | undefined;
  const farPending = new Set<number>();
  let farMapping: unknown;
  let farMaking: Promise<void> | undefined;
  const nearKey = (id: number) => -1 - id;
  const farProps = new WeakMap<ParticleTargetProps, ParticleTargetProps>();
  function getFarProps(props: ParticleTargetProps) {
    let p = farProps.get(props);
    if (!p) farProps.set(props, (p = { ...props, [TargetFarOnly]: true } as ParticleTargetProps));
    return p;
  }
  /**
   * A far-only target's surface from its level `level` on (0 its finest, `j` its grid `j - 1`'s: `getNearGrids`), the
   * finer ones not made
   */
  const nearPropsByLevel = new WeakMap<ParticleTargetProps, ParticleTargetProps[]>();
  function getNearProps(props: ParticleTargetProps, level: number) {
    let byLevel = nearPropsByLevel.get(props);
    if (!byLevel) nearPropsByLevel.set(props, (byLevel = []));
    let p = byLevel[level];
    if (!p) {
      const grid = level > 0 ? getNearGrids(props)[level - 1] : undefined;
      p = {
        ...props,
        [TargetFarOnly]: 'near',
        ...(grid !== undefined ? { resolution: grid, adjustResolution: false } : {}),
      } as ParticleTargetProps;
      byLevel[level] = p;
    }
    return p;
  }
  /** a far-only target's grids coarser than its finest (`setTargetSurfaceLevels`: of at least twice its spacing) */
  function getNearGrids(props: ParticleTargetProps) {
    const p = props as unknown as {
      type: string;
      resolution: number;
      adjustResolution?: boolean;
      blobSize: number;
      blobMethod: never;
      blobShape: never;
    };
    const grids =
      p.type === 'blob-surface'
        ? BlobSurfaceTargetLevelGrids
        : p.type === 'molecular-surface'
          ? MolecularSurfaceTargetLevelGrids
          : GaussianSurfaceTargetLevelGrids;
    const finest =
      p.type === 'blob-surface' && p.adjustResolution ? adjustBlobSurfaceResolution(p.resolution, p) : p.resolution;
    return grids.filter((g) => g >= 2 * finest).slice(0, DefaultMeshLodLevels - 2);
  }
  /**
   * A far-only target's levels it is told by, each `FarMakeAhead` times its own start: its finest, its grids' starting
   * before its far level (`getNearGrids`), its far level (the last). The level a view draws a copy at the one made
   */
  const farLevelsOf = new Map<number, LodLevelsValue>();
  function getFarLevels(id: number) {
    let levels = farLevelsOf.get(id);
    if (levels) return levels;
    const values = targetVisuals.get(id)?.renderObject?.values as { lodLevels?: ValueCell<LodLevelsValue> } | undefined;
    const own = values?.lodLevels?.ref.value;
    const info = farOnly.get(id);
    if (!own || own.length !== 2 || !info) return undefined;
    const far = own[1][0];
    const tolerance = (info.props as { lodTolerance?: number }).lodTolerance ?? 0;
    const starts = [0];
    if (tolerance > 0) {
      for (const g of getNearGrids(info.props)) {
        const start = (SurfaceLevelError * g) / tolerance;
        if (start < far) starts.push(start);
      }
    }
    // as many levels for every target (a merged object's members' own ranges of one count): none before the far one
    while (starts.length < DefaultMeshLodLevels - 1) starts.push(far);
    starts.push(far);
    const value = starts.map((start, j) => [
      start * FarMakeAhead,
      j + 1 < starts.length ? starts[j + 1] * FarMakeAhead : Infinity,
      0,
      1,
      1,
      0,
    ]) as unknown as LodLevelsValue[0][];
    levels = Object.assign(value, { pixelSize: own.pixelSize, ranges: true, fade: 0 }) as LodLevelsValue;
    farLevelsOf.set(id, levels);
    return levels;
  }
  /** a far-only target's far level (its levels' last, `getFarLevels`) */
  const getFarLevel = (id: number) => (getFarLevels(id)?.length ?? 1) - 1;
  /** the finest level of a made far-only target's surface (`getNearProps`), and the finest a view wants made */
  const farBuilt = new Map<number, number>();
  const farWanted = new Map<number, number>();
  /**
   * a far-only target's octahedron standing in before its far level while its surface is not made; not while its
   * surface is of another region than the view's (made again for it): drawn over that surface, all its copies'
   */
  function setFarStandIn(id: number) {
    const values = targetVisuals.get(id)?.renderObject?.values as { lodLevels?: ValueCell<LodLevelsValue> } | undefined;
    if (!values?.lodLevels) return false;
    return setTargetFarStandIn(values as { lodLevels: ValueCell<LodLevelsValue> }, !farMade.has(id));
  }
  function farWritten() {
    const suffix = `|${FarGroup}`;
    for (const [key, entry] of host.getMergedByType()) {
      if (!key.endsWith(suffix)) continue;
      const drawCount = (entry.object.values as { drawCount?: ValueCell<number> }).drawCount;
      if (drawCount) ValueCell.update(drawCount, drawCount.ref.value);
    }
  }
  function wantFar(ids: readonly number[], levels?: readonly number[]) {
    for (let i = 0, il = ids.length; i < il; ++i) {
      const id = ids[i];
      if (!farOnly.has(id)) continue;
      const level = levels ? levels[i] : (farWanted.get(id) ?? 0);
      const wanted = farWanted.get(id);
      if (wanted === undefined || level < wanted) farWanted.set(id, level);
      const built = farBuilt.get(id);
      if (built === undefined || level < built) farPending.add(id);
    }
    if (farPending.size > 0 && !farMaking && !host.isDestroyed()) {
      farMaking = serialize(Task.create('ParticleTargetRepresentation far', makeFar))
        .run()
        .finally(() => {
          farMaking = undefined;
          if (farPending.size > 0) wantFar([]);
        });
    }
  }
  /** a far-only target's surface from `level` on (`getNearProps`) as its near visual, entered with the others' */
  async function makeNear(runtime: RuntimeContext, list: ParticleList, id: number, level: number) {
    const info = farOnly.get(id);
    if (!info) return undefined;
    const key = nearKey(id);
    let visual = targetVisuals.get(key);
    if (!visual) {
      visual = createTargetVisual(id, materialId, host.getGraphics());
      targetVisuals.set(key, visual);
    }
    // the copies within the region of its bucket's others, else the view's
    getFarBuckets();
    const bucket = getFarBucket(id);
    let region: NearRegion = 'all';
    if (bucket) {
      if (bucket.region === undefined) {
        bucket.region = bucket.view ?? 'all';
        Mat4.copy(farTransform, host.getState().transform);
      }
      region = bucket.region;
    }
    const indices = getNearIndices(list, info.indices, region, nearPad(id), host.getState().transform, id, true);
    if (OrderedSet.size(indices) === 0) return undefined;
    await visual.createOrUpdate(
      { graphics: host.getGraphics(), runtime },
      host.getTheme(),
      withClip(getNearProps(info.props, level)),
      list,
      indices,
      info.target,
    );
    const ro = visual.renderObject;
    if (!ro) return undefined;
    applyState(ro, host.getState());
    visual.setTransform(host.getState().transform);
    return { visual, renderObject: ro, group: getNearGroup(id), id, level: host.getLevelCount() - 1 } as TargetEntry;
  }
  /** the surfaces of the far-only targets a view wants, drawn a batch at a time (`FarCommitMs`) */
  async function makeFar(runtime: RuntimeContext) {
    const list = host.getDrawn();
    let last = now();
    let changed = false;
    const layers = getStateLayers(host.getState());
    const commit = () => {
      commitLevels();
      farWritten();
      told();
      changed = false;
      last = now();
    };
    for (const id of [...farPending]) {
      farPending.delete(id);
      if (host.isDestroyed() || !list || host.getDrawn() !== list) return;
      if (!farOnly.has(id)) continue;
      // from the finest level a view wants on; made again finer (its coarser levels again too: cheaper than its finest)
      const level = farWanted.get(id) ?? 0;
      const built = farBuilt.get(id);
      if (built !== undefined && built <= level) continue;
      const entry = await makeNear(runtime, list, id, level);
      if (host.isDestroyed() || host.getDrawn() !== list) return;
      if (!entry) continue;
      farBuilt.set(id, level);
      levelMarks.replay((l, a) => entry.visual.mark(l as ModelLoci, a));
      if (layers) entry.visual.setLayers(toVisualLayers(layers));
      if (farMade.has(id)) {
        const i = host.getBaseEntries().findIndex((e) => e.id === id && isNearGroup(e.group));
        if (i >= 0) host.getBaseEntries()[i] = entry;
        else host.getBaseEntries().push(entry);
      } else {
        farMade.add(id);
        host.getBaseEntries().push(entry);
      }
      setFarStandIn(id);
      changed = true;
      if (now() - last > FarCommitMs) commit();
    }
    if (changed) commit();
  }
  /**
   * The far-only targets' surfaces are of their copies near the view alone (`near-copies.ts`), as a finer level's
   * visuals are, by bucket of the distance they are made from (a power of 2 of its start: a large target's region not
   * every small one's): a bucket's region its visuals are of (none: none made), the latest view's, whether that view is
   * within the region (`valid`: else their surfaces made again of the view's region's copies at once, the old ones
   * drawn meanwhile: copies only now near without one till then) and well within (`fresh`: else made again, not
   * urgently)
   */
  type FarBucket = {
    ids: number[];
    region: NearRegion | undefined;
    view: NearRegion | undefined;
    valid: boolean;
    fresh: boolean;
    corners: Float32Array;
  };
  const farBuckets = new Map<number, FarBucket>();
  const farBucketOf = new Map<number, number>();
  let farRemaking = false;
  let farRemakeTimer: ReturnType<typeof setTimeout> | undefined;
  const farTransform = Mat4.identity();
  /** the buckets of the far-only targets (`FarBucket`), made once a view is told of them */
  function getFarBuckets() {
    if (farBuckets.size > 0 || farOnly.size === 0) return farBuckets;
    for (const id of farOnly.keys()) {
      const levels = getFarLevels(id);
      const start = levels?.[levels.length - 1][0];
      if (!(start! > 0)) continue;
      const b = Math.ceil(Math.log2(start!));
      let bucket = farBuckets.get(b);
      if (!bucket) {
        bucket = {
          ids: [],
          region: undefined,
          view: undefined,
          valid: true,
          fresh: true,
          corners: new Float32Array(24),
        };
        farBuckets.set(b, bucket);
      }
      bucket.ids.push(id);
      farBucketOf.set(id, b);
    }
    return farBuckets;
  }
  function getFarBucket(id: number) {
    const b = farBucketOf.get(id);
    return b === undefined ? undefined : farBuckets.get(b);
  }
  function clearFarBuckets() {
    farBuckets.clear();
    farBucketOf.clear();
  }
  function tellFarView(cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView) {
    if (farOnly.size === 0) return;
    const placed = Mat4.areEqual(farTransform, host.getState().transform, 0);
    const moving = !!host.getState().previewTransform && !Mat4.isIdentity(host.getState().previewTransform);
    let urgent = false;
    let stale = false;
    for (const [b, bucket] of getFarBuckets()) {
      const end = lod.depthScale > 0 ? (2 ** b / lod.depthScale) * NearEnd : Infinity;
      const bounded = end < Infinity && !moving && setNearCorners(cameraPlane, frustum, end, bucket.corners);
      bucket.view = bounded ? getNearRegion(bucket.corners) : 'all';
      if (bucket.region === undefined) continue;
      const within = (r: NearRegion, factor: number) =>
        r === 'all' || (placed && bounded && isNearWithin(bucket.corners, r, factor));
      const valid = within(bucket.region, 1);
      // made again too where the view's region is much smaller than the one held (a view zoomed out: its copies far)
      bucket.fresh =
        bucket.region === 'all'
          ? !bounded
          : within(bucket.region, NearFresh) &&
            !(bounded && bucket.view !== 'all' && bucket.region.radius > bucket.view.radius * NearShrink);
      // not as the frame is culled: after it (`scheduleFarRemake`)
      bucket.valid = valid;
      if (!valid) urgent = true;
      if (!bucket.fresh) stale = true;
    }
    if (urgent || stale) scheduleFarRemake(urgent);
  }
  function setFarStandIns() {
    for (const id of farMade) setFarStandIn(id);
    farWritten();
  }
  function scheduleFarRemake(urgent: boolean) {
    if (host.isDestroyed() || farRemakeTimer !== undefined) return;
    farRemakeTimer = setTimeout(
      () => {
        farRemakeTimer = undefined;
        if (host.isDestroyed()) return;
        remakeFar();
      },
      urgent ? 0 : NearRemakeMs,
    );
  }
  /** the made far-only targets' surfaces of the copies about the view now, by bucket; one with none there let go */
  function remakeFar() {
    if (farRemaking || host.isDestroyed()) return;
    const buckets: FarBucket[] = [];
    for (const bucket of farBuckets.values()) {
      if (bucket.region !== undefined && bucket.view !== undefined && (!bucket.valid || !bucket.fresh)) {
        buckets.push(bucket);
      }
    }
    if (buckets.length === 0) return;
    farRemaking = true;
    const task = Task.create('ParticleTargetRepresentation far copies', async (runtime) => {
      const list = host.getDrawn();
      if (!list || host.isDestroyed()) return;
      Mat4.copy(farTransform, host.getState().transform);
      const layers = getStateLayers(host.getState());
      const dropped = new Set<number>();
      for (const bucket of buckets) {
        const region = bucket.view!;
        for (const id of bucket.ids) {
          if (!farMade.has(id)) continue;
          const info = farOnly.get(id);
          const visual = targetVisuals.get(nearKey(id));
          if (!info || !visual) continue;
          const indices = getNearIndices(list, info.indices, region, nearPad(id), host.getState().transform, id, true);
          if (OrderedSet.size(indices) === 0) {
            dropped.add(visual.renderObject?.id ?? -1);
            dropFar(id);
            continue;
          }
          const current = visual.particleIndices;
          if (current !== undefined && (indices === current || OrderedSet.areEqual(indices, current))) continue;
          await visual.createOrUpdate(
            { graphics: host.getGraphics(), runtime },
            host.getTheme(),
            withClip(getNearProps(info.props, farBuilt.get(id) ?? 0)),
            list,
            indices,
            info.target,
          );
          if (host.isDestroyed() || host.getDrawn() !== list) return;
          levelMarks.replay((l, a) => visual.mark(l as ModelLoci, a));
          if (layers) visual.setLayers(toVisualLayers(layers));
        }
        bucket.region = region;
        bucket.valid = true;
        bucket.fresh = true;
      }
      if (dropped.size > 0) {
        host.setBaseEntries(
          host.getBaseEntries().filter((e) => !(isNearGroup(e.group) && dropped.has(e.renderObject.id))),
        );
      }
      commitLevels();
      setFarStandIns();
      told();
    });
    serialize(task)
      .run()
      .catch(() => {})
      .finally(() => {
        farRemaking = false;
        let left = false;
        for (const bucket of farBuckets.values())
          if (bucket.region !== undefined && (!bucket.valid || !bucket.fresh)) left = true;
        if (!host.isDestroyed() && left) scheduleFarRemake(false);
      });
  }
  /** a far-only target's chunk of `NearChunkTargets` (`getNearGroup`), filled in the order made */
  const nearChunkOf = new Map<number, number>();
  const nearChunkSizes: number[] = [];
  function getNearGroup(id: number) {
    let chunk = nearChunkOf.get(id);
    if (chunk === undefined) {
      chunk = 0;
      while ((nearChunkSizes[chunk] ?? 0) >= NearChunkTargets) ++chunk;
      nearChunkSizes[chunk] = (nearChunkSizes[chunk] ?? 0) + 1;
      nearChunkOf.set(id, chunk);
    }
    return `${NearGroup}${chunk}`;
  }
  function freeNearChunk(id: number) {
    const chunk = nearChunkOf.get(id);
    if (chunk === undefined) return;
    nearChunkOf.delete(id);
    nearChunkSizes[chunk] -= 1;
  }
  /** a made far-only target's surface let go, its octahedron standing in again */
  function dropFar(id: number) {
    freeNearChunk(id);
    farBuilt.delete(id);
    farWanted.delete(id);
    const key = nearKey(id);
    targetVisuals.get(key)?.destroy();
    targetVisuals.delete(key);
    farMade.delete(id);
    farSeen.delete(id);
    setFarStandIn(id);
  }
  /** the bytes of the far-only targets' surfaces made */
  function farBytes() {
    let bytes = 0;
    for (const id of farMade) {
      const values = targetVisuals.get(nearKey(id))?.renderObject?.values;
      if (values) bytes += getNearBytes(values);
    }
    return bytes;
  }
  /** a made far-only target's surface and its near copies (`NearCopyBytes`), against `lodNearMemory` */
  function getNearBytes(values: object) {
    const copies = (values as { instanceCount?: ValueCell<number> }).instanceCount?.ref.value ?? 0;
    return getSurfaceBytes(values as never) + copies * NearCopyBytes;
  }
  function getFarMemory() {
    const memory = (host.getProps().structure as { lodNearMemory?: number }).lodNearMemory ?? 0;
    return memory * 1024 * 1024;
  }
  function isFarOverMemory() {
    const memory = getFarMemory();
    return memory > 0 && farMade.size > 0 && farBytes() > memory;
  }
  /** the view told again once what it last did not draw near is a while ago (a still view tells none by itself) */
  function retellFarLater(ms: number) {
    farLetGoTimer ??= setTimeout(() => {
      farLetGoTimer = undefined;
      if (!host.isDestroyed()) retellFar();
    }, Math.max(ms, 0) + 50);
  }
  /**
   * Over the memory to keep: the far-only targets' surfaces no view drew near for a while (before it last told, not
   * now: a still view tells once) let go, the longest ago first, till under it; their octahedra standing in again
   */
  function letGoFar() {
    const memory = getFarMemory();
    if (memory <= 0 || farMaking || farRemaking) return;
    let bytes = farBytes();
    if (bytes <= memory) return;
    const items: { id: number; seen: number }[] = [];
    for (const id of farMade) {
      const seen = farSeen.get(id) ?? 0;
      if (farTold - seen > LevelsOnDemandTimes.letGoCooldownMs) items.push({ id, seen });
    }
    items.sort((a, b) => a.seen - b.seen);
    const dropped = new Set<number>();
    for (const { id } of items) {
      if (bytes <= memory) break;
      const visual = targetVisuals.get(nearKey(id));
      const values = visual?.renderObject?.values;
      if (values) bytes -= getNearBytes(values);
      dropped.add(visual?.renderObject?.id ?? -1);
      dropFar(id);
    }
    if (dropped.size === 0) {
      // none not drawn near for a while: told again once the longest ago of those it did not draw then is
      let oldest = Infinity;
      for (const id of farMade) {
        const seen = farSeen.get(id) ?? 0;
        if (seen < farTold && seen < oldest) oldest = seen;
      }
      if (oldest < Infinity) retellFarLater(LevelsOnDemandTimes.letGoCooldownMs - (farTold - oldest));
      return;
    }
    commitFarDropped(dropped);
  }
  function commitFarDropped(dropped: ReadonlySet<number>) {
    host.setBaseEntries(host.getBaseEntries().filter((e) => !(isNearGroup(e.group) && dropped.has(e.renderObject.id))));
    commitLevels();
    farWritten();
    told();
  }
  let farLettingGo: Promise<void> | undefined;
  /**
   * Every far-only target's surface let go, after those being made: made anew from the level the views told from then
   * on want (`MergedWants.letGoAll`). Why: one made from a finer level on has its coarser ones to that one's volume
   */
  function letGoAllFar() {
    farPending.clear();
    farWanted.clear();
    farLettingGo ??= serialize(
      Task.create('ParticleTargetRepresentation far let go', async () => {
        if (host.isDestroyed() || farMade.size === 0) return;
        const dropped = new Set<number>();
        for (const id of [...farMade]) {
          dropped.add(targetVisuals.get(nearKey(id))?.renderObject?.id ?? -1);
          dropFar(id);
        }
        commitFarDropped(dropped);
      }),
    )
      .run()
      .finally(() => {
        farLettingGo = undefined;
      });
  }
  let farLateTimer: ReturnType<typeof setTimeout> | undefined;
  /** a view not looked at for the far-only targets' wants (a moving one's once a while) told again */
  function retellFarSoon() {
    farLateTimer ??= setTimeout(() => {
      farLateTimer = undefined;
      if (!host.isDestroyed()) retellFar();
    }, MergedWantsTimes.retellMs);
  }
  function retellFar() {
    for (const [key, wants] of levelWants) if (key.endsWith(`|${FarGroup}`)) wants.version += 1;
    farWritten();
    told();
  }
  function getFarWants(key: string, entries: readonly MergeableEntry<TargetVisual>[]) {
    let wants = levelWants.get(key);
    if (!wants) {
      const ids: number[] = [];
      const wanted: number[] = [];
      const wantedLevels: number[] = [];
      wants = {
        finest: new Uint8Array(0),
        count: 0,
        version: 0,
        made: false,
        byInstance: true,
        ids,
        used: true,
        memberLevels: (i) => getFarLevels(ids[i]),
        late: retellFarSoon,
        view: tellFarView,
        want(members, levels) {
          wanted.length = 0;
          wantedLevels.length = 0;
          const time = now();
          farTold = time;
          for (let i = 0, il = members.length; i < il; ++i) {
            const id = ids[members[i]];
            if (levels[i] >= getFarLevel(id)) continue;
            wanted.push(id);
            wantedLevels.push(levels[i]);
            // made or not yet: one made after this tell is not let go as never seen
            farSeen.set(id, time);
          }
          if (wanted.length > 0) wantFar(wanted, wantedLevels);
          // after the frame: told by its cull, whose draws a merge now would end (`commitLevels` updates the scene)
          if (isFarOverMemory())
            farLetGoSoon ??= setTimeout(() => {
              farLetGoSoon = undefined;
              if (!host.isDestroyed()) letGoFar();
            }, 0);
        },
        whenMade: () => farMaking ?? farLettingGo,
        letGoAll: letGoAllFar,
      };
      levelWants.set(key, wants);
    }
    const n = entries.length;
    wants.ids.length = 0;
    for (let i = 0; i < n; ++i) wants.ids.push((entries[i] as TargetEntry).id);
    // a member's finest level made: its far octahedron's alone, or its surface's from one on (let go over the memory)
    if (wants.finest.length < n) wants.finest = new Uint8Array(n);
    for (let i = 0; i < n; ++i) {
      const id = wants.ids[i];
      wants.finest[i] = farMade.has(id) ? (farBuilt.get(id) ?? 0) : getFarLevel(id);
    }
    wants.count = n;
    wants.levels = getFarLevels(wants.ids[0]);
    wants.version += 1;
    wants.used = true;
    return wants.levels ? wants : undefined;
  }
  /** an update's start: the made surfaces forgotten for another mapping, the far-only targets found again */
  function beginUpdate(mapping: unknown) {
    if (mapping !== farMapping) {
      farMade.clear();
      farSeen.clear();
      farBuilt.clear();
      farWanted.clear();
      nearChunkOf.clear();
      nearChunkSizes.length = 0;
      clearFarBuckets();
      farPending.clear();
      farMapping = mapping;
    }
    farOnly.clear();
    farLevelsOf.clear();
    clearFarBuckets();
  }

  function clearTimers() {
    if (farLetGoSoon !== undefined) clearTimeout(farLetGoSoon);
    if (farLetGoTimer !== undefined) clearTimeout(farLetGoTimer);
  }

  return {
    farOnly,
    farMade,
    farBuilt,
    farWanted,
    nearKey,
    getFarProps,
    setFarStandIn,
    makeNear,
    freeNearChunk,
    getFarWants,
    beginUpdate,
    clearTimers,
  };
}
