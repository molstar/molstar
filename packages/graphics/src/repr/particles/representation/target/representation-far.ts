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
import { type RuntimeContext, Scheduler, Task } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { Clip } from '@molstar/core/util/clip';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { LodView } from '@molstar/graphics/gl/renderable';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { Loci as ModelLoci } from '@molstar/model/model/loci';
import { LevelsOnDemandTimes } from '../../../levels-on-demand.js';
import type { MarkHistory } from '../../../mark-history.js';
import type { MergeableEntry, MergedEntry } from '../../../merged.js';
import type { Representation } from '../../../representation.js';
import {
  createTargetVisual,
  type ParticleTargetProps,
  type ParticleTargetRepresentationProps,
  type TargetVisual,
} from './common.js';
import { getListLodMemory } from './params.js';
import { createWantedLevels, getNearProps, getWantedLevelCount, isCartoon } from './far-levels.js';
import { createLateTell } from './late-tell.js';
import type { TargetLayers } from './layers.js';
import { createNearChunks, getNearBytes, isNearGroup } from './near-chunks.js';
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
import { TargetBatchTimes } from './target-batches.js';

/** the merged group of targets drawn as their far level alone (`farOnly`) */
export const FarGroup = 'far';
/** a far-only bucket's region made again where its radius is past the view's by this much (`tellFarView`) */
const NearShrink = 2;
/**
 * How long far-only targets' surfaces are made before what is made is drawn (ms), with octahedra to replace and with
 * coarser surfaces alone: their groups are merged again for it, a quarter of a second for a cell's near targets, longer
 * than most are made
 */
const FarDrawMs = 250;
const FarRefineMs = 1000;

/** the values of what is drawn by another object (`MergedWants.finestValues`) */
const NotDrawn = { drawCount: ValueCell.create(0) };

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

interface FarTarget {
  readonly target: ParticleTarget;
  readonly indices: OrderedSet<number>;
  readonly props: ParticleTargetProps;
}
type FarTargets = Map<number, FarTarget>;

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
   * drew on the way. A cartoon drawn as a mesh (a backend without tubes) the same, its coarsest grid the octahedron's
   * place (`CartoonMeshPart`; below, a target's octahedron is that too): what stands in is a cartoon, the finer grids
   * most of what it costs to make
   */
  let farOnly: FarTargets = new Map();
  /**
   * the far-only targets of an update under way, `farOnly` once it ends well (`endUpdate`). Why apart: what draws
   * meanwhile, or on where it fails, is of the ones before
   */
  let farNext: FarTargets | undefined;
  /** the targets of `farOnly` a view drew near, their surfaces made (kept over updates of the same mapping) */
  const farMade = new Set<number>();
  /** when a view last drew a copy of a made target near (`farMade`), by the time it told (`farTold`) */
  const farSeen = new Map<number, number>();
  let farTold = 0;
  let farLetGoTimer: ReturnType<typeof setTimeout> | undefined;
  let farLetGoSoon: ReturnType<typeof setTimeout> | undefined;
  /** the targets views want made: how far the nearest copy was as told last (exact past the finest level), and when */
  const farPending = new Map<number, { distance: number; told: number }>();
  /** `farPending`'s targets, the next one last; none: more told since (`takeFar`) */
  let farOrder: number[] | undefined;
  /** the targets whose surface failed, not wanted again till the list's next update */
  const farFailed = new Set<number>();
  /** how many wait for what is wanted (`whenFarMade`), and till when what one waited for is kept: nothing is let go then */
  let farWaiting = 0;
  let farWaitedTill = -Infinity;
  /**
   * made, not drawn yet (`drawFar`): their octahedra stand in till then. No update of the list leaves any
   * (`endUpdate`, `updateClip`)
   */
  const farUndrawn = new Set<number>();
  /** whether some were made, new or finer, since what is made was last drawn; when that was */
  let farChanged = false;
  let farDrawnAt = -Infinity;
  /** the surfaces made so far (`MergedWants.madeCount`) */
  let farMadeCount = 0;
  let farMapping: unknown;
  let farMaking: Promise<void> | undefined;
  const nearKey = (id: number) => -1 - id;
  const nearChunks = createNearChunks();
  /** the far-only targets' levels they are told by (`createWantedLevels`) */
  const farLevelsOf = new Map<number, LodLevelsValue>();
  /** how many each has (`getWantedLevelCount`), by the targets of `farOnly` */
  let farLevelCount: number | undefined;
  function getFarLevels(id: number) {
    let levels = farLevelsOf.get(id);
    if (levels) return levels;
    const values = targetVisuals.get(id)?.renderObject?.values as { lodLevels?: ValueCell<LodLevelsValue> } | undefined;
    const own = values?.lodLevels?.ref.value;
    const info = farOnly.get(id);
    if (!own || own.length !== 2 || !info) return undefined;
    farLevelCount ??= getWantedLevelCount(farOnly.values());
    levels = createWantedLevels(own, info.props, info.target, farLevelCount);
    farLevelsOf.set(id, levels);
    return levels;
  }
  /** a far-only target's far level (its levels' last, `getFarLevels`) */
  const getFarLevel = (id: number) => (getFarLevels(id)?.length ?? 1) - 1;
  /** the finest level of a made far-only target's surface (`getNearProps`), and the finest a view wants made */
  const farBuilt = new Map<number, number>();
  const farWanted = new Map<number, number>();
  /**
   * a far-only target's octahedron standing in before its far level while its surface is not drawn; not while its
   * surface is of another region than the view's (made again for it): drawn over that surface, all its copies'
   */
  function setFarStandIn(id: number) {
    // one made before the list was given another type
    if (!(farNext ?? farOnly).has(id)) return false;
    const values = targetVisuals.get(id)?.renderObject?.values as { lodLevels?: ValueCell<LodLevelsValue> } | undefined;
    if (!values?.lodLevels) return false;
    const isDrawn = farMade.has(id) && !farUndrawn.has(id);
    return setTargetFarStandIn(values as { lodLevels: ValueCell<LodLevelsValue> }, !isDrawn);
  }
  function farWritten() {
    const suffix = `|${FarGroup}`;
    for (const [key, entry] of host.getMergedByType()) {
      if (!key.endsWith(suffix)) continue;
      const drawCount = (entry.object.values as { drawCount?: ValueCell<number> }).drawCount;
      if (drawCount) ValueCell.update(drawCount, drawCount.ref.value);
    }
  }
  function wantFar(ids: readonly number[], levels: readonly number[], distances: readonly number[]) {
    for (let i = 0, il = ids.length; i < il; ++i) {
      const id = ids[i];
      if (!farOnly.has(id) || farFailed.has(id)) continue;
      const level = levels[i];
      const wanted = farWanted.get(id);
      if (wanted === undefined || level < wanted) farWanted.set(id, level);
      const built = farBuilt.get(id);
      if (built !== undefined && level >= built) continue;
      farPending.set(id, { distance: distances[i], told: farTold });
      farOrder = undefined;
    }
    startFar();
  }
  function startFar() {
    if (farPending.size === 0 || farMaking || host.isDestroyed()) return;
    farMaking = makeFar().finally(() => {
      farMaking = undefined;
      // told as it ended
      startFar();
      letGoFar();
    });
  }
  /**
   * What the views want made, a turn at a time (`makeFarTurn`), each a task of its own in the list's queue
   * (`serialize`). Why not one that pauses: an update of the list, its theme or its clip, and the copies come near
   * meanwhile (`remakeFar`) wait for it, frames drawn without them
   */
  async function makeFar() {
    farDrawnAt = -Infinity;
    while ((farPending.size > 0 || farChanged) && !host.isDestroyed()) {
      await serialize(Task.create('ParticleTargetRepresentation far', makeFarTurn)).run();
      // the event loop let go on: frames, input
      await Scheduler.immediatePromise();
    }
  }
  /**
   * the next target to be made, not pending any more: those drawn by their octahedra alone before those made again
   * finer, the nearest first; one no view told for a while dropped
   */
  function takeFar() {
    farOrder ??= [...farPending.keys()].sort(
      (a, b) =>
        Number(farMade.has(b)) - Number(farMade.has(a)) || farPending.get(b)!.distance - farPending.get(a)!.distance,
    );
    for (;;) {
      const id = farOrder.pop();
      if (id === undefined) return undefined;
      const pending = farPending.get(id);
      if (!pending) continue;
      farPending.delete(id);
      // (told by no view, for one that held it: not once let go, whoever waits)
      const isWanted =
        pending.told === -Infinity
          ? farHeld > 0
          : isFarKept() || farTold - pending.told <= LevelsOnDemandTimes.letGoCooldownMs;
      if (isWanted) return id;
      const built = farBuilt.get(id);
      if (built === undefined) farWanted.delete(id);
      else farWanted.set(id, built);
    }
  }
  /** a far-only target's surface from `level` on (`getNearProps`) as its near visual, entered with the others' */
  async function makeNear(runtime: RuntimeContext, list: ParticleList, id: number, level: number) {
    const info = (farNext ?? farOnly).get(id);
    if (!info) return undefined;
    const key = nearKey(id);
    let visual = targetVisuals.get(key);
    if (!visual) {
      visual = createTargetVisual(id, materialId, host.getGraphics());
      targetVisuals.set(key, visual);
    }
    // the copies within the region of its bucket's others, else the view's; a cartoon's all (`FarBucket`), an update's
    // too (`endUpdate`)
    getFarBuckets();
    const bucket = farNext ? undefined : getFarBucket(id);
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
      withClip(getNearProps(info.props, level, info.target.kind === 'volume')),
      list,
      indices,
      info.target,
    );
    const ro = visual.renderObject;
    if (!ro) return undefined;
    applyState(ro, host.getState());
    visual.setTransform(host.getState().transform);
    return {
      visual,
      renderObject: ro,
      group: nearChunks.getGroup(id, ro.values),
      id,
      level: host.getLevelCount() - 1,
    } as TargetEntry;
  }
  /** a turn (`TargetBatchTimes.turnMs`, a target at least) of `makeFar`: what is made drawn once in a while (`FarDrawMs`) */
  async function makeFarTurn(runtime: RuntimeContext) {
    const list = host.getDrawn();
    if (!list) {
      farPending.clear();
      farChanged = false;
      return;
    }
    const layers = getStateLayers(host.getState());
    const start = now();
    do {
      const id = takeFar();
      if (id === undefined) break;
      if (!farOnly.has(id)) continue;
      // from the finest level a view wants on; made again finer (its coarser levels again too: cheaper than its finest)
      const level = farWanted.get(id) ?? 0;
      const built = farBuilt.get(id);
      if (built !== undefined && built <= level) continue;
      let entry: TargetEntry | undefined;
      try {
        entry = await makeNear(runtime, list, id, level);
      } catch (e) {
        // the others made; its octahedron, or its coarser surface, drawn on
        console.error(e);
        farFailed.add(id);
        continue;
      }
      if (host.isDestroyed() || host.getDrawn() !== list) return;
      if (!entry) continue;
      farMadeCount += 1;
      farBuilt.set(id, level);
      levelMarks.replay((l, a) => entry.visual.mark(l as ModelLoci, a));
      if (layers) entry.visual.setLayers(toVisualLayers(layers));
      const entries = host.getBaseEntries();
      const i = farMade.has(id) ? entries.findIndex((e) => e.id === id && isNearGroup(e.group)) : -1;
      if (i >= 0) entries[i] = entry;
      else entries.push(entry);
      if (!farMade.has(id)) farUndrawn.add(id);
      farMade.add(id);
      farChanged = true;
    } while (now() - start < TargetBatchTimes.turnMs);
    const drawMs = farUndrawn.size > 0 ? FarDrawMs : FarRefineMs;
    if (farChanged && (farPending.size === 0 || now() - farDrawnAt > drawMs)) {
      drawFar(isFarOverMemory() ? dropUnseen() : undefined);
      farDrawnAt = now();
    }
  }
  /** what is made, and without what was let go (`dropped`, its objects' ids), drawn: its octahedra stand in no more */
  function drawFar(dropped?: ReadonlySet<number>) {
    if (dropped && dropped.size > 0) {
      host.setBaseEntries(
        host.getBaseEntries().filter((e) => !(isNearGroup(e.group) && dropped.has(e.renderObject.id))),
      );
    }
    farChanged = false;
    farUndrawn.clear();
    commitLevels();
    for (const id of farMade) setFarStandIn(id);
    farWritten();
    told();
  }
  /**
   * The far-only targets' surfaces are of their copies near the view alone (`near-copies.ts`), as a finer level's
   * visuals are, by bucket of the distance they are made from (a power of 2 of its start: a large target's region not
   * every small one's): a bucket's region its visuals are of (none: none made), the latest view's, whether that view is
   * within the region (`valid`: else their surfaces made again of the view's region's copies at once, the old ones
   * drawn meanwhile: copies only now near without one till then) and well within (`fresh`: else made again, not
   * urgently). Not the cartoons: a near one is of all its copies, as a mesh of every grid is. Why: a molecule's copies
   * with a trace are few, and a view that jumps finds each drawn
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
  let farRemaking: Promise<void> | undefined;
  /** how many hold every cartoon at its finest (`holdFinest`) */
  let farHeld = 0;
  let farRemakeTimer: ReturnType<typeof setTimeout> | undefined;
  const farTransform = Mat4.identity();
  /** the buckets of the far-only targets (`FarBucket`), made once a view is told of them */
  function getFarBuckets() {
    if (farBuckets.size > 0 || farOnly.size === 0) return farBuckets;
    for (const [id, info] of farOnly) {
      if (isCartoon(info.props)) continue;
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
          ? bucket.view === 'all'
          : within(bucket.region, NearFresh) &&
            !(bounded && bucket.view !== 'all' && bucket.region.radius > bucket.view.radius * NearShrink);
      // not as the frame is culled: after it (`scheduleFarRemake`)
      bucket.valid = valid;
      if (!valid) urgent = true;
      if (!bucket.fresh) stale = true;
    }
    if (urgent || stale) scheduleFarRemake(urgent);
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
    const isStale = ({ region, view, valid, fresh }: FarBucket) =>
      region !== undefined && view !== undefined && (!valid || !fresh);
    if (farRemaking || host.isDestroyed() || ![...farBuckets.values()].some(isStale)) return;
    const task = Task.create('ParticleTargetRepresentation far copies', async (runtime) => {
      const list = host.getDrawn();
      if (!list || host.isDestroyed()) return;
      Mat4.copy(farTransform, host.getState().transform);
      const layers = getStateLayers(host.getState());
      const dropped = new Set<number>();
      // (the buckets of now: an update before this has others)
      for (const bucket of [...farBuckets.values()].filter(isStale)) {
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
            withClip(getNearProps(info.props, farBuilt.get(id) ?? 0, info.target.kind === 'volume')),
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
      drawFar(dropped);
    });
    farRemaking = serialize(task)
      .run()
      .catch(() => {})
      .finally(() => {
        farRemaking = undefined;
        let left = false;
        for (const bucket of farBuckets.values())
          if (bucket.region !== undefined && (!bucket.valid || !bucket.fresh)) left = true;
        if (!host.isDestroyed() && left) scheduleFarRemake(false);
      });
  }
  /** a made far-only target's surface let go, its octahedron standing in again */
  function dropFar(id: number) {
    nearChunks.free(id);
    farBuilt.delete(id);
    farWanted.delete(id);
    const key = nearKey(id);
    targetVisuals.get(key)?.destroy();
    targetVisuals.delete(key);
    farMade.delete(id);
    farUndrawn.delete(id);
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
  function getFarMemory() {
    return getListLodMemory(host.getProps(), host.getDrawn()?.targetMapping, true) * 1024 * 1024;
  }
  /** whether nothing wanted or made is dropped, whatever the memory: held, waited for, or just now */
  const isFarKept = () => farHeld > 0 || farWaiting > 0 || now() < farWaitedTill;
  function hasFarOverMemory() {
    const memory = getFarMemory();
    return memory > 0 && farMade.size > 0 && farBytes() > memory;
  }
  const isFarOverMemory = () => !isFarKept() && hasFarOverMemory();
  /** the view told again once what it last did not draw near is a while ago (a still view tells none by itself) */
  function retellFarLater(ms: number) {
    farLetGoTimer ??= setTimeout(() => {
      farLetGoTimer = undefined;
      if (host.isDestroyed()) return;
      // another waited meanwhile: nothing is let go yet
      if (now() < farWaitedTill) retellFarLater(farWaitedTill - now());
      else retellFar();
    }, Math.max(ms, 0) + 50);
  }
  /**
   * Over the memory to keep: the far-only targets' surfaces no view drew near for a while (before it last told, not
   * now: a still view tells once) let go, the longest ago first, till under it; their octahedra standing in again. Their
   * objects' ids, to be drawn no more (`drawFar`)
   */
  function dropUnseen() {
    const dropped = new Set<number>();
    const memory = getFarMemory();
    if (memory <= 0) return dropped;
    let bytes = farBytes();
    if (bytes <= memory) return dropped;
    const items: { id: number; seen: number }[] = [];
    for (const id of farMade) {
      const seen = farSeen.get(id) ?? 0;
      if (farTold - seen > LevelsOnDemandTimes.letGoCooldownMs) items.push({ id, seen });
    }
    items.sort((a, b) => a.seen - b.seen);
    for (const { id } of items) {
      if (bytes <= memory) break;
      const visual = targetVisuals.get(nearKey(id));
      const values = visual?.renderObject?.values;
      if (values) bytes -= getNearBytes(values);
      dropped.add(visual?.renderObject?.id ?? -1);
      dropFar(id);
    }
    return dropped;
  }
  let farLettingGo: Promise<void> | undefined;
  /** whether what lets go next lets all go (`letGoAllFar`) */
  let farLetGoAll = false;
  /** lets go in the list's queue, not amid an update: its visuals are the list's (`whenFarMade` waits for it) */
  function letGoQueued() {
    farLettingGo ??= serialize(
      Task.create('ParticleTargetRepresentation far let go', async () => {
        const isAll = farLetGoAll && farHeld === 0;
        farLetGoAll = false;
        if (host.isDestroyed() || !host.getDrawn()) return;
        if (isAll) letGoMade();
        else letGoUnseen();
      }),
    )
      .run()
      .finally(() => {
        farLettingGo = undefined;
      });
  }
  /** `dropUnseen` while nothing is made (`makeFarTurn` does it itself) */
  function letGoFar() {
    if (farMaking || farRemaking || farLettingGo || !isFarOverMemory()) return;
    letGoQueued();
  }
  function letGoUnseen() {
    if (!isFarOverMemory()) return;
    const dropped = dropUnseen();
    if (dropped.size > 0) {
      drawFar(dropped);
      return;
    }
    // none not drawn near for a while: told again once the longest ago of those it did not draw then is
    let oldest = Infinity;
    for (const id of farMade) {
      const seen = farSeen.get(id) ?? 0;
      if (seen < farTold && seen < oldest) oldest = seen;
    }
    if (oldest < Infinity) retellFarLater(LevelsOnDemandTimes.letGoCooldownMs - (farTold - oldest));
  }
  /**
   * Every far-only target's surface let go, after those being made: made anew from the level the views told from then
   * on want (`MergedWants.letGoAll`). Why: one made from a finer level on has its coarser ones to that one's volume
   */
  function letGoAllFar() {
    if (farHeld > 0) return;
    farPending.clear();
    farWanted.clear();
    farLetGoAll = true;
    letGoQueued();
  }
  function letGoMade() {
    if (farMade.size === 0) return;
    const dropped = new Set<number>();
    for (const id of [...farMade]) {
      dropped.add(targetVisuals.get(nearKey(id))?.renderObject?.id ?? -1);
      dropFar(id);
    }
    drawFar(dropped);
  }
  /** a cartoon's near mesh drawn: of all its copies (`FarBucket`) */
  function isFarWhole(id: number) {
    const info = farOnly.get(id);
    return !!info && isCartoon(info.props) && farMade.has(id) && !farUndrawn.has(id);
  }
  /**
   * Every cartoon at its finest grid, in a view or not and whatever the memory, till released
   * (`MergedWants.holdFinest`), those an update brings meanwhile too: what an export writes, as from a mesh of all its
   * grids. Surfaces not: what is made of them as views want it, their octahedra else
   */
  function holdFinest() {
    farHeld += 1;
    wantHeld();
    let held = true;
    return () => {
      if (!held) return;
      held = false;
      farHeld -= 1;
      // within the memory again
      if (farHeld === 0 && !host.isDestroyed()) retellFar();
    };
  }
  /** the cartoons not at their finest wanted so (`holdFinest`): told by no view, not made once released (`takeFar`) */
  function wantHeld() {
    for (const [id, info] of farOnly) {
      if (!isCartoon(info.props) || farBuilt.get(id) === 0 || farFailed.has(id)) continue;
      farWanted.set(id, 0);
      if (!farPending.has(id)) farPending.set(id, { distance: 0, told: -Infinity });
    }
    farOrder = undefined;
    startFar();
  }
  /**
   * Settles once nothing is being made or let go; held (`holdFinest`), an update under way ended too, what it brings
   * made. Meanwhile, and a while after, nothing is dropped as not wanted: an image waits for a view of its own as the
   * canvas's tells its own, and draws it after
   */
  function whenFarMade() {
    const updating = farHeld > 0 && !!farNext;
    if (!farMaking && !farLettingGo && !updating) return undefined;
    farWaiting += 1;
    return (async () => {
      try {
        if (updating) await serialize(Task.create('ParticleTargetRepresentation far held', async () => {})).run();
        while ((farMaking || farLettingGo) && !host.isDestroyed()) await Promise.all([farMaking, farLettingGo]);
      } finally {
        farWaiting -= 1;
        farWaitedTill = now() + LevelsOnDemandTimes.letGoCooldownMs;
        if (!host.isDestroyed() && hasFarOverMemory()) retellFarLater(farWaitedTill - now());
      }
    })();
  }
  const farLate = createLateTell(host.getGraphics, () => {
    if (!host.isDestroyed()) retellFar();
  });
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
      const wantedDistances: number[] = [];
      wants = {
        finest: new Uint8Array(0),
        count: 0,
        version: 0,
        made: false,
        byInstance: true,
        ids,
        used: true,
        memberLevels: (i) => getFarLevels(ids[i]),
        late: farLate.soon,
        view: tellFarView,
        want(members, levels, distances) {
          wanted.length = 0;
          wantedLevels.length = 0;
          wantedDistances.length = 0;
          const time = now();
          farTold = time;
          for (let i = 0, il = members.length; i < il; ++i) {
            const id = ids[members[i]];
            if (levels[i] >= getFarLevel(id)) continue;
            wanted.push(id);
            wantedLevels.push(levels[i]);
            wantedDistances.push(distances[i]);
            // made or not yet: one made after this tell is not let go as never seen
            farSeen.set(id, time);
          }
          if (wanted.length > 0) wantFar(wanted, wantedLevels, wantedDistances);
          // after the frame: told by its cull, whose draws a merge now would end (`commitLevels` updates the scene)
          if (isFarOverMemory())
            farLetGoSoon ??= setTimeout(() => {
              farLetGoSoon = undefined;
              if (!host.isDestroyed()) letGoFar();
            }, 0);
        },
        whenMade: whenFarMade,
        madeCount: () => farMadeCount,
        letGoAll: letGoAllFar,
        holdFinest,
        // written by its near object, of all its copies: its coarsest grid not
        finestValues: (i) => (isFarWhole(ids[i]) ? NotDrawn : undefined),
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
  /**
   * An update's start, its far-only targets found again (`enterFar`), the made surfaces forgotten for another mapping;
   * without one the list is not drawn by its targets
   */
  function beginUpdate(mapping: unknown) {
    if (mapping !== farMapping) {
      farMade.clear();
      farSeen.clear();
      farBuilt.clear();
      farWanted.clear();
      nearChunks.clear();
      farPending.clear();
      farUndrawn.clear();
      farChanged = false;
      farOnly.clear();
      farLevelsOf.clear();
      farLevelCount = undefined;
      clearFarBuckets();
      farMapping = mapping;
    }
    farNext = mapping !== undefined ? new Map() : undefined;
  }
  const enterFar = (id: number, info: FarTarget) => void farNext?.set(id, info);
  /** whether `id` is far-only; `hasFar` whether any is: of the update under way where one is */
  const isFar = (id: number) => (farNext ?? farOnly).has(id);
  const hasFar = () => (farNext ?? farOnly).size > 0;
  /** an update's end, before what it made is drawn: all that is made with it (`farUndrawn`) */
  function endUpdate() {
    if (!farNext) return;
    farOnly = farNext;
    farNext = undefined;
    farFailed.clear();
    farLevelsOf.clear();
    farLevelCount = undefined;
    farUndrawn.clear();
    farChanged = false;
    // made of all their copies: of those near the view again as one tells (`tellFarView`)
    clearFarBuckets();
    getFarBuckets();
    Mat4.copy(farTransform, host.getState().transform);
    for (const id of farMade) {
      const bucket = getFarBucket(id);
      if (bucket) bucket.region = 'all';
      setFarStandIn(id);
    }
    if (farHeld > 0) wantHeld();
  }
  /** an update left, ended or failed: failed, the targets before drawn on */
  function leaveUpdate() {
    farNext = undefined;
  }
  /**
   * The clip of an update of it alone on the made surfaces, what is drawn has it already. Why: merged again, an object's
   * is its first member's: one made before the clip and drawn after, or first since another was let go
   */
  function updateClip(clip: Clip.Props) {
    for (const id of farMade) {
      const values = targetVisuals.get(nearKey(id))?.renderObject?.values;
      if (values) BaseGeometry.updateClip(values as never, clip);
    }
  }

  function clearTimers() {
    farLate.clear();
    if (farLetGoSoon !== undefined) clearTimeout(farLetGoSoon);
    if (farLetGoTimer !== undefined) clearTimeout(farLetGoTimer);
  }

  return {
    enterFar,
    isFar,
    hasFar,
    farMade,
    farBuilt,
    farWanted,
    nearKey,
    setFarStandIn,
    makeNear,
    freeNearChunk: nearChunks.free,
    getFarWants,
    beginUpdate,
    endUpdate,
    leaveUpdate,
    updateClip,
    clearTimers,
  };
}
