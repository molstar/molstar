/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { OrderedSet } from '@molstar/core/data/int';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Task } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { getLevelSpreadLeast, LodView } from '@molstar/graphics/gl/renderable';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { Loci as ModelLoci } from '@molstar/model/model/loci';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import type { LevelsOnDemand } from '../../../levels-on-demand.js';
import type { MarkHistory } from '../../../mark-history.js';
import type { Representation } from '../../../representation.js';
import type { ParticleTargetProps, TargetVisual } from './common.js';
import type { TargetLayers } from './layers.js';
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
  getStateLayers,
  type LeveledTarget,
  type TargetEntry,
  type TargetUpdateQueue,
} from './representation-entries.js';

/** what the near-level slots read of the representation's state, and what they call back into */
export interface TargetNearSlotsHost {
  readonly targetVisuals: ReadonlyMap<number, TargetVisual>;
  /** the targets in levels, by id */
  readonly leveled: ReadonlyMap<number, LeveledTarget>;
  /** the finer levels' visuals by their key */
  readonly levelEntries: ReadonlyMap<number, TargetEntry>;
  readonly levelMarks: MarkHistory;
  getGraphics(): GraphicsContext | undefined;
  getTheme(): Theme;
  getState(): Representation.State;
  /** what the visuals draw */
  getDrawn(): ParticleList | undefined;
  isDestroyed(): boolean;
  /** nothing of the levels made (`setLevelsHeld`) */
  isLevelsHeld(): boolean;
  getLevelCount(): number;
  /** the levels' ranges a target's level is told by */
  getViewLevels(): LodLevelsValue | undefined;
  getOnDemand(): LevelsOnDemand;
  /** a target's levels as a view wants them (`MergedWants.memberLevels`) */
  getMemberLevels(id: number): LodLevelsValue | undefined;
  told(): void;
  serialize: TargetUpdateQueue;
  /** a level's props with the clip of now */
  withClip(props: ParticleTargetProps): ParticleTargetProps;
  /** the layers a visual of the drawn list takes of the state's */
  toVisualLayers(layers: TargetLayers): TargetLayers;
  /** what is drawn told of the levels' visuals */
  commitLevels(): void;
}

export type TargetNearSlots = ReturnType<typeof createTargetNearSlots>;

export function createTargetNearSlots(host: TargetNearSlotsHost) {
  const { targetVisuals, leveled, levelEntries, levelMarks, getMemberLevels } = host;
  const { told, serialize, withClip, toVisualLayers, commitLevels } = host;

  /**
   * A finer level's visuals are of their targets' copies near the view alone (`near-copies.ts`), by slot: a level's
   * targets whose own end (their far level's start, `getMemberLevels`) is before the level's in a slot of their end's
   * power of two, the others in the level's own (`NearOwnClass`). Why: a target's coarsest grid ends at its own start, so
   * its visual holds the copies to there, not every copy of a level drawn at every depth. A slot has the region its
   * visuals' copies are within (none: no visual made yet), the latest view's, and whether that view's volume is within
   * the region (`valid`) and well within (`fresh`: not made again); the region its visuals are being made again within
   * (`remakeNear`): until all are, some hold the copies of the one and some of the other, so a view is within both; and
   * whether those of the one before are of no use (a view outside it, the list placed otherwise): not drawn until made
   * again (`levels-of-detail.md §2`)
   */
  type NearSlot = {
    readonly level: number;
    readonly cls: number;
    region: NearRegion | undefined;
    view: NearRegion | undefined;
    valid: boolean;
    fresh: boolean;
    pending: NearRegion | undefined;
    stale: boolean;
  };
  const nearSlots = new Map<number, NearSlot>();
  /** the slot of a level's targets ending with it */
  const NearOwnClass = 63;
  /** the classes of a level's slots below its greatest (`getClassFloor`) */
  const NearClassSpan = 3;
  const slotKey = (level: number, cls: number) => level * 64 + cls;
  function getSlot(level: number, cls: number) {
    const key = slotKey(level, cls);
    let slot = nearSlots.get(key);
    if (!slot) {
      slot = {
        level,
        cls,
        region: undefined,
        view: undefined,
        valid: true,
        fresh: true,
        pending: undefined,
        stale: false,
      };
      nearSlots.set(key, slot);
      if (nearViewKnown) setSlotView(slot);
    }
    return slot;
  }
  /** a target's class at a level, by the power of two at or past its own end (in Å a pixel covers) */
  function getRawClass(level: number, id: number) {
    const own = getMemberLevels(id)?.[level]?.[1];
    const end = host.getViewLevels()?.[level]?.[1];
    if (own === undefined || end === undefined || !(own < end) || !(own > 0)) return NearOwnClass;
    return Math.min(62, Math.max(0, Math.ceil(Math.log2(own)) + 31));
  }
  /**
   * by level the least class (`NearClassSpan` below the level's targets' greatest): a small region a moving view leaves
   * at each frame (its visuals made again then) holds the copies to an end of a class that lasts
   */
  const classFloor: number[] = [];
  function getClassFloor(level: number) {
    let floor = classFloor[level];
    if (floor !== undefined) return floor;
    let max = -1;
    for (const id of leveled.keys()) {
      const c = getRawClass(level, id);
      if (c !== NearOwnClass && c > max) max = c;
    }
    floor = Math.max(0, max - NearClassSpan);
    // none known yet (no target's far level made): not kept
    if (max >= 0) classFloor[level] = floor;
    return floor;
  }
  /** the slot of a target's visual of a level: its class, no less than the level's least */
  function getNearClass(level: number, id: number) {
    const c = getRawClass(level, id);
    return c === NearOwnClass ? c : Math.max(c, getClassFloor(level));
  }
  /** the last view told (`tellNearView`): a slot made after it gets its region of it */
  let nearViewKnown = false;
  let nearViewBounded = false;
  const nearCamera = Plane3D();
  const nearFrustum = Frustum3D();
  const nearLod = LodView();
  const classLevels = Object.assign([[0, 0, 0, 1, 1, 0]], { ranges: true, fade: 0 }) as unknown as LodLevelsValue & {
    pixelSize: number;
  };
  /** the slot's region of the last view: its volume to the slot's end (the level's, or its class's) */
  function setSlotView(slot: NearSlot) {
    const viewLevels = host.getViewLevels();
    if (!viewLevels || !nearViewKnown) return false;
    let range: number[];
    if (slot.cls === NearOwnClass) range = LodView.getRange(viewLevels, slot.level, nearLod, nearRange);
    else {
      (classLevels[0] as unknown as number[])[1] = 2 ** (slot.cls - 31);
      classLevels.pixelSize = viewLevels.pixelSize ?? 0;
      range = LodView.getRange(classLevels, 0, nearLod, nearRange);
    }
    // the copies drawn at the level to its end over the least spread of their distances (`LodView.spread`)
    const end = (range[1] / getLevelSpreadLeast(nearLod.spread)) * NearEnd;
    const bounded = nearViewBounded && setNearCorners(nearCamera, nearFrustum, end, nearCorners);
    slot.view = bounded ? getNearRegion(nearCorners) : 'all';
    return bounded;
  }
  /** the representation's transform the regions' copies were placed by */
  const nearTransform = Mat4.identity();
  const nearCorners = new Float32Array(24);
  const nearRange = [0, 0];
  let nearRunning = false;
  let nearTimer: ReturnType<typeof setTimeout> | undefined;
  /** the pending timer is of no delay; when the levels were last made again */
  let nearUrgent = false;
  let nearMadeAt = -Infinity;
  /** a level was set not drawn as a frame was culled: what draws them told after it */
  let nearTold = false;
  function clearNear() {
    nearSlots.clear();
    classFloor.length = 0;
    nearViewKnown = false;
  }
  /** a copy's extent about its position: twice its target's radius (the coarsest level's bounds) */
  const nearPad = (id: number) => {
    const sphere = targetVisuals.get(id)?.renderObject?.values.invariantBoundingSphere?.ref.value;
    return sphere ? 2 * (Vec3.magnitude(sphere.center) + sphere.radius) : 0;
  };
  /** the copies of `indices` (a target's) a visual of `level` is made of, its slot's region the view's where none */
  function getLevelIndices(list: ParticleList, id: number, level: number, indices: OrderedSet<number>) {
    const slot = getSlot(level, getNearClass(level, id));
    slot.region ??= slot.view ?? 'all';
    const region = slot.pending ?? slot.region;
    return getNearIndices(list, indices, region, nearPad(id), host.getState().transform, id);
  }
  /**
   * A view the coarsest level is culled for: by slot whether its volume to the slot's end is within the slot's region.
   * Past it the slot's level is not drawn (the coarser in its place: copies the view draws are not its visuals'), and
   * near its edge already its visuals are made again of the copies about the view (`remakeNear`)
   */
  function tellNearView(cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView) {
    if (!host.getViewLevels() || host.getLevelCount() < 2) return;
    const placed = Mat4.areEqual(nearTransform, host.getState().transform, 0);
    const moving = !!host.getState().previewTransform && !Mat4.isIdentity(host.getState().previewTransform);
    Plane3D.copy(nearCamera, cameraPlane);
    Frustum3D.copy(nearFrustum, frustum);
    Object.assign(nearLod, lod);
    nearViewKnown = true;
    nearViewBounded = !moving;
    let stale = false;
    for (const slot of nearSlots.values()) {
      const bounded = setSlotView(slot);
      const region = slot.region;
      if (region === undefined) continue;
      const pending = slot.pending;
      // a region of all the copies whatever the view or the placement
      const within = (r: NearRegion, factor: number) =>
        r === 'all' || (placed && bounded && isNearWithin(nearCorners, r, factor));
      slot.valid = !slot.stale && within(region, 1) && (pending === undefined || within(pending, 1));
      // all the copies for a view with an end: those near it alone instead
      slot.fresh = pending === undefined && !slot.stale && (region === 'all' ? !bounded : within(region, NearFresh));
      if (!slot.valid && host.getOnDemand().setOff(slot.level, true)) nearTold = true;
      if (!slot.fresh) stale = true;
    }
    // a level off whose visuals hold the copies of this view again (a view back before they were made again, as while
    // held): drawn again, nothing to make
    for (const slot of nearSlots.values()) {
      if (slot.valid && isLevelValid(slot.level) && host.getOnDemand().setOff(slot.level, false)) nearTold = true;
    }
    if (nearTold || stale) scheduleNear(nearTold || hasInvalidSlot());
  }
  function hasInvalidSlot() {
    for (const slot of nearSlots.values()) if (!slot.valid) return true;
    return false;
  }
  function hasStaleSlot() {
    for (const slot of nearSlots.values()) if (!slot.fresh) return true;
    return false;
  }
  /** a level is drawn again once each of its slots is valid */
  function isLevelValid(level: number) {
    for (const slot of nearSlots.values()) if (slot.level === level && !slot.valid) return false;
    return true;
  }
  /** nothing of the levels made (`setLevelsHeld`) */
  /**
   * The levels made again (`remakeNear`) not as the view's frame is drawn; `urgent`: at once (a level is off: a view
   * outside its region), else no sooner than `NearRemakeMs` after the last time (a view near a region's edge is still
   * drawn whole: a view moving on steadily makes them again so often, not each time it nears one)
   */
  function scheduleNear(urgent: boolean) {
    if (host.isDestroyed()) return;
    if (host.isLevelsHeld()) {
      // a level turned off is told (the coarser one draws in its place), nothing made again
      if (nearTold) told();
      nearTold = false;
      return;
    }
    if (nearTimer !== undefined) {
      if (!urgent || nearUrgent) return;
      clearTimeout(nearTimer);
    }
    nearUrgent = urgent;
    const delay = urgent ? 0 : Math.max(0, NearRemakeMs - (now() - nearMadeAt));
    nearTimer = setTimeout(() => {
      nearTimer = undefined;
      if (host.isDestroyed()) return checkNearMade();
      if (nearTold) told();
      nearTold = false;
      remakeNear();
      checkNearMade();
    }, delay);
  }
  /** the slots whose region the view left or nears the edge of: their visuals of the copies about the view now */
  function remakeNear() {
    if (nearRunning || host.isLevelsHeld() || host.isDestroyed() || host.getLevelCount() < 2) return;
    nearRunning = true;
    const task = Task.create('ParticleTargetRepresentation near copies', async (runtime) => {
      const list = host.getDrawn();
      if (!list || host.isDestroyed() || host.getLevelCount() < 2) return;
      const layers = getStateLayers(host.getState());
      const slots: NearSlot[] = [];
      for (const slot of nearSlots.values()) {
        if (slot.region === undefined || slot.view === undefined || slot.fresh) continue;
        slots.push(slot);
        // what its visuals hold is of no use where the view left it or the list is placed otherwise
        if (!slot.valid) slot.stale = true;
        slot.pending = slot.view;
      }
      if (slots.length === 0) return;
      Mat4.copy(nearTransform, host.getState().transform);
      let changed = false;
      for (const slot of slots) {
        const region = slot.pending!;
        for (const e of levelEntries.values()) {
          if (e.level !== slot.level || getNearClass(e.level, e.id) !== slot.cls) continue;
          const info = leveled.get(e.id);
          if (!info) continue;
          const indices = getNearIndices(list, info.indices, region, nearPad(e.id), host.getState().transform, e.id);
          const current = e.visual.particleIndices;
          if (current !== undefined && (indices === current || OrderedSet.areEqual(indices, current))) continue;
          await e.visual.createOrUpdate(
            { graphics: host.getGraphics(), runtime },
            host.getTheme(),
            withClip(info.props[slot.level]),
            list,
            indices,
            info.target,
          );
          if (host.isDestroyed() || host.getDrawn() !== list) return;
          // its markers and layers are by instance: other instances'
          levelMarks.replay((l, a) => e.visual.mark(l as ModelLoci, a));
          if (layers) e.visual.setLayers(toVisualLayers(layers));
          changed = true;
        }
      }
      if (changed) commitLevels();
      // every visual of the slots of its new region's copies, and what draws them told: drawn by it from here on
      for (const slot of slots) {
        slot.region = slot.pending;
        slot.pending = undefined;
        slot.stale = false;
        slot.valid = true;
        slot.fresh = true;
      }
      for (const level of new Set(slots.map((s) => s.level)))
        if (isLevelValid(level)) host.getOnDemand().setOff(level, false);
      told();
    });
    serialize(task)
      .run()
      .catch(() => {})
      .finally(() => {
        nearRunning = false;
        // left unfinished (the list drawn changed, an error): its levels not drawn, made again by a later view
        let left = false;
        for (const slot of nearSlots.values()) {
          if (slot.pending === undefined) continue;
          slot.pending = undefined;
          slot.stale = true;
          slot.fresh = false;
          if (!host.isDestroyed()) host.getOnDemand().setOff(slot.level, true);
          left = true;
        }
        // a view that moved on meanwhile
        nearMadeAt = now();
        if (!host.isDestroyed() && !left && hasStaleSlot()) scheduleNear(hasInvalidSlot());
        checkNearMade();
      });
  }

  /** `whenNearMade`'s waiters: resolved once no level's copies are being made again, nor at once to be */
  let nearWaiters: (() => void)[] = [];
  const isNearMade = () =>
    host.isDestroyed() || host.isLevelsHeld() || (!nearRunning && !(nearTimer !== undefined && nearUrgent));
  function checkNearMade() {
    if (nearWaiters.length === 0 || !isNearMade()) return;
    const w = nearWaiters;
    nearWaiters = [];
    for (const resolve of w) resolve();
  }
  /**
   * What the views told so far want made (`MergedWants.whenMade`): the levels' copies about the view (a level off till
   * then, `remakeNear`), then the targets' levels as wanted (`LevelsOnDemand.whenSettled`); a remake not urgent (the
   * view near a region's edge, the level drawing whole) not waited for
   */
  function whenLevelsMade(): Promise<void> | undefined {
    if (!isNearMade()) {
      return new Promise<void>((resolve) => nearWaiters.push(resolve)).then(() => host.getOnDemand().whenSettled());
    }
    return host.getOnDemand().whenSettled();
  }
  function clearTimer() {
    if (nearTimer !== undefined) clearTimeout(nearTimer);
  }

  return {
    classFloor,
    nearTransform,
    clearNear,
    nearPad,
    getLevelIndices,
    tellNearView,
    checkNearMade,
    whenLevelsMade,
    clearTimer,
  };
}
