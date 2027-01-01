/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { RuntimeContext } from '@molstar/core/task';
import type { ValueCell } from '@molstar/core/util';
import { now } from '@molstar/core/util/now';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { MeshLodFade } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import type { LodFadeBy } from '@molstar/graphics/gl/lod-pixels';
import type { ComputeBatchScope } from '@molstar/graphics/gl/compute/batch';
import { getArenaKey } from '@molstar/graphics/gl/renderable/merge-key';
import type { MergedInstanceSource } from '@molstar/graphics/gl/renderable/merged';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { createLevelsOnDemand, LevelsOnDemandTurnCost, type LevelValues } from '../../../levels-on-demand.js';
import {
  getSurfaceBytes,
  getSurfaceLevelCost,
  isSurfaceWhole,
  whenSurfaceExtracted,
} from '../../../structure/visual/util/surface-levels.js';
import { type ParticleTargetProps } from './common.js';
import {
  destroyTargetGeometry,
  getTargetSurfacePoints,
  shareTargetGeometry,
  TargetArenaOctahedron,
} from './geometry.js';
import { type TargetMember } from './member.js';
import {
  getSurfaceTargetGpuFinest,
  getSurfaceTargetGpuLevelGrids,
  getSurfaceTargetGpuLevels,
  type SurfaceTargetGpuLevelProps,
} from './surface-gpu-levels.js';
import { fitSurfaceLevels, getSurfaceLevelsReach, getTargetSurfaceFit, getTargetFarStart } from './surface-levels.js';
import type { SurfacePoints } from './surface-points.js';
import { getVolumeTargetFarStart, getVolumeTargetGpuLevels, type VolumeTargetProps } from './volume.js';
import { getSurfaceLevelPropsOffset, type SurfaceLevelKind } from '../../../structure/visual/util/surface-levels.js';

// The levels of detail of a page store's surfaces made on the GPU (`paged.ts`, a store's object of surfaces in the
// vertex arena): a target's member the surface of its coarsest level, its finer ones surfaces of their own made as a
// view draws its copies near (the cull's counts by level, read back: no copy on the CPU), each all of the target's
// copies' (a member a record over the store's pages). A level's row of a member's record draws the finest surface made
// at it or coarser: nothing dropped where a level is not made (`levels-of-detail.md §1`).

type LevelProps = ParticleTargetProps & {
  resolution: number;
  lodTolerance: number;
  /** the share of a level's start over which a copy is drawn at both stages, dithered (`LodLevelsValue.fade`) */
  lodFade?: number;
  /** where a band's share is taken (`LodLevelsValue.fadeBy`) */
  lodFadeBy?: LodFadeBy;
  /** the largest surfaces drawn together by size (`LodLevelsValue.classTriangles`), as off the store */
  lodClassTriangles?: number | 'auto';
  lodRange?: readonly [min: number, max: number, level?: number];
};

type ArenaValues = LevelValues & {
  readonly drawCount: ValueCell<number>;
  readonly drawIndirect?: ValueCell<{ readonly count?: number; readonly firstIndex?: number } | undefined>;
  readonly uIsoTableBase?: ValueCell<number>;
  readonly meta: ValueCell<unknown>;
};

/** a target's levels: their props (its own: `fitSurfaceLevels`), the surfaces made and whether each draws */
interface TargetLevels {
  readonly props: readonly LevelProps[];
  /** the levels from it on the coarsest's surface (a grid too coarse for the target) */
  readonly cap: number;
  /** the finest level made of it (its quality's) */
  readonly finest: number;
  /** what each level's surface costs, of a turn's `LevelsOnDemandTurnCost` */
  readonly costs: readonly number[];
  readonly made: (TargetMember | undefined)[];
  readonly drawn: boolean[];
  /** in place of the values of a level that is the coarsest's surface, or whose own got no room (`NoRoom`) */
  readonly stubs: (LevelValues | undefined)[];
  /**
   * the surfaces that drew the target by its props before (`add`'s `keep`, `setBefore`), by level: they draw the levels
   * whose own does not yet, till none of it is being made. Why not till its first is: its coarser ones draw first (made
   * in turns before the finer ones', or read back sooner), and would draw near copies meanwhile
   */
  before?: (TargetMember | undefined)[];
}

/** the room a surface was made with: its vertices and its triangles' range */
export interface SurfaceRoom {
  readonly vertices: number;
  readonly triangles: number;
}

/** a level whose surface got no room where its target's are drawn from: let go, made again once there is */
interface NoRoom {
  readonly id: number;
  readonly of: TargetLevels;
  readonly level: number;
  /** what it took */
  room: SurfaceRoom;
  /** how often it was made again for nothing, and from when on it may be the next time */
  tries: number;
  after: number;
}

/** the time from a surface made again without room to the next try (ms), twice as long after each */
const NoRoomRetryMs = 1000;

export interface StoreSurfaceLevelsHost {
  /** a member of `target` with `props` (a level's surface); none: not made (its target gone) */
  make(target: number, props: ParticleTargetProps, runtime: RuntimeContext): Promise<TargetMember | undefined>;
  /**
   * the surfaces `make` starts till it is closed made together (`openComputeBatch`), each joining it at once; none:
   * made one after another
   */
  openBatch?(): ComputeBatchScope | undefined;
  /**
   * the surfaces a level's row draws are others: the records of the members of `targets` written again
   * (`StoreSurfaceLevels.getLevels`). Why theirs alone: a surface made is told as it draws, one target's, and every
   * member's records written each time was the store's first view of many targets (thousands of surfaces) in minutes
   */
  written(targets: ReadonlySet<number>): void;
  /**
   * every target's finer surfaces are let go next, its levels others (`add`): what draws them is to draw the coarsest
   * till its target is added again; none: `release` keeps them till then
   */
  dropAll?(ids: Iterable<number>): void;
  /** a finer level's surface nothing draws any more (let go, its target gone or made again): returned to its arena */
  release(member: TargetMember): void;
  /** what is drawn changed */
  told(): void;
  /** `turn` run once the owner's updates before it are done, one at a time */
  run(turn: (runtime: RuntimeContext) => Promise<void>): Promise<void>;
  /** the MiB of the finer levels kept (0: all) */
  getMemory(): number;
  isLive(): boolean;
  /**
   * of a host whose targets' surfaces are drawn from one arena each (none: from any). `getMissed`: the room `member`
   * was made with where that is not its target's arena (full), so nothing draws it; `has`: whether the arena of
   * `target` has that room
   */
  readonly room?: {
    getMissed(target: number, member: TargetMember): SurfaceRoom | undefined;
    has(target: number, room: SurfaceRoom): boolean;
  };
}

export interface StoreSurfaceLevels {
  /** bumped where a view is to be told again (`MergedInstanceSource.paged.wants`) */
  readonly version: number;
  /**
   * `target`'s levels by its props, none without (no tolerance): the props of its member, the coarsest level's
   * surface (`setMember` once made). `keep`: of the same target by other props, the surfaces made of it before drawn on
   * till the new ones are, at the levels theirs are not yet
   */
  add(
    id: number,
    target: ParticleTarget,
    targetProps: ParticleTargetProps,
    theme: Pick<Theme, 'size'>,
    keep?: boolean,
  ): ParticleTargetProps | undefined;
  setMember(id: number, member: TargetMember): void;
  /** the surfaces that draw `id`'s levels finer than the coarsest now, by level; none: its coarsest alone */
  getDrawn(id: number): readonly (TargetMember | undefined)[] | undefined;
  /** the props of the surfaces of `id`'s levels finer than the coarsest, by level */
  getLevelProps(id: number): readonly ParticleTargetProps[] | undefined;
  /**
   * `before`, by level, drawn till the surfaces of `id` by its props are, as by `add`'s `keep`: surfaces of another
   * store's (`TargetSlotsObject.update`), this one's from then on; `id`'s just added
   */
  setBefore(id: number, before: (TargetMember | undefined)[]): void;
  has(id: number): boolean;
  /** `id`'s finer surfaces that draw (made, their counts read back, not empty), the finest first, and the arena of each */
  getSurfaces(id: number): { readonly member: TargetMember; readonly arena: number }[];
  /**
   * the levels of a record of `id` in an object of `arena`'s surfaces, the record filled by the surface of `own` (of
   * that arena): per level its range and, of the finest surface made at it or coarser in an arena an object draws
   * (`drawn`), the triangles (their count, their first index from `own`'s) and the table (`isoBases`); nothing (a
   * count of 0) where that surface is another arena's: its object's record draws the level
   */
  getLevels(
    id: number,
    arena: number,
    own: { readonly [k: string]: unknown },
    drawn: (arena: number) => boolean,
  ): LodLevelsValue | undefined;
  /** the targets a view drew, the finest level of each and where known its distance (by the cull's counts: not) */
  tell(ids: readonly number[], levels: readonly number[], distances?: readonly number[]): void;
  /** a target's levels forgotten (its member made again) */
  delete(id: number): void;
  clear(): void;
  /** room was made where surfaces are drawn from: those that got none made again (`StoreSurfaceLevelsHost.room`) */
  roomMade(): void;
  /** nothing made or let go while held (a host's own pace: `levels-of-detail.md §3`); released: a view told again */
  setHeld(held: boolean): void;
  /** settles once what the views told want is made and draws, or given up (`LevelsOnDemand.whenSettled`) */
  whenMade(): Promise<void> | undefined;
  /** the finer surfaces let go, made anew as the views told from then on want (`LevelsOnDemand.letGoAll`) */
  letGoAll(): void;
  dispose(): void;
}

/** The kind of a target's surface levels (`getSurfaceLevelPropsOffset`'s) */
function getSurfaceLevelKind(props: LevelProps): SurfaceLevelKind {
  const { type } = props as { type?: string };
  return type === 'molecular-surface' ? 'molecular' : type === 'blob-surface' ? 'blob' : 'gaussian';
}

/**
 * Whether a surface's count is read back and it has any triangles: a thin or sparse target's may have none at a coarse
 * grid within its extent (`capSurfaceLevels`), a coarser level drawn in its place (the far octahedron at the latest)
 */
const hasTriangles = (values: ArenaValues) => (values.drawIndirect?.ref.value?.count ?? 0) > 0;

const levelMemberProps = (props: LevelProps) =>
  ({ ...props, tryUseGpu: true, lodTolerance: 0, lodRange: undefined }) as unknown as ParticleTargetProps;

/**
 * The most surfaces of a turn, and the most elements (a target's gathered, laid out and uploaded for each of its
 * surfaces): a turn's are one batch, and its CPU work holds up a frame
 */
const TurnSurfaces = 256;
const TurnElements = 1 << 19;

/** What a surface of a target of `elements` costs besides its grid's cells, of a turn's `LevelsOnDemandTurnCost` */
export function getTargetSurfaceCost(elements: number) {
  return LevelsOnDemandTurnCost * (1 / TurnSurfaces + elements / TurnElements);
}

function getElementCount(target: ParticleTarget) {
  if (target.kind === 'structure') return target.structure.elementCount;
  return target.kind === 'sites' ? target.sites.count : 0;
}

/** A target's grids as its levels, before its far octahedron */
interface TargetGrids {
  /** each with its grid and its range, the same for every target of a kind */
  readonly grids: readonly LevelProps[];
  /** those of them drawn; the ones after of the last's surface */
  readonly cap: number;
  /** the finest made */
  readonly finest: number;
  readonly costs: readonly number[];
  /** what its far octahedron is of; none: without */
  readonly points: SurfacePoints | undefined;
  readonly farStart: number;
  /** how far its surfaces reach past its points */
  readonly reach: number;
}

/** The levels of a structure's or sites' surface */
function getAtomGrids(
  target: ParticleTarget,
  targetProps: ParticleTargetProps,
  theme: Pick<Theme, 'size'>,
): TargetGrids | undefined {
  const shared = getSurfaceTargetGpuLevels(targetProps as unknown as LevelProps);
  if (!shared || shared.length < 2) return undefined;
  const fit = getTargetSurfaceFit(target, targetProps as { type?: string; radiusOffset?: number }, theme);
  const { maxGrid } = fit;
  const all = getSurfaceTargetGpuLevelGrids(targetProps as Partial<SurfaceTargetGpuLevelProps>);
  const grids = fitSurfaceLevels(shared, fit, all);
  // the grids drawn: to the coarsest the target keeps (those after it the same grid, capped: drawn by none)
  let cap = grids.length;
  while (cap > 1 && grids[cap - 1].resolution === grids[cap - 2].resolution) cap -= 1;
  const points = getTargetSurfacePoints(target, targetProps);
  let finest = getSurfaceTargetGpuFinest(targetProps as unknown as LevelProps);
  // one it keeps: of a target thinner than its quality's grid (flat) the finer one it is capped at, the others drawn
  // by none. Not where no grid holds it, nor of blobs (their grids are by their size: at the one before the quality's
  // a blob is half its size): none made, its octahedron near too
  const isBlob = (targetProps as { type?: string }).type === 'blob-surface';
  if (!isBlob && grids[cap - 1].resolution <= maxGrid) finest = Math.min(finest, cap - 1);
  const cost = getTargetSurfaceCost(getElementCount(target));
  return {
    grids,
    cap,
    finest,
    costs: shared.map((level) => getSurfaceLevelCost(level) + cost),
    points,
    farStart: points ? getTargetFarStart(points, (targetProps as { lodFarPixels?: number }).lodFarPixels) : Infinity,
    reach: points ? getSurfaceLevelsReach(points, grids, getSurfaceLevelKind(targetProps as LevelProps), theme) : 0,
  };
}

/** The levels of a volume's isosurface: its own grid the finest, whatever the quality */
function getVolumeGrids(
  target: Extract<ParticleTarget, { kind: 'volume' }>,
  targetProps: ParticleTargetProps,
): TargetGrids | undefined {
  const of = getVolumeTargetGpuLevels(target.volume, targetProps as unknown as LevelProps);
  if (!of) return undefined;
  const { levels, count, costs, points, reach } = of;
  const farStart = getVolumeTargetFarStart(target.volume, targetProps as VolumeTargetProps);
  return { grids: levels, cap: count, finest: 0, costs, points, farStart, reach };
}

export function createStoreSurfaceLevels(host: StoreSurfaceLevelsHost): StoreSurfaceLevels {
  const targets = new Map<number, TargetLevels>();
  const byValues = new WeakMap<
    LevelValues,
    { readonly of: TargetLevels; readonly level: number; readonly id: number }
  >();
  /** the targets whose levels draw other surfaces since the host was told (`flush`) */
  const dirty = new Set<number>();
  function flush() {
    if (dirty.size === 0) return;
    const ids = new Set(dirty);
    dirty.clear();
    host.written(ids);
  }
  let count = 1;
  let version = 0;

  // ---- Surfaces without room (`StoreSurfaceLevelsHost.room`): not drawn, so not kept. Their level stays held (its
  // geometry a stub that draws nothing), the finer ones drawn; made again, and put in its place, once there is room

  const noRoom = new Map<string, NoRoom>();
  const noRoomKey = (id: number, level: number) => `${id}:${level}`;
  /** the values put in place of a stub once extracted: nothing to wait for */
  const extracted = new WeakSet<LevelValues>();
  let retryTimer: ReturnType<typeof setTimeout> | undefined;
  let retrying: Promise<void> | undefined;
  let held = false;

  /** `member` (of `id` at `level`) let go where it got no room; whether it was */
  function dropWithoutRoom(id: number, of: TargetLevels, level: number, member: TargetMember, room?: SurfaceRoom) {
    const missed = host.room?.getMissed(id, member);
    if (!missed) return false;
    // what it was drawn by before gives its room
    if (dropBefore(of)) dirty.add(id);
    const key = noRoomKey(id, level);
    const tries = (noRoom.get(key)?.tries ?? -1) + 1;
    const after = tries === 0 ? 0 : now() + NoRoomRetryMs * 2 ** (tries - 1);
    noRoom.set(key, { id, of, level, room: room ?? missed, tries, after });
    host.release(member);
    return true;
  }
  const isWithoutRoom = (e: NoRoom) =>
    noRoom.get(noRoomKey(e.id, e.level)) === e && targets.get(e.id) === e.of && host.isLive();
  function retryLater() {
    if (noRoom.size === 0 || held || retrying) return;
    retryTimer ??= setTimeout(() => {
      retryTimer = undefined;
      retryNext();
    }, 0);
  }
  /** one whose room there is now made again, then the next */
  function retryNext() {
    if (held || retrying || !host.isLive()) return;
    let next: NoRoom | undefined;
    for (const [key, e] of noRoom) {
      if (targets.get(e.id) !== e.of) noRoom.delete(key);
      else if (!next && now() >= e.after && host.room!.has(e.id, e.room)) next = e;
    }
    if (!next) return;
    const e = next;
    retrying = remake(e)
      .catch(() => {
        // not tried at once again
        e.tries += 1;
        e.after = now() + NoRoomRetryMs * 2 ** e.tries;
      })
      .then(() => {
        retrying = undefined;
        retryLater();
      });
  }
  async function remake(e: NoRoom) {
    const { id, of, level } = e;
    let member: TargetMember | undefined;
    await host.run(async (runtime) => {
      if (isWithoutRoom(e)) member = await host.make(id, levelMemberProps(of.props[level]), runtime);
    });
    if (!member) return;
    // in its place once it draws: the finer levels are drawn down from the coarsest without a gap
    const room = host.room!.getMissed(id, member);
    const values = member.renderObject.values as LevelValues;
    if (!room) await whenSurfaceExtracted(values);
    if (!isWithoutRoom(e)) {
      host.release(member);
      return;
    }
    if (dropWithoutRoom(id, of, level, member, room)) return;
    noRoom.delete(noRoomKey(id, level));
    of.made[level] = member;
    of.stubs[level] = undefined;
    extracted.add(values);
    byValues.set(values, { of, level, id });
    dirty.add(id);
    onDemand.refreshAll();
    flush();
    host.told();
  }

  /** the surfaces of `added` made, together where the host batches them, and kept by their targets */
  async function makeSurfaces(
    added: readonly { readonly level: number; readonly item: number }[],
    runtime: RuntimeContext,
  ) {
    const making: { of: TargetLevels; level: number; id: number; member: Promise<TargetMember | undefined> }[] = [];
    const batch = host.openBatch?.();
    try {
      for (const { level, item: id } of added) {
        const of = targets.get(id);
        if (!of || level >= of.cap || of.made[level]) continue;
        const member = host.make(id, levelMemberProps(of.props[level]), runtime);
        making.push({ of, level, id, member });
        if (batch) continue;
        // its failure the loop's below
        await member.catch(() => {});
        if (!host.isLive()) break;
      }
    } finally {
      batch?.close();
    }
    // all of them waited for, one failed or not: none made is left without an owner
    let failed: { readonly reason: unknown } | undefined;
    const made = await Promise.allSettled(making.map((m) => m.member));
    for (let i = 0; i < making.length; ++i) {
      const { of, level, id } = making[i];
      const result = made[i];
      if (result.status === 'rejected') {
        failed ??= result;
        continue;
      }
      const member = result.value;
      if (!member) continue;
      if (!host.isLive() || targets.get(id) !== of) {
        // made for nothing: its target gone or made again meanwhile
        host.release(member);
        continue;
      }
      if (dropWithoutRoom(id, of, level, member)) continue;
      of.made[level] = member;
      byValues.set(member.renderObject.values as LevelValues, { of, level, id });
      dirty.add(id);
    }
    if (failed) throw failed.reason;
  }

  const onDemand = createLevelsOnDemand(
    {
      setDrawn(values, range) {
        const e = byValues.get(values);
        if (!e) return false;
        // no surface of its own to come: what it was drawn by before in place of none
        let changed = !!e.of.before && !onDemand.isMaking(e.id) && dropBefore(e.of);
        if (e.of.drawn[e.level] !== range) {
          e.of.drawn[e.level] = range;
          changed = true;
        }
        if (changed) dirty.add(e.id);
        return changed;
      },
      getToken: (values) => values,
      whenReady(values) {
        const e = byValues.get(values);
        if (!e || extracted.has(values)) return undefined;
        if (!host.room || e.level >= count - 1) return whenSurfaceExtracted(values);
        return whenSurfaceExtracted(values)?.then(() => {
          // moved as it was extracted again (more than its estimate)
          const member = e.of.made[e.level];
          if (member?.renderObject.values === values && targets.get(e.id) === e.of) {
            if (dropWithoutRoom(e.id, e.of, e.level, member)) e.of.made[e.level] = undefined;
          }
          // the room of its estimate past its count returned
          retryLater();
        });
      },
      // a level without a surface of its own (`stubs`) has none to miss parts of
      isWhole: (values) => !byValues.has(values) || isSurfaceWhole(values),
      getBytes: (values) => (byValues.has(values) ? getSurfaceBytes(values) : 0),
    },
    {
      coarsest: () => count - 1,
      getValues(level, id) {
        const t = targets.get(id);
        if (!t) return undefined;
        if (level >= t.cap && level < count - 1) return (t.stubs[level] ??= {});
        if (!t.made[level] && noRoom.has(noRoomKey(id, level))) return (t.stubs[level] ??= {});
        return t.made[level]?.renderObject.values as LevelValues | undefined;
      },
      getCost: (level, id) => targets.get(id)?.costs[level] ?? 0,
      getMemory: () => host.getMemory(),
      getFinest: (id) => targets.get(id)?.finest ?? count - 1,
      async update(changed, added, runtime) {
        await makeSurfaces(added, runtime);
        if (!host.isLive()) return false;
        const letGo: TargetMember[] = [];
        for (const j of changed) {
          if (j >= count - 1) continue;
          const held = new Set(onDemand.getHeld(j));
          for (const [key, e] of noRoom) if (e.level === j && !held.has(e.id)) noRoom.delete(key);
          for (const [id, t] of targets) {
            const member = t.made[j];
            if (held.has(id) || !member) continue;
            letGo.push(member);
            t.made[j] = undefined;
            t.drawn[j] = false;
            dirty.add(id);
          }
        }
        flush();
        // after the records draw a coarser one in their place
        for (const member of letGo) host.release(member);
        return true;
      },
      written: () => flush(),
      told: () => host.told(),
      retell() {
        version += 1;
        host.told();
      },
      run: (turn) => host.run(turn),
      isLive: () => host.isLive() && count > 1,
    },
  );

  /** the surfaces a target was drawn by before its props now (`TargetLevels.before`) returned; whether there were any */
  function dropBefore(t: TargetLevels) {
    if (!t.before) return false;
    for (const member of t.before) if (member) host.release(member);
    t.before = undefined;
    return true;
  }
  /**
   * the surface that draws `t`'s level `j` (read back, some triangles, of an arena `isDrawn`) and the level it is made
   * for; none: the coarsest's. Its own, else the finest by its props before, else its own of the next coarser level
   */
  function getDrawnAt(t: TargetLevels, j: number, isDrawn?: (arena: number) => boolean) {
    const end = Math.min(t.cap, count - 1);
    for (const before of t.before && !t.drawn[j] ? [true, false] : [false]) {
      for (let k = j; k < end; ++k) {
        const member = before ? t.before![k] : t.drawn[k] ? t.made[k] : undefined;
        const values = member?.renderObject.values as unknown as ArenaValues | undefined;
        if (!values || !hasTriangles(values) || (isDrawn && !isDrawn(getArenaKey(values as never)))) continue;
        return { member: member!, level: k };
      }
    }
    return undefined;
  }
  /**
   * the levels whose own surfaces draw `t`; none: it is drawn by those of its props before. Handed on are the former
   * alone where there are any. Why: of props changed step by step, faster than the finer ones are made, the near copies
   * would stay as they were at the first step
   */
  function getOwnDrawn(t: TargetLevels) {
    const own: number[] = [];
    for (let j = 0; j < count - 1; ++j) if (t.made[j] && t.drawn[j]) own.push(j);
    return own;
  }
  /** the surfaces that draw `t`, no longer its own; none: its coarsest alone */
  function takeDrawn(t: TargetLevels) {
    const own = getOwnDrawn(t);
    if (own.length === 0) {
      const { before } = t;
      t.before = undefined;
      return before;
    }
    const drawn: (TargetMember | undefined)[] = [];
    for (const j of own) {
      drawn[j] = t.made[j];
      t.made[j] = undefined;
    }
    return drawn;
  }

  /** a target's finer surfaces returned (its coarsest the member's: its owner's) */
  function releaseFiner(t: TargetLevels) {
    dropBefore(t);
    for (const [key, e] of noRoom) if (e.of === t) noRoom.delete(key);
    for (let j = 0; j < count - 1; ++j) {
      const member = t.made[j];
      if (member) host.release(member);
      t.made[j] = undefined;
      t.drawn[j] = false;
    }
  }
  function releaseAll() {
    for (const t of targets.values()) releaseFiner(t);
  }

  return {
    get version() {
      return version;
    },
    add(id, target, targetProps, theme, keep = false) {
      const own =
        target.kind === 'volume' ? getVolumeGrids(target, targetProps) : getAtomGrids(target, targetProps, theme);
      if (!own) return undefined;
      const { grids, cap, finest, costs, farStart, reach } = own;
      // its far octahedron the coarsest level (made with the member, a surface of the arena as the grids', no grid
      // made till a copy nears), from where its bounds cover `lodFarPixels` on (`getTargetFarStart`): a grid's range
      // ended there, as off the store (`setTargetFarLevels`), the coarsest kept one's to it
      const props: LevelProps[] = grids.map((level, j) => {
        const [min, max, index] = level.lodRange!;
        const end = j >= cap - 1 ? farStart : Math.min(max, farStart);
        return { ...level, lodRange: [j >= cap ? farStart : Math.min(min, farStart), end, index] as const };
      });
      props.push({
        ...grids[cap - 1],
        lodRange: [farStart, Infinity, grids.length] as const,
        [TargetArenaOctahedron]: true,
        lodReach: reach,
      } as LevelProps);
      const last = props.length - 1;
      if (props.length !== count) {
        // other levels: none holds what it did
        host.dropAll?.(targets.keys());
        onDemand.reset();
        releaseAll();
        targets.clear();
        count = props.length;
        onDemand.setCount(count - 1);
      }
      const old = targets.get(id);
      const drawn = keep && old ? takeDrawn(old) : undefined;
      if (old) {
        releaseFiner(old);
        onDemand.forget(id);
      }
      targets.set(id, {
        props,
        cap,
        finest,
        costs,
        made: new Array(count).fill(undefined),
        drawn: new Array(count).fill(false),
        stubs: [],
        before: drawn,
      });
      return levelMemberProps(props[last]);
    },
    setMember(id, member) {
      const t = targets.get(id);
      if (!t) return;
      t.made[count - 1] = member;
      t.drawn[count - 1] = true;
      byValues.set(member.renderObject.values as LevelValues, { of: t, level: count - 1, id });
    },
    has: (id) => targets.has(id),
    getSurfaces(id) {
      const t = targets.get(id);
      const surfaces: { member: TargetMember; arena: number }[] = [];
      if (!t) return surfaces;
      for (let j = 0; j < t.cap && j < count - 1; ++j) {
        const member = getDrawnAt(t, j)?.member;
        if (!member || surfaces.some((s) => s.member === member)) continue;
        surfaces.push({ member, arena: getArenaKey(member.renderObject.values as never) });
      }
      return surfaces;
    },
    getDrawn(id) {
      const t = targets.get(id);
      if (!t) return undefined;
      const own = getOwnDrawn(t);
      const drawn = Array.from({ length: count - 1 }, (_, k) => {
        const member = own.length === 0 ? t.before?.[k] : own.includes(k) ? t.made[k] : undefined;
        return member && hasTriangles(member.renderObject.values as unknown as ArenaValues) ? member : undefined;
      });
      return drawn.some((member) => member) ? drawn : undefined;
    },
    getLevelProps: (id) => targets.get(id)?.props.slice(0, -1).map(levelMemberProps),
    setBefore(id, before) {
      const t = targets.get(id)!;
      dropBefore(t);
      t.before = before;
    },
    getLevels(id, arena, ownValues, isDrawn) {
      const t = targets.get(id);
      const coarsest = t?.made[count - 1]?.renderObject.values as ArenaValues | undefined;
      if (!t || !coarsest) return undefined;
      const own = ownValues as ArenaValues;
      const ownFirst = own.drawIndirect?.ref.value?.firstIndex ?? 0;
      const value: LodLevelsValue[0][] = [];
      const isoBases: number[] = [];
      for (let j = 0; j < count; ++j) {
        const by = getDrawnAt(t, j, isDrawn);
        const values = (by?.member.renderObject.values as ArenaValues | undefined) ?? coarsest;
        // the level whose surface draws level `j` (the debug tint's, `LodLevelsValue` `level`): the coarsest's where
        // no finer one is made
        const drawnLevel = by?.level ?? count - 1;
        const args = values.drawIndirect?.ref.value;
        const [min, max] = t.props[j].lodRange!;
        const ofArena = getArenaKey(values as never) === arena;
        const drawn = ofArena ? (args?.count ?? (values.drawCount.ref.value as number)) : 0;
        // its surface's offset along its normals, by the level it is made at (a store's surfaces made without their
        // ranges: none of their own, `levelMemberProps`), as one off the store (`applySurfaceLevel`)
        // (none of the far octahedron's: of its points' volume as made)
        const offset =
          drawnLevel === count - 1
            ? 0
            : getSurfaceLevelPropsOffset(getSurfaceLevelKind(t.props[drawnLevel]), t.props[drawnLevel]);
        value.push([min, max, drawn, 1, 1, ofArena ? (args?.firstIndex ?? 0) - ownFirst : 0, drawnLevel, offset]);
        isoBases.push(ofArena ? (values.uIsoTableBase?.ref.value ?? 0) : 0);
      }
      return Object.assign(value, {
        pixelSize: t.props[0].lodTolerance,
        ranges: true,
        // the last a far level (`hasFarLevel`)
        own: true,
        fade: t.props[0].lodFade ?? MeshLodFade,
        fadeBy: t.props[0].lodFadeBy ?? 'instance',
        // drawn by class as off the store (`particle-store.md` §2): the same param, the same default
        classTriangles: t.props[0].lodClassTriangles,
        isoBases,
      }) as LodLevelsValue;
    },
    tell(ids, levels, distances) {
      if (count < 2) return;
      // one no view is near: none of it is made, so nothing else ends what it was drawn by before
      for (let i = 0; i < ids.length; ++i) {
        const t = targets.get(ids[i]);
        if (t?.before && levels[i] >= t.cap && dropBefore(t)) dirty.add(ids[i]);
      }
      // no distance of a copy known: the finer the level, the nearer
      onDemand.tell(ids, levels, distances ?? levels);
      // nor one whose levels this view wants are made, those wanted on the way to it not (held, none is told)
      if (!held) {
        for (const id of ids) {
          const t = targets.get(id);
          if (t?.before && !onDemand.isMaking(id) && dropBefore(t)) dirty.add(id);
        }
      }
      flush();
      retryLater();
    },
    delete(id) {
      const t = targets.get(id);
      if (!t) return;
      releaseFiner(t);
      targets.delete(id);
      // no level holds it: what is made of it next is wanted, and made, anew (`LevelsOnDemand.tell`)
      onDemand.forget(id);
    },
    clear() {
      onDemand.reset();
      releaseAll();
      targets.clear();
    },
    roomMade: retryLater,
    setHeld(value) {
      held = value;
      onDemand.setHeld(value);
      retryLater();
    },
    whenMade() {
      // one told to be tried again (`retryLater`) started now: being made only then
      if (retryTimer !== undefined) {
        clearTimeout(retryTimer);
        retryTimer = undefined;
        retryNext();
      }
      return onDemand.whenSettled() ?? retrying;
    },
    letGoAll: onDemand.letGoAll,
    dispose() {
      if (retryTimer !== undefined) clearTimeout(retryTimer);
      noRoom.clear();
      onDemand.dispose();
      releaseAll();
      targets.clear();
    },
  };
}

/**
 * What the cull of an object of surfaces is told of their levels (`MergedInstanceSource.paged.wants`): those a view's
 * cull counted copies at, the finest of each target wanted
 */
export function createStoreSurfaceWants(
  surfaceLevels: ReturnType<typeof createStoreSurfaceLevels>,
  host: {
    readonly mapping: number;
    /** the target of pool member `m` where the object draws it, else below 0 (undefined past the pool) */
    targetOf(m: number): number | undefined;
  },
): NonNullable<MergedInstanceSource['paged']>['wants'] {
  return {
    get version() {
      return surfaceLevels.version;
    },
    get mapping() {
      return host.mapping;
    },
    tell(records, blocks, segments, stride) {
      const ids: number[] = [];
      const levels: number[] = [];
      const words = stride / 4;
      for (let m = 0; m < segments; ++m) {
        const t = host.targetOf(m) ?? -1;
        if (t < 0 || !surfaceLevels.has(t)) continue;
        for (let j = 0; j < blocks; ++j) {
          if (records[(j * segments + m) * words + 1] === 0) continue;
          ids.push(t);
          levels.push(j);
          break;
        }
      }
      surfaceLevels.tell(ids, levels);
    },
    whenMade: () => surfaceLevels.whenMade(),
    letGoAll: () => surfaceLevels.letGoAll(),
  };
}

/**
 * The target `id` of `levels` drawn by `drawn` (by level), the surfaces of the object theirs is made in place of
 * (`TargetSlotsObject.update`), till the first of its own is made: their geometry, its values by `make`'s props and
 * theme. Why: its own are made once a view tells what it wants, so each step of an iso value or an opacity would show
 * octahedra between
 */
export async function drawAsBefore(
  levels: Pick<StoreSurfaceLevels, 'getLevelProps' | 'setBefore'>,
  id: number,
  drawn: readonly (TargetMember | undefined)[] | undefined,
  make: (props: ParticleTargetProps, geometry: TargetMember['geometry']) => Promise<TargetMember>,
) {
  const props = levels.getLevelProps(id);
  // other levels: none of them one of these
  if (!drawn || drawn.length !== props?.length) return;
  // owned at once: what it is of may let them go meanwhile
  const shared = drawn.map((member) => member && shareTargetGeometry(member.geometry));
  const before: (TargetMember | undefined)[] = [];
  try {
    for (let k = 0; k < shared.length; ++k) {
      const geometry = shared[k];
      if (geometry) before[k] = await make(props[k], geometry);
    }
  } catch (e) {
    for (const geometry of shared) if (geometry) destroyTargetGeometry(geometry);
    throw e;
  }
  levels.setBefore(id, before);
}
