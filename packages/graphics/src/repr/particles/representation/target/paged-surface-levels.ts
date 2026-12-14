/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { RuntimeContext } from '@molstar/core/task';
import type { ValueCell } from '@molstar/core/util';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { getArenaKey } from '@molstar/graphics/gl/renderable/merge-key';
import type { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { createLevelsOnDemand, type LevelValues } from '../../../levels-on-demand.js';
import {
  getSurfaceBytes,
  getSurfaceLevelCost,
  whenSurfaceExtracted,
} from '../../../structure/visual/util/surface-levels.js';
import type { ParticleTargetProps, TargetMember } from './common.js';
import {
  GaussianSurfaceTargetGpuLevelGrids,
  getGaussianSurfaceTargetGpuFinest,
  getGaussianSurfaceTargetGpuLevels,
} from './gaussian-surface.js';
import { capSurfaceLevels, getSitesSurfaceMaxGrid, getStructureSurfaceMaxGrid } from './surface-levels.js';

// The levels of detail of a page store's surfaces made on the GPU (`paged.ts`, a store's object of surfaces in the
// vertex arena): a target's member the surface of its coarsest level, its finer ones surfaces of their own made as a
// view draws its copies near (the cull's counts by level, read back: no copy on the CPU), each all of the target's
// copies' (a member a record over the store's pages). A level's row of a member's record draws the finest surface made
// at it or coarser: nothing dropped where a level is not made (`levels-of-detail.md §1`).

type LevelProps = ParticleTargetProps & {
  resolution: number;
  lodTolerance: number;
  lodRange?: readonly [min: number, max: number];
};

type ArenaValues = LevelValues & {
  readonly drawCount: ValueCell<number>;
  readonly drawIndirect?: ValueCell<{ readonly count?: number; readonly firstIndex?: number } | undefined>;
  readonly uIsoTableBase?: ValueCell<number>;
  readonly meta: ValueCell<unknown>;
};

/** a target's levels: their props (its own: `capSurfaceLevels`), the surfaces made and whether each draws */
interface TargetLevels {
  readonly props: readonly LevelProps[];
  /** the levels from it on the coarsest's surface (a grid too coarse for the target) */
  readonly cap: number;
  /** the finest level made of it (its quality's) */
  readonly finest: number;
  readonly made: (TargetMember | undefined)[];
  readonly drawn: boolean[];
  /** in place of the values of a level that is the coarsest's surface */
  readonly stubs: (LevelValues | undefined)[];
}

export interface StoreSurfaceLevelsHost {
  /** a member of `target` with `props` (a level's surface); none: not made (its target gone) */
  make(target: number, props: ParticleTargetProps, runtime: RuntimeContext): Promise<TargetMember | undefined>;
  /** the surfaces a level's row draws are others: the members' records written again (`StoreSurfaceLevels.getLevels`) */
  written(): void;
  /** a finer level's surface nothing draws any more (let go, its target gone or made again): returned to its arena */
  release(member: TargetMember): void;
  /** what is drawn changed */
  told(): void;
  /** `turn` run once the owner's updates before it are done, one at a time */
  run(turn: (runtime: RuntimeContext) => Promise<void>): Promise<void>;
  /** the MiB of the finer levels kept (0: all) */
  getMemory(): number;
  isLive(): boolean;
}

export interface StoreSurfaceLevels {
  /** bumped where a view is to be told again (`MergedInstanceSource.paged.wants`) */
  readonly version: number;
  /**
   * `target`'s levels by its props, none without (no tolerance): the props of its member, the coarsest level's
   * surface (`setMember` once made)
   */
  add(id: number, target: ParticleTarget, targetProps: ParticleTargetProps): ParticleTargetProps | undefined;
  setMember(id: number, member: TargetMember): void;
  has(id: number): boolean;
  /** `id`'s finer surfaces that draw (made, their counts read back), the finest first, and the arena of each */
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
  /** the targets a view drew and the finest level of each (by the cull's counts) */
  tell(ids: readonly number[], levels: readonly number[]): void;
  /** a target's levels forgotten (its member made again) */
  delete(id: number): void;
  clear(): void;
  /** nothing made or let go while held (a host's own pace: `levels-of-detail.md §3`); released: a view told again */
  setHeld(held: boolean): void;
  dispose(): void;
}

const levelMemberProps = (props: LevelProps) =>
  ({ ...props, tryUseGpu: true, lodTolerance: 0, lodRange: undefined }) as unknown as ParticleTargetProps;

export function createStoreSurfaceLevels(host: StoreSurfaceLevelsHost): StoreSurfaceLevels {
  const targets = new Map<number, TargetLevels>();
  const byValues = new WeakMap<LevelValues, { readonly of: TargetLevels; readonly level: number }>();
  let count = 1;
  let version = 0;

  const onDemand = createLevelsOnDemand(
    {
      setDrawn(values, range) {
        const e = byValues.get(values);
        if (!e || e.of.drawn[e.level] === range) return false;
        e.of.drawn[e.level] = range;
        return true;
      },
      getToken: (values) => values,
      whenReady: (values) => (byValues.has(values) ? whenSurfaceExtracted(values) : undefined),
      getBytes: (values) => (byValues.has(values) ? getSurfaceBytes(values) : 0),
    },
    {
      coarsest: () => count - 1,
      getValues(level, id) {
        const t = targets.get(id);
        if (!t) return undefined;
        if (level >= t.cap && level < count - 1) return (t.stubs[level] ??= {});
        return t.made[level]?.renderObject.values as LevelValues | undefined;
      },
      getCost: (level) => getSurfaceLevelCost({ resolution: GaussianSurfaceTargetGpuLevelGrids[level] }),
      getMemory: () => host.getMemory(),
      getFinest: (id) => targets.get(id)?.finest ?? count - 1,
      async update(changed, added, runtime) {
        for (const { level, item } of added) {
          const t = targets.get(item);
          if (!t || level >= t.cap || t.made[level]) continue;
          const member = await host.make(item, levelMemberProps(t.props[level]), runtime);
          if (!host.isLive() || !member || targets.get(item) !== t) {
            // made for nothing: its target gone or made again meanwhile
            if (member) host.release(member);
            if (!host.isLive()) return false;
            continue;
          }
          t.made[level] = member;
          byValues.set(member.renderObject.values as LevelValues, { of: t, level });
        }
        const letGo: TargetMember[] = [];
        for (const j of changed) {
          if (j >= count - 1) continue;
          const held = new Set(onDemand.getHeld(j));
          for (const [id, t] of targets) {
            const member = t.made[j];
            if (held.has(id) || !member) continue;
            letGo.push(member);
            t.made[j] = undefined;
            t.drawn[j] = false;
          }
        }
        host.written();
        // after the records draw a coarser one in their place
        for (const member of letGo) host.release(member);
        return true;
      },
      written: () => host.written(),
      told: () => host.told(),
      retell() {
        version += 1;
        host.told();
      },
      run: (turn) => host.run(turn),
      isLive: () => host.isLive() && count > 1,
    },
  );

  /** a target's finer surfaces returned (its coarsest the member's: its owner's) */
  function releaseFiner(t: TargetLevels) {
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
    add(id, target, targetProps) {
      const shared = getGaussianSurfaceTargetGpuLevels(targetProps as unknown as LevelProps);
      if (!shared || shared.length < 2) return undefined;
      const maxGrid =
        target.kind === 'structure'
          ? getStructureSurfaceMaxGrid(target.structure)
          : target.kind === 'sites'
            ? getSitesSurfaceMaxGrid(target.sites)
            : Infinity;
      const props = capSurfaceLevels(shared, maxGrid);
      const last = props.length - 1;
      let cap = last;
      while (cap > 0 && props[cap - 1].resolution === props[last].resolution) cap -= 1;
      if (props.length !== count) {
        // other levels: none holds what it did
        onDemand.reset();
        releaseAll();
        targets.clear();
        count = props.length;
        onDemand.setCount(count - 1);
      }
      const before = targets.get(id);
      if (before) {
        releaseFiner(before);
        onDemand.forget(id);
      }
      targets.set(id, {
        props,
        cap,
        finest: getGaussianSurfaceTargetGpuFinest(targetProps as unknown as LevelProps),
        made: new Array(count).fill(undefined),
        drawn: new Array(count).fill(false),
        stubs: [],
      });
      return levelMemberProps(props[last]);
    },
    setMember(id, member) {
      const t = targets.get(id);
      if (!t) return;
      t.made[count - 1] = member;
      t.drawn[count - 1] = true;
      byValues.set(member.renderObject.values as LevelValues, { of: t, level: count - 1 });
    },
    has: (id) => targets.has(id),
    getSurfaces(id) {
      const t = targets.get(id);
      const surfaces: { member: TargetMember; arena: number }[] = [];
      if (!t) return surfaces;
      for (let k = 0; k < t.cap && k < count - 1; ++k) {
        const member = t.made[k];
        const v = member?.renderObject.values as ArenaValues | undefined;
        if (!member || !v || !t.drawn[k] || v.drawIndirect?.ref.value?.count === undefined) continue;
        surfaces.push({ member, arena: getArenaKey(v as never) });
      }
      return surfaces;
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
        let values = coarsest;
        for (let k = j; k < t.cap && k < count - 1; ++k) {
          const v = t.made[k]?.renderObject.values as ArenaValues | undefined;
          // made, drawing (its count read back) and of an arena an object draws
          if (!v || !t.drawn[k] || v.drawIndirect?.ref.value?.count === undefined) continue;
          if (!isDrawn(getArenaKey(v as never))) continue;
          values = v;
          break;
        }
        const args = values.drawIndirect?.ref.value;
        const [min, max] = t.props[j].lodRange!;
        const ofArena = getArenaKey(values as never) === arena;
        const drawn = ofArena ? (args?.count ?? (values.drawCount.ref.value as number)) : 0;
        value.push([min, max, drawn, 1, 1, ofArena ? (args?.firstIndex ?? 0) - ownFirst : 0]);
        isoBases.push(ofArena ? (values.uIsoTableBase?.ref.value ?? 0) : 0);
      }
      return Object.assign(value, {
        pixelSize: t.props[0].lodTolerance,
        ranges: true,
        fade: 0,
        isoBases,
      }) as LodLevelsValue;
    },
    tell(ids, levels) {
      if (count < 2) return;
      // no distance of a copy known here: the finer the level, the nearer
      onDemand.tell(ids, levels, levels);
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
    setHeld(held) {
      onDemand.setHeld(held);
    },
    dispose() {
      onDemand.dispose();
      releaseAll();
      targets.clear();
    },
  };
}
