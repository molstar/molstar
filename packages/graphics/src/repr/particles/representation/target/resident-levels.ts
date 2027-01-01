/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { RuntimeContext } from '@molstar/core/task';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ArenaSurface } from '@molstar/graphics/geo/geometry/arena-surface';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { openComputeBatch } from '@molstar/graphics/gl/compute/batch';
import { createPackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
import { hasVertexArenaRoom, type VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { getArenaKey } from '@molstar/graphics/gl/renderable/merge-key';
import { SizeTheme } from '@molstar/graphics/theme/size';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { VisualContext } from '../../../visual.js';
import { whenSurfaceExtracted } from '../../../structure/visual/util/surface-levels.js';
import { createTargetMember, type TargetMember } from './member.js';
import { destroyTargetGeometry, targetGeometryPropsChanged, targetSizeThemeAffectsGeometry } from './geometry.js';
import { type ParticleTargetProps } from './common.js';
import type { GaussianSurfaceTargetProps } from './gaussian-surface.js';
import { createStoreSurfaceLevels } from './paged-surface-levels.js';
import { isSameSurfaceLevels, StoreArenaMemberKeys, StoreArenaSharedKeys } from './paged-targets.js';

// The levels of detail of a flat list's surfaces made on the GPU, each copy resident once: a target one member of a
// merged object, of its far octahedron and all its copies, a finer level a surface alone (no copies of its own) the
// member's levels draw (`LodLevelsValue.isoBases`; `paged-surface-levels.ts`, as a page store's). A level made or let
// go writes its member's levels, no copy: the object is made once. All of a target's surfaces are in its octahedron's
// arena (`lodArena`): an object draws from one arena's buffers; one that has no room there is let go, a coarser one
// drawn in its place, and made again once there is (`StoreSurfaceLevelsHost.room`).

type Values = { readonly [k: string]: unknown } & { readonly lodLevels?: ValueCell<LodLevelsValue> };

/** a levels value's properties besides its levels */
function getLevelsProps(levels: LodLevelsValue) {
  const { pixelSize, ranges, fade, fadeBy, own, classTriangles } = levels;
  return { pixelSize, ranges, fade, fadeBy, own, classTriangles };
}

/** What a target's levels are by of its list (`createParticleTargetPropsProvider`) */
type ListLevelProps = { readonly lodFirst?: number; readonly lodSlots?: number };

interface Resident {
  readonly target: ParticleTarget;
  readonly props: ParticleTargetProps;
  readonly base: ParticleTargetProps;
  readonly size: Theme['size'];
  /** its props' `lodClassTriangles`: not of its geometry, written with its levels */
  classTriangles?: LodLevelsValue['classTriangles'];
  values?: Values;
  /** `values` those of its props before, drawn till its object is told (`setObject`) */
  isKept?: boolean;
}

export interface ResidentSurfaceLevelsHost {
  getGraphics(): GraphicsContext | undefined;
  getTheme(): Theme;
  readonly materialId: number;
  /** members' levels written: their objects read them again */
  written(): void;
  /**
   * a finer surface of a target that is no longer resident (`retain`, `clear`), drawn till the update's objects are:
   * returned by it then, followed by `roomMade`; none: returned at once, the target's octahedron drawn till then
   */
  retire?(geometry: TargetMember['geometry']): void;
  /** a view to be told again */
  told(): void;
  run(turn: (runtime: RuntimeContext) => Promise<void>): Promise<void>;
  getMemory(): number;
  isLive(): boolean;
}

/** the values of a surface in the arena that are its geometry's, not its copies', colors' or layers' */
const FinestValueKeys: readonly string[] = [
  ...StoreArenaMemberKeys,
  ...StoreArenaSharedKeys,
  'drawCount',
  'drawIndirect',
  'uVertexCount',
  'meta',
];

export function createResidentSurfaceLevels(host: ResidentSurfaceLevelsHost) {
  const residents = new Map<number, Resident>();
  let retired: { geometry: Parameters<typeof destroyTargetGeometry>[0] }[] = [];
  let retireTimer: ReturnType<typeof setTimeout> | undefined;
  /** targets leave (`retain`, `clear`): their finer surfaces the host's to return (`retire`) */
  let leaving = false;
  let disposed = false;
  /** the residents' packed atoms, read by each of their surfaces */
  const atoms = createPackedAtomStore();

  const arenaOf = (values: Values | undefined): VertexArena | undefined => {
    const graphics = host.getGraphics();
    return values && graphics ? ArenaSurface.fromValues(values as never)?.get(graphics)?.arena : undefined;
  };
  /** the arena of `id`'s octahedron, before it is made another target's */
  function getArena(id: number) {
    const own = arenaOf(residents.get(id)?.values);
    if (own) return own;
    for (const r of residents.values()) {
      const arena = arenaOf(r.values);
      if (arena) return arena;
    }
    return undefined;
  }

  const levels = createStoreSurfaceLevels({
    async make(id, props, runtime) {
      const r = residents.get(id);
      const graphics = host.getGraphics();
      if (!r || disposed) return undefined;
      return createTargetMember(
        { graphics, runtime } as VisualContext,
        r.target,
        host.getTheme(),
        { ...props, lodArena: () => getArena(id), lodAtoms: atoms } as ParticleTargetProps,
        graphics,
        host.materialId,
      );
    },
    openBatch() {
      const compute = host.getGraphics()?.compute;
      return compute && openComputeBatch(compute);
    },
    written(ids) {
      if (write(ids)) host.written();
    },
    dropAll(ids) {
      for (const id of ids) drawCoarsest(id);
    },
    // once the frame that still draws it is past: its ranges taken by another meanwhile
    release(member) {
      if (member.geometry.kind !== 'texture-mesh') return;
      if (leaving && host.retire) {
        host.retire(member.geometry);
        return;
      }
      retired.push(member);
      retireTimer ??= setTimeout(releaseRetired, 0);
    },
    told: () => host.told(),
    run: (turn) => host.run(turn),
    getMemory: () => host.getMemory(),
    isLive: () => !disposed && host.isLive() && residents.size > 0,
    room: {
      getMissed(id, member) {
        const graphics = host.getGraphics();
        const values = member.renderObject.values as unknown as Values;
        const surface = graphics && ArenaSurface.fromValues(values as never)?.get(graphics);
        const own = arenaOf(residents.get(id)?.values);
        if (!surface || !own || surface.arena === own) return undefined;
        return { vertices: surface.dataPages * 2 ** surface.arena.pageShift, triangles: surface.triangleCapacity };
      },
      has(id, room) {
        const compute = host.getGraphics()?.compute;
        const own = arenaOf(residents.get(id)?.values);
        return !!compute && !!own && hasVertexArenaRoom(compute, own, room.vertices, room.triangles);
      },
    },
  });
  function releaseRetired() {
    retireTimer = undefined;
    for (const member of retired) destroyTargetGeometry(member.geometry);
    retired = [];
    if (!disposed) levels.roomMade();
  }

  /** the levels of the members of `ids` as their surfaces are now; whether any changed */
  function write(ids: Iterable<number>) {
    let changed = false;
    for (const id of ids) {
      const resident = residents.get(id);
      const values = resident?.values;
      const cell = values?.lodLevels;
      if (!values || !cell) continue;
      const arena = getArenaKey(values as never);
      const value = levels.getLevels(id, arena, values, (a) => a === arena);
      if (!value) continue;
      // a member's own starts (its far start), and none drawn over an empty range (the grids past the coarsest kept)
      for (const l of value) if (!(l[0] < l[1])) (l as unknown as number[])[2] = 0;
      const own = Object.assign(value, { own: true, classTriangles: resident.classTriangles }) as LodLevelsValue;
      if (cell.ref.value?.own && isSameSurfaceLevels(cell.ref.value, own)) continue;
      ValueCell.update(cell, own);
      changed = true;
    }
    return changed;
  }

  /** the members whose octahedron's count was read back, written together */
  const extracted = new Set<number>();
  let extractedTimer: ReturnType<typeof setTimeout> | undefined;
  function whenExtracted(id: number, values: Values) {
    void whenSurfaceExtracted(values)?.then(() => {
      if (disposed || residents.get(id)?.values !== values) return;
      extracted.add(id);
      extractedTimer ??= setTimeout(() => {
        extractedTimer = undefined;
        if (disposed) return;
        const ids = [...extracted];
        extracted.clear();
        if (write(ids)) host.written();
      }, 0);
    });
  }

  /** whether the objects are to be told of members let go (`forget`), once for all of an update */
  let forgotten = false;
  /** `id`'s member, drawn till its list's update is done, by its octahedron at every level: its finer surfaces' ranges freed */
  function drawCoarsest(id: number) {
    const cell = residents.get(id)?.values?.lodLevels;
    const before = cell?.ref.value;
    if (cell && before?.own && before.isoBases) {
      const last = before.length - 1;
      const [, , count, , , first, level, offset] = before[last];
      const value = before.map(([min, max]) => [min, max, count, 1, 1, first, level, offset]);
      const isoBases = before.isoBases.map(() => before.isoBases![last]);
      ValueCell.update(
        cell,
        Object.assign(value, { ...getLevelsProps(before), isoBases }) as unknown as LodLevelsValue,
      );
      if (!forgotten) {
        forgotten = true;
        queueMicrotask(() => {
          forgotten = false;
          if (!disposed) host.written();
        });
      }
    }
  }
  function forget(id: number) {
    if (!leaving || !host.retire) drawCoarsest(id);
    levels.delete(id);
    residents.delete(id);
  }
  function leave(f: () => void) {
    leaving = true;
    try {
      f();
    } finally {
      leaving = false;
    }
  }

  return {
    get size() {
      return residents.size;
    },
    has: (id: number) => residents.has(id),
    /**
     * `target`'s levels by its props (`targetProps`), its surfaces kept where they are the same: the props of its
     * member (its octahedron's); none: not drawn in levels
     */
    add(id: number, target: ParticleTarget, targetProps: ParticleTargetProps): ParticleTargetProps | undefined {
      const before = residents.get(id);
      const classTriangles = (targetProps as { lodClassTriangles?: LodLevelsValue['classTriangles'] })
        .lodClassTriangles;
      const { size } = host.getTheme();
      const graphics = host.getGraphics();
      if (
        before &&
        before.target === target &&
        (before.props as { quality?: string }).quality === (targetProps as { quality?: string }).quality &&
        // the list's levels others: made again with it (`createStoreSurfaceLevels`: all of them of one count)
        (before.props as ListLevelProps).lodFirst === (targetProps as ListLevelProps).lodFirst &&
        (before.props as ListLevelProps).lodSlots === (targetProps as ListLevelProps).lodSlots &&
        !targetGeometryPropsChanged(target, before.props, targetProps, graphics) &&
        (!targetSizeThemeAffectsGeometry(target, targetProps, graphics) || SizeTheme.areEqual(before.size, size))
      ) {
        // what is not its geometry's as given now
        before.classTriangles = classTriangles;
        const { resolution, lodFinest, lodArena, tryUseGpu, lodTolerance, lodRange, adjustResolution } =
          before.base as unknown as GaussianSurfaceTargetProps & { adjustResolution?: boolean };
        const own = { resolution, lodFinest, lodArena, tryUseGpu, lodTolerance, lodRange, adjustResolution };
        return { ...before.base, ...targetProps, ...own } as ParticleTargetProps;
      }
      // by other props the same target: drawn as it was till its first surface by these is, not by its octahedron (an
      // iso value moved step by step would show nothing else)
      const keep = before?.target === target && !!before.values;
      if (before && !keep) forget(id);
      const props = levels.add(id, target, targetProps, host.getTheme(), keep);
      if (!props) {
        if (keep) forget(id);
        return undefined;
      }
      const base = { ...props, lodArena: () => getArena(id) } as ParticleTargetProps;
      const values = keep ? before.values : undefined;
      residents.set(id, { target, props: targetProps, base, size, classTriangles, values, isKept: keep });
      return base;
    },
    /** the object of `id`'s member as made or updated by the props of `add` */
    setObject(id: number, object: GraphicsRenderObject) {
      const r = residents.get(id);
      if (!r) return;
      const values = object.values as unknown as Values;
      const made = r.values !== values || r.isKept;
      r.values = values;
      r.isKept = false;
      levels.setMember(id, { renderObject: object, geometry: undefined as never });
      write([id]);
      if (made) whenExtracted(id, values);
    },
    /** the targets but `ids` let go */
    retain(ids: ReadonlySet<number>) {
      leave(() => {
        for (const id of [...residents.keys()]) if (!ids.has(id)) forget(id);
      });
      const used = new Set<Int16Array>();
      for (const { target } of residents.values()) {
        if (target.kind === 'sites' && target.sites.quantized) used.add(target.sites.quantized.data);
      }
      atoms.trim((data) => used.has(data));
    },
    /** the ranges `id`'s levels are told by, its far start `ahead` times as far (`MergedWants.memberLevels`) */
    getWantedLevels(id: number, ahead: number): LodLevelsValue | undefined {
      const own = residents.get(id)?.values?.lodLevels?.ref.value;
      if (!own?.own || own.length < 2) return undefined;
      const start = own[own.length - 1][0];
      const far = start * ahead;
      // the last grid drawn, up to the far start, reaches as far as that is told
      const value = own.map((l, j) => {
        if (j === own.length - 1) return [far, Infinity, 0, 1, 1, 0];
        return [Math.min(l[0], far), l[1] >= start && l[0] < start ? far : l[1], 0, 1, 1, 0];
      }) as unknown as LodLevelsValue[0][];
      return Object.assign(value, { pixelSize: own.pixelSize, ranges: true, fade: 0 }) as LodLevelsValue;
    },
    /** the values of `id`'s finest surface made, over its member's; none: its octahedron alone */
    getFinestValues(id: number) {
      const values = levels.getSurfaces(id)[0]?.member.renderObject.values as
        | { readonly [k: string]: ValueCell<any> }
        | undefined;
      if (!values) return undefined;
      const own: { [k: string]: ValueCell<any> } = { lodLevels: ValueCell.create([]) };
      for (const k of FinestValueKeys) if (values[k]) own[k] = values[k];
      return own;
    },
    /** surfaces the host retired returned (`ResidentSurfaceLevelsHost.retire`) */
    roomMade: levels.roomMade,
    tell: levels.tell,
    setHeld: levels.setHeld,
    whenMade: levels.whenMade,
    letGoAll: levels.letGoAll,
    clear() {
      leave(() => {
        for (const id of [...residents.keys()]) forget(id);
        levels.clear();
      });
      extracted.clear();
      atoms.clear();
    },
    dispose() {
      disposed = true;
      if (extractedTimer !== undefined) clearTimeout(extractedTimer);
      levels.dispose();
      residents.clear();
      atoms.dispose();
      if (retireTimer !== undefined) clearTimeout(retireTimer);
      releaseRetired();
    },
  };
}
export type ResidentSurfaceLevels = ReturnType<typeof createResidentSurfaceLevels>;
