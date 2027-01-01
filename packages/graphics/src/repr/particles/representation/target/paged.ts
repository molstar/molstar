/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { ValueCell } from '@molstar/core/util/value-cell';
import { UserTiming } from '@molstar/core/task/util/user-timing';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { Boundary } from '@molstar/core/math/geometry/boundary';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  type ParticleList,
  Particle,
  ParticleRotations,
  ParticleTarget,
  ParticleValues,
} from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { type ParticlePage, ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { createSiteColorMemberValues } from '@molstar/graphics/gl/renderable/site-color';

import { ParticleTileView } from '@molstar/model/model/particles/particle-tile-view';
import { type ParticleDensityGrid, ParticleTileOpaque } from '@molstar/model/model/particles/particle-tile-opaque';
import { setOccluderGrid } from '@molstar/graphics/gl/occluder-grid';
import type { ParticleTileSet } from '@molstar/model/model/particles/particle-tiles';
import { arrayExtend } from '@molstar/core/util/array';

import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { PagedCullChanges } from '@molstar/graphics/gl/compute/paged-cull';
import { openComputeBatch } from '@molstar/graphics/gl/compute/batch';
import { onVertexArenaGrow } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import {
  createMergedRecordsRenderObject,
  type GraphicsRenderObject,
  type MergedGraphicsRenderObject,
} from '@molstar/graphics/gl/render-object';
import {
  createEmptyMergeMember,
  fillMergeRecord,
  type MergeableValues,
  type MergedInstanceSource,
  type MergedType,
  type MergeRecord,
} from '@molstar/graphics/gl/renderable/merged';
import { RenderableState } from '@molstar/graphics/gl/renderable';
import { createDataArray, type DataArray } from '@molstar/graphics/gl/renderable/util';
import { TextureChanges } from '@molstar/graphics/gl/renderable/texture-changes';
import { getMarkedCount } from '@molstar/graphics/geo/geometry/marker-data';
import { Color } from '@molstar/core/util/color';
import { ColorTheme } from '@molstar/graphics/theme/color';
import type { SizeValues } from '@molstar/graphics/gl/renderable/schema';
import type { CylindersValues } from '@molstar/graphics/gl/renderable/cylinders';
import { SizeTheme } from '@molstar/graphics/theme/size';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { VisualContext } from '../../../visual.js';
import {
  ParticleTargetRepresentationParams,
  type ParticleTargetRepresentationProps,
  createParticleTargetPropsProvider,
  getTargetLodFirst,
  isTargetOccluderOff,
} from './common.js';
import { type ColorLevelsProps, getListLevels } from './color-levels.js';
import { areListLevelsEqual, type ListLevels, NoListLevels } from './list-levels.js';
import { createTargetMember, type TargetMember } from './member.js';
import { OctahedraBatch } from './surface-levels.js';
import { createTargetBatches } from './target-batches.js';
import { destroyTargetGeometry } from './geometry.js';
import { outgrowsPools, StoreNumbers } from './store-numbers.js';
import { getStoreFormatOf } from './page-values.js';
import {
  CopyPoseFloats,
  countStorePages,
  ParticlePageStore,
  StorePageSize,
  type StoreBlock,
  type StorePlacement,
  writeCopyPose,
} from './page-store.js';
import {
  getChangedTargets,
  getStoreKind,
  isStoreMemberGpu,
  StoreArenaMemberKeys,
  StoreArenaSharedKeys,
  getStoreObjectKey,
  getStoreObjectRange,
  isSameSurfaceLevels,
  MaxStoreTypeObjects,
  hasNewTargets,
} from './paged-targets.js';
import { createStoreSurfaceLevels, createStoreSurfaceWants, drawAsBefore } from './paged-surface-levels.js';
import { createStoreBallAndStick } from './paged-sticks.js';
import { createPagedColors, isByMember, setMemberColor, setMemberLevelColors } from './paged-colors.js';
import { createPagedLayers } from './paged-layers.js';
import { createPagedMarks } from './paged-marks.js';
import { createPagedMembers } from './paged-members.js';
import {
  createRecordPool,
  createStoreCull,
  emptyChanges,
  NoBounds,
  type StoreCoarseLevels,
  type StoreObject,
  type TargetPagedHost,
  type TargetSlotsObject,
} from './paged-object.js';
import { getListLodMemory, getVolumeTargetLod, type VolumeTargetLod } from './params.js';
import { hasTargetAtoms } from './target-parts.js';
import { getArenaKey, getDoubleSided } from '@molstar/graphics/gl/renderable/merge-key';
import { pushBlockRanges, StoreLayers } from './store-layers.js';

// A slot list's targets as the objects of a page store (`ParticlePageStore`): a page a block of
// store pages, added and let go by the list's changes, its instances culled and composed on the GPU
// (`MergedInstanceSource.paged`). A target a member of the store, in one object (`StoreObject`: the members of one
// merge, a kind, a tube's finest grid, a mesh's level ranges); an object a pool of records (`MergeRecord`) of the
// store's every member, the last of no geometry (its sphere the object's: the pages' boxes and the members' reach);
// the colors and markers layers by store index (a page's particles at its store page's), every object's; a drawn
// instance's id its store index (its slot by its page's record).

/** The pool's members past the store's (the room it is made with), and its least */
const PoolHeadroom = 1.5;
const MinPoolMembers = 16;

/** a pool member's color before its target's (colors by member: drawn by none till then) */
const DefaultMemberColor = Color(0xcccccc);

/** a target's center where it has none */
const Origin = Vec3();
const tmpOffset = Vec3();

const tmpTransform = Mat4();

/** a yield to `ctx`'s runtime where it asks for one */
async function yieldTo(ctx: VisualContext, message: string, current: number, max?: number) {
  if (ctx.runtime.shouldUpdate) await ctx.runtime.update({ message, current, max });
}

export function createTargetPagedObject(
  materialId: number,
  graphics: GraphicsContext | undefined,
  host?: TargetPagedHost,
): TargetSlotsObject {
  let store = new ParticlePageStore();

  let list: ParticleList | undefined;
  /**
   * the versions of a slot list since the store was laid out (`ParticleSlots.getChanges`): their slots the same
   * particles (a slot kept while it lives), a layer's loci by an earlier one's slots the store's (a view's step)
   */
  let slotVersions = new WeakSet<ParticleList>();
  let currentTheme: Theme | undefined;
  let currentProps: ParticleTargetRepresentationProps | undefined;
  /** of the list's targets (`getTargetLodFirst`) */
  let lodFirst = 0;
  /** of its volumes (`getVolumeTargetLod`) */
  let volumeLod: VolumeTargetLod | undefined;
  let currentTargets: ReadonlyMap<number, ParticleTarget> | undefined;
  /** the pages held, by start (a block's key) */
  const pages = new Map<number, ParticlePage>();
  /**
   * a template's coarse levels' blocks (`addNested`), by key: the template's block (`of`) and each particle's index in
   * it (what colors and picks it as the template's particle)
   */
  const coarse: StoreCoarseLevels = new Map();

  let byTarget = new Map<number, TargetMember>();
  let acceptedByTarget = new Map<number, boolean>();
  /** whether the list drawn has templates: its store one object, of spheres (`isNestedPagedDrawable`) */
  let nestedList = false;

  /**
   * the store's objects: one a merge of its members, made as a member of another merge is (`objectOf`); a member in
   * one (`memberObject`, by pool member)
   */
  let objects: StoreObject[] = [];
  let memberObject: (StoreObject | undefined)[] = [];
  /** whether the update running made an object (its layers' defines to set, `applyLayers`) */
  let objectsMade = false;
  /** the pools' members (every object's: the store's and room; a record more each, of no geometry), 0: not laid out */
  let capacity = 0;
  /** what the objects' cullers share, another a layout of the pools (the objects made again) */
  let storeCull = createStoreCull(0);
  /** per pool member the target its record is filled with (in its object's pool), -1 none */
  let poolTargets: number[] = [];
  /** advanced as a pool member is given another target: a cull's records read back after it are of the ones before */
  let poolMapping = 0;
  /** the members made by the update running (`getMember`): yielded between */
  let membersMade = 0;
  /**
   * the objects' placement and transient transform (`setTransform`): the poses composed on the GPU, in the list's
   * frame, so placed by `uObjectTransform` (the transient one after the placement), the bounds by `objectPlacement`
   */
  const placement = Mat4.identity();
  const preview = Mat4.identity();

  // the layers by store index (a texel a store page's particle: its `aInstance`), the merged object's own cells
  const colors = ValueCell.create(createDataArray(StorePageSize, 4, Uint8Array));
  /**
   * the levels of color by the list, and the particles' colors by those of a color a copy (a texel a level each, by
   * store index): a texel while there are none
   */
  let listLevels: ListLevels = NoListLevels;
  const copyColors = ValueCell.create(createDataArray(1, 4, Uint8Array));
  /** the levels `copyColors` is laid out for */
  let copyStride = 0;
  /** per template block's key its template (its own block's, not a coarse level's) */
  const templateLists = new Map<number, ParticleList>();
  /** the store's markers and its copies' (a list with templates'), the store indices of slots and loci */
  const marks = createPagedMarks(
    {
      get store() {
        return store;
      },
      get list() {
        return list;
      },
      get slotVersions() {
        return slotVersions;
      },
      get objects() {
        return objects;
      },
      copiesLaidOut: () => layers.resetWarned(),
    },
    graphics,
    coarse,
    templateLists,
  );
  const { markers, markerCells, storeCells, copyMarkersSource } = marks;
  const { layoutMarkers, layoutCopyMarkers, getLoci, mark, addMarkedCount, setStoreMarkers, setObjectMarkers } = marks;
  /** the layers given (`setLayers`), by store index and the copies' own */
  const layers = createPagedLayers(
    {
      get store() {
        return store;
      },
      get list() {
        return list;
      },
      get objects() {
        return objects;
      },
    },
    graphics,
    coarse,
    pages,
    templateLists,
    marks,
  );
  const { layerCells, layerState, setLayers, applyLayers } = layers;
  /** what every object reads by store index, held once for all of them (`SharedLayers`) */
  const objectLayers = new Map<string, ValueCell<DataArray<any>>>([
    ['tColor', colors],
    ['tCopyColor', copyColors],
    ['tMarker', markers],
    ...layerCells,
  ]);

  const { writeColors, releaseColors } = createPagedColors(pages, coarse);

  /** advanced as what the objects' members read (`getMembers`) changes */
  let membersVersion = 0;
  const previewCell = ValueCell.create(preview);
  /** per object its members as last read, while they are used (each copy's instances) */
  const readMembers = new WeakMap<StoreObject, { version: number; members: WeakRef<GraphicsRenderObject[]> }>();
  /** `o`'s targets with their copies on the CPU (`MergedInstanceSource.getMembers`) */
  function getMembers(o: StoreObject): readonly GraphicsRenderObject[] {
    const targets = currentTargets;
    if (!list || !targets || !currentTheme || !o.renderObject) return [];
    const last = readMembers.get(o);
    const kept = last?.version === membersVersion ? last.members.deref() : undefined;
    if (kept) return kept;
    const drawn = new Set<number>();
    for (let m = 0; m < poolTargets.length; ++m)
      if (memberObject[m] === o || (o.companionOf && o.extras.has(m))) drawn.add(poolTargets[m]);
    const members = createPagedMembers(o.renderObject, {
      list,
      targets,
      theme: currentTheme,
      byMember,
      colors: colors.ref.value,
      listLevels,
      copyColors: copyColors.ref.value,
      indexOf: marks.indexOf,
      indexOfInstance: marks.indexOfInstance,
      isDrawn: marks.isDrawn,
      layers: layerState,
      placement,
      preview: previewCell,
      memberOf: (t) =>
        !drawn.has(t)
          ? undefined
          : o.companionOf
            ? sticks.get(t)
            : (surfaceLevels.getSurfaces(t)[0]?.member ?? byTarget.get(t)),
    });
    readMembers.set(o, { version: membersVersion, members: new WeakRef(members) });
    return members;
  }

  /** the objects without one given what draws them, placed */
  function makeRenderObjects() {
    let placed = false;
    for (const o of objects) {
      if (o.renderObject) continue;
      // a state of its own, not its first member's: disposed when dropped, the members and later objects not
      o.renderObject = createMergedRecordsRenderObject(
        o.type,
        o.shared as never,
        o.pool,
        RenderableState.create(o.state),
        o.materialId,
        {
          gpuCulling: true,
          source: createSource(o),
        },
      );
      setOccluderGrid(o.renderObject.state, occluder?.grid);
      placed = true;
    }
    if (placed) placeObjects();
  }

  function createSource(o: StoreObject): MergedInstanceSource {
    const source = createObjectSource(o);
    o.paged = source.paged;
    return source;
  }
  function createObjectSource(o: StoreObject): MergedInstanceSource {
    return {
      getMembers: () => getMembers(o),
      layers: objectLayers,
      markers: markerCells,
      takeMembers: () => {
        const taken = o.changedMembers;
        o.changedMembers = new Set();
        return taken;
      },
      counts: {
        instanceCounts: o.counts,
        spheres: o.bounds,
        take: () => {
          const taken = o.countedMembers;
          o.countedMembers = new Set();
          return taken;
        },
      },
      paged: {
        source: store,
        takeChanges: (): PagedCullChanges => {
          const taken = o.pending;
          o.pending = emptyChanges();
          return taken;
        },
        reaches: o.reaches,
        offsets: o.offsets,
        shared: storeCull,
        companionOf: o.companionOf?.paged,
        // surfaces made on the GPU: the levels a view's cull counted copies at, the finest of each target wanted
        wants:
          o.type === 'texture-mesh'
            ? createStoreSurfaceWants(surfaceLevels, {
                get mapping() {
                  return poolMapping;
                },
                targetOf: (m) => (memberObject[m] === o ? poolTargets[m] : -1),
              })
            : (o.type === 'spheres' || o.type === 'mesh') && isBallAndStick()
              ? createSticksWants(o)
              : undefined,
        copyMarkers: copyMarkersSource,
        get maxInstances() {
          return currentProps?.maxParticles ?? 0;
        },
        copyLayers: layers.copyLayers,
      },
    };
  }

  /**
   * whether the colors are a member's (the theme's `targetColor` for every target: one color a target, read by the
   * member's segment, `object` colors), not a layer by store index filled a particle at a time; the other way the
   * object made again
   */
  let byMember = false;
  /**
   * The objects let go: disposed, so the passes holding buffers for them release them (particle-store.md §3); an
   * object's state its own (a copy of its first member's, made with it), so no member is
   */
  function dropObjects() {
    for (const o of objects) if (o.renderObject) o.renderObject.state.disposed = true;
    objects = [];
    memberObject = [];
    poolTargets = [];
    poolMapping += 1;
    capacity = 0;
  }

  /** the particles of each block `next` is added as (`addNested` where `nested`) */
  function getBlockCounts(next: ParticleList, nested: boolean) {
    const counts: number[] = [];
    if (nested) {
      counts.push(ParticleNesting.getTopList(next).count);
      for (const template of ParticleNesting.getIdSpace(next).moves.keys()) {
        counts.push(ParticleNesting.getLeafList(next, template).count);
        for (const l of ParticleNesting.getTemplateLevels(next, template)) counts.push(l.list.count);
      }
    } else {
      ParticleSlots.forEachPage(next, (p) => counts.push(p.list.count));
    }
    return counts;
  }

  /**
   * the numbers of a store of `next`: the ones of its other layers', so the GPU holds its values and poses once
   * (particle-store.md §1); its own where a frame's copies or a view's wants add to them (templates, a deferred list)
   */
  function getNumbers(next: ParticleList, nested: boolean, targets: ReadonlyMap<number, ParticleTarget>) {
    if (nested) return undefined;
    const pages: ParticlePage[] = [];
    ParticleSlots.forEachPage(next, (p) => pages.push(p));
    return pages.some((p) => Particle.getDeferred(p.list)) ? undefined : StoreNumbers.forPages(pages, targets);
  }

  /** nothing drawn, a store with room for the pages of `next` and no more (at least a small store's) */
  function reset(next?: ParticleList, nested = false, targets: ReadonlyMap<number, ParticleTarget> = new Map()) {
    store.dispose();
    const numbers = next && getNumbers(next, nested, targets);
    const pageCapacity = next
      ? Math.max(16, countStorePages(getBlockCounts(next, nested)), numbers?.pageCount ?? 0)
      : undefined;
    store = new ParticlePageStore({ pageCapacity, numbers });
    pages.clear();
    coarse.clear();
    templateLists.clear();
    dropObjects();
  }

  /**
   * whether the store draws `target`: of a kind it draws (`getStoreKind`: its object the one of its merge), a list
   * with templates' as spheres alone; else it is left out of the store's runs
   */
  function isDrawn(target: ParticleTarget, targetProps: ReturnType<typeof createParticleTargetPropsProvider>) {
    const kind = getStoreKind(target, targetProps(target), graphics);
    return nestedList ? kind === 'spheres' : kind !== undefined;
  }

  /**
   * the objects of surfaces in the vertex arena as their members' surfaces are now: a record's cells are its own (a
   * pool's), not its surface's, so what a surface writes after it is made (its count, its table's base) and its
   * arena's buffers (others once the arena grew by a later surface) are read again
   */
  function refreshArena(mark = false) {
    for (const o of objects) {
      if (o.type !== 'texture-mesh') continue;
      let shared = false;
      for (let m = 0; m < poolTargets.length; ++m) {
        const filled = memberObject[m] === o && poolTargets[m] >= 0 ? byTarget.get(poolTargets[m]) : o.extras.get(m);
        const values = filled?.renderObject.values as unknown as MergeableValues | undefined;
        if (!values) continue;
        if (!shared) fillMergeRecord(o.shared as never, values, StoreArenaSharedKeys);
        shared = true;
        fillMergeRecord(o.pool[m], values, StoreArenaMemberKeys);
        if (mark) o.changedMembers.add(m);
      }
    }
    writeSurfaceLevels(mark);
  }

  /** what an update is run with, while it runs (the current ones its last's) */
  let updating:
    | { theme: Theme; props: ParticleTargetRepresentationProps; before: TargetSlotsObject | undefined }
    | undefined;
  /** member `m` of `of` drawn by `o` too, at the levels whose surfaces are in its arena: its record filled by `by` */
  function fillExtra(o: StoreObject, m: number, by: TargetMember, of: StoreObject) {
    const record = o.pool[m];
    const values = by.renderObject.values as unknown as MergeableValues;
    // the arena's buffers as they are now: an object of extras alone may have held none as the arena grew
    // (`refreshArena` reads its members' alone), its cells of the buffers before
    fillMergeRecord(o.shared as never, values, StoreArenaSharedKeys);
    fillMergeRecord(record, values, o.fillKeys);
    fillMergeRecord(record, values, StoreArenaMemberKeys);
    const theme = updating?.theme ?? currentTheme;
    if (byMember && theme) setMemberColor(record, (theme.color as ColorTheme<any>).targetColor!(poolTargets[m])!);
    setMemberLevelColors(listLevels, record, poolTargets[m]);
    ValueCell.update(record.boundingSphere, NoBounds);
    o.renderObject?.merged.replaceGeometry(m);
    o.changedMembers.add(m);
    o.reaches[m] = of.reaches[m];
    for (let i = m * 3; i < m * 3 + 3; ++i) o.offsets[i] = of.offsets[i];
    // its reach another: its box and what is predicted of it the object's culler's again
    o.pending.members.add(m);
    storeCull.pending.members.add(m);
    setMemberCount(o, m, of.counts[m]);
    o.extras.set(m, by);
  }
  function clearExtra(o: StoreObject, m: number) {
    fillMergeRecord(o.pool[m], o.shared, o.fillKeys);
    ValueCell.update(o.pool[m].boundingSphere, NoBounds);
    o.renderObject?.merged.replaceGeometry(m);
    o.changedMembers.add(m);
    o.reaches[m] = -1;
    o.pending.members.add(m);
    storeCull.pending.members.add(m);
    setMemberCount(o, m, 0);
    o.extras.delete(m);
  }
  /** member `m` drawn by its object alone again (filled anew, or another's now) */
  function clearExtras(m: number) {
    for (const o of objects) if (o.extras.has(m)) clearExtra(o, m);
  }

  const { sticks, isBallAndStick, createSticksWants, makeSticks, setBalls, fillSticks } = createStoreBallAndStick({
    graphics,
    materialId,
    get objects() {
      return objects;
    },
    get memberObject() {
      return memberObject;
    },
    get poolTargets() {
      return poolTargets;
    },
    get poolMapping() {
      return poolMapping;
    },
    get members() {
      return byTarget;
    },
    get targets() {
      return currentTargets;
    },
    get theme() {
      return currentTheme;
    },
    get props() {
      return currentProps;
    },
    get updatingProps() {
      return updating?.props;
    },
    get lodFirst() {
      return lodFirst;
    },
    // a list with templates by its balls alone
    hasSticks: () => !nestedList && !!host,
    isLive: () => !disposed && !!host && objects.length > 0,
    membersWritten() {
      membersVersion += 1;
    },
    fillExtra,
    clearExtra,
    createObject,
    showMade,
    told: () => host?.told(),
    run: (turn) => host?.run(turn) ?? Promise.resolve(),
  });
  /** an object made outside an update: drawn, placed and bounded as an update's, with the layers set */
  function showMade() {
    makeRenderObjects();
    if (list) setObjectBounds(list);
    // an update applies them to the objects it finds (`applyLayers`)
    if (StoreLayers.some((l) => (layerState[l.key]?.layers.length ?? 0) > 0)) applyLayers(layerState);
    host?.objectsChanged();
  }

  /**
   * the levels of detail of the surfaces made on the GPU (`paged-surface-levels.ts`): a member the coarsest level's
   * surface, the finer ones made as the cull counts copies at them (`createSource`'s `wants`)
   */
  let disposed = false;
  /**
   * members dropped whose surfaces are in the vertex arena: returned to it (`destroyTargetGeometry`) once the objects'
   * records draw others, at the end of an update (frames are drawn between its steps) or at once outside one
   */
  let retired: TargetMember[] = [];
  function retire(member: TargetMember) {
    if (member.geometry.kind !== 'texture-mesh') return;
    if (updating && !disposed) retired.push(member);
    else destroyTargetGeometry(member.geometry);
  }
  function releaseRetired() {
    for (const member of retired) destroyTargetGeometry(member.geometry);
    retired = [];
  }
  const surfaceLevels = createStoreSurfaceLevels({
    make: async (target, targetProps, runtime) => {
      const t = currentTargets?.get(target);
      if (!t || !currentTheme || disposed) return undefined;
      return createTargetMember(
        { graphics, runtime } as VisualContext,
        t,
        currentTheme,
        targetProps,
        graphics,
        materialId,
      );
    },
    openBatch: () => graphics?.compute && openComputeBatch(graphics.compute),
    written: (targets) => writeSurfaceLevels(true, targets),
    release: (member) => retire(member),
    told: () => host?.told(),
    run: (turn) => host?.run(turn) ?? Promise.resolve(),
    getMemory: () => (currentProps ? getListLodMemory(currentProps, currentTargets) : 0),
    isLive: () => !disposed && !!host && objects.length > 0,
  });
  /**
   * the records' levels of the members with them: the surface a level's row draws another (made, let go, moved in its
   * arena); `mark`: outside an update, the objects told of their members; `targets`: of those targets' members alone
   */
  function writeSurfaceLevels(mark: boolean, targets?: ReadonlySet<number>) {
    // the members hold the finest surfaces made: one made or let go since is another
    membersVersion += 1;
    const props = updating?.props ?? currentProps;
    let made = false;
    for (let m = 0; m < poolTargets.length; ++m) {
      const o = memberObject[m];
      const t = poolTargets[m];
      if (!o || o.type !== 'texture-mesh' || t < 0 || (targets && !targets.has(t)) || !surfaceLevels.has(t)) continue;
      const own = byTarget.get(t);
      if (!own) continue;
      const arena = getArenaKey(o.shared as never);
      // a finer surface of another arena than its object's (arenas are by page size, and of a size each): drawn by
      // the object of that arena, the member's record there of those levels (the cull's regions are by target and
      // level whatever the object: a copy drawn once, by the object with the level's surface)
      const surfaces = surfaceLevels.getSurfaces(t);
      const drawnBy = new Map<number, StoreObject>([[arena, o]]);
      for (const s of surfaces) {
        if (s.arena < 0 || drawnBy.has(s.arena)) continue;
        // an object of ranges is made of a member with them
        const values = s.member.renderObject.values as unknown as MergeableValues;
        const ranges = o.pool[m].lodLevels?.ref.value;
        if (values.lodLevels && ranges) ValueCell.update(values.lodLevels, ranges);
        const key = getStoreObjectKey('texture-mesh', values as never);
        let other = objects.find((x) => x.key === key);
        if (!other && props && objectsLike(o.type, values).length < MaxStoreTypeObjects) {
          other = createObject(key, s.member, props);
          made = true;
        }
        // none to be had: the level's surface not drawn, a coarser one in its place
        if (!other || other === o) continue;
        drawnBy.set(s.arena, other);
        const by = other.extras.get(m);
        if (!by || !surfaces.some((x) => x.member === by && x.arena === s.arena)) fillExtra(other, m, s.member, o);
      }
      for (const x of objects) {
        if (x !== o && x.extras.has(m) && drawnBy.get(getArenaKey(x.extras.get(m)!.renderObject.values as never)) !== x)
          clearExtra(x, m);
      }
      for (const [a, x] of drawnBy) {
        const filled = x === o ? own : x.extras.get(m);
        const cell = x.pool[m].lodLevels;
        const levels =
          filled && surfaceLevels.getLevels(t, a, filled.renderObject.values as never, (k) => drawnBy.has(k));
        if (!levels || !cell || isSameSurfaceLevels(cell.ref.value as LodLevelsValue, levels)) continue;
        ValueCell.update(cell, levels);
        if (mark) x.changedMembers.add(m);
      }
    }
    if (made && mark) showMade();
  }
  /** an arena grown by any surface of the context (another representation's too): after its surfaces' cells are set */
  let arenaRefreshQueued = false;
  const unsubscribeArena = graphics?.compute
    ? onVertexArenaGrow(graphics.compute, () => {
        if (arenaRefreshQueued) return;
        arenaRefreshQueued = true;
        queueMicrotask(() => {
          arenaRefreshQueued = false;
          refreshArena(true);
        });
      })
    : undefined;

  function placementOf(targets: ReadonlyMap<number, ParticleTarget>, props: ParticleTargetRepresentationProps) {
    const targetProps = createParticleTargetPropsProvider(props);
    const accepted = acceptedByTarget;
    return {
      targets,
      centerOf: (t: number) => ParticleTarget.getCenter(targets.get(t)!) ?? Origin,
      accepts: (t: number) => {
        let a = accepted.get(t);
        if (a === undefined) {
          const target = targets.get(t);
          a = !!target && isDrawn(target, targetProps);
          if (target) accepted.set(t, a);
        }
        return a;
      },
    };
  }

  /**
   * whether the known ids `changed` given other targets are replaced in place (particle-store.md §3): each drawn by
   * the store before and now (its runs those of its member), or never asked (none of its particles written); else
   * all made again. Where replaced, their members and acceptance forgotten, the latter the new targets'
   */
  function replacesInPlace(
    changed: readonly number[],
    targets: ReadonlyMap<number, ParticleTarget>,
    props: ParticleTargetRepresentationProps,
  ) {
    const targetProps = createParticleTargetPropsProvider(props);
    const drawn = changed.map((t) => isDrawn(targets.get(t)!, targetProps));
    for (let i = 0; i < changed.length; ++i) {
      const before = acceptedByTarget.get(changed[i]);
      if (before !== undefined && before !== drawn[i]) return false;
    }
    for (let i = 0; i < changed.length; ++i) {
      const member = byTarget.get(changed[i]);
      if (member) retire(member);
      byTarget.delete(changed[i]);
      surfaceLevels.delete(changed[i]);
      sticks.delete(changed[i]);
      if (acceptedByTarget.has(changed[i])) acceptedByTarget.set(changed[i], drawn[i]);
    }
    return true;
  }

  async function getMember(
    ctx: VisualContext,
    target: number,
    targets: ReadonlyMap<number, ParticleTarget>,
    theme: Theme,
    props: ParticleTargetRepresentationProps,
    turn?: () => Promise<void>,
    batched = false,
  ) {
    const kept = byTarget.get(target);
    if (kept) return kept;
    // a yield between the members made while nothing of the store is drawn (`particle-store.md` §2): many new targets
    // several tasks, a frame waiting on one member's span, not all of them; made in a batch: between its batches
    if (!batched && objects.every((o) => !o.renderObject) && membersMade > 0) {
      await yieldTo(ctx, 'Creating target members', membersMade);
    }
    membersMade += 1;
    const t = targets.get(target)!;
    const targetProps = createParticleTargetPropsProvider(props, lodFirst, volumeLod)(t);
    // a surface made on the GPU with levels of detail: its member the coarsest level's (the finer ones as wanted)
    const levelProps =
      !nestedList && getStoreKind(t, targetProps, graphics) === 'texture-mesh'
        ? surfaceLevels.add(target, t, targetProps, theme)
        : undefined;
    if (!levelProps) surfaceLevels.delete(target);
    const member = await createTargetMember(
      ctx,
      t,
      theme,
      levelProps ?? ({ ...targetProps, tryUseGpu: isStoreMemberGpu(targetProps) } as typeof targetProps),
      graphics,
      materialId,
      turn,
    );
    // a surface made on the GPU: final (its count read back, its table where it stays) before its record is filled
    await (member.geometry as { arena?: { extracted?: Promise<void> } }).arena?.extracted;
    if (levelProps) {
      // its levels its values' (its record's a copy; an object of levels by ranges is made of such a member)
      surfaceLevels.setMember(target, member);
      await drawAsBefore(surfaceLevels, target, updating?.before?.getDrawnSurfaces(target, t), (levelProps, geometry) =>
        createTargetMember(ctx, t, theme, levelProps, graphics, materialId, undefined, geometry),
      );
      const values = member.renderObject.values as unknown as MergeableValues;
      const arena = getArenaKey(values);
      const levels = surfaceLevels.getLevels(target, arena, values as never, (a) => a === arena);
      if (levels && values.lodLevels) ValueCell.update(values.lodLevels, levels);
    }
    byTarget.set(target, member);
    return member;
  }

  /**
   * The surfaces made on the GPU the pool's targets want, made together (`createTargetBatches`): their GPU work recorded
   * in batches, a readback a batch, not one a target in turn (a round trip to the GPU each, milliseconds in a browser:
   * seconds for thousands of targets), a yield between batches (`particle-store.md` §2); the pool filled from them
   * after. The other members (made on the CPU) one by one as the pool is filled, a yield between them
   */
  async function makeMembers(
    ctx: VisualContext,
    targets: ReadonlyMap<number, ParticleTarget>,
    theme: Theme,
    props: ParticleTargetRepresentationProps,
  ) {
    if (nestedList || !graphics?.compute) return;
    const targetProps = createParticleTargetPropsProvider(props, lodFirst, volumeLod);
    const wanted: number[] = [];
    const seen = new Set<number>();
    for (let m = 0; m < store.pool.count; ++m) {
      const t = store.pool.targets[m];
      if (t < 0 || poolTargets[m] === t || byTarget.has(t) || seen.has(t)) continue;
      seen.add(t);
      const target = targets.get(t);
      if (target && getStoreKind(target, targetProps(target), graphics) === 'texture-mesh') wanted.push(t);
    }
    const batches = createTargetBatches(graphics.compute, OctahedraBatch);
    // yields (between batches, a batch's turns) only while nothing of the store is drawn (`particle-store.md` §2)
    const drawn = objects.some((o) => o.renderObject);
    const turn = drawn ? undefined : batches.turn;
    for (let k = 0; k < wanted.length; k += OctahedraBatch) {
      if (k > 0 && !drawn) await yieldTo(ctx, 'Creating target members', k, wanted.length);
      const end = Math.min(k + OctahedraBatch, wanted.length);
      for (let i = k; i < end; ++i) {
        const t = wanted[i];
        await batches.add(
          () => getMember(ctx, t, targets, theme, props, turn, true).then(() => {}),
          () => {},
        );
      }
      await batches.flush();
    }
  }

  /**
   * member `m`'s count in its object `o`, in the source's copy alone (`counts.instanceCounts`): the merged object reads
   * a paged source's counts from it, not its members' cells (thousands of them a step, a cell's box each)
   */
  function setMemberCount(o: StoreObject, m: number, count: number) {
    if (o.counts[m] === count) return;
    o.counts[m] = count;
    o.countedMembers.add(m);
  }

  /**
   * the pools laid out for the store's members and room: the objects made again (dropped, made as their members are
   * filled: `objectOf`). Room for every target of the list's catalog (a slot list's `targetInfo`: its tile set's, all
   * of them): laid out once, not again as tiles bring targets (an object's layers all uploaded again each time)
   */
  function layoutPools(targetCount: number) {
    dropObjects();
    let any = false;
    for (let m = 0; m < store.pool.count && !any; ++m) any = store.pool.targets[m] >= 0;
    if (!any) return;
    capacity = Math.max(MinPoolMembers, Math.ceil(store.pool.count * PoolHeadroom), targetCount + 1);
    poolTargets = new Array<number>(capacity).fill(-1);
    poolMapping += 1;
    memberObject = new Array<StoreObject | undefined>(capacity);
    storeCull = createStoreCull(capacity + 1);
    store.pool.capacity = capacity;
  }

  /** an object of the members merged as `like` (`key`): its pool the empty record's, none its member yet */
  function createObject(
    key: string,
    like: TargetMember,
    props: ParticleTargetRepresentationProps,
    companionOf?: StoreObject,
  ) {
    const { state } = like.renderObject;
    const type = like.renderObject.type as MergedType;
    // the shared values: a target member's without geometry, in cells of their own (the object's), the clip as drawn
    // now (its member's from when it was made, a cut moved since)
    const shared = createEmptyMergeMember(type, like.renderObject.values as unknown as MergeableValues);
    BaseGeometry.updateClip(shared as never, props.clip, true);
    // no groups nor colors by them of that member's: an empty record's, a pool of them each its part of merged layers
    ValueCell.update(shared.uGroupCount, 1);
    // nor sizes by them or by their types: a texel, not that member's in every record of the pool
    const { sizeType, tSize } = shared as unknown as SizeValues & { sizeType?: ValueCell<string> };
    if (sizeType?.ref.value === 'group' || sizeType?.ref.value === 'siteType')
      ValueCell.update(tSize, createDataArray(1, 4, Uint8Array));
    // nor the sites its sticks lie between (a group each)
    const { dCylinderSites, tSite } = shared as unknown as Partial<CylindersValues>;
    if (dCylinderSites?.ref.value) ValueCell.update(tSite!, createDataArray(1, 4, Int16Array));
    if ('tSiteColor' in shared) {
      Object.assign(shared, createSiteColorMemberValues());
      setMemberLevelColors(listLevels, shared);
    }
    // a color a member: the object's colors a table by segment, its members' all of one type from the start
    if (byMember) setMemberColor(shared, DefaultMemberColor);
    const { pool, fillKeys } = createRecordPool(type, shared, capacity + 1);
    const o: StoreObject = {
      key,
      type,
      companionOf,
      renderObject: undefined,
      pool,
      shared,
      fillKeys,
      materialId: like.renderObject.materialId,
      state,
      reaches: new Float32Array(pool.length).fill(-1),
      offsets: new Float32Array(pool.length * 3),
      counts: new Int32Array(pool.length),
      bounds: new Float64Array(pool.length * 4).fill(NaN),
      sphere: Sphere3D(),
      changedMembers: new Set(),
      countedMembers: new Set(),
      extras: new Map(),
      // the pages there are its too (an object made after them: its culler's boxes of their members)
      pending: { ...emptyChanges(), written: Array.from({ length: store.pageCount }, (_, p) => p) },
    };
    objects.push(o);
    objectsMade = true;
    return o;
  }

  /** the objects of `type` that draw the sides `values` do (`getDoubleSided`), in the same range */
  const objectsLike = (type: string, values: MergeableValues) =>
    objects.filter(
      (o) =>
        o.type === type &&
        !!getDoubleSided(o.shared) === !!getDoubleSided(values) &&
        getStoreObjectRange(o.shared as never) === getStoreObjectRange(values as never),
    );

  /**
   * the object `member` is drawn by: the one of its merge (`getStoreObjectKey`; a list with templates' one), made
   * where there is none; past the objects a type has at most of the sides and range it draws (`MaxStoreTypeObjects`)
   * the first of those (a tube at the object's grid; a member's stages its own whatever the object). A surface in the
   * vertex arena has one of its key whatever the limit: an object draws from its arena's buffers alone, another's draws
   * it from the wrong ones
   */
  function objectOf(member: TargetMember, props: ParticleTargetRepresentationProps) {
    const { type, values } = member.renderObject;
    const key = nestedList ? 'nested' : getStoreObjectKey(type, values as never);
    for (const o of objects) if (o.key === key) return o;
    const ofType = objectsLike(type, values as never);
    if (ofType.length < MaxStoreTypeObjects || type === 'texture-mesh') return createObject(key, member, props);
    return ofType[0];
  }

  /** member `m` no more `o`'s (its target another object's now): the empty record again, none of its instances */
  function clearMember(o: StoreObject, m: number) {
    fillMergeRecord(o.pool[m], o.shared, o.fillKeys);
    ValueCell.update(o.pool[m].boundingSphere, NoBounds);
    o.renderObject?.merged.replaceGeometry(m);
    o.changedMembers.add(m);
    o.reaches[m] = -1;
    storeCull.reaches[m] = -1;
    setMemberCount(o, m, 0);
  }

  /**
   * the objects' spheres (their last member's): where the list's slots' particles all are (a tile set's,
   * `ParticlePages.sphere`: the same from the first step, the camera reset to the whole), else the list's particles'
   * (`Particle.getBoundary`: a slot list's of its pages', each cached on its page's list), padded by an object's
   * largest reach. Not the store pages' boxes' union box's sphere: a round cell's tiles' box has corners √3 as far as
   * its surface, a page's box a whole tile where its particles fill a part
   */
  function setObjectBounds(list: ParticleList) {
    const sphere = list.pages?.sphere ?? Particle.getBoundary(list).sphere;
    if (!(sphere.radius >= 0) || ParticleSlots.getLiveCount(list) === 0) return;
    // a coarse sample's instances drawn larger (`ParticleList.scale`); not by a template's coarse levels' (`coarse`:
    // drawn by far copies alone, up to 63 times larger: a sphere half again too large), a far copy's at its edge past
    // it by a little
    let scale = 0;
    for (const block of store.blockList) if (!coarse.has(block.key)) scale = Math.max(scale, block.maxScale);
    for (const o of objects) {
      let reach = 0;
      for (let m = 0; m < o.reaches.length; ++m) reach = Math.max(reach, o.reaches[m]);
      const last = o.pool.length - 1;
      Sphere3D.copy(o.sphere, sphere);
      o.sphere.radius += reach * (scale || store.maxScale);
      // placed: what fits the camera reads it, what culls and draws it the transient transform after it
      // (`getDrawnBoundingSphere`)
      if (!Mat4.isIdentity(placement)) Sphere3D.transform(o.sphere, o.sphere, placement);
      const at = last * 4;
      const b = o.bounds;
      const c = o.sphere.center;
      if (b[at] === c[0] && b[at + 1] === c[1] && b[at + 2] === c[2] && b[at + 3] === o.sphere.radius) continue;
      b[at] = c[0];
      b[at + 1] = c[1];
      b[at + 2] = c[2];
      b[at + 3] = o.sphere.radius;
      ValueCell.update(o.pool[last].boundingSphere, Sphere3D.clone(o.sphere));
      o.countedMembers.add(last);
    }
  }

  /**
   * the objects placed (`setTransform`): an object's `uObjectTransform` the transient transform after the placement
   * (what the vertex stages, the cull and the sphere raster apply), its placement on it (`objectPlacement`)
   */
  function placeObjects() {
    const transform = Mat4.mul(tmpTransform, preview, placement);
    for (const o of objects) {
      if (!o.renderObject) continue;
      const values = o.renderObject.values as unknown as {
        uObjectTransform: ValueCell<Mat4>;
        objectPlacement: ValueCell<Mat4>;
      };
      const drawn = values.uObjectTransform;
      if (!Mat4.areEqual(values.objectPlacement.ref.value, placement, 0)) {
        ValueCell.update(values.objectPlacement, Mat4.copy(values.objectPlacement.ref.value, placement));
      }
      if (!Mat4.areEqual(drawn.ref.value, transform, 0)) ValueCell.update(drawn, Mat4.copy(drawn.ref.value, transform));
    }
  }

  /**
   * the layers for the store's pages; `kept`: its pages where they were, what the layers hold kept (the pages written
   * after). Why: a page more than a list given whole has room for cleared every marker, and wrote every particle's
   * color again
   */
  function ensureLayers(kept: boolean) {
    const capacity = store.pageCapacity * StorePageSize;
    const make = (cell: ValueCell<DataArray<Uint8Array>>, count: number, itemSize: number, keep: boolean) => {
      // a page's colors are written with it
      if (keep) TextureChanges.grow(cell, count, itemSize, []);
      else ValueCell.update(cell, { ...createDataArray(count, itemSize, Uint8Array), hasRoom: true });
    };
    if (!byMember && colors.ref.value.count < capacity) make(colors, capacity, 4, kept);
    // a texel a level of a particle: made again where the levels are others, let go without any
    const stride = listLevels.copy.length;
    if (stride !== copyStride || copyColors.ref.value.count < capacity * stride) {
      make(copyColors, Math.max(1, capacity * stride), 4, kept && stride === copyStride);
      copyStride = stride;
    }
    layoutMarkers(capacity, kept);
  }

  /**
   * the tiles the store's occluder grid is of (`setOccluderGrid`: on each of its objects: what the store hides
   * where they draw it, `getSceneOccluder`), and the grid of them (none: none)
   */
  let occluderTiles: ArrayLike<number> | undefined;
  let occluderSet = false;
  /** the times layers were given (`setLayers`): given while an update runs, they may be of its list, not known yet */
  let layersGiven = 0;
  let occluder:
    | { readonly set: ParticleTileSet; readonly grid: ParticleDensityGrid; readonly tiles: ArrayLike<number> }
    | undefined;

  async function update(
    ctx: VisualContext,
    next: ParticleList,
    theme: Theme,
    props: ParticleTargetRepresentationProps,
    reset = true,
    before?: TargetSlotsObject,
  ) {
    try {
      return await updateStore(ctx, next, theme, props, reset, before);
    } finally {
      // an update that threw: its theme and props no member's made after it, a member dropped after it returned at
      // once (what it retired is returned by the next update: the records may draw it still)
      updating = undefined;
    }
  }

  async function updateStore(
    ctx: VisualContext,
    next: ParticleList,
    theme: Theme,
    props: ParticleTargetRepresentationProps,
    canReset: boolean,
    before: TargetSlotsObject | undefined,
  ) {
    // a list with templates: its targets by the flattened list's ids (its templates' moved past the top list's), what
    // its themes and members are keyed by
    membersMade = 0;
    objectsMade = false;
    updating = { theme, props, before };
    const layersBefore = layersGiven;
    const nested = ParticleNesting.hasTemplates(next);
    const targets = nested
      ? (ParticleNesting.getIdSpace(next).targetMapping as ReadonlyMap<number, ParticleTarget>)
      : (next.targetMapping ?? new Map<number, ParticleTarget>());
    // the budget read by the culler each cull (`maxInstances`): no page or member of it, none made again
    const propsChanged =
      !currentProps ||
      !PD.areEqual(ParticleTargetRepresentationParams, currentProps, {
        ...props,
        maxParticles: currentProps.maxParticles,
      });
    const sizeChanged = !currentTheme || !SizeTheme.areEqual(theme.size, currentTheme.size);
    const colorChanged = !currentTheme || !ColorTheme.areEqual(theme.color, currentTheme.color);
    // known ids given other targets: their members replaced in place where the store draws them as before (a list
    // with templates: its templates' copies composed with their targets, all made again)
    const changedTargets = currentTargets ? getChangedTargets(currentTargets, targets) : [];
    // the first grid of the list's surfaces' levels another (sites gained): the levels of all of them others
    const first = getTargetLodFirst(props, targets);
    const ofVolumes = getVolumeTargetLod(props, targets);
    const lodFirstChanged = first !== lodFirst || !ofVolumes !== !volumeLod;
    lodFirst = first;
    volumeLod = ofVolumes;
    const kept = !propsChanged && !sizeChanged && !lodFirstChanged && !!currentTargets;
    const replaced =
      kept && changedTargets.length > 0 && !nested && replacesInPlace(changedTargets, targets, props)
        ? new Set(changedTargets)
        : undefined;
    // a list with templates where it had none, or the other way (what the store draws of it another): all made again
    const nestedChanged = nested !== nestedList;
    nestedList = nested;
    // a slot list of no pages (an empty view) keeps the levels, as the mode of its colors below
    const isEmptyView = next.pages?.pages.length === 0;
    const levels =
      isEmptyView && kept
        ? listLevels
        : getListLevels(props.structure as Partial<ColorLevelsProps>, theme.color as ColorTheme<any>);
    const levelsChanged = !areListLevelsEqual(levels, listLevels);
    // other counts of them (a level now a copy's, or none of the list's): the members' defines others
    const levelCountsChanged =
      levels.target.length !== listLevels.target.length ||
      levels.copy.length !== listLevels.copy.length ||
      // as many, but others by copy (another list's): the members' places of them others
      levels.target.some((l, i) => l.theme.factory !== listLevels.target[i].theme.factory);
    const newMembers = !kept || nestedChanged || levelCountsChanged || (changedTargets.length > 0 && !replaced);
    // an id mapped now that was not: a retargeted page's particles of it have no run in its block, written again
    const gainedTargets = !!currentTargets && hasNewTargets(currentTargets, targets);
    // the same colors and by member before: the targets new since alone asked (a step's view: thousands of targets)
    const known = !colorChanged && byMember && !newMembers ? currentTargets : undefined;
    // a slot list of no pages (an empty view) keeps the mode: its theme colors no target, made again for the next
    const memberColors = isEmptyView ? byMember : isByMember(theme, targets, known, replaced);
    const modeChanged = memberColors !== byMember;
    // the same pages again (a theme, props or clipping changed): no page changed, not all of them written again
    const changes =
      !newMembers && !modeChanged && list
        ? list.pages && list.pages === next.pages
          ? { from: list.pages, added: [], removed: [], posed: [], retargeted: [] }
          : ParticleSlots.getChanges(list, next)
        : undefined;
    if (!canReset && objects.some((o) => o.renderObject)) {
      if (
        !changes ||
        outgrowsPools(store, capacity, changes, targets, placementOf(targets, props).accepts, gainedTargets)
      )
        return false;
    }
    byMember = memberColors;
    listLevels = levels;
    /** the targets whose sticks were made before (or found to be none): made again with them, as off the store */
    let sticksBefore: number[] = [];
    if (newMembers) {
      for (const member of byTarget.values()) retire(member);
      byTarget = new Map();
      acceptedByTarget = new Map();
      surfaceLevels.clear();
      sticksBefore = sticks.getMade();
      sticks.clear();
    }
    // all made again (its pages, members and object): counted in timing mode, a cost of every page's
    if (!changes) UserTiming.span('store: reset', () => reset(next, nested, targets));

    const placement = placementOf(targets, props);
    const written: StoreBlock[] = [];
    const add = (page: ParticlePage) => {
      pages.set(page.start, page);
      // its box where known (a tile's list: its bounds from the tiling's pass), not a pass over its words
      const known = page.list._propertyData[Particle.BoundaryDescriptor.name] as Boundary | undefined;
      written.push(store.add(page.start, page.list, page.start, placement, known?.box));
    };
    UserTiming.span('store: pages', () => {
      // a replaced target's member filled again (`poolTargets` its no more, a free member's at its return); where its
      // center moved, the blocks holding it written again (their poses composed with the center)
      const recentered = new Set<number>();
      if (changes && replaced) {
        const moved = new Set<number>();
        for (const t of replaced) if (store.pool.renew(t, placement.centerOf)) moved.add(store.pool.get(t));
        for (let m = 0; m < poolTargets.length; ++m) if (replaced.has(poolTargets[m])) poolTargets[m] = -1;
        poolMapping += 1;
        if (moved.size > 0) {
          for (const block of store.blockList) {
            for (let i = 0; i < block.members.length; i += 2) {
              if (!moved.has(block.members[i])) continue;
              recentered.add(block.key);
              break;
            }
          }
        }
      }
      if (changes) {
        for (const p of changes.removed) {
          store.remove(p.start);
          pages.delete(p.start);
        }
        for (const p of changes.posed) {
          store.remove(p.start);
          add(p);
        }
        for (const p of changes.added) add(p);
        // other targets alone (`Particle.withTargets`): its slots, poses and target ids the same, its block kept where no
        // id is newly mapped (else written again, as posed); a known target given another `ParticleTarget` replaced
        // above (its member, its blocks where its center moved) or all made again
        for (const p of changes.retargeted) {
          if (gainedTargets) {
            store.remove(p.start);
            add(p);
          } else {
            pages.set(p.start, p);
          }
        }
        if (recentered.size > 0) {
          for (const block of written) recentered.delete(block.key);
          for (const key of recentered) {
            if (!store.getBlock(key)) continue;
            store.remove(key);
            add(pages.get(key)!);
          }
        }
      } else if (nested) {
        addNested(next, placement, written);
      }
    });
    if (!changes && !nested) {
      // all written (the first update, a reset): nothing of the store drawn, a yield between its pages
      // (`particle-store.md` §2)
      const all: ParticlePage[] = [];
      ParticleSlots.forEachPage(next, (p) => all.push(p));
      for (let k = 0; k < all.length; ++k) {
        if (k > 0) await yieldTo(ctx, 'Writing particle pages', k, all.length);
        UserTiming.span('store: pages', () => add(all[k]));
      }
    }
    const storeChanges = store.takeChanges();

    // the pools: laid out where the store's members are more (the objects made again); a member filled where the
    // store gave it another target (its geometry allocated again, `Merged.replaceGeometry`), in the object of its
    // merge (made where it is the first of it)
    const poolMade = capacity === 0 || store.pool.count > capacity;
    const targetCount = nested ? ParticleNesting.getIdSpace(next).targetInfo.size : (next.targetInfo?.size ?? 0);
    if (poolMade) layoutPools(targetCount);
    await makeMembers(ctx, targets, theme, props);
    for (const t of sticksBefore) {
      const target = targets.get(t);
      if (!target || store.pool.get(t) < 0 || nested || props.structure.type !== 'ball-and-stick') continue;
      if ((target.kind === 'structure' || target.kind === 'sites') && hasTargetAtoms(target))
        sticks.set(t, await makeSticks(ctx, target, theme, props));
    }
    for (let m = 0; m < store.pool.count; ++m) {
      const t = store.pool.targets[m];
      if (t < 0 || poolTargets[m] === t) continue;
      const member = await getMember(ctx, t, targets, theme, props);
      setBalls(t);
      const o = objectOf(member, props);
      clearExtras(m);
      const before = memberObject[m];
      if (before && before !== o) clearMember(before, m);
      memberObject[m] = o;
      const memberValues = member.renderObject.values as unknown as MergeableValues;
      const values = o.pool[m];
      UserTiming.span('store: fill member', () => fillMergeRecord(values, memberValues, o.fillKeys));
      if (byMember) setMemberColor(values, (theme.color as ColorTheme<any>).targetColor!(t)!);
      setMemberLevelColors(listLevels, values, t);
      // a member's bounds none of its own: the object's the last member's
      ValueCell.update(values.boundingSphere, NoBounds);
      poolTargets[m] = t;
      poolMapping += 1;
      UserTiming.span('store: replace geometry', () => o.renderObject?.merged.replaceGeometry(m));
      o.changedMembers.add(m);
      storeChanges.members.add(m);
      // a pose places the geometry's point x at p + R (x - c): within |C - c| + r of its particle
      const ibs = values.invariantBoundingSphere.ref.value;
      Vec3.sub(tmpOffset, ibs.center, ParticleTarget.getCenter(targets.get(t)!) ?? Origin);
      Vec3.toArray(tmpOffset, o.offsets, m * 3);
      o.reaches[m] = Vec3.magnitude(tmpOffset) + ibs.radius;
      storeCull.reaches[m] = o.reaches[m];
      // its sticks made before (its blocks let go and written again)
      if (sticks.has(t)) fillSticks(m, props);
    }
    refreshArena();
    UserTiming.span('store: members', () => {
      // the store's changes every object's culler's (one made by this update its first sync's: every page)
      for (const o of [...objects, storeCull]) {
        // appended one by one: a spread of a store's every page (a reset of a large view) is past the arguments' limit
        arrayExtend(o.pending.written, storeChanges.written);
        arrayExtend(o.pending.released, storeChanges.released);
        arrayExtend(o.pending.copies, storeChanges.copies);
        o.pending.grown = o.pending.grown || storeChanges.grown;
        for (const m of storeChanges.members) o.pending.members.add(m);
      }
      for (const m of storeChanges.members) {
        const o = m < capacity ? memberObject[m] : undefined;
        if (!o) continue;
        setMemberCount(o, m, m < store.pool.count ? store.pool.counts[m] : 0);
        if (o.type === 'texture-mesh' || o.type === 'spheres' || o.type === 'mesh')
          for (const x of objects) if (x.extras.has(m)) setMemberCount(x, m, o.counts[m]);
      }
      setObjectBounds(next);
    });

    // colors by member: the theme's changed, every member's again (its segment's texel)
    const memberColorsChanged = byMember && colorChanged;
    const memberLevelsChanged = levelsChanged && levels.target.length > 0;
    if ((memberColorsChanged || memberLevelsChanged) && changes) {
      const setColors = (record: MergeRecord, t: number) => {
        if (memberColorsChanged) setMemberColor(record, (theme.color as ColorTheme<any>).targetColor!(t)!);
        if (memberLevelsChanged) setMemberLevelColors(listLevels, record, t);
      };
      for (let m = 0; m < store.pool.count; ++m) {
        const t = poolTargets[m];
        const o = memberObject[m];
        if (t < 0 || !o) continue;
        setColors(o.pool[m], t);
        o.changedMembers.add(m);
        for (const x of objects) {
          if (!x.extras.has(m)) continue;
          setColors(x.pool[m], t);
          x.changedMembers.add(m);
        }
      }
    }

    // the layers: all where the store is made again or the theme changed, else the pages written; colors by member
    // none. The markers all cleared where it is made again, else those of the pages written (a store page's texels
    // another tile's before, marked or not): a theme changed, or a store grown, keeps what is marked
    const all = !changes;
    ensureLayers(!all);
    UserTiming.span('store: colors', () => {
      const write = (cell: typeof colors, themes: readonly ColorTheme<any>[], whole: boolean) => {
        if (themes.length === 0) return;
        if (whole) writeColors(cell, themes, store.blockList, true);
        else if (written.length > 0) writeColors(cell, themes, written, false);
      };
      if (!byMember) write(colors, [theme.color as ColorTheme<any>], all || colorChanged);
      write(
        copyColors,
        levels.copy.map((l) => l.theme),
        all || levelsChanged,
      );
      releaseColors();
    });
    // the copies' markers cleared with the store's, and where its templates or their copies changed
    if (all || storeChanges.copies.length > 0 || written.some((b) => b.template)) layoutCopyMarkers();
    if (!all && written.length > 0 && storeCells.markerStatus.ref.value !== 0) {
      const writtenRanges: number[] = [];
      for (const block of written) pushBlockRanges(block, writtenRanges);
      const array = markers.ref.value.array;
      for (let k = 0; k < writtenRanges.length; k += 2) {
        addMarkedCount(-getMarkedCount(array, writtenRanges[k], writtenRanges[k + 1]));
        array.fill(0, writtenRanges[k], writtenRanges[k + 1]);
      }
      setStoreMarkers();
      TextureChanges.update(markers, writtenRanges);
    }
    // the copies' markers laid out again (cleared) or the store's changed
    setObjectMarkers(false);

    makeRenderObjects();
    // what its shown tiles hide (their opacities): the depth pyramid primed from it (`HiZPass.setOccluder`); a view's
    // step the last grid updated in place by the tiles it added and let go, not made again
    const view = isTargetOccluderOff(props) ? undefined : ParticleTileView.of(next);
    if (objects.length > 0 && (view?.tiles !== occluderTiles || !occluderSet)) {
      occluderTiles = view?.tiles;
      occluderSet = true;
      const last = occluder?.set === view?.set ? occluder : undefined;
      const grid = view
        ? UserTiming.span('store: occluder', () => ParticleTileOpaque.updateDensityGrid(view.set, view.tiles, last))
        : undefined;
      occluder = view && grid ? { set: view.set, grid, tiles: view.tiles } : undefined;
    }
    // on every object, one made since too
    for (const o of objects) if (o.renderObject) setOccluderGrid(o.renderObject.state, occluder?.grid);

    if (!changes || !list) slotVersions = new WeakSet();
    else if (next.pages) slotVersions.add(list);
    list = next;
    currentTheme = theme;
    currentProps = { ...props };
    updating = undefined;
    currentTargets = targets;
    membersVersion += 1;
    releaseRetired();
    // the layers on the store's texels as now laid out: all where laid out again, its templates or their copies
    // changed (the copies' own too) or layers were given meanwhile, else the pages written alone (the others' texels
    // at the same store indices)
    if (StoreLayers.some((l) => (layerState[l.key]?.layers.length ?? 0) > 0)) {
      const relaid =
        all ||
        objectsMade ||
        layersGiven !== layersBefore ||
        storeChanges.copies.length > 0 ||
        written.some((b) => b.template);
      if (relaid) applyLayers(layerState);
      else if (written.length > 0) {
        const writtenRanges: number[] = [];
        for (const block of written) pushBlockRanges(block, writtenRanges);
        applyLayers(layerState, writtenRanges);
      }
    }
    return true;
  }

  /**
   * A list with templates in the store: its leaves a block (its key and slots 0, its particles' as a flat list's; its
   * copies' particles in no run), each template a block of its leaf list (`ParticleNesting.getLeafList`: its targets in
   * the flattened list's ids, a key below 0 a template, its pages drawn by its copies) and its copies (their top
   * particles' poses about the template's center: `ParticleTarget.getCenter`, the template's boundary's by default)
   */
  function addNested(next: ParticleList, placement: StorePlacement, written: StoreBlock[]) {
    // its leaves by the flattened list's tables (its themes'), its copies' particles of no target drawn
    const top: ParticlePage = { start: 0, list: ParticleNesting.getTopList(next) };
    // the store's format of all its lists (the top list's first: without rotations where its templates have them)
    const templates = [...ParticleNesting.getIdSpace(next).moves.keys()];
    store.format ??= getStoreFormatOf([top.list, ...templates]);
    pages.set(0, top);
    written.push(store.add(0, top.list, 0, placement));
    const p = Vec3();
    const q = Quat();
    let k = 0;
    for (const template of ParticleNesting.getIdSpace(next).moves.keys()) {
      const key = -++k;
      const leaves = ParticleNesting.getLeafList(next, template);
      pages.set(key, { start: 0, list: leaves });
      templateLists.set(key, template);
      written.push(store.add(key, leaves, 0, placement, undefined, true));
      const tops = Int32Array.from(ParticleNesting.getCopiesOf(next, template));
      const poses = new Float32Array(tops.length * CopyPoseFloats);
      let center: Vec3 | undefined;
      for (let c = 0; c < tops.length; ++c) {
        const t = tops[c];
        center = ParticleTarget.getCenter(ParticleNesting.getTemplate(next, ParticleValues.get(next.targets, t))!)!;
        GridPositions.get(next.coordinates, t, p);
        ParticleRotations.get(next.rotations, t, q);
        writeCopyPose(poses, c * CopyPoseFloats, p, q, center);
      }
      // its coarse levels each a template block of the same copies, a copy drawn at one by its distance: what picks
      // it its center and its particles' spacing (the cube root of its bounding sphere's volume a particle: a flat
      // template's too, its box of no volume)
      const levels = ParticleNesting.getTemplateLevels(next, template);
      // the template's own (its leaves its positions: cached on it, as its center's), not the leaf list's (a pass)
      const bounds = Particle.getBoundary(template).sphere;
      const r = bounds.radius;
      const spacing = Math.cbrt(((4 / 3) * Math.PI * r * r * r) / Math.max(1, leaves.count));
      // its sphere about its center (where a copy places it): a copy out of view culled whole
      const radius = r + (center ? Vec3.distance(bounds.center, center) : 0);
      const of = { tops, poses, levels: levels.length, center, spacing, radius };
      store.setCopies(key, { ...of, level: 0 });
      for (const l of levels) {
        const levelKey = -++k;
        pages.set(levelKey, { start: 0, list: l.list });
        coarse.set(levelKey, { of: key, indices: l.indices });
        written.push(store.add(levelKey, l.list, 0, placement, undefined, true));
        store.setCopies(levelKey, { ...of, level: l.level });
      }
    }
  }

  return {
    get renderObjects() {
      const drawn: MergedGraphicsRenderObject[] = [];
      for (const o of objects) if (o.renderObject) drawn.push(o.renderObject);
      return drawn;
    },
    get store() {
      return store;
    },
    update,
    graphics,
    getDrawnSurfaces: (id, target) => (currentTargets?.get(id) === target ? surfaceLevels.getDrawn(id) : undefined),
    applyState(apply) {
      for (const o of objects) if (o.renderObject) apply(o.renderObject);
    },
    setTransform(transform, transient) {
      const placed = !Mat4.areEqual(placement, transform, 0);
      Mat4.copy(placement, transform);
      Mat4.copy(preview, transient);
      ValueCell.update(previewCell, preview);
      if (placed) membersVersion += 1;
      placeObjects();
      // their bounds placed again (the last members': read at the objects' next sync)
      if (placed && list) setObjectBounds(list);
    },
    updateClip(clip) {
      // the objects' alone (what draws and what the culls read; an object's clip cells the shared values'): the
      // members' records have none
      for (const o of objects) if (o.renderObject) BaseGeometry.updateClip(o.renderObject.values as never, clip);
      // the next full update's props compared with this clip: not changed props, no reset
      if (currentProps) currentProps = { ...currentProps, clip };
    },
    getLoci,
    mark,
    setLayers(given) {
      membersVersion += 1;
      layersGiven += 1;
      setLayers(given);
    },
    setLevelsHeld(held) {
      surfaceLevels.setHeld(held);
      sticks.setHeld(held);
    },
    destroy() {
      disposed = true;
      surfaceLevels.dispose();
      sticks.dispose();
      unsubscribeArena?.();
      reset();
      releaseRetired();
      for (const member of byTarget.values()) retire(member);
      byTarget = new Map();
      acceptedByTarget = new Map();
      list = undefined;
      currentTheme = undefined;
      currentProps = undefined;
      currentTargets = undefined;
    },
  };
}
