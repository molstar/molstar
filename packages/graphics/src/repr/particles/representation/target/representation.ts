/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expectVertexArenaSurfaces } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { createRetired, createTargetBatches } from './target-batches.js';
import { fitSurfaceLevels, getTargetSurfaceFit, OctahedraBatch } from './surface-levels.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  Representation,
  type RepresentationContext,
  type RepresentationParamsGetter,
  type RepresentationProvider,
} from '../../../representation.js';
import {
  type ParticleList,
  Particle,
  type ParticleTarget,
  getParticleTargetGroups,
} from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { Theme } from '@molstar/graphics/theme/theme';
import { type GraphicsRenderObject, getNextMaterialId, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { Subject } from 'rxjs';
import { type RuntimeContext, Task } from '@molstar/core/task';
import { type Loci as ModelLoci, EmptyLoci, isEveryLoci } from '@molstar/model/model/loci';
import { ValueCell } from '@molstar/core/util/value-cell';
import { createTemplateCopyLayers } from './copy-layers.js';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import type { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { OrderedSet } from '@molstar/core/data/int';
import { mergeRenderObjectsByType, type MergeableEntry, type MergedEntry } from '../../../merged.js';
import { createLevelsOnDemand } from '../../../levels-on-demand.js';
import { createMarkHistory } from '../../../mark-history.js';
import {
  getSurfaceLevelCost,
  getSurfaceViewLevels,
  SurfaceLevels,
} from '../../../structure/visual/util/surface-levels.js';
import type { GaussianSurfaceTargetProps } from './gaussian-surface.js';
import {
  getSurfaceTargetGpuFinest,
  getSurfaceTargetGpuLevelGrids,
  getSurfaceTargetGpuLevels,
  type SurfaceTargetGpuLevelProps,
} from './surface-gpu-levels.js';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { Visual } from '../../../visual.js';
import { getListLodMemory, getVolumeTargetLod } from './params.js';
import { getMaxParticleRadius } from './particle-transform.js';
import { canCullOnGpu } from '@molstar/graphics/gl/renderable/merged';
import {
  ParticleTargetRepresentationParams,
  type ParticleTargetRepresentationProps,
  createTargetVisual,
  createParticleTargetPropsProvider,
  getTargetLodFirst,
  type ParticleTargetProps,
  type TargetVisual,
  isTargetOccluder,
  isTargetOccluderOff,
} from './common.js';
import {
  destroyTargetGeometry,
  getTargetGeometryChoice,
  isFarOnlyTarget,
  isGpuSurfaceChoice,
  TargetFarOnly,
} from './geometry.js';
import { mapTargetLayers, type TargetLayers } from './layers.js';
import { setColorThemeList } from './list-levels.js';
import type { SignatureContext } from '../../../signatures.js';
import { createResidentSurfaceLevels } from './resident-levels.js';
import {
  getParticleTargetParams,
  getParticleTargetSignatures,
  getSlotsTheme,
  hasUnreadTemplates,
} from './representation-support.js';
import { createTargetNearSlots } from './representation-near.js';
import { FarMakeAhead, getFarProps } from './far-levels.js';
import { isNearGroup } from './near-chunks.js';
import { createTargetFarStage, FarGroup } from './representation-far.js';
import { BallsGroup, createTargetSticksStage, isSticksGroup } from './representation-sticks.js';
import { createTargetLoci } from './representation-loci.js';
import { createTargetViewWants, ResidentGroup } from './representation-wants.js';
import {
  applyState,
  type ExpandedVisual,
  getStateLayers,
  type LeveledTarget,
  type LevelWants,
  type TargetEntry,
} from './representation-entries.js';
import { createTargetPagedObject } from './paged.js';
import { getTargetGpuCulling } from './particle-transform.js';
import type { TargetSlotsObject } from './paged-object.js';
import { isNestedPagedDrawable, isPagedDrawable } from './paged-targets.js';
import {
  canExpandTemplates,
  createExpandedMarkerState,
  createTemplateCopyMarkers,
  getLevelLoci,
  getTemplateCopies,
  getTemplateWideLocals,
  getTemplates,
  setExpansionLayers,
  setTargetExpansion,
  type TemplateCopies,
} from './expanded.js';
import { getCopyBlockBudget } from './copy-markers.js';
import { ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { ParticleTileDrawings } from '@molstar/model/model/particles/particle-tile-drawings';
import { ParticleTileView } from '@molstar/model/model/particles/particle-tile-view';
import { ParticleTiles } from '@molstar/model/model/particles/particle-tiles';
import { ParticleDensityGrid } from '@molstar/model/model/particles/particle-tile-opaque';
import {
  type OccluderGrid,
  setOccluderContent,
  setOccluderGrid,
  usesOccluderGrid,
} from '@molstar/graphics/gl/occluder-grid';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';

export { ParticleTargetRepresentationParams };

/** The levels a view tells a GPU surface's targets by (`getSurfaceViewLevels`'s), the octahedron's last */
function withFarLevel(levels: LodLevelsValue | undefined) {
  if (!levels) return undefined;
  const value = [...levels.map((l) => [...l]), [Infinity, Infinity, 0, 1, 1, 0]] as unknown as LodLevelsValue[0][];
  return Object.assign(value, { pixelSize: levels.pixelSize, ranges: true, fade: 0 }) as LodLevelsValue;
}

/** a template's coarse level's visual of a target keyed by its id plus the level times this (`updateExpanded`) */
const CoarseLevelKeys = 2 ** 32;
export type { ParticleTargetRepresentationProps };

export interface ParticleTargetRepresentation extends Representation<ParticleList, ParticleTargetRepresentationParams> {
  /**
   * While held no level of detail is made, made again about a view or let go (a host's: no work of the levels' in a
   * move it paces itself); what is made draws on, a coarser level where a finer one is missing
   * (`levels-of-detail.md §3`). Released: made as the view wants it then
   */
  setLevelsHeld(held: boolean): void;
}

export type ParticleTargetRepresentationProvider<Id extends string = string> = RepresentationProvider<
  ParticleList,
  ParticleTargetRepresentationParams,
  Representation.State,
  Id
>;

export function ParticleTargetRepresentation(
  ctx: RepresentationContext,
  getParams: RepresentationParamsGetter<ParticleList, ParticleTargetRepresentationParams>,
): ParticleTargetRepresentation {
  let { graphics } = ctx;
  const updated = new Subject<number>();
  const geometryState = new Representation.GeometryState();
  const renderObjects: GraphicsRenderObject[] = [];
  const _state = Representation.createState();
  // a color theme of its own: its list is known by it (`setColorThemeList`), the empty one is every representation's
  let _theme: Theme = { ...Theme.createEmpty(), color: { ...ColorTheme.Empty } };

  // shared across all target visuals of this representation so mergeable ones can actually be merged
  // (canMergeRenderObjects requires equal materialId; a per-visual id would never match)
  const materialId = getNextMaterialId();

  let version = 0;
  /** the list drawn: `_list` flattened (`ParticleNesting.flatten`), `_list` itself without templates */
  let _particles: ParticleList | undefined;
  /** the list given: its loci what the representation gives and marks (a list with templates' by path) */
  let _list: ParticleList | undefined;
  /**
   * an untiled list drawn by the store (`pageStore` on): its copy ordered by tile (`ParticleTiles.orderByTiles`), the
   * list drawn; its loci mapped to and from the given list's (`toDrawnLoci`, `toListLoci`)
   */
  let reordered: ParticleTiles.TileOrdered | undefined;
  /** an untiled list on the store not yet ordered by tile: ordered by the update's task (`createOrUpdate`) */
  let toOrder: ParticleList | undefined;
  /** the list drawn its copy ordered by tile (`ordered`), else as it is */
  function setReordered(ordered: ParticleTiles.TileOrdered | undefined) {
    if (ordered !== reordered) targetLoci.clearRank();
    reordered = ordered;
    if (ordered) _particles = ordered.list;
  }
  let _params: ParticleTargetRepresentationParams;
  let _props: ParticleTargetRepresentationProps;
  // Map from targetId → TargetVisual; re-used across updates.
  const targetVisuals = new Map<number, TargetVisual>();

  let mergedByType = new Map<string, MergedEntry<TargetVisual>>();

  /**
   * A flat list's targets whose surfaces are extracted on the GPU, in levels of detail that are visuals of their own
   * (`getSurfaceTargetGpuLevels`): the coarsest of every target (its visual by its id), a finer one of the
   * targets a view draws a copy of within its distances (keyed past the ids, `levelKey`), made as it does and let go
   * over the memory to keep (`createLevelsOnDemand`). A level's visuals merge with their level's alone; the coarsest's
   * merged objects' culls tell each target's level by its nearest copy in view (`getLevelWants`)
   */
  let levelCount = 1;
  /** the grids of the levels (Å), from the first its list has (`getTargetLodFirst`) */
  let levelGrids: readonly number[] = [];
  /** the targets in levels, by id: what a level's visual is made of */
  const leveled = new Map<number, LeveledTarget>();
  /** what the list's update draws but the finer levels' visuals, and those by their key */
  let baseEntries: TargetEntry[] = [];
  const levelEntries = new Map<number, TargetEntry>();
  /** the levels' ranges a target's level is told by */
  let viewLevels: LodLevelsValue | undefined;
  /** the targets' mapping the levels are held of */
  let levelMapping: unknown;
  /**
   * a target's levels as a view wants them (`MergedWants.memberLevels`): the grids' ranges ended at its far start
   * (its octahedron's, the coarsest level), made that much ahead (`FarMakeAhead`)
   */
  const levelsOf = new Map<number, LodLevelsValue>();
  function getMemberLevels(id: number) {
    let levels = levelsOf.get(id);
    if (levels || !viewLevels) return levels;
    const values = targetVisuals.get(id)?.renderObject?.values as { lodLevels?: ValueCell<LodLevelsValue> } | undefined;
    const own = values?.lodLevels?.ref.value;
    if (!own || own.length !== 2 || !own.own) return undefined;
    const far = own[1][0] * FarMakeAhead;
    const coarsest = viewLevels.length - 1;
    const value = viewLevels.map((e, j) =>
      j < coarsest ? [Math.min(e[0], far), Math.min(e[1], far), 0, 1, 1, 0] : [far, Infinity, 0, 1, 1, 0],
    ) as unknown as LodLevelsValue[0][];
    levels = Object.assign(value, { pixelSize: viewLevels.pixelSize, ranges: true, fade: 0 }) as LodLevelsValue;
    levelsOf.set(id, levels);
    return levels;
  }
  const residentRecords = ValueCell.create(0);
  /** a coarsest level's merged object's members told by a view, by the object's group */
  const levelWants = new Map<string, LevelWants>();
  /** the marks set, for the visuals a level is given later (made unmarked) */
  const levelMarks = createMarkHistory();
  let occluderGrid: OccluderGrid | undefined;
  let objectsChanged: (() => void) | undefined;
  let destroyed = false;
  const levelKey = (level: number, id: number) => id + (levelCount - 1 - level) * CoarseLevelKeys;
  const levelGroup = (level: number) => `L${level}`;
  const told = () => {
    if (objectsChanged) objectsChanged();
    else updated.next(version++);
  };

  /** the layers a visual of the drawn list takes of the state's (a flattened list's by its flat loci) */
  function toVisualLayers(layers: TargetLayers) {
    if (reordered) return mapTargetLayers(layers, targetLoci.toDrawnLoci);
    return _list !== _particles
      ? mapTargetLayers(layers, (loci) =>
          Particle.isLoci(loci) && loci.particles === _list ? ParticleNesting.toFlatLoci(loci) : loci,
        )
      : layers;
  }

  /** the level's merged objects culled again: their members' values written (which of a target's levels is drawn) */
  function levelWritten(level: number) {
    groupWritten(levelGroup(level));
  }
  function groupWritten(group: string) {
    const suffix = `|${group}`;
    for (const [key, entry] of mergedByType) {
      if (!key.endsWith(suffix)) continue;
      const drawCount = (entry.object.values as { drawCount?: ValueCell<number> }).drawCount;
      if (drawCount) ValueCell.update(drawCount, drawCount.ref.value);
    }
  }

  const near = createTargetNearSlots({
    targetVisuals,
    leveled,
    levelEntries,
    levelMarks,
    getGraphics: () => graphics,
    getTheme: () => _theme,
    getState: () => _state,
    getDrawn: () => drawn,
    isDestroyed: () => destroyed,
    isLevelsHeld: () => levelsHeld,
    getLevelCount: () => levelCount,
    getViewLevels: () => viewLevels,
    getOnDemand: () => onDemand,
    getMemberLevels,
    told,
    serialize: (task) => serialize(task),
    withClip,
    toVisualLayers,
    commitLevels,
  });
  /** nothing of the levels made (`setLevelsHeld`) */
  let levelsHeld = false;
  /** what is drawn told of the levels' visuals: others, or of other copies */
  function commitLevels() {
    updateRenderObjectList([...baseEntries, ...levelEntries.values()]);
    setRenderObjectOccluders();
    for (const e of baseEntries) geometryState.add(e.renderObject.id, e.visual.geometryVersion);
    for (const e of levelEntries.values()) geometryState.add(e.renderObject.id, e.visual.geometryVersion);
    geometryState.snapshot();
  }

  /**
   * A level's props with the clip of now: an update of the clip alone (`isClipOnly`) sets it on what is drawn, not in
   * the props the levels were made by, and a level made or made again later is of those
   */
  let clipped = new WeakMap<ParticleTargetProps, ParticleTargetProps>();
  let clippedBy: unknown;
  function withClip(props: ParticleTargetProps): ParticleTargetProps {
    const clip = _props.clip;
    if ((props as { clip?: unknown }).clip === clip) return props;
    if (clippedBy !== clip) {
      clipped = new WeakMap();
      clippedBy = clip;
    }
    let p = clipped.get(props);
    if (!p) {
      p = { ...props, clip } as ParticleTargetProps;
      clipped.set(props, p);
    }
    return p;
  }

  const onDemand = createLevelsOnDemand(SurfaceLevels, {
    coarsest: () => levelCount - 1,
    getValues: (level, id) =>
      targetVisuals.get(level === levelCount - 1 ? id : levelKey(level, id))?.renderObject?.values as
        | { readonly [k: string]: unknown }
        | undefined,
    getCost: (level) => getSurfaceLevelCost({ resolution: levelGrids[level] }),
    getMemory: () => getListLodMemory(_props, drawn?.targetMapping),
    getFinest: (id) => leveled.get(id)?.finest ?? levelCount - 1,
    async update(changed, added, runtime) {
      const list = drawn;
      if (!list || destroyed) return false;
      const layers = getStateLayers(_state);
      for (const { level, item } of added) {
        const info = leveled.get(item);
        if (!info) continue;
        const key = levelKey(level, item);
        let visual = targetVisuals.get(key);
        if (!visual) {
          visual = createTargetVisual(item, materialId, graphics);
          targetVisuals.set(key, visual);
        }
        const indices = near.getLevelIndices(list, item, level, info.indices);
        await visual.createOrUpdate(
          { graphics, runtime },
          _theme,
          withClip(info.props[level]),
          list,
          indices,
          info.target,
        );
        if (destroyed || drawn !== list) return false;
        const ro = visual.renderObject;
        if (!ro) continue;
        applyState(ro, _state);
        visual.setTransform(_state.transform);
        // made unmarked and without the state's layers
        levelMarks.replay((l, a) => visual.mark(l as ModelLoci, a));
        if (layers) visual.setLayers(toVisualLayers(layers));
        levelEntries.set(key, { visual, renderObject: ro, group: levelGroup(level), id: item, level });
      }
      for (const j of changed) {
        const held = new Set(onDemand.getHeld(j));
        for (const [key, e] of levelEntries) {
          if (e.level !== j || held.has(e.id)) continue;
          targetVisuals.get(key)?.destroy();
          targetVisuals.delete(key);
          levelEntries.delete(key);
        }
      }
      commitLevels();
      return true;
    },
    written: levelWritten,
    told,
    retell() {
      viewWants.clearLate();
      for (const wants of levelWants.values()) wants.version += 1;
      levelWritten(levelCount - 1);
      told();
    },
    run: (turn) => serialize(Task.create('ParticleTargetRepresentation levels', (runtime) => turn(runtime))).run(),
    isLive: () => !destroyed && !!drawn && levelCount > 1,
  });

  /** the targets whose surfaces are made on the GPU in levels one member of a merged object draws, each copy once */
  const resident = createResidentSurfaceLevels({
    getGraphics: () => graphics,
    getTheme: () => _theme,
    materialId,
    written() {
      groupWritten(ResidentGroup);
      told();
    },
    retire: (geometry) => retired.add(geometry),
    told() {
      for (const wants of levelWants.values()) wants.version += 1;
      groupWritten(ResidentGroup);
      told();
    },
    run: (turn) => serialize(Task.create('ParticleTargetRepresentation levels', (runtime) => turn(runtime))).run(),
    getMemory: () => getListLodMemory(_props, drawn?.targetMapping),
    isLive: () => !destroyed && !!drawn,
  });

  /** no target in levels: a list not drawn flat by its targets' visuals */
  function clearLevels() {
    levelCount = 1;
    onDemand.reset();
    onDemand.setCount(0);
    resident.clear();
    leveled.clear();
    levelEntries.clear();
    baseEntries = [];
    levelWants.clear();
    levelMarks.clear();
    viewLevels = undefined;
    near.clearNear();
    // what is still wanted of the list before: nothing made of it any more, among the next one's objects
    far.beginUpdate(undefined);
    sticks.beginUpdate(undefined);
  }
  /** whether visuals are made later of what is drawn: the marks kept for them */
  const keepsMarks = () => levelCount > 1 || far.hasFar() || sticks.targets.size > 0;

  const far = createTargetFarStage({
    materialId,
    targetVisuals,
    levelWants,
    levelMarks,
    getGraphics: () => graphics,
    getTheme: () => _theme,
    getProps: () => _props,
    getState: () => _state,
    getDrawn: () => drawn,
    isDestroyed: () => destroyed,
    getLevelCount: () => levelCount,
    getBaseEntries: () => baseEntries,
    setBaseEntries: (entries) => {
      baseEntries = entries;
    },
    getMergedByType: () => mergedByType,
    commitLevels,
    told,
    serialize: (task) => serialize(task),
    withClip,
    nearPad: near.nearPad,
    toVisualLayers,
  });

  const sticks = createTargetSticksStage({
    materialId,
    targetVisuals,
    levelWants,
    levelMarks,
    getGraphics: () => graphics,
    getTheme: () => _theme,
    getProps: () => _props,
    getState: () => _state,
    getDrawn: () => drawn,
    isDestroyed: () => destroyed,
    getLevelCount: () => levelCount,
    getBaseEntries: () => baseEntries,
    setBaseEntries: (entries) => {
      baseEntries = entries;
    },
    commitLevels,
    told,
    serialize: (task) => serialize(task),
    withClip,
    toVisualLayers,
  });

  const viewWants = createTargetViewWants({
    levelWants,
    levelsOf,
    residentRecords,
    onDemand,
    resident,
    near,
    far,
    sticks,
    getGraphics: () => graphics,
    getMemberLevels,
    getLevelCount: () => levelCount,
    getViewLevels: () => viewLevels,
    getLevelGroup: levelGroup,
    isDestroyed: () => destroyed,
    levelWritten,
    groupWritten,
    told,
  });
  /**
   * a list with templates drawn by its copies' poses (`expanded.ts`): the visuals of its templates' leaf targets, by
   * target id (the flattened list's), each its template and copies
   */
  const expandedVisuals = new Map<number, ExpandedVisual>();
  /** their copies' markers (a copy marked apart from the others), their objects' own marker state with them */
  const copyMarkers = createTemplateCopyMarkers(() => getCopyBlockBudget(graphics));
  const expandedMarkers = createExpandedMarkerState();
  /** their copies' own layers (a layer on a copy apart from the others) */
  const copyLayers = createTemplateCopyLayers(() => getCopyBlockBudget(graphics));
  /**
   * a slot list's object on GPU culling (`paged.ts`): its instances a page store's, culled and composed on the GPU,
   * updated by the list's changes
   */
  let slots: TargetSlotsObject | undefined;
  /** the one an update makes in its place, or in the visuals': what is set meanwhile its too */
  let makingSlots: TargetSlotsObject | undefined;
  let slotsVersion = 0;
  function createSlots() {
    const made = createTargetPagedObject(materialId, graphics, {
      told,
      objectsChanged() {
        if (slots !== made || destroyed) return;
        renderObjects.length = 0;
        made.applyState((ro) => applyState(ro, _state));
        for (const object of made.renderObjects) {
          renderObjects.push(object);
          geometryState.add(object.id, slotsVersion++);
        }
        geometryState.snapshot();
        told();
      },
      run: (turn) => serialize(Task.create('ParticleTargetRepresentation levels', (runtime) => turn(runtime))).run(),
    });
    // placed as the visuals are (particle-store.md §5): kept for its objects to come
    made.setTransform(_state.transform, _state.previewTransform);
    if (levelsHeld) made.setLevelsHeld(true);
    // the state's layers: applied by its update, as it lays out its texels
    const layers = getStateLayers(_state);
    if (layers) made.setLayers(reordered ? mapTargetLayers(layers, targetLoci.toDrawnLoci) : layers);
    return made;
  }
  /** no longer the list's once this returns, drawn till the update's objects are (nothing more made of its levels) */
  function retireSlots() {
    if (!slots) return;
    slots.setLevelsHeld(true);
    retired.add(slots);
    slots = undefined;
  }
  function retireVisuals() {
    for (const visual of targetVisuals.values()) visual.destroy(retired.add);
    targetVisuals.clear();
    expandedVisuals.clear();
    mergedByType.clear();
    clearLevels();
  }
  /** what the visuals draw: the list, or a slot list flattened where not culled on the GPU (its keys its slots) */
  let drawn: ParticleList | undefined;

  /** What the last full update built from: a later one changing the clip alone sets it on the visuals (`isClipOnly`) */
  let built: { particles: ParticleList; theme: Theme; props: ParticleTargetRepresentationProps } | undefined;

  /**
   * Whether the update to `_props` changes the clip alone, its defines kept: a clip object moved (a clipping gizmo's
   * drag), nothing to rebuild and nothing merged otherwise; every target's full update and the merge check are skipped
   */
  function isClipOnly() {
    // what is drawn: the targets' visuals, or the store's object (a slot list on the GPU)
    if (!built || built.particles !== _particles || built.theme !== _theme) return false;
    if (targetVisuals.size === 0 && !slots?.renderObjects.length) return false;
    const before = built.props;
    return BaseGeometry.isClipChangeOnly(_props, before) && BaseGeometry.isSameClipDefines(before.clip, _props.clip);
  }

  /**
   * what an update replaced: the targets' geometries of another kind or of targets gone, the store's object. No copy is
   * missing from a frame while a list is made otherwise
   */
  const retired = createRetired<Geometry | TargetSlotsObject>((r) => {
    if ('renderObjects' in r) r.destroy();
    else {
      destroyTargetGeometry(r);
      if (!destroyed) resident.roomMade();
    }
  });

  /** updates one after another, see `Representation.createUpdateQueue` */
  const serialize = Representation.createUpdateQueue();
  function createOrUpdate(props: Partial<ParticleTargetRepresentationProps> = {}, input?: ParticleList) {
    if (input) {
      _list = input;
      // a list with templates by its leaves' targets (`getThemeList`: no copy expanded)
      _params = getParams(ctx, ParticleNesting.hasTemplates(input) ? ParticleNesting.getThemeList(input) : input);
      if (!_props) _props = PD.getDefaultValues(_params);
    }
    // Quality-derived props are resolved per target (see `createParticleTargetPropsProvider`),
    // since each target has its own data and its own geometry params.
    Object.assign(_props, props);
    // a list with templates drawn by the store's object as it is where it draws its every leaf target (culled and
    // composed on the GPU, a template's particles once), else flattened (`ParticleNesting.flatten`, cached on it): its
    // copies expanded on the CPU only where drawn so; again with the props (a geometry the store does not draw)
    if (_list) {
      // drawn by its copies' poses where the vertex stage composes them (`expanded.ts`, WebGL2)
      // a template not read (a pack opened by range) without the GPU's cull: not flattened (its particles not there),
      // drawn as nothing by the task till it is read whole
      _particles =
        ParticleNesting.hasTemplates(_list) &&
        !(canCullOnGpu(graphics) && isNestedPagedDrawable(_list, _props, graphics)) &&
        !(!canCullOnGpu(graphics) && canExpandTemplates(graphics)) &&
        !hasUnreadTemplates(_list)
          ? ParticleNesting.flatten(_list)
          : _list;
      // an untiled list on the store: ordered by tile once (kept per list), as a pack written with tiles is; where
      // not yet, by the update's task (`toOrder`: seconds for millions of particles, the main thread let go between)
      const toBeOrdered =
        _particles === _list &&
        _props.pageStore === 'on' &&
        canCullOnGpu(graphics) &&
        !ParticleNesting.hasTemplates(_list) &&
        !_list.pages &&
        !ParticleTiles.getDirectory(_list) &&
        isPagedDrawable(_list, _props, graphics);
      const ordered = toBeOrdered ? ParticleTiles.getOrderedByTiles(_list) : undefined;
      toOrder = toBeOrdered && !ordered ? _list : undefined;
      setReordered(ordered);
      setColorThemeList(_theme.color, _list);
    }
    // how it draws a tile view (its clip objects, its opacity): what the view's picks go by, a moved cut too (a
    // clipping gizmo's drag updates the representation alone, not the state)
    ParticleTileDrawings.set(self, _particles, _props);

    if (isClipOnly()) {
      const clip = _props.clip;
      built!.props = { ..._props };
      return serialize(
        Task.create('ParticleTargetRepresentation clip', async () => {
          // what is drawn alone: a visual not merged, a merged object's first member (its clip cells the object's);
          // not the thousands of other members (not read while merged): a full update gives them the clip
          // (`BaseGeometry.updateValues`) before they are merged again
          const stored = slots?.renderObjects;
          for (const ro of renderObjects) {
            if (stored?.includes(ro as never)) continue;
            const values = isMergedRenderObject(ro) ? ro.shared : ro.values;
            BaseGeometry.updateClip(values as any, clip);
          }
          // the store's objects: their uniforms and their culls' clip, no page written again
          slots?.updateClip(clip);
          far.updateClip(clip);

          updated.next(version++);
        }),
      );
    }

    const task = Task.create('ParticleTargetRepresentation', async (runtime) => {
      if (toOrder) {
        const list = toOrder;
        const ordered = await ParticleTiles.orderByTilesAsync(list, runtime);
        // destroyed meanwhile, or another update's list since (that one's task orders it)
        if (destroyed || toOrder !== list) return;
        toOrder = undefined;
        setReordered(ordered);
        ParticleTileDrawings.set(self, _particles, _props);
      }
      if (!_particles) return;

      let particles = _particles;
      // a list with templates drawn as it is: by the store's object, or by its copies' poses (see `createOrUpdate`)
      const nested = ParticleNesting.hasTemplates(particles);
      const nestedPaged = nested && canCullOnGpu(graphics);
      // a tile-ordered list (a pack written with tiles) drawn whole as a slot list of all its tiles: a tile a range,
      // as a tile view draws them; not a target an index set (its particles a run a tile). Where its every target
      // is drawn as spheres, or by the store at all (`pageStore` on: an untiled list as its copy ordered by tile):
      // else by its targets' visuals, as a list by target (`isPagedDrawable`)
      if (!nested && !particles.pages && canCullOnGpu(graphics) && isPagedDrawable(particles, _props, graphics))
        particles = ParticleTileView.ofWhole(particles) ?? particles;
      if ((particles.pages || nestedPaged) && canCullOnGpu(graphics)) {
        // a slot list: the store's object alone
        // the themes of the slot list where it is another (the list's index their arrays by its particles)
        // a list with templates: by its leaves by level (`getThemeList`: a page a template's leaves, colored once for
        // all copies), not an index of the flattened list
        const theme = nestedPaged
          ? getSlotsTheme(_theme, ParticleNesting.getThemeList(particles))
          : particles === _particles
            ? _theme
            : getSlotsTheme(_theme, particles);
        // of a context lost since: nothing of it is drawn, or kept, by this one
        const before = slots?.graphics === graphics ? slots : undefined;
        if (!before || !(await before.update({ graphics, runtime }, particles, theme, _props, false))) {
          // another beside what is drawn (that store or the visuals), which draws till this one's objects do
          const made = createSlots();
          makingSlots = made;
          try {
            await made.update({ graphics, runtime }, particles, theme, _props, true, before);
          } catch (e) {
            made.destroy();
            throw e;
          } finally {
            makingSlots = undefined;
          }
          if (destroyed) {
            made.destroy();
            return;
          }
          retireSlots();
          retireVisuals();
          slots = made;
        }
        if (destroyed || !slots) return;
        renderObjects.length = 0;
        // the store's objects: one a merge of its members (particle-store.md §2)
        slots.applyState((ro) => applyState(ro, _state));
        for (const object of slots.renderObjects) {
          renderObjects.push(object);
          geometryState.add(object.id, slotsVersion++);
        }
        // a list with templates drawn whole: what it hides (its templates' grids placed by their copies), as a flat
        // list's; a tile view's its store's object sets
        if (nestedPaged) await setOccluder(runtime);
        setOccluderContents();
        geometryState.snapshot();
        drawn = particles;
        built = { particles, theme: _theme, props: { ..._props } };
        retired.release();
        updated.next(version++);
        return;
      }
      // its templates not read (a pack opened by range, the GPU's cull gone: another backend) drawn as nothing, not
      // refused: the plugin reads the pack whole then (`ParticleListFromPackStream`), its list drawn again
      if (nested && hasUnreadTemplates(particles)) {
        retireSlots();
        retireVisuals();
        renderObjects.length = 0;
        drawn = undefined;
        retired.release();
        updated.next(version++);
        return;
      }
      if (nested) {
        clearLevels();
        await updateExpanded(runtime, particles);
        return;
      }
      // a slot list not culled on the GPU: drawn flat, picked by its keys (its slots), not marked
      if (particles.pages) particles = ParticleSlots.flatten(particles);
      drawn = particles;
      // the coarsest level draws every copy while the levels' visuals are made again, one after another
      // (`levels-of-detail.md §1`)
      onDemand.setPaused(true);
      const batches = createTargetBatches(graphics?.compute, OctahedraBatch);
      /** the targets' new surfaces announced to the vertex arenas (`expectVertexArenaSurfaces`), released once made */
      let releaseExpected: (() => void) | undefined;
      try {
        const targets = particles.targetMapping ?? new Map<number, ParticleTarget>();

        // Grouping by target id is computed once per particle list and cached on it.
        const groups = getParticleTargetGroups(particles);
        const lodFirst = getTargetLodFirst(_props, targets);
        const list = particles;
        const volumeLod = getVolumeTargetLod(_props, targets, () => getMaxParticleRadius(list));
        // a GPU surface's levels drawn by one member, but with colors by vertex (a surface's own)
        const isResident = !/vertex/i.test(_theme.color.granularity);
        // of a volume then as a mesh: no level of a volume's is a visual of its own
        const shownProps = isResident ? _props : { ..._props, volume: { ..._props.volume, tryUseGpu: false } };
        const targetProps = createParticleTargetPropsProvider(shownProps, lodFirst, volumeLod);

        const instanced: { targetId: number; target: ParticleTarget; indices: OrderedSet<number> }[] = [];

        for (let g = 0; g < groups.targetIds.length; g++) {
          const targetId = groups.targetIds[g];
          const target = targets.get(targetId);
          // Particles without a target object are not shown here; use the spacefill representation for them.
          if (!target) continue;

          const indices = groups.sets[g];
          if (OrderedSet.size(indices) === 0) continue;

          instanced.push({ targetId, target, indices });
        }

        const presentTargets = new Set<number>();
        const entries: TargetEntry[] = [];

        // the targets in levels (`leveled`): the same levels for all of them, the ones a level holds of the same targets
        const levelProps = new Map<ParticleTargetProps, ParticleTargetProps[] | undefined>();
        const getLevels = (target: ParticleTarget, props: ParticleTargetProps) => {
          const choice = getTargetGeometryChoice(target, props, graphics);
          if (target.kind === 'volume' || !isGpuSurfaceChoice(choice)) return undefined;
          let levels = levelProps.get(props);
          if (!levels && !levelProps.has(props)) {
            // a visual a level here: none past its grids (`lodSlots`), a list's volumes are meshes then
            const own = { ...(props as unknown as GaussianSurfaceTargetProps), lodSlots: undefined };
            levels = getSurfaceTargetGpuLevels(own) as ParticleTargetProps[] | undefined;
            levelProps.set(props, levels);
          }
          return levels;
        };
        // a target's own: a level of a grid too coarse for it at the coarsest that holds its surface, its atoms' radii
        // offset by what a coarse one needs (`fitSurfaceLevels`)
        const ownLevels = new Map<ParticleTargetProps[], Map<string, ParticleTargetProps[]>>();
        const getOwnLevels = (levels: ParticleTargetProps[], target: ParticleTarget, base: ParticleTargetProps) => {
          const fit = getTargetSurfaceFit(target, base as { type?: string; radiusOffset?: number }, _theme);
          const leveled = levels as unknown as { resolution: number; lodRadiusOffset?: number }[];
          const fitted = fitSurfaceLevels(
            leveled,
            fit,
            getSurfaceTargetGpuLevelGrids(base as Partial<SurfaceTargetGpuLevelProps>),
          );
          if (fitted === leveled) return levels;
          const key = fitted.map((l) => `${l.resolution} ${l.lodRadiusOffset ?? 0}`).join();
          let byFit = ownLevels.get(levels);
          if (!byFit) ownLevels.set(levels, (byFit = new Map()));
          let own = byFit.get(key);
          if (!own) byFit.set(key, (own = fitted as unknown as ParticleTargetProps[]));
          return own;
        };
        // a grid's level ended at the target's far start, the octahedron the coarsest (`TargetFarOnly`)
        const nearOf = new WeakMap<ParticleTargetProps, ParticleTargetProps>();
        const withFar = new WeakMap<ParticleTargetProps[], ParticleTargetProps[]>();
        const getWithFar = (grids: ParticleTargetProps[], base: ParticleTargetProps) => {
          let all = withFar.get(grids);
          if (!all) {
            all = grids.map((p) => {
              let near = nearOf.get(p);
              if (!near) nearOf.set(p, (near = { ...p, [TargetFarOnly]: 'near' } as ParticleTargetProps));
              return near;
            });
            all.push(getFarProps(base));
            withFar.set(grids, all);
          }
          return all;
        };
        let count = 1;
        /** whether `target` is drawn by one member of all its levels */
        const isLeveled = (target: ParticleTarget, props: ParticleTargetProps) => {
          if (!isResident) return false;
          if (target.kind !== 'volume') return !!getLevels(target, props);
          return !!props.lodTolerance && isGpuSurfaceChoice(getTargetGeometryChoice(target, props, graphics));
        };
        const residents = new Set<number>();
        for (const { target } of instanced) {
          if (isResident) break;
          const levels = getLevels(target, targetProps(target));
          if (!levels) continue;
          count = levels.length + 1;
          levelGrids = levels.map((l) => (l as { resolution: number }).resolution);
          break;
        }
        far.beginUpdate(particles.targetMapping);
        sticks.beginUpdate(particles.targetMapping);
        // the levels made of other props (a structure's: its grids, their ranges, their fade, the far start) made again
        // as a view wants them, as on a first update: what the ones held hold and the near regions they are of are the
        // old ranges' (kept, a target's levels draw nothing where its new ranges are); their fade's place a prop of the
        // representation's (`lodFadeBy`, every kind's)
        const structureChanged =
          built !== undefined &&
          (built.props.structure !== _props.structure || built.props.lodFadeBy !== _props.lodFadeBy);
        if (count !== levelCount || particles.targetMapping !== levelMapping || structureChanged) {
          onDemand.reset();
          near.clearNear();
        }
        Mat4.copy(near.nearTransform, _state.transform);
        levelCount = count;
        levelMapping = particles.targetMapping;
        onDemand.setCount(count - 1);
        // the finest level each target was made at: a target's levels finer than its new finest are let go (a quality
        // lowered: the level count the same, nothing else forgets them)
        const finestBefore = new Map<number, number>();
        for (const [id, info] of leveled) finestBefore.set(id, info.finest);
        leveled.clear();
        levelEntries.clear();
        levelsOf.clear();
        near.classFloor.length = 0;
        viewLevels = undefined;
        const coarsest = count - 1;
        const held: Set<number>[] = [];
        for (let j = 0; j < coarsest; ++j) held.push(new Set(onDemand.getHeld(j)));

        // reserved a batch at a time: the arenas grown for all of them, not again each batch (each growth waits for the
        // device's memory to be checked)
        let newSurfaces = 0;
        for (const { targetId, target } of instanced) {
          if (targetVisuals.get(targetId)?.renderObject?.type === 'texture-mesh') continue;
          const props = targetProps(target);
          if (isLeveled(target, props) || getLevels(target, props)) newSurfaces += 1;
        }
        if (newSurfaces > 1) releaseExpected = expectVertexArenaSurfaces(graphics!.compute!, newSurfaces);

        for (const { targetId, target, indices } of instanced) {
          const base = targetProps(target);
          let ofGpu = isLeveled(target, base) ? resident.add(targetId, target, base) : undefined;
          // culled on the GPU whatever the count but where set off: all its data is there, and its levels' wants read
          // back (`MergedWants.drawn`), not searched for
          if (ofGpu?.gpuCulling === 'auto') ofGpu = { ...ofGpu, gpuCulling: true };
          if (ofGpu) residents.add(targetId);
          const shared = ofGpu ? undefined : getLevels(target, base);
          const grids = shared && getOwnLevels(shared, target, base);
          const levels = grids && getWithFar(grids, base);
          if (levels && grids) {
            const finest = getSurfaceTargetGpuFinest(base as unknown as GaussianSurfaceTargetProps);
            leveled.set(targetId, { target, indices, props: levels, finest });
            // a coarser finest than before: none of its levels held (the coarsest draws it whole, `setPaused`), those
            // from its finest on made again as a view wants them
            if (finest > (finestBefore.get(targetId) ?? finest)) {
              onDemand.forget(targetId);
              for (const h of held) h.delete(targetId);
            }
            viewLevels ??= withFarLevel(
              getSurfaceViewLevels(grids as unknown as Parameters<typeof getSurfaceViewLevels>[0]),
            );
          }
          // its coarsest level (or its one visual), then the finer ones held
          for (let j = coarsest; j >= 0; --j) {
            if (j < coarsest && (!levels || !held[j].has(targetId))) continue;
            // destroyed while the event loop went on: no visual made that nothing destroys
            if (destroyed) return;
            const key = j === coarsest ? targetId : levelKey(j, targetId);
            presentTargets.add(key);

            let visual = targetVisuals.get(key);
            if (!visual) {
              visual = createTargetVisual(targetId, materialId, graphics, retired.add);
              targetVisuals.set(key, visual);
            }

            // a surface made on the CPU: its far octahedron (a cartoon's mesh: its coarsest grid), its surface of its own
            // once a view drew it near (`farOnly`)
            const isFar =
              !levels && !ofGpu && isFarOnlyTarget(getTargetGeometryChoice(target, base, graphics), base, graphics);
            // ball & stick: its balls, its sticks of their own once a view drew it near
            const isBalls = !!(base as { lodBalls?: number }).lodBalls;
            if (isBalls) sticks.targets.set(targetId, { target, indices, props: base });
            if (isFar) far.enterFar(targetId, { target, indices, props: base });
            const props = levels ? levels[j] : (ofGpu ?? (isFar ? getFarProps(base) : base));
            // a finer level's of the copies near the view alone
            const own = j < coarsest ? near.getLevelIndices(particles, targetId, j, indices) : indices;
            const made = visual;
            const finish = () => {
              if (!made.renderObject) return;
              // Render objects can be created here, so they need the current state applied.
              applyState(made.renderObject, _state);
              made.setTransform(_state.transform);
              if (ofGpu) resident.setObject(targetId, made.renderObject);
              const entry: TargetEntry = {
                visual: made,
                renderObject: made.renderObject,
                group: levels
                  ? levelGroup(j)
                  : isFar
                    ? FarGroup
                    : isBalls
                      ? BallsGroup
                      : ofGpu
                        ? ResidentGroup
                        : undefined,
                gpuCulling: ofGpu?.gpuCulling ?? getTargetGpuCulling(made.renderObject.type, base.gpuCulling),
                id: targetId,
                level: Math.min(j, coarsest),
              };
              entries.push(entry);
              if (j < coarsest) levelEntries.set(key, entry);
              geometryState.add(made.renderObject.id, made.geometryVersion);
            };
            if (ofGpu) {
              // its octahedron with the others'
              const { turn } = batches;
              await batches.add(
                () => made.createOrUpdate({ graphics, runtime }, _theme, props, particles, own, target, turn),
                finish,
              );
            } else {
              await batches.flush();
              const before = made.renderObject;
              await made.createOrUpdate({ graphics, runtime }, _theme, props, particles, own, target);
              finish();
              if (before !== made.renderObject) await batches.step();
            }
          }
          if (sticks.targets.has(targetId) && sticks.isMade(targetId)) {
            await batches.flush();
            if (destroyed) return;
            const entry = await sticks.update(runtime, particles, targetId);
            if (entry) {
              presentTargets.add(sticks.sticksKey(targetId));
              entries.push(entry);
              geometryState.add(entry.renderObject.id, entry.visual.geometryVersion);
            }
          }
          if (far.isFar(targetId)) {
            await batches.flush();
            if (destroyed) return;
            far.setFarStandIn(targetId);
            if (far.farMade.has(targetId)) {
              const nearEntry = await far.makeNear(runtime, particles, targetId, far.farBuilt.get(targetId) ?? 0);
              if (nearEntry) {
                presentTargets.add(far.nearKey(targetId));
                entries.push(nearEntry);
                geometryState.add(nearEntry.renderObject.id, nearEntry.visual.geometryVersion);
              } else {
                // none of its copies near any more
                far.farMade.delete(targetId);
                far.farBuilt.delete(targetId);
                far.farWanted.delete(targetId);
                far.freeNearChunk(targetId);
                far.setFarStandIn(targetId);
              }
            }
          }
        }
        await batches.flush();
        if (destroyed) return;
        resident.retain(residents);
        baseEntries = entries.filter((e) => e.level === coarsest);
        if (!keepsMarks()) levelMarks.clear();

        // Remove visuals for targets no longer present.
        for (const [tid, visual] of targetVisuals) {
          if (!presentTargets.has(tid)) {
            visual.destroy(retired.add);
            targetVisuals.delete(tid);
          }
        }

        retireSlots();
        // the layers on the visuals as made (before they are merged)
        applyLayers(getStateLayers(_state));
        far.endUpdate();
        updateRenderObjectList(entries);
        await setOccluder(runtime);
      } finally {
        far.leaveUpdate();
        releaseExpected?.();
        await batches.dispose();
        recordsWritten();
        // which of a target's levels is drawn, a level's geometry made again read anew (also where an update threw)
        if (!destroyed) {
          onDemand.setPaused(false);
          onDemand.refreshAll();
        }
      }
      geometryState.snapshot();
      built = { particles, theme: _theme, props: { ..._props } };
      retired.release();
      updated.next(version++);
    });
    return serialize(task);
  }

  /**
   * A list with templates drawn by its copies' poses (`expanded.ts`): its own leaves' visuals as a flat list's (of its
   * top list, `getTopList`), a visual a leaf target of each template (of its leaf list, `getLeafList`: its particles in
   * the template's frame) drawn by the template's copies, not merged
   */
  async function updateExpanded(runtime: RuntimeContext, list: ParticleList) {
    drawn = list;
    const present = new Set<number>();
    const entries: { visual: TargetVisual; renderObject: GraphicsRenderObject }[] = [];
    const expandedObjects: GraphicsRenderObject[] = [];
    const previous = new Map(expandedVisuals);
    expandedVisuals.clear();
    /** `leaves`' visuals; of a template's at its coarse level `level` (none: the template whole) by `copies` */
    const add = async (
      leaves: ParticleList,
      template?: ParticleList,
      copies?: TemplateCopies,
      level?: ParticleNesting.TemplateLevel,
    ) => {
      const groups = getParticleTargetGroups(leaves);
      const targets = leaves.targetMapping;
      const volumeLod = targets && getVolumeTargetLod(_props, targets, () => getMaxParticleRadius(leaves));
      const targetProps = createParticleTargetPropsProvider(_props, undefined, volumeLod);
      for (let g = 0; g < groups.targetIds.length; g++) {
        // destroyed while a surface was awaited: no visual made that nothing destroys
        if (destroyed) return;
        const id = groups.targetIds[g];
        const target = targets?.get(id);
        const indices = groups.sets[g];
        if (!target || target.kind === 'particles' || OrderedSet.size(indices) === 0) continue;
        // a coarse level's visual of a target keyed past the target ids
        const targetId = id + (level ? level.level * CoarseLevelKeys : 0);
        present.add(targetId);
        let visual = targetVisuals.get(targetId);
        // a visual drawn flat before (a transform of its own) made again for the template's frame
        if (visual && template && !previous.has(targetId)) {
          visual.destroy(retired.add);
          visual = undefined;
        }
        if (!visual) {
          visual = createTargetVisual(targetId, materialId, graphics, retired.add);
          targetVisuals.set(targetId, visual);
        }
        await visual.createOrUpdate({ graphics, runtime }, _theme, targetProps(target), leaves, indices, target);
        const ro = visual.renderObject;
        if (!ro) continue;
        applyState(ro, _state);
        if (copies) {
          // a leaf list's particle its template particle, a coarse level's by its indices
          const toLocal = level
            ? (i: number) => level.indices[OrderedSet.getAt(indices, i)]
            : (i: number) => OrderedSet.getAt(indices, i);
          setTargetExpansion(ro, copies, level?.level ?? 0, copyMarkerOf(template!), toLocal, copyLayerOf(template!));
          expandedVisuals.set(targetId, { template: template!, copies, level, toLocal, target: id });
          expandedObjects.push(ro);
        } else {
          visual.setTransform(_state.transform);
          entries.push({ visual, renderObject: ro });
        }
        geometryState.add(ro.id, visual.geometryVersion);
      }
    };
    await add(ParticleNesting.getTopList(list));
    if (destroyed) return;
    const templates = getTemplates(list).map((t) => [t, getTemplateCopies(list, t, _state.transform)] as const);
    // the copies' markers laid out (cleared), as the objects' own are made again
    copyMarkers.layout(list, templates);
    // and their layers (none: the state's applied once the objects are made, `applyLayers`)
    copyLayers.layout(list, templates);
    expandedMarkers.clear();
    for (const [template, copies] of templates) {
      await add(ParticleNesting.getLeafList(list, template), template, copies);
      // its far copies by its coarse levels (a copy one of them by the view, `getCopyLevels`)
      for (const level of ParticleNesting.getTemplateLevels(list, template)) {
        await add(level.list, template, copies, level);
      }
    }
    if (destroyed) return;

    for (const [tid, visual] of targetVisuals) {
      if (!present.has(tid)) {
        visual.destroy(retired.add);
        targetVisuals.delete(tid);
      }
    }
    retireSlots();
    applyLayers(getStateLayers(_state));
    updateRenderObjectList(entries);
    for (const ro of expandedObjects) {
      if (_state.previewTransform) Visual.setPreviewTransform(ro, _state.previewTransform);
      renderObjects.push(ro);
    }
    await setOccluder(runtime);
    geometryState.snapshot();
    built = { particles: list, theme: _theme, props: { ..._props } };
    retired.release();
    updated.next(version++);
  }

  /** the copies' layers' image an object of `template` reads (by the markers' copies), whether a copy has one */
  function copyLayerOf(template: ParticleList) {
    return { image: copyLayers.image, has: copyLayers.has(template) };
  }

  /** the copies' markers' image an object of `template` reads, its first copy in it */
  function copyMarkerOf(template: ParticleList) {
    return { image: copyMarkers.image, base: copyMarkers.base(template) };
  }

  function updateRenderObjectList(entries: MergeableEntry<TargetVisual>[]) {
    for (const wants of levelWants.values()) wants.used = false;
    mergedByType = mergeRenderObjectsByType(
      entries,
      mergedByType,
      renderObjects,
      _props.gpuCulling,
      canCullOnGpu(graphics),
      graphics,
      _state.previewTransform,
      viewWants.getLevelWants,
    );
    for (const [key, wants] of levelWants) if (!wants.used) levelWants.delete(key);
    markPartial();
  }

  /**
   * The objects drawn of finer levels' members alone marked `partial`: they hold copies near the view the coarsest level
   * already holds, so their bounds (not nested in the whole's) never reset the camera
   */
  function markPartial() {
    const finer = new Set<number>();
    for (const e of levelEntries.values()) finer.add(e.renderObject.id);
    // a far-only target's surface: of copies its far octahedron holds too
    for (const e of baseEntries) if (isNearGroup(e.group) || isSticksGroup(e.group)) finer.add(e.renderObject.id);
    const merged = new Set<number>();
    for (const m of mergedByType.values()) {
      merged.add(m.object.id);
      m.object.state.partial = m.ids.length > 0 && m.ids.every((id) => finer.has(id));
    }
    for (const ro of renderObjects) if (!merged.has(ro.id)) ro.state.partial = finer.has(ro.id);
  }

  /** the grid (`setOccluder`) and the list on the objects */
  function setRenderObjectOccluders() {
    for (const ro of renderObjects) setOccluderGrid(ro.state, occluderGrid);
    setOccluderContents();
  }

  /**
   * the list as what every object draws, a store's and one without a grid too: its representations by distance are one
   * occluder (`getSceneOccluder`); none moved (the grid in the list's frame), none of a cartoon or ball & stick (`isTargetOccluder`)
   */
  function setOccluderContents() {
    const content = Mat4.isIdentity(_state.transform) && isTargetOccluder(_props) ? _list : undefined;
    for (const ro of renderObjects) setOccluderContent(ro.state, content);
  }

  /**
   * What the list drawn whole by its targets hides on its objects (`setOccluderGrid`): its density grid, a pack's or
   * computed once in `runtime`'s task (`occluder`; without one only a grid known); none moved (the grid in the list's
   * frame), with clip objects (the grid's rays march what they cut away too: it would hide what they reveal; a change
   * of their count a full update, `isSameClipDefines`) or where the backend does not use it
   */
  async function setOccluder(runtime?: RuntimeContext) {
    let grid: OccluderGrid | undefined;
    if (_particles && !isTargetOccluderOff(_props) && Mat4.isIdentity(_state.transform) && usesOccluderGrid(graphics)) {
      // a list with templates': its templates' grids placed by their copies (given where theirs are: a pack's)
      grid =
        ParticleDensityGrid.get(_particles) ??
        (ParticleNesting.hasTemplates(_particles) ? ParticleNesting.getDensityGrid(_particles) : undefined);
      if (!grid && _props.occluder === 'compute' && runtime) {
        grid = await ParticleDensityGrid.computeTask(_particles).runInContext(runtime);
        if (grid) ParticleDensityGrid.set(_particles, grid);
      }
    }
    occluderGrid = grid;
    setRenderObjectOccluders();
  }

  /**
   * the members of the merged object of resident surfaces written but their markers and levels (`MergedWants.records`):
   * by an update, its end (a frame in between reads the rest then), and by the state (layers, the transform)
   */
  function recordsWritten() {
    ValueCell.update(residentRecords, residentRecords.ref.value + 1);
  }

  /**
   * `layers` on the visuals: a list with templates flattened by its flat loci; drawn by its copies its objects by
   * their template's particles every copy holds (`getTemplateWideLocals`), the rest by copy (`TemplateCopyLayers`:
   * an object's layer kept where it reaches none of its own, its copies' read by it); the store's object its own
   * (by store index and copy); a flattened slot list's visuals none
   */
  function applyLayers(layers: TargetLayers | undefined) {
    if (!layers) return;
    // the store's object: by store index and by copy (`TargetSlotsObject.setLayers`), kept for its updates
    if (slots || makingSlots) {
      const own = reordered ? mapTargetLayers(layers, targetLoci.toDrawnLoci) : layers;
      slots?.setLayers(own);
      makingSlots?.setLayers(own);
      if (slots) return;
    }
    if (!_particles || drawn !== _particles) return;
    const list = _particles;
    const flattened = _list !== _particles;
    if (expandedVisuals.size > 0) copyLayers.set(list, layers as Parameters<typeof copyLayers.set>[1]);
    for (const [targetId, visual] of targetVisuals) {
      const e = expandedVisuals.get(targetId);
      if (e) {
        visual.setLayers(
          mapTargetLayers(layers, (loci) => {
            if (isEveryLoci(loci)) return loci;
            const locals = getTemplateWideLocals(list, e.template, e.copies.tops, loci);
            return (locals && getLevelLoci(list, e.template, locals, e.level)) ?? EmptyLoci;
          }),
        );
        const ro = visual.renderObject;
        if (ro) {
          setExpansionLayers(ro, copyLayerOf(e.template));
          raiseCopyAverages(ro, e.template);
        }
      } else if (flattened) {
        visual.setLayers(
          mapTargetLayers(layers, (loci) =>
            Particle.isLoci(loci) && loci.particles === _list ? ParticleNesting.toFlatLoci(loci) : loci,
          ),
        );
      } else {
        visual.setLayers(layers);
      }
    }
  }

  /**
   * An expanded object's averages where its copies have transparency or emission of their own (its own none, or
   * less): what puts it into the passes that draw them (its own recomputed where its layer is set again)
   */
  function raiseCopyAverages(ro: GraphicsRenderObject, template: ParticleList) {
    const values = ro.values as unknown as {
      transparencyAverage: ValueCell<number>;
      emissiveAverage: ValueCell<number>;
      wiggleAverage: ValueCell<number>;
    };
    if (copyLayers.has(template, 'transparency') && values.transparencyAverage.ref.value < 0.5) {
      ValueCell.update(values.transparencyAverage, 0.5);
    }
    if (copyLayers.has(template, 'emissive') && values.emissiveAverage.ref.value < 0.5) {
      ValueCell.update(values.emissiveAverage, 0.5);
    }
    // what animates it (drawn anew each frame)
    if (copyLayers.has(template, 'wiggle') && values.wiggleAverage.ref.value < 0.5) {
      ValueCell.update(values.wiggleAverage, 0.5);
    }
  }

  function setState(state: Partial<Representation.State>) {
    Representation.updateState(_state, state);
    applyLayers(getStateLayers(state));
    // apply per visual, not per (possibly merged) renderObject: a merged render object only
    // aliases its first member's state, so looping renderObjects would miss the other members
    const moved = new Map<ParticleList, TemplateCopies>();
    for (const [targetId, visual] of targetVisuals) {
      if (visual.renderObject) applyState(visual.renderObject, state);
      if (state.transform === undefined) continue;
      // a template's leaf target: its copies placed by the transform (its instances in the template's frame)
      const e = expandedVisuals.get(targetId);
      if (e && _particles && visual.renderObject) {
        // a template's copies once for its visuals
        let copies = moved.get(e.template);
        if (!copies) moved.set(e.template, (copies = getTemplateCopies(_particles, e.template, state.transform)));
        e.copies = copies;
        setTargetExpansion(
          visual.renderObject,
          copies,
          e.level?.level ?? 0,
          copyMarkerOf(e.template),
          e.toLocal,
          copyLayerOf(e.template),
        );
      } else {
        visual.setTransform(state.transform);
      }
    }
    // what is drawn, while an update makes other objects too: those of the visuals may be new ones by now
    for (const ro of renderObjects) applyState(ro, state);
    // a slot list's object: its state its own, placed by the transform, the transient one after it (particle-store.md §5)
    if (state.transform !== undefined || state.previewTransform !== undefined) {
      slots?.setTransform(_state.transform, _state.previewTransform);
      makingSlots?.setTransform(_state.transform, _state.previewTransform);
    }
    // on what is drawn: a merged object moves as one, its members' are not read (`mergeRenderObjectsByType`)
    const preview = state.previewTransform;
    if (preview !== undefined) {
      const stored = slots?.renderObjects;
      for (const ro of renderObjects) if (!stored?.includes(ro as never)) Visual.setPreviewTransform(ro, preview);
    }
    recordsWritten();
    if (state.transform !== undefined) {
      if (targetVisuals.size > 0) void setOccluder();
      setOccluderContents();
    }
  }

  function setTheme(theme: Theme) {
    _theme = theme;
  }

  const targetLoci = createTargetLoci({
    targetVisuals,
    expandedVisuals,
    levelMarks,
    copyMarkers,
    expandedMarkers,
    getParticles: () => _particles,
    getList: () => _list,
    getReordered: () => reordered,
    getDrawn: () => drawn,
    getSlots: () => slots,
    getMergedByType: () => mergedByType,
    getState: () => _state,
    keepsMarks,
  });

  function destroy() {
    destroyed = true;
    onDemand.dispose();
    resident.dispose();
    near.checkNearMade();
    near.clearTimer();
    viewWants.clearLate();
    far.clearTimers();
    sticks.clearTimers();
    ParticleTileDrawings.set(self, undefined, undefined);
    for (const visual of targetVisuals.values()) {
      visual.destroy();
    }
    retired.dispose();
    targetVisuals.clear();
    expandedVisuals.clear();
    mergedByType.clear();
    renderObjects.length = 0;
    slots?.destroy();
    slots = undefined;
    drawn = undefined;
  }

  const self: ParticleTargetRepresentation = {
    label: 'Particle Target',
    get updated() {
      return updated;
    },
    get renderObjects(): ReadonlyArray<GraphicsRenderObject> {
      return renderObjects;
    },
    get props(): Readonly<ParticleTargetRepresentationProps> {
      return _props;
    },
    get params(): Readonly<ParticleTargetRepresentationParams> {
      return _params;
    },
    get state(): Readonly<Representation.State> {
      return _state;
    },
    get theme(): Readonly<Theme> {
      return _theme;
    },
    get groupCount() {
      return renderObjects.reduce((sum, ro) => sum + ((ro.values as any).uGroupCount?.ref?.value || 0), 0);
    },
    get geometryVersion() {
      return geometryState.version;
    },
    createOrUpdate,
    setState,
    setTheme,
    getLoci: targetLoci.getLoci,
    getAllLoci: targetLoci.getAllLoci,
    eachLocation: targetLoci.eachLocation,
    mark: targetLoci.mark,
    setGraphics: (value: GraphicsContext) => {
      graphics = value;
    },
    setObjectsChanged: (changed) => {
      objectsChanged = changed;
      retired.setDrawn(!!changed);
    },
    takeObjects: () => retired.taken(),
    getSignatures: (props: ParticleTargetRepresentationProps, ctx: SignatureContext) =>
      getParticleTargetSignatures(props, ctx),
    setLevelsHeld(held) {
      if (levelsHeld === held) return;
      levelsHeld = held;
      near.checkNearMade();
      // released: the view told again, its wants and the copies about it made then
      onDemand.setHeld(held);
      resident.setHeld(held);
      sticks.setHeld(held);
      slots?.setLevelsHeld(held);
      makingSlots?.setLevelsHeld(held);
    },
    destroy,
  };
  return self;
}

export const ParticleTargetRepresentationProvider: ParticleTargetRepresentationProvider<'target'> = {
  name: 'target',
  label: 'Target',
  description: 'Displays each particle as an instanced reference structure or shape.',
  factory: ParticleTargetRepresentation,
  getParams: getParticleTargetParams,
  defaultValues: PD.getDefaultValues(ParticleTargetRepresentationParams),
  defaultColorTheme: { name: 'particle-entity' },
  defaultSizeTheme: { name: 'uniform', props: { value: 1.6 } },
  // a slot list of no tiles yet (the camera seeing none of them, or before the first loads) by its catalog's targets:
  // its params normalized against it (`State`), the type not applicable then dropped for good
  isApplicable: (data: any) => {
    const list = data as ParticleList;
    return !!list.targetMapping?.size || (!!list.pages && list.targetInfo.size > 0);
  },
};
