/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { ValueCell } from '@molstar/core/util/value-cell';
import { UserTiming } from '@molstar/core/task/util/user-timing';
import { Interval, OrderedSet, SortedArray } from '@molstar/core/data/int';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { Boundary } from '@molstar/core/math/geometry/boundary';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { applyMarkerAction, MarkerAction, MarkerActions } from '@molstar/core/util/marker-action';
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
import type { Clip } from '@molstar/core/util/clip';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';

import { ParticleTileView } from '@molstar/model/model/particles/particle-tile-view';
import { type ParticleDensityGrid, ParticleTileOpaque } from '@molstar/model/model/particles/particle-tile-opaque';
import { setOccluderGrid } from '@molstar/graphics/gl/occluder-grid';
import type { ParticleTileSet } from '@molstar/model/model/particles/particle-tiles';
import { arrayExtend } from '@molstar/core/util/array';

import { type Loci as ModelLoci, EmptyLoci, isEveryLoci } from '@molstar/model/model/loci';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { PagedCullChanges } from '@molstar/graphics/gl/compute/paged-cull';
import { onVertexArenaGrow } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import {
  createMergedRecordsRenderObject,
  type GraphicsRenderObject,
  type MergedGraphicsRenderObject,
} from '@molstar/graphics/gl/render-object';
import {
  createEmptyMergeMember,
  fillMergeRecord,
  getSourceRecordFillKeys,
  pickMergeRecord,
  type MergeableValues,
  type MergedInstanceSource,
  type MergedType,
  type MergeRecord,
} from '@molstar/graphics/gl/renderable/merged';
import { RenderableState } from '@molstar/graphics/gl/renderable';
import { createDataArray, type DataArray } from '@molstar/graphics/gl/renderable/util';
import { TextureChanges } from '@molstar/graphics/gl/renderable/texture-changes';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import { getMarkedCount, getMarkedCountAt } from '@molstar/graphics/geo/geometry/marker-data';
import { createObjectColor } from '@molstar/graphics/geo/geometry/color-data';
import { Color } from '@molstar/core/util/color';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { fillParticleColors } from '@molstar/graphics/theme/color/particle-pages';
import { createCopyMarkers, getCopyBlockBudget } from './copy-markers.js';
import {
  type AnyLayers,
  type CopyLayerKey,
  type CopyLayerRoom,
  type CopyState,
  getCopyLayerSize,
  getCopyLayerStates,
  warnCopyLayerRoom,
  writeLayerItems,
} from './copy-layers.js';
import { getTemplateWideLocals } from './expanded.js';
import { getTransparencyAverage } from '@molstar/graphics/geo/geometry/transparency-data';
import { getEmissiveAverage } from '@molstar/graphics/geo/geometry/emissive-data';
import { getWiggleAverage } from '@molstar/graphics/geo/geometry/wiggle-data';
import { SizeTheme } from '@molstar/graphics/theme/size';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Visual, type VisualContext } from '../../../visual.js';
import {
  ParticleTargetRepresentationParams,
  type ParticleTargetRepresentationProps,
  createParticleTargetPropsProvider,
  createTargetMember,
  destroyTargetGeometry,
  type TargetMember,
  type TargetLayers,
  isTargetOccluderOff,
} from './common.js';
import {
  CopyPoseFloats,
  getStoreFormatOf,
  PageFlagsWord,
  TemplatePage,
  PageRecordWords,
  ParticlePageStore,
  StorePageBits,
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
  isSameSurfaceLevels,
  MaxStoreTypeObjects,
  NoStoreLevels,
  setStoreMemberLevels,
  hasNewTargets,
} from './paged-targets.js';
import { createStoreSurfaceLevels } from './paged-surface-levels.js';
import { getTargetLodMemory } from './params.js';
import type { RuntimeContext } from '@molstar/core/task';
import { getArenaKey } from '@molstar/graphics/gl/renderable/merge-key';
import { encodeCopyLayers, forEachRangeIn, getCopyLayerSpan, pushBlockRanges, StoreLayers } from './store-layers.js';

// A slot list's targets as the objects of a page store (`ParticlePageStore`): a page a block of
// store pages, added and let go by the list's changes, its instances culled and composed on the GPU
// (`MergedInstanceSource.paged`). A target a member of the store, in one object (`StoreObject`: the members of one
// merge, a kind, a tube's finest grid, a mesh's level ranges); an object a pool of records (`MergeRecord`) of the
// store's every member, the last of no geometry (its sphere the object's: the pages' boxes and the members' reach);
// the colors and markers layers by store index (a page's particles at its store page's), every object's; a drawn
// instance's id its store index (its slot by its page's record).

/** The page store's objects of a slot list's targets (`ParticleTargetRepresentation` on GPU culling) */
export interface TargetSlotsObject {
  /** what draws the store: an object a merge of its members (particle-store.md §2), none before its first member */
  readonly renderObjects: readonly MergedGraphicsRenderObject[];
  readonly store: ParticlePageStore;
  /** `list` (a slot list) drawn: by its changes from the last list where it is that one's next version, else all */
  update(ctx: VisualContext, list: ParticleList, theme: Theme, props: ParticleTargetRepresentationProps): Promise<void>;
  /** the state of what is drawn and of its members (visible, pickable) */
  applyState(apply: (renderObject: GraphicsRenderObject) => void): void;
  /**
   * placed by `transform` (the representation's), `preview` (its transient one) after it: drawn, culled and bounded
   * there, its picks by slot as before; kept for the objects to come (particle-store.md §5)
   */
  setTransform(transform: Mat4, preview: Mat4): void;
  /**
   * `clip` set on what is drawn, nothing else changed (a clip object moved: a clipping gizmo's drag; its defines the
   * same, `BaseGeometry.isSameClipDefines`): its uniforms, the cull's clip objects; no page written again
   */
  updateClip(clip: Clip.Props): void;
  /** the particle picked, undefined where `pickingId` is not this object's */
  getLoci(pickingId: PickingId): ModelLoci | undefined;
  mark(loci: ModelLoci, action: MarkerAction): boolean;
  /** the layers given (each its kind's again), kept for the updates to come (`TargetLayers`) */
  setLayers(layers: TargetLayers): void;
  /** nothing of its surfaces' finer levels made or let go while held (`levels-of-detail.md §3`) */
  setLevelsHeld(held: boolean): void;
  destroy(): void;
}

/** The pool's members past the store's (the room it is made with), and its least */
const PoolHeadroom = 1.5;
const MinPoolMembers = 16;

/** a pool member's color before its target's (colors by member: drawn by none till then) */
const DefaultMemberColor = Color(0xcccccc);

/** a target's center where it has none */
const Origin = Vec3();

/** a member's bounds none of its own (the last member's the object's): skipped where the object's are made */
const NoBounds = Sphere3D.create(Vec3.create(NaN, NaN, NaN), NaN);
const tmpTransform = Mat4();

/** a yield to `ctx`'s runtime where it asks for one */
async function yieldTo(ctx: VisualContext, message: string, current: number, max?: number) {
  if (ctx.runtime.shouldUpdate) await ctx.runtime.update({ message, current, max });
}

/**
 * An object of a page store: the members of one merge of it (`getStoreObjectKey`), drawn and culled as one merged
 * object. Its pool of the store's every member (a record a member, filled with a target's values: the cells of
 * `fillKeys` a record's own, the others the empty record's, of what the source holds) and one more of no geometry; a
 * member of another object the empty record here, its reach below 0 (none of its instances this object's cull's:
 * `MergedInstanceSource.paged`); no render object a member
 */
interface StoreObject {
  readonly key: string;
  readonly type: MergedType;
  renderObject: MergedGraphicsRenderObject | undefined;
  readonly pool: MergeRecord[];
  /** the values the members share (a copy of a target member's: defines, uniforms, props, clip), the object's */
  readonly shared: MergeableValues;
  readonly fillKeys: readonly string[];
  /** its first member's state: the render object's a copy (disposed when dropped, the members and later objects not) */
  readonly state: RenderableState;
  /** a mesh object's levels of detail, its first member's (`setStoreMemberLevels`); none: `NoStoreLevels` */
  readonly levels: LodLevelsValue;
  /**
   * per member its geometry's reach from its target's center (the culler's: a particle's sphere its scale times it),
   * below 0 where the member is not this object's
   */
  readonly reaches: Float32Array;
  /** per member its instance count as its cell holds it, and its bounds (none but the last's) */
  readonly counts: Int32Array;
  readonly bounds: Float64Array;
  readonly sphere: Sphere3D;
  changedMembers: Set<number>;
  countedMembers: Set<number>;
  /**
   * of surfaces in the vertex arena: the members of another object it draws levels of (their surfaces of those levels
   * in its arena, `writeSurfaceLevels`), each with the surface its record is filled by
   */
  readonly extras: Map<number, TargetMember>;
  /** the store's changes since its culler's last sync (merged across updates) */
  pending: ReturnType<typeof emptyChanges>;
}

function emptyChanges() {
  return {
    written: [] as number[],
    released: [] as number[],
    runs: [] as number[],
    extras: [] as number[],
    copies: [] as number[],
    members: new Set<number>(),
    grown: false,
  };
}

/** Who holds a store's object: told where what it draws changed by itself, its work run between the owner's updates */
export interface TargetPagedHost {
  told(): void;
  /** its objects are others, outside an update (one made for a level's surfaces of another arena) */
  objectsChanged(): void;
  run(turn: (runtime: RuntimeContext) => Promise<void>): Promise<void>;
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
  let currentTargets: ReadonlyMap<number, ParticleTarget> | undefined;
  /** the pages held, by start (a block's key) */
  const pages = new Map<number, ParticlePage>();
  /**
   * a template's coarse levels' blocks (`addNested`), by key: the template's block (`of`) and each particle's index in
   * it (what colors and picks it as the template's particle)
   */
  const coarse = new Map<number, { readonly of: number; readonly indices: Int32Array }>();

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
  /**
   * what the objects' cullers share (`MergedInstanceSource.paged.shared`): the store's changes once, its members'
   * reaches whatever their object; another a layout of the pools (the objects made again)
   */
  const createStoreCull = (members: number) => {
    const shared = {
      reaches: new Float32Array(members).fill(-1),
      pending: emptyChanges(),
      takeChanges: (): PagedCullChanges => {
        const taken = shared.pending;
        shared.pending = emptyChanges();
        return taken;
      },
    };
    return shared;
  };
  let storeCull = createStoreCull(0);
  /** per pool member the target its record is filled with (in its object's pool), -1 none */
  let poolTargets: number[] = [];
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
  const markers = ValueCell.create(createDataArray(StorePageSize, 1, Uint8Array));
  /**
   * the layers by store index (`StoreLayers`: a flat list's particles, a template's particles in every copy), the
   * merged object's own cells read where their define is on; a texel while off
   */
  const layerCells = new Map<string, ValueCell<DataArray<Uint8Array>>>(
    StoreLayers.map((l) => [l.tex, ValueCell.create(createDataArray(1, getCopyLayerSize(l.key), Uint8Array))]),
  );
  /** the layers given (`setLayers`): applied again where the store is updated */
  const layerState: TargetLayers = {};
  /**
   * the copies' own layers (a list with templates': `getCopyLayerStates`), by the copy markers' copies
   * (`CulledSchema.sCopyLayers`): `CopyLayerKinds` pairs of words a copy, then their bytes
   */
  let copyLayerBuffer = new Uint32Array(0);
  let copyLayerVersion = 0;
  const copyLayerStates = new Map<CopyLayerKey, Map<number, Map<number, CopyState>>>();
  /** warned of copies layered whole since the copies were laid out (`warnCopyLayerRoom`) */
  let copyLayersWarned = false;
  /** per template block's key its template (its own block's, not a coarse level's) */
  const templateLists = new Map<number, ParticleList>();
  const markerCells = {
    markerAverage: ValueCell.create(0),
    markerStatus: ValueCell.create(0),
    uMarker: ValueCell.create(0),
  };
  /**
   * the store's markers' own aggregates (what `Visual.mark` reads and sets), the object's (`markerCells`) by them and
   * the copies' markers (`setObjectMarkers`). Why: the object's status -1 while a copy was marked made every mark of the
   * store's scan its markers whole (a hover's clear, then the average: the yeast cell's 31.5 M template particles and
   * their levels a mark)
   */
  const storeCells = {
    markerAverage: ValueCell.create(0),
    markerStatus: ValueCell.create(0),
    uMarker: ValueCell.create(0),
  };
  /**
   * the store's marked entries, kept by every writer of its markers (`Visual.mark` by the ranges it marks, the
   * clears and a template's marks here): its aggregates by this count, never a pass over the markers
   * (`particle-store.md` §4)
   */
  const markedCount = ValueCell.create(0);
  const markValues = {
    tMarker: markers,
    ...storeCells,
    markedCount,
    uGroupCount: ValueCell.create(1),
    instanceCount: ValueCell.create(0),
    uInstanceGranularity: ValueCell.create(true),
  };
  /**
   * the copies' markers (a list with templates': a template particle drawn once a copy from one store index, the
   * store's marker every copy's), laid out again where the templates or their copies are others (cleared); per top
   * particle placing a copy its copy (the cull's index)
   */
  const copyMarkers = createCopyMarkers(() => getCopyBlockBudget(graphics));
  let copyMarkersVersion = 0;
  /**
   * per top particle placing a copy its copies (the cull's indices: one a template block, its coarse levels' each) and
   * their templates' pages; a level's template particles by their indices in it (`coarse`'s inverted, made as marked)
   */
  let copyOfTop = new Map<number, { copy: number; key: number; pages: Int32Array }[]>();
  let levelLocals = new Map<number, Map<number, number>>();
  /**
   * per template (its block's key) its copies at every level and its blocks (its own and its coarse levels'): what a
   * template's marks (the store's markers of its particles: every copy's) are applied to, or made each copy's
   */
  let templateCopies = new Map<number, { copy: number; key: number; pages: Int32Array }[]>();
  let templateBlocks = new Map<number, { key: number; pages: Int32Array; tops: number }[]>();
  /** a block's template (a coarse level's its template's) */
  const templateOf = (key: number) => coarse.get(key)?.of ?? key;
  const copyMarkersSource = {
    get version() {
      return copyMarkersVersion;
    },
    get words() {
      return copyMarkers.words;
    },
    get bytes() {
      return copyMarkers.bytes;
    },
    get byteLength() {
      return copyMarkers.byteLength;
    },
    takeChanged: () => copyMarkers.takeChanged(),
  };
  function layoutCopyMarkers() {
    copyLayersWarned = false;
    const templates = store.templates;
    copyMarkers.layout(templates.map((t) => ({ pages: t.pages, copyCount: t.copies.tops.length })));
    copyOfTop = new Map();
    levelLocals = new Map();
    templateCopies = new Map();
    templateBlocks = new Map();
    let c = 0;
    for (const t of templates) {
      const of = templateOf(t.key);
      let blocks = templateBlocks.get(of);
      if (!blocks) templateBlocks.set(of, (blocks = []));
      blocks.push({ key: t.key, pages: t.pages, tops: t.copies.tops.length });
      let all = templateCopies.get(of);
      if (!all) templateCopies.set(of, (all = []));
      for (let k = 0; k < t.copies.tops.length; ++k) {
        const top = t.copies.tops[k];
        let copies = copyOfTop.get(top);
        if (!copies) copyOfTop.set(top, (copies = []));
        const entry = { copy: c++, key: t.key, pages: t.pages };
        copies.push(entry);
        all.push(entry);
      }
    }
    copyMarkersVersion += 1;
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
        materialId,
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
    return {
      layers: new Map<string, ValueCell<DataArray<any>>>([['tColor', colors], ['tMarker', markers], ...layerCells]),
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
        shared: storeCull,
        // surfaces made on the GPU: the levels a view's cull counted copies at, the finest of each target wanted
        wants:
          o.type === 'texture-mesh'
            ? {
                get version() {
                  return surfaceLevels.version;
                },
                tell(records, blocks, segments, stride) {
                  const ids: number[] = [];
                  const levels: number[] = [];
                  const words = stride / 4;
                  for (let m = 0; m < segments && m < poolTargets.length; ++m) {
                    const t = poolTargets[m];
                    if (memberObject[m] !== o || t < 0 || !surfaceLevels.has(t)) continue;
                    for (let j = 0; j < blocks; ++j) {
                      if (records[(j * segments + m) * words + 1] === 0) continue;
                      ids.push(t);
                      levels.push(j);
                      break;
                    }
                  }
                  surfaceLevels.tell(ids, levels);
                },
              }
            : undefined,
        copyMarkers: copyMarkersSource,
        get maxInstances() {
          return currentProps?.maxParticles ?? 0;
        },
        copyLayers: {
          get version() {
            return copyLayerVersion;
          },
          get buffer() {
            return copyLayerBuffer;
          },
        },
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
   * `values`' colors one `color` (`createObjectColor`'s cells' values: the shared values' their color type, a record's
   * its texel alone)
   */
  function setMemberColor(values: MergeableValues | MergeRecord, color: Color) {
    const object = createObjectColor(color) as unknown as { [k: string]: ValueCell<any> };
    const cells = values as unknown as { [k: string]: ValueCell<any> | undefined };
    for (const k in object) {
      const cell = cells[k];
      if (cell) ValueCell.update(cell, object[k].ref.value);
    }
  }
  /**
   * whether `theme` gives each of `targets` its color (`known`: those of them it gave one already, not asked again,
   * but those `replaced`)
   */
  function isByMember(
    theme: Theme,
    targets: ReadonlyMap<number, ParticleTarget>,
    known?: ReadonlyMap<number, ParticleTarget>,
    replaced?: ReadonlySet<number>,
  ) {
    const targetColor = (theme.color as ColorTheme<any>).targetColor;
    if (!targetColor) return false;
    for (const t of targets.keys()) {
      if ((!known?.has(t) || replaced?.has(t)) && targetColor(t) === undefined) return false;
    }
    return true;
  }

  /**
   * The objects let go: disposed, so the passes holding buffers for them release them (particle-store.md §3); an
   * object's state its own (a copy of its first member's, made with it), so no member is
   */
  function dropObjects() {
    for (const o of objects) if (o.renderObject) o.renderObject.state.disposed = true;
    objects = [];
    memberObject = [];
    poolTargets = [];
    capacity = 0;
  }

  function reset() {
    store = new ParticlePageStore();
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
  let updating: { theme: Theme; props: ParticleTargetRepresentationProps } | undefined;
  /** member `m` of `of` drawn by `o` too, at the levels whose surfaces are in its arena: its record filled by `by` */
  function fillExtra(o: StoreObject, m: number, by: TargetMember, of: StoreObject) {
    const record = o.pool[m];
    const values = by.renderObject.values as unknown as MergeableValues;
    fillMergeRecord(record, values, o.fillKeys);
    fillMergeRecord(record, values, StoreArenaMemberKeys);
    const theme = updating?.theme ?? currentTheme;
    if (byMember && theme) setMemberColor(record, (theme.color as ColorTheme<any>).targetColor!(poolTargets[m])!);
    ValueCell.update(record.boundingSphere, NoBounds);
    o.renderObject?.merged.replaceGeometry(m);
    o.changedMembers.add(m);
    o.reaches[m] = of.reaches[m];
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
    written: () => writeSurfaceLevels(true),
    release: (member) => retire(member),
    told: () => host?.told(),
    run: (turn) => host?.run(turn) ?? Promise.resolve(),
    getMemory: () => (currentProps ? getTargetLodMemory(currentProps.structure) : 0),
    isLive: () => !disposed && !!host && objects.length > 0,
  });
  /**
   * the records' levels of the members with them: the surface a level's row draws another (made, let go, moved in its
   * arena); `mark`: outside an update, the objects told of their members
   */
  function writeSurfaceLevels(mark: boolean) {
    const props = updating?.props ?? currentProps;
    let made = false;
    for (let m = 0; m < poolTargets.length; ++m) {
      const o = memberObject[m];
      const t = poolTargets[m];
      if (!o || o.type !== 'texture-mesh' || t < 0 || !surfaceLevels.has(t)) continue;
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
        if (!other && props && objects.filter((x) => x.type === o.type).length < MaxStoreTypeObjects) {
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
    // an object made outside an update: drawn, placed and bounded as an update's
    if (made && mark) {
      makeRenderObjects();
      if (list) setObjectBounds(list);
      // and with the layers set: an update applies them to the objects it finds (`applyLayers`)
      if (StoreLayers.some((l) => (layerState[l.key]?.layers.length ?? 0) > 0)) applyLayers(layerState);
      host?.objectsChanged();
    }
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
  ) {
    const kept = byTarget.get(target);
    if (kept) return kept;
    // a yield between the members made while nothing of the store is drawn (`particle-store.md` §2): many new targets
    // several tasks, a frame waiting on one member's span, not all of them
    if (objects.every((o) => !o.renderObject) && membersMade > 0) {
      await yieldTo(ctx, 'Creating target members', membersMade);
    }
    membersMade += 1;
    const t = targets.get(target)!;
    const targetProps = createParticleTargetPropsProvider(props)(t);
    // a surface made on the GPU with levels of detail: its member the coarsest level's (the finer ones as wanted)
    const levelProps =
      !nestedList && getStoreKind(t, targetProps, graphics) === 'texture-mesh'
        ? surfaceLevels.add(target, t, targetProps)
        : undefined;
    if (!levelProps) surfaceLevels.delete(target);
    const member = await createTargetMember(
      ctx,
      t,
      theme,
      levelProps ?? ({ ...targetProps, tryUseGpu: isStoreMemberGpu(targetProps) } as typeof targetProps),
      graphics,
      materialId,
    );
    // a surface made on the GPU: final (its count read back, its table where it stays) before its record is filled
    await (member.geometry as { arena?: { extracted?: Promise<void> } }).arena?.extracted;
    if (levelProps) {
      // its levels its values' (its record's a copy; an object of levels by ranges is made of such a member)
      surfaceLevels.setMember(target, member);
      const values = member.renderObject.values as unknown as MergeableValues;
      const arena = getArenaKey(values);
      const levels = surfaceLevels.getLevels(target, arena, values as never, (a) => a === arena);
      if (levels && values.lodLevels) ValueCell.update(values.lodLevels, levels);
    }
    byTarget.set(target, member);
    return member;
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
    memberObject = new Array<StoreObject | undefined>(capacity);
    storeCull = createStoreCull(capacity + 1);
    store.pool.capacity = capacity;
  }

  /** an object of the members merged as `like` (`key`): its pool the empty record's, none its member yet */
  function createObject(key: string, like: TargetMember, props: ParticleTargetRepresentationProps) {
    const { state } = like.renderObject;
    const type = like.renderObject.type as MergedType;
    // the shared values: a target member's without geometry, in cells of their own (the object's), the clip as drawn
    // now (its member's from when it was made, a cut moved since)
    const shared = createEmptyMergeMember(type, like.renderObject.values as unknown as MergeableValues);
    BaseGeometry.updateClip(shared as never, props.clip, true);
    // a color a member: the object's colors a table by segment, its members' all of one type from the start
    if (byMember) setMemberColor(shared, DefaultMemberColor);
    // an empty record: the shared values' cells (no geometry nor instances); a member's own cells those a fill writes
    const empty = pickMergeRecord(type, shared);
    const fillKeys = getSourceRecordFillKeys(type, shared, new Set(['tColor', 'tMarker']));
    const pool: MergeRecord[] = [];
    for (let m = 0; m <= capacity; ++m) {
      const record: { [k: string]: ValueCell<any> | undefined } = { ...empty };
      for (const k of fillKeys) record[k] = ValueCell.create(empty[k]!.ref.value);
      // a surface in the vertex arena: read as one by its record (`dIsoArena`: its table's base its segment's), the
      // arena it is of a record's own (`getArenaKey`: by its `meta`), none and nothing drawn until a member fills it
      if (type === 'texture-mesh') {
        record.dIsoArena = (shared as { dIsoArena?: ValueCell<boolean> }).dIsoArena;
        record.meta = ValueCell.create(undefined);
        if (record.drawIndirect) record.drawIndirect = ValueCell.create(undefined);
      }
      ValueCell.update(record.boundingSphere!, NoBounds);
      pool.push(record as MergeRecord);
    }
    const o: StoreObject = {
      key,
      type,
      renderObject: undefined,
      pool,
      shared,
      fillKeys,
      state,
      // a mesh's levels of detail the object's (its first member's): an object is of one set of ranges
      levels: type === 'mesh' ? setStoreMemberLevels(like.renderObject.values as never, undefined) : NoStoreLevels,
      reaches: new Float32Array(pool.length).fill(-1),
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

  /**
   * the object `member` is drawn by: the one of its merge (`getStoreObjectKey`; a list with templates' one), made
   * where there is none; past the objects a type has at most (`MaxStoreTypeObjects`) the type's first, one of levels
   * where it has (its member of other ranges then at its finest in them: `setStoreMemberLevels`; a tube at the
   * object's grid)
   */
  function objectOf(member: TargetMember, props: ParticleTargetRepresentationProps) {
    const { type, values } = member.renderObject;
    const key = nestedList ? 'nested' : getStoreObjectKey(type, values as never);
    for (const o of objects) if (o.key === key) return o;
    const ofType = objects.filter((o) => o.type === type);
    if (ofType.length < MaxStoreTypeObjects) return createObject(key, member, props);
    return ofType.find((o) => o.levels.length > 0) ?? ofType[0];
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

  /** the layers for the store's pages (made again where they grew: all written) */
  function ensureLayers() {
    const capacity = store.pageCapacity * StorePageSize;
    let grown = false;
    if (!byMember && colors.ref.value.count < capacity) {
      ValueCell.update(colors, createDataArray(capacity, 4, Uint8Array));
      grown = true;
    }
    if (markers.ref.value.count < capacity) {
      ValueCell.update(markers, createDataArray(capacity, 1, Uint8Array));
      grown = true;
    }
    return grown;
  }

  let colorScratch = new Uint8Array(0);
  let templateScratch = new Uint8Array(0);
  /**
   * the template whose colors `templateScratch` holds in this pass of `fillColors` (cleared before each: a theme's
   * colors another's), filled once for its block and its coarse levels'. Why: filled a block each, the yeast cell's
   * 31.5 M particles four times (itself and its three levels: 0.9 s of its 6 s load)
   */
  let templateFilled: ParticleList | undefined;
  function getTemplateColors(template: ParticleList, theme: Theme) {
    if (templateFilled !== template) {
      if (templateScratch.length < template.count * 4) templateScratch = new Uint8Array(template.count * 4);
      fillParticleColors(theme.color as ColorTheme<any>, template, templateScratch, 0);
      templateFilled = template;
    }
    return templateScratch;
  }
  /**
   * `block`'s colors into its store pages' texels: the ranges written. A template's coarse level's its template's
   * particles' (`coarse`: the theme's of the template, not of a sample). `templateFilled` cleared before a pass
   */
  function fillColors(block: StoreBlock, theme: Theme, ranges: number[]) {
    const page = pages.get(block.key)!;
    const n = block.count;
    const level = coarse.get(block.key);
    let source: Uint8Array;
    if (level) {
      const from = new Uint32Array(getTemplateColors(pages.get(level.of)!.list, theme).buffer);
      if (colorScratch.length < n * 4) colorScratch = new Uint8Array(n * 4);
      // a color a word
      const to = new Uint32Array(colorScratch.buffer);
      const { indices } = level;
      for (let i = 0; i < n; ++i) to[i] = from[indices[i]];
      source = colorScratch;
    } else if (block.template) {
      source = getTemplateColors(page.list, theme);
    } else {
      if (colorScratch.length < n * 4) colorScratch = new Uint8Array(n * 4);
      fillParticleColors(theme.color as ColorTheme<any>, page.list, colorScratch, 0);
      source = colorScratch;
    }
    const array = colors.ref.value.array;
    for (let k = 0; k < block.pages.length; ++k) {
      const lo = k << StorePageBits;
      const hi = Math.min(n, lo + StorePageSize);
      const at = block.pages[k] << StorePageBits;
      array.set(source.subarray(lo * 4, hi * 4), at * 4);
      ranges.push(at, at + hi - lo);
    }
  }

  /**
   * the tiles the store's occluder grid is of (`setOccluderGrid`: on each of its objects, the first visible one's
   * read: what the store hides whichever is drawn), and the grid of them (none: none)
   */
  let occluderTiles: ArrayLike<number> | undefined;
  let occluderSet = false;
  let occluder:
    | { readonly set: ParticleTileSet; readonly grid: ParticleDensityGrid; readonly tiles: ArrayLike<number> }
    | undefined;

  async function update(
    ctx: VisualContext,
    next: ParticleList,
    theme: Theme,
    props: ParticleTargetRepresentationProps,
  ) {
    // a list with templates: its targets by the flattened list's ids (its templates' moved past the top list's), what
    // its themes and members are keyed by
    membersMade = 0;
    objectsMade = false;
    updating = { theme, props };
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
    const kept = !propsChanged && !sizeChanged && !!currentTargets;
    const replaced =
      kept && changedTargets.length > 0 && !nested && replacesInPlace(changedTargets, targets, props)
        ? new Set(changedTargets)
        : undefined;
    // a list with templates where it had none, or the other way (what the store draws of it another): all made again
    const nestedChanged = nested !== nestedList;
    nestedList = nested;
    const newMembers = !kept || nestedChanged || (changedTargets.length > 0 && !replaced);
    // an id mapped now that was not: a retargeted page's particles of it have no run in its block, written again
    const gainedTargets = !!currentTargets && hasNewTargets(currentTargets, targets);
    if (newMembers) {
      for (const member of byTarget.values()) retire(member);
      byTarget = new Map();
      acceptedByTarget = new Map();
      surfaceLevels.clear();
    }
    // the same colors and by member before: the targets new since alone asked (a step's view: thousands of targets)
    const known = !colorChanged && byMember && !newMembers ? currentTargets : undefined;
    // a slot list of no pages (an empty view) keeps the mode: its theme colors no target, made again for the next
    const memberColors = next.pages?.pages.length === 0 ? byMember : isByMember(theme, targets, known, replaced);
    const modeChanged = memberColors !== byMember;
    byMember = memberColors;
    // the same pages again (a theme, props or clipping changed): no page changed, not all of them written again
    const changes =
      !newMembers && !modeChanged && list
        ? list.pages && list.pages === next.pages
          ? { from: list.pages, added: [], removed: [], posed: [], retargeted: [] }
          : ParticleSlots.getChanges(list, next)
        : undefined;
    // all made again (its pages, members and object): counted in timing mode, a cost of every page's
    if (!changes) UserTiming.span('store: reset', reset);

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
    for (let m = 0; m < store.pool.count; ++m) {
      const t = store.pool.targets[m];
      if (t < 0 || poolTargets[m] === t) continue;
      const member = await getMember(ctx, t, targets, theme, props);
      const o = objectOf(member, props);
      clearExtras(m);
      const before = memberObject[m];
      if (before && before !== o) clearMember(before, m);
      memberObject[m] = o;
      const memberValues = member.renderObject.values as unknown as MergeableValues;
      // a mesh of other ranges than its object's (past the objects a type has): at its finest in them
      if (o.levels.length > 0) setStoreMemberLevels(memberValues as never, o.levels);
      const values = o.pool[m];
      UserTiming.span('store: fill member', () => fillMergeRecord(values, memberValues, o.fillKeys));
      if (byMember) setMemberColor(values, (theme.color as ColorTheme<any>).targetColor!(t)!);
      // a member's bounds none of its own: the object's the last member's
      ValueCell.update(values.boundingSphere, NoBounds);
      poolTargets[m] = t;
      UserTiming.span('store: replace geometry', () => o.renderObject?.merged.replaceGeometry(m));
      o.changedMembers.add(m);
      storeChanges.members.add(m);
      // a pose places the geometry's point x at p + R (x - c): within |C - c| + r of its particle
      const ibs = values.invariantBoundingSphere.ref.value;
      o.reaches[m] = Vec3.distance(ibs.center, ParticleTarget.getCenter(targets.get(t)!) ?? Origin) + ibs.radius;
      storeCull.reaches[m] = o.reaches[m];
    }
    refreshArena();
    UserTiming.span('store: members', () => {
      // the store's changes every object's culler's (one made by this update its first sync's: every page)
      for (const o of [...objects, storeCull]) {
        // appended one by one: a spread of a store's every page (a reset of a large view) is past the arguments' limit
        arrayExtend(o.pending.written, storeChanges.written);
        arrayExtend(o.pending.released, storeChanges.released);
        arrayExtend(o.pending.runs, storeChanges.runs);
        arrayExtend(o.pending.extras, storeChanges.extras);
        arrayExtend(o.pending.copies, storeChanges.copies);
        o.pending.grown = o.pending.grown || storeChanges.grown;
        for (const m of storeChanges.members) o.pending.members.add(m);
      }
      for (const m of storeChanges.members) {
        const o = m < capacity ? memberObject[m] : undefined;
        if (!o) continue;
        setMemberCount(o, m, m < store.pool.count ? store.pool.counts[m] : 0);
        if (o.type === 'texture-mesh') for (const x of objects) if (x.extras.has(m)) setMemberCount(x, m, o.counts[m]);
      }
      setObjectBounds(next);
    });

    // colors by member: the theme's changed, every member's again (its segment's texel)
    if (byMember && colorChanged && changes) {
      const targetColor = (theme.color as ColorTheme<any>).targetColor!;
      for (let m = 0; m < store.pool.count; ++m) {
        const t = poolTargets[m];
        const o = memberObject[m];
        if (t < 0 || !o) continue;
        setMemberColor(o.pool[m], targetColor(t)!);
        o.changedMembers.add(m);
        for (const x of objects) {
          if (!x.extras.has(m)) continue;
          setMemberColor(x.pool[m], targetColor(t)!);
          x.changedMembers.add(m);
        }
      }
    }

    // the layers: all where they are new or the theme changed, else the pages written; colors by member none. The
    // markers all cleared where the store's texels are laid out again, else those of the pages written (a store page's
    // texels another tile's before, marked or not): a theme changed keeps what is marked
    const layersMade = ensureLayers();
    const all = layersMade || !changes || colorChanged || poolMade || storeChanges.grown;
    const clearMarkers = layersMade || !changes || poolMade || storeChanges.grown;
    const ranges: number[] = [];
    UserTiming.span('store: colors', () => {
      templateFilled = undefined;
      if (all) {
        if (!byMember) {
          for (const block of store.blockList) fillColors(block, theme, ranges);
          TextureChanges.update(colors, undefined);
        }
      } else if (written.length > 0) {
        for (const block of written) {
          if (byMember) pushBlockRanges(block, ranges);
          else fillColors(block, theme, ranges);
        }
        if (!byMember) TextureChanges.update(colors, ranges);
      }
    });
    // the copies' markers cleared with the store's, and where its templates or their copies changed
    if (clearMarkers || storeChanges.copies.length > 0 || written.some((b) => b.template)) layoutCopyMarkers();
    if (clearMarkers) {
      markers.ref.value.array.fill(0);
      ValueCell.updateIfChanged(markedCount, 0);
      setStoreMarkers();
      TextureChanges.update(markers, undefined);
    } else if (written.length > 0 && storeCells.markerStatus.ref.value !== 0) {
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
    releaseRetired();
    // the layers on the store's texels as now laid out: all where laid out again or its templates or their copies
    // changed (the copies' own too), else the pages written alone (the others' texels at the same store indices)
    if (StoreLayers.some((l) => (layerState[l.key]?.layers.length ?? 0) > 0)) {
      const relaid = all || objectsMade || storeChanges.copies.length > 0 || written.some((b) => b.template);
      if (relaid) applyLayers(layerState);
      else if (written.length > 0) {
        const writtenRanges: number[] = [];
        for (const block of written) pushBlockRanges(block, writtenRanges);
        applyLayers(layerState, writtenRanges);
      }
    }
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

  /** a store index's slot, -1 where its page holds none */
  function slotOf(index: number) {
    const p = index >> StorePageBits;
    const j = index & (StorePageSize - 1);
    if (p >= store.pageCount) return -1;
    const o = p * PageRecordWords;
    if (j >= store.records[o + 6]) return -1;
    return store.records[o + 7] + j;
  }

  /** a slot's store index, -1 where none (a list with templates: a top particle's, its leaves' block's) */
  function indexOf(slot: number) {
    if (!list!.pages) {
      const block = store.getBlock(0);
      if (!block || slot < 0 || slot >= block.count) return -1;
      return (block.pages[slot >> StorePageBits] << StorePageBits) + (slot & (StorePageSize - 1));
    }
    const page = ParticleSlots.findPage(list!, slot);
    if (page < 0) return -1;
    const block = store.getBlock(list!.pages!.pages[page].start);
    if (!block) return -1;
    const j = slot - block.start;
    if (j < 0 || j >= block.count) return -1;
    return (block.pages[j >> StorePageBits] << StorePageBits) + (j & (StorePageSize - 1));
  }

  /**
   * The path of template page `page`'s particle `j` in copy `copy` (the cull's: the templates' copies in the store's
   * order, `ParticlePageStore.templates`), undefined where none
   */
  function copyPathOf(page: number, j: number, copy: number) {
    if (copy < 0) return;
    let base = 0;
    for (const t of store.templates) {
      const n = t.copies.tops.length;
      if (copy >= base + n) {
        base += n;
        continue;
      }
      const k = t.pages.indexOf(page);
      if (k < 0) return;
      // a coarse level's particle its template's (`coarse`)
      const local = k * StorePageSize + j;
      const level = coarse.get(t.key);
      return { top: t.copies.tops[copy - base], local: level ? level.indices[local] : local };
    }
  }

  function getLoci(pickingId: PickingId): ModelLoci | undefined {
    if (!list || !objects.some((o) => o.renderObject?.id === pickingId.objectId)) return undefined;
    // a template's particle: its copy the pick's (gathered from the composed pose it drew: `paged-pick.ts`), its path
    // (the copy's top particle, its index in the template)
    const page = pickingId.instanceId >> StorePageBits;
    if (page < store.pageCount && store.records[page * PageRecordWords + PageFlagsWord] & TemplatePage) {
      const copy = pickingId.copyId ?? -1;
      const path = copyPathOf(page, pickingId.instanceId & (StorePageSize - 1), copy);
      return path ? ParticleNesting.ofInstance(list, path.top, path.local) : EmptyLoci;
    }
    const slot = slotOf(pickingId.instanceId);
    if (slot < 0) return EmptyLoci;
    return Particle.Loci(list, OrderedSet.ofSingleton(slot));
  }

  /** `locals` (template particles) as the store indices of a block of their template (a coarse level's: its sample's) */
  function storeIndicesOf(key: number, pages: Int32Array, locals: OrderedSet<number>) {
    const inLevel = getLevelLocals(key);
    const indices: number[] = [];
    OrderedSet.forEach(locals, (local) => {
      const j = inLevel ? inLevel.get(local) : local;
      if (j === undefined) return;
      const page = pages[j >> StorePageBits];
      if (page !== undefined) indices.push((page << StorePageBits) + (j & (StorePageSize - 1)));
    });
    indices.sort((a, b) => a - b);
    return indices;
  }

  /**
   * template `of`'s marks (the store's markers of its particles, every copy's) made each copy's and cleared: before
   * an action that takes away from a part of them (a copy's, one instance), not all of the template's
   */
  function spreadTemplateMarks(of: number) {
    const array = markers.ref.value.array;
    let marked = false;
    for (const { pages } of templateBlocks.get(of) ?? []) {
      for (let i = 0; i < pages.length && !marked; ++i) {
        const lo = pages[i] << StorePageBits;
        for (let k = lo; k < lo + StorePageSize && !marked; ++k) marked = array[k] !== 0;
      }
    }
    if (!marked) return false;
    for (const { copy } of templateCopies.get(of) ?? []) copyMarkers.include(copy, array);
    for (const { pages } of templateBlocks.get(of) ?? []) {
      for (let i = 0; i < pages.length; ++i) {
        const lo = pages[i] << StorePageBits;
        const hi = (pages[i] + 1) << StorePageBits;
        addMarkedCount(-getMarkedCount(array, lo, hi));
        array.fill(0, lo, hi);
      }
    }
    return true;
  }

  /**
   * `loci`'s copies marked (a list with templates'): its top particles placing a copy that copy whole, its paths a
   * copy's particles by their template's store indices; the same particles of every copy of a template (a selection
   * by entity: `ParticleNesting.ofTemplateParticles`) the template's (the store's markers of its particles, read by
   * every copy: no block a copy); its other particles left to the store's markers. An action taking away from a part of
   * a template's marks makes them each copy's first. Whether the copies' markers changed, and the store's
   */
  function markCopies(loci: ModelLoci, action: MarkerAction) {
    const none = { copies: false, store: false };
    if (copyMarkers.copyCount === 0) return none;
    if (isEveryLoci(loci)) return { copies: copyMarkers.markAll(action), store: false };
    if (!Particle.isLoci(loci) || loci.particles !== list) return none;
    // a bit set, not a toggle
    const adds = MarkerActions.isAdding(action) && action !== MarkerAction.Toggle;
    let copies = false;
    let storeChanged = false;
    const spread = (of: number) => {
      if (adds || !spreadTemplateMarks(of)) return;
      copies = true;
      storeChanged = true;
    };
    // a copy at every level it may be drawn at (its template's block and its coarse levels')
    OrderedSet.forEach(loci.indices, (top) => {
      const entries = copyOfTop.get(top);
      if (!entries) return;
      spread(templateOf(entries[0].key));
      for (const { copy } of entries) if (copyMarkers.markCopy(copy, action)) copies = true;
    });
    const partial = loci.partial;
    if (!partial) return { copies, store: storeChanged };
    // by template: the same particles of each of its copies (an entity's) its own
    const byTemplate = new Map<number, number[]>();
    for (let k = 0; k < partial.tops.length; ++k) {
      const entries = copyOfTop.get(partial.tops[k]);
      if (!entries) continue;
      const of = templateOf(entries[0].key);
      let ks = byTemplate.get(of);
      if (!ks) byTemplate.set(of, (ks = []));
      ks.push(k);
    }
    const array = markers.ref.value.array;
    for (const [of, ks] of byTemplate) {
      const blocks = templateBlocks.get(of) ?? [];
      const locals = partial.locals[ks[0]];
      const whole =
        ks.length === blocks[0]?.tops &&
        ks.every((k) => partial.locals[k] === locals || OrderedSet.areEqual(partial.locals[k], locals));
      if (whole && action !== MarkerAction.Toggle) {
        for (const { key, pages } of blocks) {
          const indices = storeIndicesOf(key, pages, locals);
          if (indices.length === 0) continue;
          addMarkedCount(-getMarkedCountAt(array, indices));
          applyMarkerAction(array, SortedArray.ofSortedArray(indices), action);
          addMarkedCount(getMarkedCountAt(array, indices));
        }
        storeChanged = true;
        // taken away: from a copy's own marks of them too
        if (!adds) {
          for (const k of ks) {
            for (const { copy, key, pages } of copyOfTop.get(partial.tops[k])!) {
              if (!copyMarkers.isMarked(copy)) continue;
              const indices = storeIndicesOf(key, pages, partial.locals[k]);
              if (copyMarkers.markIndices(copy, SortedArray.ofSortedArray(indices), action)) copies = true;
            }
          }
        }
        continue;
      }
      spread(of);
      for (const k of ks) {
        for (const { copy, key, pages } of copyOfTop.get(partial.tops[k])!) {
          // a level's particles those of its sample (by their indices in it), the others none
          const indices = storeIndicesOf(key, pages, partial.locals[k]);
          if (indices.length === 0) continue;
          if (copyMarkers.markIndices(copy, SortedArray.ofSortedArray(indices), action)) copies = true;
        }
      }
    }
    return { copies, store: storeChanged };
  }

  /** a coarse level's particles by their template particles' indices (none for a template's own block) */
  function getLevelLocals(key: number) {
    const level = coarse.get(key);
    if (!level) return undefined;
    let m = levelLocals.get(key);
    if (!m) {
      m = new Map();
      for (let i = 0; i < level.indices.length; ++i) m.set(level.indices[i], i);
      levelLocals.set(key, m);
    }
    return m;
  }

  function mark(loci: ModelLoci, action: MarkerAction) {
    if (!list || !objects.some((o) => o.renderObject)) return false;
    const capacity = store.pageCapacity * StorePageSize;
    ValueCell.updateIfChanged(markValues.instanceCount, capacity);
    const byCopies = markCopies(loci, action);
    const copiesChanged = byCopies.copies;
    // a template's marks in the store's markers: uploaded whole (a template's pages, its levels' too), its aggregates
    // by the marked count its writers kept (`Visual.mark` not told)
    if (byCopies.store) {
      TextureChanges.update(markers, undefined);
      setStoreMarkers();
    }
    const storeChanged = markStore(loci, action, capacity) || byCopies.store;
    if (!copiesChanged && !storeChanged) return false;
    if (copiesChanged) copyMarkersVersion += 1;
    setObjectMarkers(copiesChanged);
    return true;
  }

  /**
   * `loci`'s store indices as runs (`[start, end)` to `f`): its slots' (a flat list's, a list with templates' own
   * leaves), and of a list with templates the particles of a template it holds in every copy
   * (`getTemplateWideLocals`), at each of its levels; every loci all of them
   */
  function forEachStoreRun(loci: ModelLoci, capacity: number, f: (start: number, end: number) => void) {
    if (isEveryLoci(loci)) {
      f(0, capacity);
      return;
    }
    if (!list || !Particle.isLoci(loci)) return;
    if (loci.particles !== list && !slotVersions.has(loci.particles)) return;
    const indices: number[] = [];
    OrderedSet.forEach(loci.indices, (slot) => {
      const i = indexOf(slot);
      if (i >= 0) indices.push(i);
    });
    for (const t of store.templates) {
      const template = templateLists.get(t.key);
      if (!template) continue;
      const locals = getTemplateWideLocals(list, template, t.copies.tops, loci);
      if (!locals) continue;
      for (const { key, pages } of templateBlocks.get(t.key) ?? []) {
        for (const i of storeIndicesOf(key, pages, locals)) indices.push(i);
      }
    }
    if (indices.length === 0) return;
    indices.sort((a, b) => a - b);
    let start = indices[0];
    let end = start + 1;
    for (let k = 1; k < indices.length; ++k) {
      const i = indices[k];
      if (i === end) end += 1;
      else if (i > end) {
        f(start, end);
        start = i;
        end = i + 1;
      }
    }
    f(start, end);
  }

  function setLayers(layers: TargetLayers) {
    for (const l of StoreLayers) {
      const value = layers[l.key];
      if (value !== undefined) (layerState as Record<string, unknown>)[l.key] = value;
    }
    applyLayers(layers);
  }

  /**
   * `layers` (each given its kind's again) on the store's texels and its copies': a kind with layers its define on
   * (by instance), its texels by store index, its copies' own (a list with templates'); the object's transparency and
   * emission averages by them (a copy's at least a half), its members' (what the merged object averages). `ranges`
   * (`[start, end)` store index pairs): those texels alone written again and uploaded, the copies' own kept (an
   * update's pages written, its templates and their copies the same)
   */
  function applyLayers(layers: TargetLayers, ranges?: readonly number[]) {
    if (objects.length === 0 || !list) return;
    const capacity = store.pageCapacity * StorePageSize;
    let copiesChanged = false;
    // the copies' blocks within the budget (`CopyLayerRoom`), the kinds kept (not given) holding theirs
    const budget = getCopyBlockBudget(graphics);
    const room: CopyLayerRoom = { bytes: budget, coarse: 0 };
    if (!ranges) {
      for (const [key, byTemplate] of copyLayerStates) {
        if (layers[key]) continue;
        const size = getCopyLayerSize(key);
        for (const [of, byCopy] of byTemplate) {
          const span = getCopyLayerSpan(templateBlocks.get(of));
          for (const st of byCopy.values()) if (st.block) room.bytes -= span * size;
        }
      }
    }
    // sorted and merged (a gap's texels written again as well: all by the layers), undefined: most of them, all
    const sorted = ranges && TextureChanges.mergeRanges(ranges, capacity);
    for (const l of StoreLayers) {
      const value = layers[l.key] as AnyLayers | undefined;
      if (!value) continue;
      const on = value.layers.length > 0;
      const size = getCopyLayerSize(l.key);
      const cell = layerCells.get(l.tex)!;
      if (on && sorted && cell.ref.value.count >= capacity) {
        const array = cell.ref.value.array;
        for (let k = 0; k < sorted.length; k += 2) array.fill(0, sorted[k] * size, sorted[k + 1] * size);
        for (const layer of value.layers) {
          forEachStoreRun(layer.loci, capacity, (start, end) =>
            forEachRangeIn(sorted, start, end, (s, e) => writeLayerItems(l.key, array, s, e, layer)),
          );
        }
        TextureChanges.update(cell, sorted);
      } else if (on) {
        if (cell.ref.value.count < capacity) ValueCell.update(cell, createDataArray(capacity, size, Uint8Array));
        const array = cell.ref.value.array;
        array.fill(0);
        for (const layer of value.layers) {
          forEachStoreRun(layer.loci, capacity, (start, end) => writeLayerItems(l.key, array, start, end, layer));
        }
        TextureChanges.update(cell, undefined);
      } else if (cell.ref.value.count > 1) {
        ValueCell.update(cell, createDataArray(1, size, Uint8Array));
      }
      for (const o of objects) {
        const values = o.shared as unknown as Record<string, ValueCell<any>>;
        if (values[l.type]) ValueCell.updateIfChanged(values[l.type], 'instance');
        ValueCell.updateIfChanged(values[l.define], on);
      }
      // the copies' own (a list with templates'), not by store index: as they were where texels alone are written
      if (ranges) continue;
      const byTemplate = new Map<number, Map<number, CopyState>>();
      if (on) {
        for (const t of store.templates) {
          const template = templateLists.get(t.key);
          if (!template) continue;
          const blockBytes = getCopyLayerSpan(templateBlocks.get(t.key)) * size;
          const states = getCopyLayerStates(list, template, t.copies.tops, l.key, value, room, blockBytes);
          if (states.size > 0) byTemplate.set(t.key, states);
        }
      }
      if (byTemplate.size > 0 || (copyLayerStates.get(l.key)?.size ?? 0) > 0) copiesChanged = true;
      copyLayerStates.set(l.key, byTemplate);
    }
    if (!copyLayersWarned) copyLayersWarned = warnCopyLayerRoom(room, budget);
    if (copiesChanged) {
      copyLayerBuffer = encodeCopyLayers(store.templates, copyLayerStates, {
        templateOf,
        levelOf: (key) => coarse.get(key),
        countOf: (key) => pages.get(key)?.list.count ?? 0,
      });
      copyLayerVersion += 1;
    }
    // the averages: the store's texels', at least a half where a copy has its own
    const average = (key: CopyLayerKey, get: (array: Uint8Array, count: number) => number) => {
      const cell = layerCells.get(StoreLayers.find((l) => l.key === key)!.tex)!;
      const own = cell.ref.value.count > 1 ? get(cell.ref.value.array, capacity) : 0;
      return (copyLayerStates.get(key)?.size ?? 0) > 0 ? Math.max(own, 0.5) : own;
    };
    if (layers.transparency || layers.emissive || layers.wiggle) {
      const transparency = average('transparency', getTransparencyAverage);
      const emissive = average('emissive', getEmissiveAverage);
      const wiggle = average('wiggle', getWiggleAverage);
      for (const o of objects) {
        for (let m = 0; m < o.pool.length; ++m) {
          const record = o.pool[m] as unknown as Record<string, ValueCell<number> | undefined>;
          if (record.transparencyAverage) ValueCell.updateIfChanged(record.transparencyAverage, transparency);
          if (record.emissiveAverage) ValueCell.updateIfChanged(record.emissiveAverage, emissive);
          if (record.wiggleAverage) ValueCell.updateIfChanged(record.wiggleAverage, wiggle);
          o.changedMembers.add(m);
        }
      }
    }
  }

  /** the store's marked entries changed by `delta` (a writer of its markers other than `Visual.mark`) */
  function addMarkedCount(delta: number) {
    if (delta !== 0) ValueCell.update(markedCount, markedCount.ref.value + delta);
  }

  /** the store's markers' aggregates by their marked count (`storeCells`; a status of 0 or -1) */
  function setStoreMarkers() {
    const capacity = store.pageCapacity * StorePageSize;
    const average = capacity === 0 ? 0 : markedCount.ref.value / capacity;
    const status = average === 0 ? 0 : -1;
    ValueCell.updateIfChanged(storeCells.markerAverage, average);
    ValueCell.updateIfChanged(storeCells.markerStatus, status);
    ValueCell.updateIfChanged(storeCells.uMarker, status);
  }

  /**
   * The object's marker aggregates (`markerCells`) by the store's and the copies' markers: the store's where no copy
   * is marked, else read per instance (`uMarker` -1), its average not known but above 0; `moved`: the uniform's version
   * moved all the same (the object updated, the culler's sync uploading the copies')
   */
  function setObjectMarkers(moved: boolean) {
    const storeAverage = storeCells.markerAverage.ref.value;
    const storeStatus = storeCells.markerStatus.ref.value;
    const anyCopy = copyMarkers.markedCount > 0;
    const average = anyCopy ? (storeAverage > 0 ? storeAverage : 0.5) : storeAverage;
    const status = anyCopy ? -1 : storeStatus;
    // the store's markers stood for by its status (their changes' upload deferred, `Visual.mark`): read per instance
    // now, what was deferred uploaded
    if (status === -1 && storeStatus !== -1) TextureChanges.update(markers, []);
    ValueCell.updateIfChanged(markerCells.markerAverage, average);
    ValueCell.updateIfChanged(markerCells.markerStatus, status);
    if (moved) ValueCell.update(markerCells.uMarker, status);
    else ValueCell.updateIfChanged(markerCells.uMarker, status);
  }

  function markStore(loci: ModelLoci, action: MarkerAction, capacity: number) {
    const lociApply: Visual.LociApply = (loci, apply) => {
      if (isEveryLoci(loci)) return apply(Interval.ofBounds(0, capacity));
      if (!Particle.isLoci(loci) || Particle.isLociEmpty(loci)) return false;
      const indices: number[] = [];
      OrderedSet.forEach(loci.indices, (slot) => {
        const i = indexOf(slot);
        if (i >= 0) indices.push(i);
      });
      if (indices.length === 0) return false;
      indices.sort((a, b) => a - b);
      let changed = false;
      let start = indices[0];
      let end = start + 1;
      for (let k = 1; k < indices.length; ++k) {
        const i = indices[k];
        if (i === end) {
          end += 1;
          continue;
        }
        if (apply(Interval.ofBounds(start, end))) changed = true;
        start = i;
        end = i + 1;
      }
      if (apply(Interval.ofBounds(start, end))) changed = true;
      return changed;
    };
    return Visual.mark({ values: markValues } as unknown as GraphicsRenderObject, loci, action, lociApply);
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
    applyState(apply) {
      for (const o of objects) if (o.renderObject) apply(o.renderObject);
    },
    setTransform(transform, transient) {
      const placed = !Mat4.areEqual(placement, transform, 0);
      Mat4.copy(placement, transform);
      Mat4.copy(preview, transient);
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
    setLayers,
    setLevelsHeld(held) {
      surfaceLevels.setHeld(held);
    },
    destroy() {
      disposed = true;
      surfaceLevels.dispose();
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
