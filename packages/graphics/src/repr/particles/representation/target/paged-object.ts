/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Sphere3D } from '@molstar/core/math/geometry';
import { type Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { PagedCullChanges } from '@molstar/graphics/gl/compute/paged-cull';
import type { MarkerAction } from '@molstar/core/util/marker-action';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { Clip } from '@molstar/core/util/clip';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Loci as ModelLoci } from '@molstar/model/model/loci';
import type { GraphicsRenderObject, MergedGraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { VisualContext } from '../../../visual.js';
import type { ParticleTargetRepresentationProps } from './common.js';
import type { TargetLayers } from './layers.js';
import type { ParticlePageStore } from './page-store.js';
import type { RuntimeContext } from '@molstar/core/task';
import {
  getSourceRecordFillKeys,
  pickMergeRecord,
  type MergeableValues,
  type MergedType,
  type MergeRecord,
} from '@molstar/graphics/gl/renderable/merged';
import type { RenderableState } from '@molstar/graphics/gl/renderable';
import type { TargetMember } from './member.js';

/**
 * An object of a page store: the members of one merge of it (`getStoreObjectKey`), drawn and culled as one merged
 * object. Its pool of the store's every member (a record a member, filled with a target's values: the cells of
 * `fillKeys` a record's own, the others the empty record's, of what the source holds) and one more of no geometry; a
 * member of another object the empty record here, its reach below 0 (none of its instances this object's cull's:
 * `MergedInstanceSource.paged`); no render object a member
 */
export interface StoreObject {
  readonly key: string;
  readonly type: MergedType;
  /** of sticks: the object of their balls it draws beside (`MergedInstanceSource.paged.companionOf`) */
  readonly companionOf?: StoreObject;
  /** what its source has of it (`MergedInstanceSource.paged`) */
  paged?: object;
  renderObject: MergedGraphicsRenderObject | undefined;
  readonly pool: MergeRecord[];
  /** the values the members share (a copy of a target member's: defines, uniforms, props, clip), the object's */
  readonly shared: MergeableValues;
  readonly fillKeys: readonly string[];
  /** its members' material (`getTargetMaterialId`): the uniforms of one are of all its objects of a shader */
  readonly materialId: number;
  /** its first member's state: the render object's a copy (disposed when dropped, the members and later objects not) */
  readonly state: RenderableState;
  /**
   * per member its geometry's reach from its target's center (the culler's: a particle's sphere its scale times it),
   * below 0 where the member is not this object's
   */
  readonly reaches: Float32Array;
  /** by member its bounding sphere's center from its particle, three each (`StageRowsPart.offsets`) */
  readonly offsets: Float32Array;
  /** per member its instance count as its cell holds it, and its bounds (none but the last's) */
  readonly counts: Int32Array;
  readonly bounds: Float64Array;
  readonly sphere: Sphere3D;
  changedMembers: Set<number>;
  countedMembers: Set<number>;
  /**
   * of surfaces in the vertex arena: the members of another object it draws levels of (their surfaces of those levels
   * in its arena, `writeSurfaceLevels`), each with the surface its record is filled by; of sticks all its members
   */
  readonly extras: Map<number, TargetMember>;
  /** the store's changes since its culler's last sync (merged across updates) */
  pending: ReturnType<typeof emptyChanges>;
}

export function emptyChanges() {
  return {
    written: [] as number[],
    released: [] as number[],
    copies: [] as number[],
    members: new Set<number>(),
    grown: false,
  };
}

/**
 * what the cullers of a store's objects share (`MergedInstanceSource.paged.shared`): the store's changes once, its
 * members' reaches whatever their object
 */
export function createStoreCull(members: number) {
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
}

/** a member's bounds none of its own (the last member's the object's): skipped where the object's are made */
export const NoBounds = Sphere3D.create(Vec3.create(NaN, NaN, NaN), NaN);

/** `size` empty records of an object of `shared` values, and the cells a fill writes: a record's own */
export function createRecordPool(type: MergedType, shared: MergeableValues, size: number) {
  // an empty record: the shared values' cells (no geometry nor instances); a member's own cells those a fill writes
  const empty = pickMergeRecord(type, shared);
  const fillKeys = getSourceRecordFillKeys(type, shared, new Set(['tColor', 'tCopyColor', 'tMarker']));
  const pool: MergeRecord[] = [];
  for (let m = 0; m < size; ++m) {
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
  return { pool, fillKeys };
}

/** the store's templates' coarse levels' blocks by key (the store object's `coarse`) */
export type StoreCoarseLevels = Map<number, { readonly of: number; readonly indices: Int32Array }>;

/** The page store's objects of a slot list's targets (`ParticleTargetRepresentation` on GPU culling) */
export interface TargetSlotsObject {
  /** what draws the store: an object a merge of its members (particle-store.md §2), none before its first member */
  readonly renderObjects: readonly MergedGraphicsRenderObject[];
  readonly store: ParticlePageStore;
  /**
   * `list` (a slot list) drawn: by its changes from the last list where it is that one's next version, else all.
   * `reset` false: where all, or the objects (more targets than the pools have room for), were made again and something
   * is drawn, nothing is done and it is `false`, another object to be made in this one's place, which draws till then
   * (particle-store.md §3). `before`: the object made in place of, its targets' surfaces drawn by this one too till the
   * first of its own of each is
   */
  update(
    ctx: VisualContext,
    list: ParticleList,
    theme: Theme,
    props: ParticleTargetRepresentationProps,
    reset?: boolean,
    before?: TargetSlotsObject,
  ): Promise<boolean>;
  /** what it was made with: its buffers are that context's */
  readonly graphics: GraphicsContext | undefined;
  /** what draws `target` of `id` finer than its coarsest surface, by level; none where it is not drawn so */
  getDrawnSurfaces(id: number, target: ParticleTarget): readonly (TargetMember | undefined)[] | undefined;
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

/** Who holds a store's object: told where what it draws changed by itself, its work run between the owner's updates */
export interface TargetPagedHost {
  told(): void;
  /** its objects are others, outside an update (one made for a level's surfaces of another arena) */
  objectsChanged(): void;
  run(turn: (runtime: RuntimeContext) => Promise<void>): Promise<void>;
}
