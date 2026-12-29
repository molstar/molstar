/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createEmptyInstanceGrid } from '@molstar/core/math/geometry/instance-grid';
import { ValueCell } from '@molstar/core/util';
import type { PagedCullChanges, PagedCullSource } from '../compute/paged-cull.js';
import type { GraphicsRenderObject } from '../render-object.js';
import {
  BaseTexSpecs,
  getMergedTypeDescriptor,
  getMergeRecordKeys,
  type MergeableValues,
  type MergedTexSpec,
  type MergedType,
  type MergeRecord,
} from './merge-key.js';
import type { SharedLayers } from './shared-layers.js';

/**
 * The instances of a merged object kept elsewhere (a page store, `page-store.ts`), culled and composed on the GPU by a
 * culler of its own (`merged-paged-culler.ts`): a member's instances its `instanceCount` (the store's live count of
 * it), so the segments come out as the store's members; its per-instance layers the source's cells (written and logged
 * by range, `TextureChanges`). An instance count changed is not a new layout of the geometry: the segments and the
 * segment table made again alone
 */
export interface MergedInstanceSource {
  /**
   * the layers of instance granularity by texture key (`tColor`, `tMarker`, ...): the merged object's own cells; one map
   * for all the objects that read them, held once on the GPU (`SharedLayers`)
   */
  readonly layers: SharedLayers;
  /**
   * the markers' aggregates of its marker layer (`Visual.mark` on the layer sets them): the merged object's own cells,
   * not the members' (their instances have no markers of their own); the marked lists not used (no counts a member)
   */
  readonly markers?: {
    readonly markerAverage: ValueCell<number>;
    readonly markerStatus: ValueCell<number>;
    readonly uMarker: ValueCell<number>;
  };
  /**
   * the members whose cells it changed since the last call (their counts, bounds, a fill, `fillMergeRecord`): what
   * `sync` reads of the members, the others' cells not read (undefined: all). A values object's reads are slow and
   * scattered, thousands of members an update with a few of them changed
   */
  takeMembers?(): Iterable<number> | undefined;
  /**
   * per member its instance count and placed bounds as its cells hold them, the source's typed copies: what `sync` and
   * the culler read of the members `take` tells of (their count or bounds changed alone), not their cells
   */
  readonly counts?: MergedSourceCounts;
  /**
   * its members with their instances written out (`getMergedMembers`: geometry export, debug helpers): as large as an
   * object of its own instances, made when asked for
   */
  getMembers?(): readonly GraphicsRenderObject[];
  /**
   * a page store's instances (`ParticlePageStore`, `paged-cull.ts`): culled and composed on the GPU by a culler of its
   * own (`merged-paged-culler.ts`); its changes taken at each sync, its members' reaches (a member's
   * geometry's from its center: a particle's sphere its scale times it; below 0: a member of the store that is not
   * this object's, another object's of the store: none of its instances culled into this one)
   */
  readonly paged: {
    readonly source: PagedCullSource;
    takeChanges(): PagedCullChanges;
    readonly reaches: ArrayLike<number>;
    /** by member its bounding sphere's center from its particle, three each (`StageRowsPart.offsets`); none: at it */
    readonly offsets?: ArrayLike<number>;
    /**
     * the `paged` of another object of the store this one draws beside (the sticks of balls): the copies that object's
     * finest stage draws, from its regions; no stage, region nor copy culled of its own (`particle-store.md` §2)
     */
    readonly companionOf?: object;
    /**
     * of a store drawn by several objects (a source each, the same `shared`): its changes taken once and its members'
     * reaches whatever their object, for the one culler they share (`merged-paged-culler.ts`); none: a culler its own
     */
    readonly shared?: { takeChanges(): PagedCullChanges; readonly reaches: ArrayLike<number> };
    /**
     * its copies' markers (a nested list's: a template particle drawn once a copy from one store index, its store
     * marker every copy's), uploaded where its version changed: the words (two a copy), then the blocks' bytes; none
     * without copies
     */
    readonly copyMarkers?: {
      readonly version: number;
      readonly words: Uint32Array;
      readonly bytes: Uint8Array;
      readonly byteLength: number;
      /** the bytes changed since the last call (`[start, end)` pairs in `bytes`), undefined all of them */
      takeChanged(): readonly number[] | undefined;
    };
    /**
     * its copies' own layers (a nested list's, `CulledSchema.sCopyLayers`): uploaded whole where its version changed;
     * none without a copy's
     */
    readonly copyLayers?: { readonly version: number; readonly buffer: Uint32Array };
    /** the copies' instances a frame draws at most, by their levels (`PagedCullView.maxInstances`; 0: no cap) */
    readonly maxInstances?: number;
    /**
     * told what a view drew, where its `version` is another or once a while (`PagedWantsMs`): the draw records read
     * back (`records`: `blocks` levels of `segments` records of `stride` bytes, a record's second word its instances),
     * so its owner knows the levels its members' copies are at without an instance on the CPU
     */
    readonly wants?: {
      readonly version: number;
      /**
       * advanced as a segment's member is given another target: records read back of a cull before it are not told
       * (they would name the targets before)
       */
      readonly mapping?: number;
      /** the copies of the raster's regions counted too, in their levels' records (spheres') */
      readonly withRaster?: boolean;
      tell(records: Uint32Array, blocks: number, segments: number, stride: number): void;
      /** as `MergedWants.whenMade`: what the records told so far want made and drawn, or given up */
      whenMade?(): Promise<void> | undefined;
      /** as `MergedWants.letGoAll` */
      letGoAll?(): void;
      /** as `MergedWants.holdFinest` */
      holdFinest?(): () => void;
    };
  };
}

/** A source's members' instance counts and placed bounds (`MergedInstanceSource.counts`) */
export interface MergedSourceCounts {
  /** per member its instance count, as its `instanceCount` */
  readonly instanceCounts: ArrayLike<number>;
  /** per member its placed bounds (center, radius: four a member), as its `boundingSphere` */
  readonly spheres: ArrayLike<number>;
  /** the members whose count or bounds it changed since the last call (their cells with them, not read) */
  take(): Iterable<number>;
}

/**
 * Values like `like` (of `type`) without geometry: no vertices nor draws, no instances, every cell its own (`like`'s
 * values in cells of its own: a cell written later changes these alone). A source's shared values and its empty record
 * (`pickMergeRecord` of them: a member not filled yet, a segment that draws nothing)
 */
export function createEmptyMergeMember(type: MergedType, like: MergeableValues): MergeableValues {
  const { vertexAttributes, hasElements } = getMergedTypeDescriptor(type, like);
  const values: { [k: string]: ValueCell<any> } = {};
  for (const [k, cell] of Object.entries(like as unknown as { [k: string]: ValueCell<any> })) {
    values[k] = ValueCell.create(cell.ref.value);
  }
  for (const { key, ctor } of vertexAttributes) values[key] = ValueCell.create(new ctor(0));
  if (hasElements) values.elements = ValueCell.create(new Uint32Array(0));
  values.drawCount = ValueCell.create(0);
  values.uVertexCount = ValueCell.create(0);
  values.instanceCount = ValueCell.create(0);
  // no grid of its own (`like`'s may be pending): a cell of all its instances
  values.instanceGrid = ValueCell.create(createEmptyInstanceGrid());
  values.markerAverage = ValueCell.create(0);
  values.markerStatus = ValueCell.create(0);
  return values as unknown as MergeableValues;
}

/** What a source holds of its members (`MergedInstanceSource`): their instances, grids and markers, not a record's */
const SourceHeldKeys = new Set<string>([
  'instanceCount',
  'aTransform',
  'aInstance',
  'instancePoses',
  'instanceGrid',
  'instanceCellSize',
  'markerStatus',
  'markerAverage',
  'markerType',
  'markerInstanceCounts',
  'markedInstanceCount',
]);

/**
 * The keys of a record (`MergeRecord`) a member of a source fills, of a merged object of `type` with the shared values
 * `shared` and the source's layers `sourceLayers`: its geometry, counts, bounds, levels, sites, aggregates and layers
 * of its own; not what the source holds (`SourceHeldKeys`, its layers of instances) nor the layers of no granularity
 * (the shared values'). The other keys' cells may be shared by the source's records
 */
export function getSourceRecordFillKeys(
  type: MergedType,
  shared: MergeableValues,
  sourceLayers: ReadonlySet<string>,
): string[] {
  const { extraTextures } = getMergedTypeDescriptor(type, shared);
  const layers = new Map<string, MergedTexSpec>();
  for (const spec of [...extraTextures, ...BaseTexSpecs]) layers.set(spec.tex, spec);
  return getMergeRecordKeys(type, shared).filter((k) => {
    if (SourceHeldKeys.has(k)) return false;
    const spec = layers.get(k);
    if (!spec) return true;
    const granularity = spec.granularity(shared);
    return granularity !== 'none' && !(granularity === 'instance' && sourceLayers.has(k));
  });
}

/**
 * `record` filled with `values` (of the same type and defines): its cells of `keys` given `values`' value where another
 * (`getSourceRecordFillKeys`: its own cells); with a source, its geometry then another (`Merged.replaceGeometry`)
 */
export function fillMergeRecord(record: MergeRecord, values: MergeableValues, keys: readonly string[]) {
  for (const k of keys) {
    const cell = values[k];
    const target = record[k];
    if (cell && target && target.ref.value !== cell.ref.value) ValueCell.update(target, cell.ref.value);
  }
}
