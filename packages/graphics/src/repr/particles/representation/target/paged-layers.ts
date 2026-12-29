/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import type { ParticlePage } from '@molstar/model/model/particles/particle-slots';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { createDataArray, type DataArray } from '@molstar/graphics/gl/renderable/util';
import { TextureChanges } from '@molstar/graphics/gl/renderable/texture-changes';
import { getTransparencyAverage } from '@molstar/graphics/geo/geometry/transparency-data';
import { getEmissiveAverage } from '@molstar/graphics/geo/geometry/emissive-data';
import { getWiggleAverage } from '@molstar/graphics/geo/geometry/wiggle-data';
import { getCopyBlockBudget } from './copy-markers.js';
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
import type { TargetLayers } from './layers.js';
import { type ParticlePageStore, StorePageSize } from './page-store.js';
import type { StoreCoarseLevels, StoreObject } from './paged-object.js';
import type { PagedMarks } from './paged-marks.js';
import { encodeCopyLayers, forEachRangeIn, getCopyLayerSpan, StoreLayers } from './store-layers.js';

// A page store's layers (`TargetLayers`): by store index (`StoreLayers`, the merged objects' own cells) and the copies'
// own (a list with templates': `getCopyLayerStates`), with the objects' defines and averages by them.

/** What the store's layers read of the store object */
export interface PagedLayersHost {
  readonly store: ParticlePageStore;
  readonly list: ParticleList | undefined;
  readonly objects: readonly StoreObject[];
}

export type PagedLayers = ReturnType<typeof createPagedLayers>;

/**
 * the store's layers (`coarse`, `pages`, `templateLists`: the store object's; `marks`: its markers, the copies as laid
 * out and the store runs of a loci)
 */
export function createPagedLayers(
  host: PagedLayersHost,
  graphics: GraphicsContext | undefined,
  coarse: StoreCoarseLevels,
  pages: ReadonlyMap<number, ParticlePage>,
  templateLists: ReadonlyMap<number, ParticleList>,
  marks: PagedMarks,
) {
  const { templateOf, forEachStoreRun } = marks;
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
    const { store, list, objects } = host;
    if (objects.length === 0 || !list) return;
    const templateBlocks = marks.templateBlocks;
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
    for (const l of StoreLayers) {
      const value = layers[l.key] as AnyLayers | undefined;
      if (!value) continue;
      const on = value.layers.length > 0;
      const size = getCopyLayerSize(l.key);
      const cell = layerCells.get(l.tex)!;
      const { count } = cell.ref.value;
      // sorted and merged (a gap's texels written again as well: all by the layers), undefined: most of them, all; the
      // slots a store grew by too (a layer on every loci: its average is of all)
      const changed = ranges && count < capacity ? [...ranges, count, capacity] : ranges;
      const sorted = changed && TextureChanges.mergeRanges(changed, capacity);
      if (on && sorted && count > 1) {
        // the store grown: the other pages' as they were
        if (count < capacity) TextureChanges.grow(cell, capacity, size, []);
        const array = cell.ref.value.array;
        for (let k = 0; k < sorted.length; k += 2) array.fill(0, sorted[k] * size, sorted[k + 1] * size);
        for (const layer of value.layers) {
          forEachStoreRun(layer.loci, capacity, (start, end) =>
            forEachRangeIn(sorted, start, end, (s, e) => writeLayerItems(l.key, array, s, e, layer)),
          );
        }
        TextureChanges.update(cell, sorted);
      } else if (on) {
        // as many as the store's slots, not more: what it grows by is told from them
        if (count !== capacity) {
          ValueCell.update(cell, { ...createDataArray(capacity, size, Uint8Array), hasRoom: true });
        }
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

  return {
    /** the layers by store index, by texture name (the merged objects' own cells) */
    layerCells,
    /** the layers given (`setLayers`) */
    layerState,
    /** the copies' own layers (`MergedInstanceSource.paged.copyLayers`) */
    copyLayers: {
      get version() {
        return copyLayerVersion;
      },
      get buffer() {
        return copyLayerBuffer;
      },
    },
    /** the copies laid out again: their room warned of again */
    resetWarned() {
      copyLayersWarned = false;
    },
    setLayers,
    applyLayers,
  };
}
