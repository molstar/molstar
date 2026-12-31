/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import { Interval, OrderedSet, SortedArray } from '@molstar/core/data/int';
import { applyMarkerAction, MarkerAction, MarkerActions } from '@molstar/core/util/marker-action';
import { type ParticleList, Particle } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { type Loci as ModelLoci, EmptyLoci, isEveryLoci } from '@molstar/model/model/loci';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { createDataArray } from '@molstar/graphics/gl/renderable/util';
import { TextureChanges } from '@molstar/graphics/gl/renderable/texture-changes';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import { getMarkedCount, getMarkedCountAt } from '@molstar/graphics/geo/geometry/marker-data';
import { ParticleTileView } from '@molstar/model/model/particles/particle-tile-view';
import { Visual } from '../../../visual.js';
import { createCopyMarkers, getCopyBlockBudget } from './copy-markers.js';
import { getTemplateWideLocals } from './expanded.js';
import {
  PageFlagsWord,
  PageRecordWords,
  type ParticlePageStore,
  StorePageBits,
  StorePageSize,
  TemplatePage,
} from './page-store.js';
import type { StoreCoarseLevels, StoreObject } from './paged-object.js';

// A page store's markers (by store index, a template's particles every copy's) and its copies' own (a list with
// templates': `createCopyMarkers`), the copies laid out by template, and the store indices of slots and loci: what
// marks, picks and layers by loci read.

/** What the store's marks read of the store object */
export interface PagedMarksHost {
  readonly store: ParticlePageStore;
  readonly list: ParticleList | undefined;
  /** the versions of a slot list since the store was laid out: a loci by one of them the store's */
  readonly slotVersions: WeakSet<ParticleList>;
  readonly objects: readonly StoreObject[];
  /** the copies laid out again (`layoutCopyMarkers`), before anything else of it */
  copiesLaidOut(): void;
}

export type PagedMarks = ReturnType<typeof createPagedMarks>;

/**
 * the store's markers and the copies' (`coarse`, `templateLists`: the store object's, a template's coarse levels and
 * its template by block key)
 */
export function createPagedMarks(
  host: PagedMarksHost,
  graphics: GraphicsContext | undefined,
  coarse: StoreCoarseLevels,
  templateLists: ReadonlyMap<number, ParticleList>,
) {
  /** the store's markers, a texel where none is made (`makeMarkers`) */
  const markers = ValueCell.create(createDataArray(1, 1, Uint8Array));
  /**
   * the store's slots that have a marker, made or not. Why: an update adding pages gives them theirs after its members
   * are made, a mark in between counted those not there as marked, for good
   */
  let markerCount = 0;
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
    host.copiesLaidOut();
    const templates = host.store.templates;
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

  /** a store index's slot, -1 where its page holds none */
  function slotOf(index: number) {
    const store = host.store;
    const p = index >> StorePageBits;
    const j = index & (StorePageSize - 1);
    if (p >= store.pageCount) return -1;
    const o = p * PageRecordWords;
    if (j >= store.records[o + 6]) return -1;
    return store.records[o + 7] + j;
  }

  /** a slot's store index, -1 where none (a list with templates: a top particle's, its leaves' block's) */
  function indexOf(slot: number) {
    const store = host.store;
    const list = host.list;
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
   * the store index of an instance of a list with templates by its path: a template particle's in its template's own
   * block (every copy's), a top particle's own; -1 where none
   */
  function indexOfInstance(top: number, local: number) {
    const copies = copyOfTop.get(top);
    if (!copies) return indexOf(top);
    const own = copies.find((c) => !coarse.has(c.key));
    const page = own?.pages[local >> StorePageBits];
    return page === undefined ? -1 : (page << StorePageBits) + (local & (StorePageSize - 1));
  }

  /**
   * whether `loci` is of what the store draws: its list, that list whole (`ParticleTileView.ofWhole`: a slot a
   * particle's index in it) or a version of it since the store was laid out
   */
  function isDrawn(loci: Particle.Loci) {
    const { list } = host;
    if (!list) return false;
    const { particles } = loci;
    return particles === list || particles === ParticleTileView.getWholeList(list) || host.slotVersions.has(particles);
  }

  /**
   * The path of template page `page`'s particle `j` in copy `copy` (the cull's: the templates' copies in the store's
   * order, `ParticlePageStore.templates`), undefined where none
   */
  function copyPathOf(page: number, j: number, copy: number) {
    if (copy < 0) return;
    let base = 0;
    for (const t of host.store.templates) {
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
    const store = host.store;
    const list = host.list;
    if (!list || !host.objects.some((o) => o.renderObject?.id === pickingId.objectId)) return undefined;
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
    if (markedCount.ref.value === 0) return false;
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
    if (!Particle.isLoci(loci) || loci.particles !== host.list) return none;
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
    for (const [of, ks] of byTemplate) {
      const blocks = templateBlocks.get(of) ?? [];
      const locals = partial.locals[ks[0]];
      const whole =
        ks.length === blocks[0]?.tops &&
        ks.every((k) => partial.locals[k] === locals || OrderedSet.areEqual(partial.locals[k], locals));
      if (whole && action !== MarkerAction.Toggle) {
        // nothing of the store's to take away
        const stored = adds || markedCount.ref.value > 0;
        if (stored) makeMarkers();
        const array = markers.ref.value.array;
        for (const { key, pages } of stored ? blocks : []) {
          const indices = storeIndicesOf(key, pages, locals);
          if (indices.length === 0) continue;
          addMarkedCount(-getMarkedCountAt(array, indices));
          applyMarkerAction(array, SortedArray.ofSortedArray(indices), action);
          addMarkedCount(getMarkedCountAt(array, indices));
        }
        if (stored) storeChanged = true;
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

  function getMarkerCount() {
    return Math.min(host.store.pageCapacity * StorePageSize, markerCount);
  }

  const hasMarkers = () => markers.ref.value.count > 1;

  /**
   * the markers for the store's `count` slots; `kept`: its pages where they were, what is marked kept, else all cleared
   * and let go
   */
  function layoutMarkers(count: number, kept: boolean) {
    markerCount = kept ? Math.max(markerCount, count) : count;
    if (!kept) {
      ValueCell.updateIfChanged(markedCount, 0);
      setStoreMarkers();
      if (hasMarkers()) ValueCell.update(markers, createDataArray(1, 1, Uint8Array));
    } else if (hasMarkers() && markers.ref.value.count < markerCount) {
      // the added ones' zeros uploaded: no write of a page unless one is marked
      TextureChanges.grow(markers, markerCount, 1, [markers.ref.value.count, markerCount]);
    }
  }

  /**
   * the markers made, before one is written or they are read (a status of -1, a copy's marks too): until then the
   * status stands for them (`uMarker`). Why: a byte a slot, 45 MB a layer of the yeast cell, on the CPU and the GPU
   */
  function makeMarkers() {
    if (hasMarkers()) return;
    ValueCell.update(markers, { ...createDataArray(Math.max(2, markerCount), 1, Uint8Array), hasRoom: true });
  }

  function mark(loci: ModelLoci, action: MarkerAction) {
    if (!host.list || !host.objects.some((o) => o.renderObject)) return false;
    const capacity = getMarkerCount();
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
    const list = host.list;
    if (!list || !Particle.isLoci(loci) || !isDrawn(loci)) return;
    const indices: number[] = [];
    OrderedSet.forEach(loci.indices, (slot) => {
      const i = indexOf(slot);
      if (i >= 0) indices.push(i);
    });
    for (const t of host.store.templates) {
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

  /** the store's marked entries changed by `delta` (a writer of its markers other than `Visual.mark`) */
  function addMarkedCount(delta: number) {
    if (delta !== 0) ValueCell.update(markedCount, markedCount.ref.value + delta);
  }

  /** the store's markers' aggregates by their marked count (`storeCells`; a status of 0 or -1) */
  function setStoreMarkers() {
    const capacity = getMarkerCount();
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
    if (status === -1 && storeStatus !== -1) {
      makeMarkers();
      TextureChanges.update(markers, []);
    }
    ValueCell.updateIfChanged(markerCells.markerAverage, average);
    ValueCell.updateIfChanged(markerCells.markerStatus, status);
    if (moved) ValueCell.update(markerCells.uMarker, status);
    else ValueCell.updateIfChanged(markerCells.uMarker, status);
  }

  function markStore(loci: ModelLoci, action: MarkerAction, capacity: number) {
    // all clear: nothing to take away
    if (MarkerActions.isRemoving(action) && storeCells.markerStatus.ref.value === 0) return false;
    const indices: number[] = [];
    if (!isEveryLoci(loci)) {
      if (!Particle.isLoci(loci) || Particle.isLociEmpty(loci)) return false;
      OrderedSet.forEach(loci.indices, (slot) => {
        const i = indexOf(slot);
        if (i >= 0) indices.push(i);
      });
      if (indices.length === 0) return false;
      indices.sort((a, b) => a - b);
    }
    makeMarkers();
    const lociApply: Visual.LociApply = (loci, apply) => {
      if (isEveryLoci(loci)) return apply(Interval.ofBounds(0, capacity));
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
    /** the store's markers by store index (the merged objects' own cell) */
    markers,
    /** the objects' marker aggregates (`setObjectMarkers`) */
    markerCells,
    layoutMarkers,
    /** the store's markers' own aggregates (`setStoreMarkers`) */
    storeCells,
    markedCount,
    copyMarkersSource,
    /** per template its blocks (its own and its coarse levels'), as the copies were last laid out */
    get templateBlocks(): ReadonlyMap<number, readonly { key: number; pages: Int32Array; tops: number }[]> {
      return templateBlocks;
    },
    templateOf,
    indexOf,
    indexOfInstance,
    isDrawn,
    layoutCopyMarkers,
    getLoci,
    mark,
    forEachStoreRun,
    addMarkedCount,
    setStoreMarkers,
    setObjectMarkers,
  };
}
