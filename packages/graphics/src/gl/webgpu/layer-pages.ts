/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import { SegmentedArray } from '../segmented-array.js';
import { TextureChanges } from '../renderable/texture-changes.js';
import type { SharedLayers } from '../renderable/shared-layers.js';
import type { DataArray } from '../renderable/util.js';
import type { BufferCopy, BufferRange } from './buffer-pages.js';
import { getStorageBufferView } from './compute.js';
import type { WebGPUDrawContext } from './context.js';
import {
  type DataLayer,
  DataLayerElementBytes,
  DataLayerNames,
  DataLayers,
  getDataLayerPages,
  MaxDataPages,
} from './data-layers.js';

/**
 * Theme layers in ranges of the data pages (`ctx.dataPages`): an item's own, or those several items read alike
 * (`acquireSharedLayerPages`)
 */
export interface LayerPages {
  readonly layers: readonly DataLayer[];
  /** per layer the word offset it is read at (`getDataOffsetName`), a uniform of the items reading it */
  readonly offsets: readonly ValueCell<number>[];
  /** per layer its page: from 0 on, `pageCount` in all */
  readonly pageOf: readonly number[];
  readonly pageCount: number;
  /** advances as a layer goes into another page */
  readonly layout: number;
  /** advances as a layer is in another range or at another place in it: what binds or reads it there is of before */
  readonly placement: number;
  getRange(page: number): BufferRange | undefined;
  /** where `layer` is: its range and the byte offset in it */
  find(layer: string): { readonly range: BufferRange; readonly offset: number } | undefined;
  readonly byteCount: number;
  /**
   * the layers that changed written, laid out again where one was outgrown; false where they don't fit in `maxPages`
   * bindings (`ctx.dataBindingSize`): nothing of them to be drawn, warned of once
   */
  update(maxPages: number): boolean;
  destroy(): void;
}

/**
 * `layers` of `cells` in the data pages, one after another (16-byte aligned) in a range moved to a larger one when a
 * layer outgrows it. Layers together beyond the binding limit (`ctx.dataBindingSize`) in up to `maxPages` ranges, each
 * within it, bound as pages of their own (`DataPageNames`).
 */
export function createLayerPages(
  ctx: WebGPUDrawContext,
  name: string,
  layers: readonly DataLayer[],
  cells: { readonly [k: string]: ValueCell<any> },
): LayerPages {
  const layerOffsets = layers.map(() => ValueCell.create(0));
  const layerVersions = layers.map(() => -1);
  /** of segmented layers (merged objects: the members' layers as parts), the parts written */
  const layerParts: (SegmentedArray.Uploaded | undefined)[] = layers.map(() => undefined);
  /** per page its range, per layer its page and offset in it as written */
  const layerRanges: (BufferRange | undefined)[] = new Array(MaxDataPages).fill(undefined);
  const layerPageOf = layers.map(() => -1);
  const layerPageOffsets = layers.map(() => -1);
  // scratch of `update`, allocated once: per layer its size, page and offset, per page its bytes, cursor and whether moved
  const nextSizes = layers.map(() => 0);
  const expectedSizes = layers.map(() => 0);
  /**
   * per layer its slot (bytes): the size it was laid out with, grown by half again when outgrown (or less than a
   * quarter used), so a layer grown a little moves neither itself nor the layers after it (all written again); one
   * whose elements have room (`DataArray.hasRoom`) none more. The only room: a page is made the size of its layers' slots
   */
  const layerSlots = layers.map(() => 0);
  const nextPageOf = layers.map(() => 0);
  const nextOffsets = layers.map(() => 0);
  const pageBytes: number[] = new Array(MaxDataPages).fill(0);
  const pageCursors: number[] = new Array(MaxDataPages).fill(0);
  const movedPages: boolean[] = new Array(MaxDataPages).fill(false);
  /** per page its range before an update (freed after its layers were copied), per layer whether copied */
  const oldRanges: (BufferRange | undefined)[] = new Array(MaxDataPages).fill(undefined);
  const copiedLayers = layers.map(() => false);
  const layerCopies: BufferCopy[] = [];
  /** per layer the bytes written to its range (what a move copies) */
  const layerWritten = layers.map(() => 0);
  /** false where a layer alone exceeds the limit, or the layers more than the pages: not drawn (warned) */
  let fits = true;
  let warned = false;
  let pageCount = 0;
  let layout = 0;
  let placement = 0;
  /**
   * Writes the elements `ranges` (`[start, end)` pairs, all where undefined) of segmented `array` at `offset`: whole
   * words, composed from the parts (a word may hold elements of two)
   */
  function writeSegmentedLayer(
    range: BufferRange,
    array: SegmentedArray,
    ranges: readonly number[] | undefined,
    offset: number,
  ) {
    const bpe = array.BYTES_PER_ELEMENT;
    // the whole words within the parts written on the GPU (`writeGpuParts`, after these writes) left out: their bytes
    // zeros on the CPU (a smoothed layer of a merged surface: its vertices times its instances); the words at a part's
    // ends written, shared with its neighbours'
    let gpuWords: number[] | undefined;
    for (const p of array.parts) {
      if (!p.gpu || p.count === 0) continue;
      const a = Math.ceil((p.offset * bpe) / 4) * 4;
      const b = Math.floor(((p.offset + p.count) * bpe) / 4) * 4;
      if (b > a) (gpuWords ??= []).push(a, b);
    }
    const writeBytes = (s: number, e: number) => {
      if (e > s) ctx.dataPages.write(range, SegmentedArray.read(array, s / bpe, Math.ceil(e / bpe)), offset + s);
    };
    const write = (start: number, end: number) => {
      let s = Math.floor((start * bpe) / 4) * 4;
      const e = Math.min(array.byteLength, Math.ceil((end * bpe) / 4) * 4);
      if (gpuWords) {
        for (let k = 0; k < gpuWords.length && s < e; k += 2) {
          if (gpuWords[k + 1] <= s || gpuWords[k] >= e) continue;
          writeBytes(s, gpuWords[k]);
          s = gpuWords[k + 1];
        }
      }
      writeBytes(s, e);
    };
    if (ranges) {
      for (let k = 0; k < ranges.length; k += 2) write(ranges[k], ranges[k + 1]);
    } else {
      // all at once: a write per part is a write per member of a merged object (many thousands)
      write(0, array.length);
    }
  }
  /**
   * The parts of `array` written on the GPU (`SegmentedArray.Part.gpu`) written there again, after the writes of
   * `ranges` (all: undefined) from the CPU: those whose bytes or the words around them were written (zeros on the CPU)
   */
  function writeGpuParts(
    range: BufferRange,
    array: SegmentedArray,
    ranges: readonly number[] | undefined,
    offset: number,
  ) {
    const bpe = array.BYTES_PER_ELEMENT;
    for (const p of array.parts) {
      if (!p.gpu || p.count === 0) continue;
      const start = p.offset * bpe;
      const end = (p.offset + p.count) * bpe;
      if (ranges) {
        let written = false;
        for (let k = 0; k < ranges.length && !written; k += 2) {
          const s = Math.floor((ranges[k] * bpe) / 4) * 4;
          const e = Math.ceil((ranges[k + 1] * bpe) / 4) * 4;
          written = s < end && e > start;
        }
        if (!written) continue;
      }
      p.gpu.write(getStorageBufferView(range.buffer), range.offset + offset + start);
    }
  }
  /** whether elements of `image` are written on the GPU (`DataArray.gpu`, a part's) */
  const hasGpuData = ({ array, gpu }: DataArray<any>) =>
    !!gpu || (SegmentedArray.is(array) && array.parts.some((p) => !!p.gpu));
  const layerImage = (layer: DataLayer) => cells[layer].ref.value as DataArray<Uint8Array>;
  /** the bytes of the elements of `layer` (its array may be longer) */
  const layerBytes = (layer: DataLayer) => layerImage(layer).count * DataLayerElementBytes[DataLayers[layer]];
  const alignLayer = (bytes: number) => Math.ceil(bytes / 16) * 16;
  /**
   * The pages of the layers of `sizes` (bytes) into `pageOf` and their bytes into `pageBytes`: all in the first within
   * the limit, else packed largest first; false where they don't fit in `maxPages`
   */
  function layOut(sizes: readonly number[], pageOf: number[], maxPages: number) {
    const limit = ctx.dataBindingSize;
    let total = 0;
    for (let i = 0, il = sizes.length; i < il; ++i) total += sizes[i];
    pageBytes.fill(0);
    if (total <= limit) {
      pageOf.fill(0);
      pageBytes[0] = total;
      return true;
    }
    const order = sizes.map((_, i) => i).sort((a, b) => sizes[b] - sizes[a]);
    for (const i of order) {
      const p = pageBytes.findIndex((s) => s + sizes[i] <= limit);
      if (p < 0 || p >= maxPages) return false;
      pageOf[i] = p;
      pageBytes[p] += sizes[i];
    }
    return true;
  }
  /** `layOut` by the sizes the layers will have (`DataArray.expected`), `pageBytes` those they have */
  function layOutExpected(sizes: readonly number[], pageOf: number[], maxPages: number) {
    for (let i = 0, il = layers.length; i < il; ++i) {
      const expected = (layerImage(layers[i]).expected ?? 0) * DataLayerElementBytes[DataLayers[layers[i]]];
      expectedSizes[i] = Math.max(sizes[i], alignLayer(expected));
    }
    if (!layOut(expectedSizes, pageOf, maxPages)) return false;
    pageBytes.fill(0);
    for (let i = 0, il = sizes.length; i < il; ++i) pageBytes[pageOf[i]] += sizes[i];
    return true;
  }
  function update(maxPages: number) {
    if (layers.length === 0) return true;
    // nothing to do where no layer changed (their sizes with them); not fitting is checked again on every update
    if (fits && pageCount <= maxPages) {
      let changed = false;
      for (let i = 0, il = layers.length; i < il; ++i) {
        if (cells[layers[i]].ref.version !== layerVersions[i]) {
          changed = true;
          break;
        }
      }
      if (!changed) return true;
    }
    const sizes = nextSizes;
    const pageOf = nextPageOf;
    for (let i = 0, il = layers.length; i < il; ++i) {
      const need = alignLayer(layerBytes(layers[i]));
      const slot = layerSlots[i];
      if (need > slot || need * 4 < slot) {
        // room to grow up to a binding's size, never below the need: a layer larger than a binding doesn't fit
        const exact = slot === 0 || layerImage(layers[i]).hasRoom;
        layerSlots[i] = exact ? need : Math.max(need, Math.min(ctx.dataBindingSize, alignLayer(need * 1.5)));
      }
      sizes[i] = layerSlots[i];
    }
    // the slots' room dropped where it doesn't fit, the layers laid out tight
    fits = layOutExpected(sizes, pageOf, maxPages);
    if (!fits) {
      for (let i = 0, il = layers.length; i < il; ++i) sizes[i] = layerSlots[i] = alignLayer(layerBytes(layers[i]));
      fits = layOutExpected(sizes, pageOf, maxPages);
    }
    if (!fits) {
      if (!warned) {
        ctx.warnUnsupported(
          `the layers of ${name} (${expectedSizes.join(', ')} bytes) exceed ${maxPages} storage bindings of ` +
            `${ctx.dataBindingSize} bytes`,
        );
      }
      warned = true;
      return false;
    }
    warned = false;
    // per page its layers one after another, a range per page (moved to a larger one when outgrown)
    const pageOffsets = nextOffsets;
    pageCursors.fill(0);
    for (let i = 0, il = layers.length; i < il; ++i) {
      pageOffsets[i] = pageCursors[pageOf[i]];
      pageCursors[pageOf[i]] += sizes[i];
    }
    for (let p = 0; p < MaxDataPages; ++p) {
      const range = layerRanges[p];
      movedPages[p] = false;
      oldRanges[p] = range;
      if (range && (pageBytes[p] === 0 || pageBytes[p] > range.size)) layerRanges[p] = undefined;
      if (pageBytes[p] > 0 && !layerRanges[p]) {
        const allocated = ctx.dataPages.allocate(pageBytes[p]);
        ctx.byteCounts.texture += allocated.size;
        layerRanges[p] = allocated;
        movedPages[p] = true;
      }
    }
    // a layer moved (its page's range, or its place in it: another layer before it grew) with its bytes on the GPU:
    // copied there (`BufferPages.copy`, before this update's writes), not written again from the CPU (a merged object's
    // members' sites, hundreds of MB, at each growth); else written whole
    for (let i = 0; i < layers.length; ++i) {
      const p = pageOf[i];
      const moved = movedPages[p] || layerPageOf[i] !== p || layerPageOffsets[i] !== pageOffsets[i];
      copiedLayers[i] = false;
      if (!moved || layerPageOf[i] < 0 || layerVersions[i] < 0 || layerWritten[i] <= 0) continue;
      // in a caller's encoder what writes it on the GPU can't be submitted before the copy (below): written again
      if (ctx.inCallerFrame() && hasGpuData(layerImage(layers[i]))) continue;
      const from = oldRanges[layerPageOf[i]];
      if (!from) continue;
      // the bytes written, those that fit (a layer shrunk), and only from a range kept or freed below
      const size = Math.min(layerWritten[i], sizes[i]);
      if (size <= 0) continue;
      layerCopies.push({ from, fromOffset: layerPageOffsets[i], to: layerRanges[p]!, toOffset: pageOffsets[i], size });
      copiedLayers[i] = true;
    }
    if (layerCopies.length > 0) {
      // the elements written on the GPU recorded, maybe not submitted: the copy, submitted at once, would run before
      if (layers.some((l, i) => copiedLayers[i] && hasGpuData(layerImage(l)))) ctx.flush();
      ctx.dataPages.copy(layerCopies);
      layerCopies.length = 0;
    }
    for (let p = 0; p < MaxDataPages; ++p) {
      const old = oldRanges[p];
      if (old && old !== layerRanges[p]) {
        ctx.dataPages.free(old);
        ctx.byteCounts.texture -= old.size;
      }
      oldRanges[p] = undefined;
    }
    pageCount = 0;
    for (let i = 0; i < layers.length; ++i) {
      if (pageOf[i] !== layerPageOf[i]) layout += 1;
      if (movedPages[pageOf[i]] || pageOf[i] !== layerPageOf[i] || pageOffsets[i] !== layerPageOffsets[i])
        placement += 1;
      pageCount = Math.max(pageCount, pageOf[i] + 1);
      const range = layerRanges[pageOf[i]]!;
      const offset = pageOffsets[i];
      // written again where its range or its place in it changed, unless copied
      const moved =
        !copiedLayers[i] && (movedPages[pageOf[i]] || layerPageOf[i] !== pageOf[i] || layerPageOffsets[i] !== offset);
      layerPageOf[i] = pageOf[i];
      layerPageOffsets[i] = offset;
      layerWritten[i] = Math.min(sizes[i], Math.ceil(layerBytes(layers[i]) / 4) * 4);
      const cell = cells[layers[i]];
      const image = layerImage(layers[i]);
      const { array } = image;
      if (SegmentedArray.is(array)) {
        if (moved || cell.ref.version !== layerVersions[i]) {
          const ranges = moved ? undefined : SegmentedArray.changedRanges(array, layerParts[i]);
          if (!ranges) layerParts[i] = SegmentedArray.uploaded(array);
          writeSegmentedLayer(range, array, ranges, offset);
          writeGpuParts(range, array, ranges, offset);
          layerVersions[i] = cell.ref.version;
        }
      } else if (moved || cell.ref.version !== layerVersions[i]) {
        layerParts[i] = undefined;
        // the changed elements only where logged (`TextureChanges`), whole words of the page
        const elementSize = DataLayerElementBytes[DataLayers[layers[i]]];
        // whole words of the elements (the array may be longer, reused; its length is whole words)
        const byteCount = Math.min(array.byteLength, Math.ceil(layerBytes(layers[i]) / 4) * 4);
        const ranges = moved ? undefined : TextureChanges.get(image, layerVersions[i], cell.ref.version);
        if (image.gpu) {
          // written on the GPU, whole (its array zeros on the CPU): data sampled per vertex of an object of its own (an
          // arena surface's smoothed colors), as a merged object's parts (`writeGpuParts`)
          image.gpu.write(getStorageBufferView(range.buffer), range.offset + offset);
        } else if (ranges) {
          for (let k = 0; k < ranges.length; k += 2) {
            const start = Math.floor((ranges[k] * elementSize) / 4) * 4;
            const end = Math.min(byteCount, Math.ceil((ranges[k + 1] * elementSize) / 4) * 4);
            const bytes = new Uint8Array(array.buffer, array.byteOffset + start, end - start);
            ctx.dataPages.write(range, bytes, offset + start);
          }
        } else {
          ctx.dataPages.write(range, new Uint8Array(array.buffer, array.byteOffset, byteCount), offset);
        }
        layerVersions[i] = cell.ref.version;
      }
      ValueCell.updateIfChanged(layerOffsets[i], (range.offset + offset) / 4);
    }
    return true;
  }

  return {
    layers,
    offsets: layerOffsets,
    pageOf: layerPageOf,
    get pageCount() {
      return pageCount;
    },
    get layout() {
      return layout;
    },
    get placement() {
      return placement;
    },
    getRange: (page) => layerRanges[page],
    find(layer) {
      const i = layers.indexOf(layer as DataLayer);
      const range = i < 0 ? undefined : layerRanges[layerPageOf[i]];
      return range && { range, offset: layerPageOffsets[i] };
    },
    get byteCount() {
      let count = 0;
      for (const range of layerRanges) if (range) count += range.size;
      return count;
    },
    update,
    destroy() {
      for (let p = 0; p < layerRanges.length; ++p) {
        const range = layerRanges[p];
        if (!range) continue;
        ctx.dataPages.free(range);
        ctx.byteCounts.texture -= range.size;
        layerRanges[p] = undefined;
      }
    },
  };
}

/** Pages of layers several items read, held while one does */
export interface SharedLayerPages {
  readonly pages: LayerPages;
  /** the items holding them */
  readonly holders: number;
  release(): void;
}

const sharedPages = new WeakMap<WebGPUDrawContext, Map<SharedLayers, { pages: LayerPages; holders: number }>>();

/**
 * The pages of `shared` in `ctx`, the ones of every item that reads them: each brings them up to date (the first does).
 * A layer that changed, so moved others, is a value of every one of the items: all updated and their draws recorded again
 */
export function acquireSharedLayerPages(ctx: WebGPUDrawContext, shared: SharedLayers): SharedLayerPages {
  let sets = sharedPages.get(ctx);
  if (!sets) sharedPages.set(ctx, (sets = new Map()));
  let held = sets.get(shared);
  if (!held) {
    const pages = createLayerPages(
      ctx,
      'several items',
      DataLayerNames.filter((n) => shared.has(n)),
      Object.fromEntries(shared),
    );
    held = { pages, holders: 0 };
    sets.set(shared, held);
  }
  const { pages } = held;
  const entry = held;
  entry.holders += 1;
  let released = false;
  return {
    pages,
    get holders() {
      return entry.holders;
    },
    release() {
      if (released) return;
      released = true;
      entry.holders -= 1;
      if (entry.holders > 0) return;
      pages.destroy();
      sets.delete(shared);
    },
  };
}

/** The page of the binding of page `page` of shared layers: from the last on, an item's own from the first */
export function getSharedPage(page: number) {
  return MaxDataPages - 1 - page;
}

/**
 * The layout (`DataLayerPagesName`) of an item of the schema layers `schemaLayers` with its `own` pages and the
 * `shared` ones it reads the layers `read` of
 */
export function getItemLayerPages(
  schemaLayers: readonly DataLayer[],
  own: LayerPages,
  shared: LayerPages | undefined,
  read: readonly DataLayer[],
) {
  let pages = getDataLayerPages(schemaLayers, own.layers, own.pageOf);
  if (shared) {
    const pageOf = read.map((l) => getSharedPage(shared.pageOf[shared.layers.indexOf(l)]));
    pages += getDataLayerPages(schemaLayers, read, pageOf);
  }
  return pages;
}
