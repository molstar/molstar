/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { CopyLayerBlock, CopyLayerKinds, CopyLayerValue } from '@molstar/graphics/gl/instance-expansion';
import { type CopyLayerKey, type CopyState, getCopyLayerSize } from './copy-layers.js';
import { type ParticlePageStore, type StoreBlock, StorePageBits, StorePageSize } from './page-store.js';

// The layers a page store's object holds by store index (`paged.ts`), and its copies' own as the GPU reads them: what
// the store's layers are, and their encodings, apart from the store's state.

/** The layers a store holds by store index: its texture, define and type cells, a kind's bytes an item */
export const StoreLayers = [
  { key: 'overpaint', tex: 'tOverpaint', define: 'dOverpaint', type: 'overpaintType' },
  { key: 'transparency', tex: 'tTransparency', define: 'dTransparency', type: 'transparencyType' },
  { key: 'clipping', tex: 'tClipping', define: 'dClipping', type: 'clippingType' },
  { key: 'emissive', tex: 'tEmissive', define: 'dEmissive', type: 'emissiveType' },
  { key: 'substance', tex: 'tSubstance', define: 'dSubstance', type: 'substanceType' },
  { key: 'wiggle', tex: 'tWiggle', define: 'dWiggle', type: 'wiggleType' },
] as const;

/**
 * a template's copy's block of layers in store indices (`encodeCopyLayers`): its blocks' (`blocks`, its levels') pages'
 * spans
 */
export function getCopyLayerSpan(blocks: readonly { readonly pages: Int32Array }[] | undefined) {
  let span = 0;
  for (const { pages: p } of blocks ?? []) {
    let lo = Infinity;
    let hi = -Infinity;
    for (let i = 0; i < p.length; ++i) {
      lo = Math.min(lo, p[i]);
      hi = Math.max(hi, p[i] + 1);
    }
    if (p.length > 0) span += (hi - lo) << StorePageBits;
  }
  return span;
}

/** `block`'s store pages' texel ranges, pushed to `ranges` (its markers', colors by member) */
export function pushBlockRanges(block: StoreBlock, ranges: number[]) {
  for (let k = 0; k < block.pages.length; ++k) {
    const lo = k << StorePageBits;
    const hi = Math.min(block.count, lo + StorePageSize);
    const at = block.pages[k] << StorePageBits;
    ranges.push(at, at + hi - lo);
  }
}

/** the parts of `[start, end)` within sorted disjoint `ranges` (pairs) to `f` */
export function forEachRangeIn(
  ranges: readonly number[],
  start: number,
  end: number,
  f: (s: number, e: number) => void,
) {
  // the first range ending past start
  let lo = 0;
  let hi = ranges.length / 2;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (ranges[2 * mid + 1] <= start) lo = mid + 1;
    else hi = mid;
  }
  for (let k = 2 * lo; k < ranges.length && ranges[k] < end; k += 2) {
    f(Math.max(start, ranges[k]), Math.min(end, ranges[k + 1]));
  }
}

/** What `encodeCopyLayers` reads of a store's blocks by key */
export interface CopyLayerBlocks {
  /** the template a block is of (a coarse level's its template's) */
  templateOf(key: number): number;
  /** a coarse level's block: its template's particles it holds */
  levelOf(key: number): { readonly indices: Int32Array } | undefined;
  /** the particles of a block's page list */
  countOf(key: number): number;
}

/**
 * The copies' own layers as the GPU reads them (`sCopyLayers`): per copy (the copy markers', a template's at each
 * level) `CopyLayerKinds` pairs of words, none, a value (`CopyLayerValue`, its first byte) or a block
 * (`CopyLayerBlock`, its first byte less its first store index times the size: by store index over its pages' span),
 * then their bytes; empty where no copy has a layer of its own
 */
export function encodeCopyLayers(
  templates: ParticlePageStore['templates'],
  states: ReadonlyMap<CopyLayerKey, ReadonlyMap<number, ReadonlyMap<number, CopyState>>>,
  blocks: CopyLayerBlocks,
): Uint32Array<ArrayBuffer> {
  let copyCount = 0;
  for (const t of templates) copyCount += t.copies.tops.length;
  const any = [...states.values()].some((m) => m.size > 0);
  if (!any) return new Uint32Array(0);
  const wordCount = copyCount * CopyLayerKinds * 2;
  const words: number[] = new Array(wordCount).fill(0);
  const chunks: Uint8Array[] = [];
  let at = wordCount * 4;
  let c = 0;
  for (const t of templates) {
    const of = blocks.templateOf(t.key);
    const level = blocks.levelOf(t.key);
    const count = blocks.countOf(t.key);
    // the block's span of store indices
    let lo = Infinity;
    let hi = -Infinity;
    for (let i = 0; i < t.pages.length; ++i) {
      lo = Math.min(lo, t.pages[i] << StorePageBits);
      hi = Math.max(hi, (t.pages[i] + 1) << StorePageBits);
    }
    for (let k = 0; k < t.copies.tops.length; ++k, ++c) {
      StoreLayers.forEach((l, kind) => {
        const state = states.get(l.key)?.get(of)?.get(k);
        if (!state) return;
        const size = getCopyLayerSize(l.key);
        const o = 2 * (c * CopyLayerKinds + kind);
        let bytes: Uint8Array;
        if (state.value) {
          bytes = state.value;
          words[o] = CopyLayerValue;
          words[o + 1] = at;
        } else {
          bytes = new Uint8Array((hi - lo) * size);
          const block = state.block!;
          for (let i = 0; i < count; ++i) {
            const local = level ? level.indices[i] : i;
            const index = (t.pages[i >> StorePageBits] << StorePageBits) + (i & (StorePageSize - 1));
            bytes.set(block.subarray(local * size, local * size + size), (index - lo) * size);
          }
          words[o] = CopyLayerBlock;
          words[o + 1] = (at - lo * size) | 0;
        }
        chunks.push(bytes);
        at += (bytes.length + 3) & ~3;
      });
    }
  }
  const buffer = new Uint8Array(at);
  const head = new Uint32Array(buffer.buffer, 0, wordCount);
  for (let i = 0; i < wordCount; ++i) head[i] = words[i] >>> 0;
  let offset = wordCount * 4;
  for (const bytes of chunks) {
    buffer.set(bytes, offset);
    offset += (bytes.length + 3) & ~3;
  }
  return new Uint32Array(buffer.buffer);
}
