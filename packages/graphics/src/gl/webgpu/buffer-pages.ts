/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { BufferUsage } from './constants.js';
import { createRangeAllocator, type RangeAllocator } from '../range-allocator.js';

/** A range of a page: bound with its offset and size (`setVertexBuffer`, `setIndexBuffer`) */
export interface BufferRange {
  readonly buffer: GPUBuffer;
  /** the page as a storage binding: one object a page (a key of bind groups) */
  readonly binding: GPUBufferBinding;
  readonly offset: number;
  /** the bytes reserved (aligned), at least the bytes written */
  readonly size: number;
}

/** A copy of `BufferPages.copy` */
export interface BufferCopy {
  readonly from: BufferRange;
  readonly fromOffset: number;
  readonly to: BufferRange;
  readonly toOffset: number;
  readonly size: number;
}

/**
 * Shared GPU buffers (pages) that data of many owners is sub-allocated in: draws binding ranges of one buffer cost the
 * replay of a render bundle far less than buffers of their own. A range freed becomes
 * reusable after the next submission: commands recorded before may still read it, and a queue write runs before them
 */
export interface BufferPages {
  /** a range of at least `size` bytes */
  allocate(size: number): BufferRange;
  free(range: BufferRange): void;
  /**
   * Makes the ranges freed before the last submission reusable, and drops pages left empty (also done by `allocate`);
   * `idle`: no commands are recorded and not submitted, so every range freed is (an idle canvas)
   */
  reclaim(idle?: boolean): void;
  /**
   * writes `array` into `range` at `byteOffset` (a multiple of 4; the default 0); a last partial word is padded with
   * zeros
   */
  write(range: BufferRange, array: ArrayBufferView, byteOffset?: number): void;
  /**
   * Copies each of `copies` (`size` bytes, a multiple of 4, at `fromOffset` of `from` to `toOffset` of `to`) on the
   * GPU, as if all read before any is written, submitted at once: after the writes before, before those after. A
   * `from` may be freed after (its bytes kept until a submission followed): data moved without uploading it again
   */
  copy(copies: readonly BufferCopy[]): void;
  /** pages in use and their bytes */
  readonly pageCount: number;
  readonly pageBytes: number;
  destroy(): void;
}

/** Offsets and sizes of ranges: vertex and index offsets need 4 bytes, 16 keeps them on vector boundaries */
const RangeAlignment = 16;

export function createBufferPages(
  device: GPUDevice,
  options: {
    readonly usage: number;
    /** the size of a page; larger ranges get a page of their own */
    readonly pageSize: number;
    /** of offsets and sizes, `RangeAlignment` by default (uniform ranges need the dynamic offset alignment) */
    readonly alignment?: number;
    readonly label: string;
    /** advances with each submission (`DrawLists.submitCount`) */
    readonly getSubmitCount: () => number;
    /** a range was freed: for the owner to reclaim it after the next submission, or once idle (`reclaim`) */
    readonly onFree?: () => void;
  },
): BufferPages {
  type Page = {
    readonly buffer: GPUBuffer;
    readonly binding: GPUBufferBinding;
    readonly allocator: RangeAllocator;
    readonly dedicated: boolean;
  };
  type Range = BufferRange & { readonly page: Page };
  const pages: Page[] = [];
  /** ranges freed, reusable once a submission followed (`submit`: the count when freed) */
  const pending: { range: Range; submit: number }[] = [];
  let pageBytes = 0;
  const alignment = options.alignment ?? RangeAlignment;

  const createPage = (size: number, dedicated: boolean): Page => {
    const buffer = device.createBuffer({
      size,
      usage: options.usage | BufferUsage.COPY_DST | BufferUsage.COPY_SRC,
      label: `${options.label} ${pages.length}`,
    });
    const page = { buffer, binding: { buffer }, allocator: createRangeAllocator(size, alignment), dedicated };
    pages.push(page);
    pageBytes += size;
    return page;
  };

  /** the submission pending ranges were last released in: none freed since is reusable before the next */
  let releasedAt = -1;
  const releasePending = (idle = false) => {
    if (pending.length === 0) return;
    const submit = options.getSubmitCount();
    if (submit === releasedAt && !idle) return;
    releasedAt = submit;
    let kept = 0;
    for (let i = 0, il = pending.length; i < il; ++i) {
      const p = pending[i];
      if (p.submit === submit && !idle) {
        pending[kept++] = p;
        continue;
      }
      const { page, offset, size } = p.range;
      page.allocator.free(offset, size);
      if (page.dedicated || page.allocator.used === 0) dropIfEmpty(page);
    }
    pending.length = kept;
  };

  const dropIfEmpty = (page: Page) => {
    if (page.allocator.used !== 0) return;
    // the last shared page stays for the next allocations
    if (!page.dedicated && pages.filter((p) => !p.dedicated).length <= 1) return;
    pages.splice(pages.indexOf(page), 1);
    pageBytes -= page.allocator.capacity;
    page.buffer.destroy();
  };

  return {
    allocate(size) {
      releasePending();
      const n = Math.ceil(Math.max(size, 4) / alignment) * alignment;
      let page: Page | undefined;
      let offset = -1;
      if (n > options.pageSize / 4) {
        page = createPage(n, true);
        offset = page.allocator.allocate(n);
      } else {
        for (const p of pages) {
          if (p.dedicated) continue;
          offset = p.allocator.allocate(n);
          if (offset >= 0) {
            page = p;
            break;
          }
        }
        if (!page) {
          page = createPage(options.pageSize, false);
          offset = page.allocator.allocate(n);
        }
      }
      const range: Range = { buffer: page.buffer, binding: page.binding, offset, size: n, page };
      return range;
    },
    free(range) {
      pending.push({ range: range as Range, submit: options.getSubmitCount() });
      options.onFree?.();
    },
    reclaim(idle = false) {
      releasePending(idle);
    },
    write(range, array, byteOffset = 0) {
      const offset = range.offset + byteOffset;
      const bytes = Math.floor(array.byteLength / 4) * 4;
      if (bytes > 0) device.queue.writeBuffer(range.buffer, offset, array.buffer, array.byteOffset, bytes);
      const rest = array.byteLength - bytes;
      if (rest > 0) {
        const tail = new Uint8Array(4);
        tail.set(new Uint8Array(array.buffer, array.byteOffset + bytes, rest));
        device.queue.writeBuffer(range.buffer, offset + bytes, tail);
      }
    },
    copy(copies) {
      let total = 0;
      let shared = false;
      const sources = new Set<GPUBuffer>();
      for (const c of copies) {
        total += c.size;
        sources.add(c.from.buffer);
      }
      if (total <= 0) return;
      for (const c of copies) if (sources.has(c.to.buffer)) shared = true;
      const encoder = device.createCommandEncoder({ label: `${options.label} copy` });
      let staging: GPUBuffer | undefined;
      if (shared) {
        // a buffer read and written (a range's bytes moved within it, or into another's read too): all read into a
        // buffer of their own first (a buffer can't be copied into itself; a copy may overwrite another's source)
        staging = device.createBuffer({ size: total, usage: BufferUsage.COPY_SRC | BufferUsage.COPY_DST });
        let at = 0;
        for (const c of copies) {
          if (c.size > 0) encoder.copyBufferToBuffer(c.from.buffer, c.from.offset + c.fromOffset, staging, at, c.size);
          at += c.size;
        }
        at = 0;
        for (const c of copies) {
          if (c.size > 0) encoder.copyBufferToBuffer(staging, at, c.to.buffer, c.to.offset + c.toOffset, c.size);
          at += c.size;
        }
      } else {
        for (const c of copies) {
          if (c.size > 0) {
            encoder.copyBufferToBuffer(
              c.from.buffer,
              c.from.offset + c.fromOffset,
              c.to.buffer,
              c.to.offset + c.toOffset,
              c.size,
            );
          }
        }
      }
      device.queue.submit([encoder.finish()]);
      staging?.destroy();
    },
    get pageCount() {
      return pages.length;
    },
    get pageBytes() {
      return pageBytes;
    },
    destroy() {
      for (const p of pages) p.buffer.destroy();
      pages.length = 0;
      pending.length = 0;
      pageBytes = 0;
    },
  };
}
