/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Task } from '@molstar/core/task';
import type { Asset, AssetManager } from './assets.js';
import { wholeReader } from './internal/range-pages.js';

// Range reads of an asset (`_spec/assets.md` §10): byte ranges of a URL or a file, read by page and kept in a page
// cache by asset and page, shared by the readers of the asset and let go with the last of them. Exported through
// `assets.ts`. The implementation (`DefaultAssetManager.openRange`'s page stores, the whole-asset fallback) is in
// `internal/range-pages.ts`, which the package does not publish.

/** A byte range: `[offset, offset + length)`. */
export interface AssetRange {
  readonly offset: number;
  readonly length: number;
}

export interface AssetRangeReader {
  /** The asset's size in bytes, known after open (`Content-Range` total, `stat`, `Blob.size`). */
  readonly size: number;
  /**
   * The validators of the revision read, known after open and constant for the reader's life (a change between pages
   * is refused): HTTP's `ETag` and `Last-Modified` as the server sent them (a weak `W/` tag kept), a `File`'s or a
   * `file://` URL's modification time as an HTTP date. A field the source does not give, or a cross-origin server does
   * not expose, is absent; the whole-asset fallback gives none. Readers of one asset share one object. A consumer
   * compares them, with `size`, across opens.
   */
  readonly validators: { readonly etag?: string; readonly lastModified?: string };
  /**
   * One result per range, in order, each a copy-free view of cached pages where one page covers it. Ranges past the
   * end are clipped; an empty result is a zero-length array. Rejects as aborted with the signal's reason.
   */
  read(ranges: readonly AssetRange[], signal?: AbortSignal): Promise<Uint8Array[]>;
  /** Gives back the reference: pages are let go with the last holder. */
  dispose(): void;
}

/** One request of `AssetRequests`: a range's bytes, or none (a HEAD: the headers alone). */
export interface AssetRequest {
  readonly range?: AssetRange;
  /** Drops the request: it rejects as aborted. */
  readonly signal?: AbortSignal;
}

/** The answer to an `AssetRequest`, whatever its status. */
export interface AssetAnswer {
  readonly status: number;
  /** As sent; from another origin, only those its server exposes. */
  readonly headers: Headers;
  /** The range's bytes as sent (never more than asked for) of a 206; empty for any other status, its body let go. */
  readonly bytes: Uint8Array;
}

/**
 * Single requests to one URL, nothing cached: for a reader with ranges and checks of its own (a particle pack: its size
 * from its own header where the server gives none). Everything else reads by `openRanges`.
 */
export type AssetRequests = (request: AssetRequest) => Promise<AssetAnswer>;

export interface RangeReadOptions
  extends Pick<
    AssetManager.ResolveOptions,
    'credentials' | 'redirect' | 'referrerPolicy' | 'signal' | 'maxBytes' | 'partition'
  > {
  /** The page size, bytes (default 64 KiB; a power of two, 4 KiB to 4 MiB). */
  pageSize?: number;
  /** Pages held at most for this asset (default 256: 16 MiB); least recently used go first. */
  maxPages?: number;
}

/**
 * A range read cannot be trusted: a `Content-Range` that is not the one asked for or has no total, a 416 on a valid
 * range, the asset's size, `ETag` or `Last-Modified` changed between pages, a body longer or shorter than its range, a
 * reader used after its manager was cleared. Matched by `name` across copies of the core, as `SizeLimitExceeded` is.
 */
export class AssetRangeError extends Error {
  constructor(
    why: string,
    /** The URL or the file name. */
    readonly source?: string,
  ) {
    super(source ? `${source}: ${why}` : why);
    this.name = 'AssetRangeError';
  }
}

/**
 * `manager.openRange` when the manager has it; else the whole asset is resolved (`binary`, `shared`, bounded by
 * `maxBytes`) and ranges are served as views of its bytes: correct, not lazy.
 */
export function openRanges(
  manager: AssetManager,
  asset: Asset,
  options: RangeReadOptions = {},
): Task<AssetRangeReader> {
  if (manager.openRange) return manager.openRange(asset, options);
  return wholeReader(manager, asset, options);
}
