/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PrintSize } from '@molstar/ui/picture/size';
import type { Resolution } from './image-options.js';

/** The image a page asks for (`export.image`; viewer › Export › Image & animation), in `export.image`'s words. */
export interface ExportImageStart {
  /** Pixels, a print size (`{ width: 180, height: 120, unit: 'mm', dpi: 300 }`: 2,126 px wide), or a name (`viewport`, `uhd`). */
  readonly size?:
    | Exclude<Resolution, 'custom' | 'print'>
    | { readonly width: number; readonly height: number; readonly unit?: 'px' }
    | PrintSize;
  /** Off: the whole frame, at exactly `size` (default on: cut to what is drawn). */
  readonly autoCrop?: boolean;
  readonly format?: 'png' | 'jpeg' | 'jpeg-hdr' | 'webp';
  readonly transparent?: boolean;
  /** The file's name, its extension left out. */
  readonly name?: string;
}

/** `start` as the Image form's values. */
export function imageStart({ size, format, transparent, name }: ExportImageStart): Record<string, unknown> {
  const sized =
    size === undefined
      ? {}
      : typeof size === 'string'
        ? { resolution: size }
        : 'dpi' in size
          ? { unit: size.unit, printWidth: size.width, printHeight: size.height, dpi: size.dpi, resolution: 'print' }
          : { width: size.width, height: size.height, resolution: 'custom' };
  return {
    ...sized,
    ...(format ? { format } : {}),
    ...(transparent !== undefined ? { transparent } : {}),
    ...(name !== undefined ? { name } : {}),
  };
}
