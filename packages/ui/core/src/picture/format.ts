/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a picture is written as (picture §2), DOM-free: each format's name, its file, and what it can hold. What a page
// can encode is the page's to ask.

/** A picture's format. */
export interface PictureFormat<Id extends string = string> {
  readonly id: Id;
  readonly label: string;
  /** The MIME type, what an encoder and the clipboard are asked for. */
  readonly type: string;
  /** The file's extension, without its dot. */
  readonly extension: string;
  /** It holds transparent pixels. */
  readonly transparency: boolean;
  /** It loses detail for size: it is written at a quality. */
  readonly lossy: boolean;
  /** It holds light above white. */
  readonly hdr: boolean;
  /** The largest side its files can say, pixels. */
  readonly maxSide: number;
}

/** A JPEG's sides are 16 bits, a WebP's 14, a PNG's 31. */
export const PictureFormats = [
  {
    id: 'png',
    label: 'PNG',
    type: 'image/png',
    extension: 'png',
    transparency: true,
    lossy: false,
    hdr: false,
    maxSide: 2147483647,
  },
  {
    id: 'jpeg',
    label: 'JPEG',
    type: 'image/jpeg',
    extension: 'jpg',
    transparency: false,
    lossy: true,
    hdr: false,
    maxSide: 65535,
  },
  // the standard picture with a gain map in the same file: a screen without HDR shows the JPEG
  {
    id: 'jpeg-hdr',
    label: 'JPEG HDR (gain map)',
    type: 'image/jpeg',
    extension: 'jpg',
    transparency: false,
    lossy: true,
    hdr: true,
    maxSide: 65535,
  },
  {
    id: 'webp',
    label: 'WebP',
    type: 'image/webp',
    extension: 'webp',
    transparency: true,
    lossy: true,
    hdr: false,
    maxSide: 16383,
  },
] as const satisfies readonly PictureFormat[];
export type PictureFormatId = (typeof PictureFormats)[number]['id'];

/** The format of an id. */
export function pictureFormat(id: PictureFormatId): PictureFormat<PictureFormatId> {
  return PictureFormats.find((f) => f.id === id)!;
}
