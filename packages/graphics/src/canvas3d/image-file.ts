/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { imageHeader } from '@molstar/core/util/image-header';
import { MaxTaskTime } from '@molstar/graphics/gl/renderer/environment-light';
import { type DecodedImage, decodeImage, type ImageType } from '@molstar/io/common/image';
import { isHdr, parseHdr } from '@molstar/io/reader/hdr/parser';
import type { HdrFile } from '@molstar/io/reader/hdr/schema';

/** Pixels a side of an image at most: a file of a few kB may stand for gigabytes of them */
const MaxImageSize = 16384;

/** What an image is of: colors for screens, or light of any brightness */
export type ImageFile = DecodedImage | HdrFile;

/** The image that `bytes` are of, read between frames; `name` for what is said of one that is not read */
export async function readImageFile(bytes: Uint8Array, name: string): Promise<ImageFile> {
  if (isHdr(bytes)) {
    // (observed, so that it gives others their turn)
    const parsed = await parseHdr(bytes, MaxImageSize).run(() => {}, MaxTaskTime);
    if (parsed.isError) throw new Error(`${name}: ${parsed.message}`);
    return parsed.result;
  }
  const header = imageHeader(bytes);
  if (!header) throw new Error(`${name} is not an image that is read (HDR, JPEG, PNG, WebP, AVIF, GIF, BMP)`);
  const { type, width, height } = header;
  if (width > MaxImageSize || height > MaxImageSize)
    throw new Error(`${name} is too large: ${width} × ${height} pixels`);
  return decodeImage(bytes, { type: type as ImageType, name });
}
