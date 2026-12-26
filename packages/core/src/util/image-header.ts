/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a picture's first bytes say of it, nothing decoded: a few kB of a file may be a gigabyte of pixels, so its size
// is asked before a browser is given it. The bytes may be anyone's: each read is within them, each step goes on.

export interface ImageHeader {
  /** `image/png`, `image/jpeg`, `image/gif`, `image/webp`, `image/bmp`, `image/avif`: by its bytes, never its name. */
  readonly type: string;
  /** Pixels, as it is stored (a JPEG's turn is not applied). */
  readonly width: number;
  readonly height: number;
}

/** The kind and the size of a raster picture; undefined for anything else, and for one whose size is cut away. */
export function imageHeader(bytes: Uint8Array): ImageHeader | undefined {
  const v = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  for (const [type, isIt, size] of Kinds) {
    if (!isIt(v)) continue;
    const [width, height] = size(v) ?? [0, 0];
    return width > 0 && height > 0 ? { type, width, height } : undefined;
  }
  return undefined;
}

type Size = readonly [width: number, height: number];

/** Whether the ASCII `text` is at `at`. */
function has(v: DataView, at: number, text: string): boolean {
  if (at + text.length > v.byteLength) return false;
  for (let i = 0; i < text.length; i++) if (v.getUint8(at + i) !== text.charCodeAt(i)) return false;
  return true;
}

const Kinds: readonly (readonly [string, (v: DataView) => boolean, (v: DataView) => Size | undefined])[] = [
  [
    'image/png',
    (v) => has(v, 1, 'PNG') && v.getUint8(0) === 0x89,
    (v) => (v.byteLength >= 24 && has(v, 12, 'IHDR') ? [v.getUint32(16), v.getUint32(20)] : undefined),
  ],
  ['image/jpeg', (v) => v.byteLength > 2 && v.getUint16(0) === 0xffd8, jpegSize],
  ['image/gif', (v) => has(v, 0, 'GIF8'), gifSize],
  ['image/webp', (v) => has(v, 0, 'RIFF') && has(v, 8, 'WEBP'), webpSize],
  [
    'image/bmp',
    (v) => has(v, 0, 'BM'),
    (v) => {
      if (v.byteLength < 26) return undefined;
      // (OS/2's header has them short; a negative height is one stored from the top)
      if (v.getUint32(14, true) === 12) return [v.getUint16(18, true), v.getUint16(20, true)];
      return [v.getInt32(18, true), Math.abs(v.getInt32(22, true))];
    },
  ],
  ['image/avif', (v) => has(v, 4, 'ftypavif') || has(v, 4, 'ftypavis'), avifSize],
];

/** The frame's size, its segments passed over up to the picture's data. */
function jpegSize(v: DataView): Size | undefined {
  for (let at = 2; at + 4 <= v.byteLength; ) {
    if (v.getUint8(at) !== 0xff) return undefined;
    const marker = v.getUint8(at + 1);
    if (marker === 0xff) {
      at++;
      continue;
    }
    if (marker === 0xd9 || marker === 0xda) return undefined;
    const isFrame = marker >= 0xc0 && marker <= 0xcf && marker !== 0xc4 && marker !== 0xc8 && marker !== 0xcc;
    if (isFrame) return at + 9 <= v.byteLength ? [v.getUint16(at + 7), v.getUint16(at + 5)] : undefined;
    const length = v.getUint16(at + 2);
    if (length < 2) return undefined;
    at += 2 + length;
  }
  return undefined;
}

/** The screen's size, or the first frame's where that is larger (a browser grows the picture to it). */
function gifSize(v: DataView): Size | undefined {
  if (v.byteLength < 10) return undefined;
  const width = v.getUint16(6, true);
  const height = v.getUint16(8, true);
  if (v.byteLength < 13) return [width, height];
  const flags = v.getUint8(10);
  let at = 13 + (flags & 0x80 ? 3 << ((flags & 7) + 1) : 0);
  // extensions: a label, then blocks up to an empty one
  while (at + 2 < v.byteLength && v.getUint8(at) === 0x21) {
    at += 2;
    while (at < v.byteLength && v.getUint8(at)) at += v.getUint8(at) + 1;
    at++;
  }
  if (at + 9 > v.byteLength || v.getUint8(at) !== 0x2c) return [width, height];
  return [
    Math.max(width, v.getUint16(at + 1, true) + v.getUint16(at + 5, true)),
    Math.max(height, v.getUint16(at + 3, true) + v.getUint16(at + 7, true)),
  ];
}

function webpSize(v: DataView): Size | undefined {
  if (has(v, 12, 'VP8X') && v.byteLength >= 30)
    return [1 + v.getUint16(24, true) + (v.getUint8(26) << 16), 1 + v.getUint16(27, true) + (v.getUint8(29) << 16)];
  if (has(v, 12, 'VP8L') && v.byteLength >= 25) {
    const bits = v.getUint32(21, true);
    return [1 + (bits & 0x3fff), 1 + ((bits >>> 14) & 0x3fff)];
  }
  if (has(v, 12, 'VP8 ') && v.byteLength >= 30) return [v.getUint16(26, true) & 0x3fff, v.getUint16(28, true) & 0x3fff];
  return undefined;
}

/** The largest of the sizes its items say (a picture of tiles says the tiles' too), all before its data. */
function avifSize(v: DataView): Size | undefined {
  let size: Size | undefined;
  const end = Math.min(v.byteLength - 16, 1 << 16);
  for (let at = 8; at <= end; at++) {
    if (!has(v, at, 'ispe')) continue;
    const [w, h] = [v.getUint32(at + 8), v.getUint32(at + 12)];
    if (!size || w * h > size[0] * size[1]) size = [w, h];
  }
  return size;
}
