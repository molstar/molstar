/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { imageHeader } from '../image-header.js';

const bytes = (...parts: (string | number[])[]) =>
  Uint8Array.from(parts.flatMap((p) => (typeof p === 'string' ? [...p].map((c) => c.charCodeAt(0)) : p)));
const u32 = (n: number) => [n >>> 24, (n >>> 16) & 255, (n >>> 8) & 255, n & 255];
const le16 = (n: number) => [n & 255, n >> 8];

describe('imageHeader', () => {
  it.each<[string, Uint8Array, [string, number, number]]>([
    ['PNG', bytes([0x89], 'PNG\r\n', [0x1a], '\n', u32(13), 'IHDR', u32(15_000), u32(12)), ['image/png', 15_000, 12]],
    ['GIF', bytes('GIF89a', le16(300), le16(2)), ['image/gif', 300, 2]],
    [
      'JPEG',
      // an APP0 passed over, a fill byte, a DHT (no size), then the frame
      bytes([0xff, 0xd8, 0xff, 0xe0, 0, 4, 1, 2, 0xff, 0xff, 0xc4, 0, 3, 0, 0xff, 0xc2, 0, 11, 8, 1, 0, 2, 0]),
      ['image/jpeg', 512, 256],
    ],
    ['BMP', bytes('BM', new Array(12).fill(0), [40, 0, 0, 0, 5, 1, 0, 0, 0xfe, 255, 255, 255]), ['image/bmp', 261, 2]],
    [
      'WebP, lossy',
      bytes('RIFF', u32(0), 'WEBPVP8 ', u32(0), [0, 0, 0, 0x9d, 1, 0x2a], le16(640), le16(480)),
      ['image/webp', 640, 480],
    ],
    [
      'WebP, lossless',
      bytes('RIFF', u32(0), 'WEBPVP8L', u32(0), [0x2f, 0xff, 0xc0, 0x3f, 0]),
      ['image/webp', 256, 256],
    ],
    [
      'WebP, extended',
      bytes('RIFF', u32(0), 'WEBPVP8X', u32(0), u32(0), [255, 3, 0], [15, 0, 0]),
      ['image/webp', 1024, 16],
    ],
    [
      'AVIF',
      bytes(
        u32(20),
        'ftypavif',
        u32(0),
        'mif1',
        u32(20 + 8 + 12),
        'meta',
        u32(0),
        u32(28),
        'iprp',
        u32(20),
        'ispe',
        u32(0),
        u32(800),
        u32(600),
      ),
      ['image/avif', 800, 600],
    ],
  ])('%s', (_, data, [type, width, height]) => {
    expect(imageHeader(data)).toEqual({ type, width, height });
  });

  it('is none for what is no picture, and for one cut short', () => {
    for (const x of [
      bytes(),
      bytes('<html>'),
      bytes([0x89], 'PNG'),
      bytes('GIF89a'),
      bytes([0xff, 0xd8, 0xff]),
      bytes('RIFF', u32(0), 'WEBP'),
    ])
      expect(imageHeader(x)).toBeUndefined();
    // a JPEG of segments of no length does not stand still
    expect(imageHeader(bytes([0xff, 0xd8, 0xff, 0xe0, 0, 0, 0xff, 0xe0, 0, 0]))).toBeUndefined();
  });
});
