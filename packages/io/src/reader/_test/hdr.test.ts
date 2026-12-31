/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { isHdr, parseHdr } from '../hdr/parser.js';
import { readHdrRow } from '../hdr/schema.js';

type Pixel = readonly [r: number, g: number, b: number, e: number];

const text = (s: string) => Array.from(s, (c) => c.charCodeAt(0));
/** a file of `size` and the bytes of its pixels, with the header's `lines` */
function file(size: string, pixels: readonly number[], lines: readonly string[] = ['FORMAT=32-bit_rle_rgbe']) {
  return Uint8Array.from([...text(['#?RADIANCE', ...lines, '', size, ''].join('\n')), ...pixels]);
}

/** a line of `pixels` in runs, each component's as the format has them: what repeats and what does not */
function encode(pixels: readonly Pixel[]) {
  const n = pixels.length;
  const out = [2, 2, n >> 8, n & 255];
  for (let c = 0; c < 4; ++c) {
    for (let x = 0; x < n; ) {
      let same = 1;
      while (x + same < n && same < 127 && pixels[x + same][c] === pixels[x][c]) ++same;
      if (same > 2) {
        out.push(128 + same, pixels[x][c]);
        x += same;
        continue;
      }
      const from = x;
      while (x < n && x - from < 128 && !(pixels[x + 1]?.[c] === pixels[x][c] && pixels[x + 2]?.[c] === pixels[x][c]))
        ++x;
      out.push(x - from, ...pixels.slice(from, x).map((p) => p[c]));
    }
  }
  return out;
}

async function read(data: Uint8Array) {
  const parsed = await parseHdr(data).run();
  if (parsed.isError) throw new Error(parsed.message);
  return parsed.result;
}
async function readError(data: Uint8Array) {
  const parsed = await parseHdr(data).run();
  return parsed.isError ? parsed.message : undefined;
}

describe('hdr', () => {
  it('reads light brighter than white, a pixel three mantissas and an exponent', async () => {
    const pixels = [128, 64, 32, 129, 255, 0, 128, 140, 10, 20, 30, 0];
    const hdr = await read(file('-Y 1 +X 3', pixels));
    expect([hdr.width, hdr.height, hdr.exposure]).toEqual([3, 1, 1]);
    expect(Array.from(readHdrRow(new Float32Array(9), hdr, 0))).toEqual([1, 0.5, 0.25, 4080, 0, 2048, 0, 0, 0]);
  });

  it('reads lines in runs, as every file has them', async () => {
    const line = (l: number) =>
      Array.from({ length: 300 }, (_, x): Pixel => [x < 200 ? 7 : x & 255, (x * (l + 3)) & 255, l, 128 + (x >> 7)]);
    const lines = [line(0), line(1), line(2)];
    const encoded = lines.map(encode);
    const hdr = await read(file('-Y 3 +X 300', encoded.flat()));
    expect(Array.from(hdr.rgbe)).toEqual(lines.flat(2));
    // (runs were made, and spans)
    expect(encoded[0].length).toBeLessThan(300 * 3);
  });

  it('puts the first row on top and the first pixel left, however they are stored', async () => {
    // of 2 x 3: 1 2 | 3 4 | 5 6
    const stored: { [size: string]: number[] } = {
      '-Y 3 +X 2': [1, 2, 3, 4, 5, 6],
      '-Y 3 -X 2': [2, 1, 4, 3, 6, 5],
      '+Y 3 +X 2': [5, 6, 3, 4, 1, 2],
      '+Y 3 -X 2': [6, 5, 4, 3, 2, 1],
      '+X 2 -Y 3': [1, 3, 5, 2, 4, 6],
      '-X 2 -Y 3': [2, 4, 6, 1, 3, 5],
      '+X 2 +Y 3': [5, 3, 1, 6, 4, 2],
      '-X 2 +Y 3': [6, 4, 2, 5, 3, 1],
    };
    for (const [size, order] of Object.entries(stored)) {
      const hdr = await read(
        file(
          size,
          order.flatMap((v) => [v, 0, 0, 128]),
        ),
      );
      expect([hdr.width, hdr.height], size).toEqual([2, 3]);
      expect(
        Array.from(hdr.rgbe).filter((_, i) => i % 4 === 0),
        size,
      ).toEqual([1, 2, 3, 4, 5, 6]);
    }
  });

  it('takes the header as writers have it: comments, other variables, exposures that multiply', async () => {
    const lines = ['# made by a test', 'SOFTWARE=x=y', 'EXPOSURE= 2', 'FORMAT=32-bit_rle_rgbe', 'EXPOSURE=0.25'];
    const data = file('-Y 1 +X 1', [1, 2, 3, 128], lines);
    expect((await read(data)).exposure).toBe(0.5);
    const asRgbe = Uint8Array.from([...text('#?RGBE\r\n\r\n-Y 1 +X 1\r\n'), 1, 2, 3, 128]);
    expect(Array.from((await read(asRgbe)).rgbe)).toEqual([1, 2, 3, 128]);
    expect(isHdr(data)).toBe(true);
    expect(isHdr(Uint8Array.of(0xff, 0xd8, 0xff))).toBe(false);
    // around the sign, and without one
    const loose = file('-Y 1 +X 1', [1, 2, 3, 128], ['EXPOSURE = 4', 'FORMAT = 32-bit_rle_rgbe', 'PRIMARIES']);
    expect((await read(loose)).exposure).toBe(4);
  });

  it('says what is wrong with a file, and asks no memory for a size that its bytes cannot hold', async () => {
    const line = encode(Array.from({ length: 8 }, (): Pixel => [1, 2, 3, 128]));
    const errors = {
      'not a Radiance picture': Uint8Array.of(1, 2, 3, 4),
      'the header does not end': Uint8Array.from(text('#?RADIANCE\nFORMAT=32-bit_rle_rgbe\n')),
      "the format '32-bit_rle_xyze' is not read": file('-Y 1 +X 1', [1, 2, 3, 4], ['FORMAT=32-bit_rle_xyze']),
      "the format 'x' is not read": file('-Y 1 +X 1', [1, 2, 3, 4], ['FORMAT = x']),
      "the format '' is not read": file('-Y 1 +X 1', [1, 2, 3, 4], ['FORMAT']),
      "not an exposure: ''": file('-Y 1 +X 1', [1, 2, 3, 4], ['EXPOSURE']),
      "not an exposure: 'x'": file('-Y 1 +X 1', [1, 2, 3, 4], ['EXPOSURE=x']),
      'no size in line 4': file('-Y 1 +Y 1', [1, 2, 3, 4]),
      'it has no pixels': file('-Y 0 +X 1', []),
      'it ends before its last line': file('-Y 2000000 +X 30000', line),
      'line 1 of its pixels has another width': file('-Y 1 +X 9', line),
      'line 1 of its pixels has a run past its end': file('-Y 1 +X 8', [2, 2, 0, 8, 137, 1, 136, 1, 136, 1, 136, 1]),
      'line 1 of its pixels ends early': file('-Y 1 +X 8', [2, 2, 0, 8, 1, 1, 1, 1, 1, 1, 1, 1]),
      'line 1 of its pixels has the old encoding, which is not read': file('-Y 1 +X 2', [9, 9, 9, 9, 1, 1, 1, 1]),
    };
    for (const [message, data] of Object.entries(errors)) expect(await readError(data)).toBe(message);

    // larger than is asked for, whatever its bytes hold
    const pixels = [1, 2, 3, 128, 1, 2, 3, 128];
    for (const size of ['-Y 1 +X 2', '-Y 2 +X 1']) {
      const parsed = await parseHdr(file(size, pixels), 1).run();
      expect(parsed.isError && parsed.message).toContain('more than 1 a side');
      expect((await parseHdr(file(size, pixels), 2).run()).isError).toBe(false);
    }
  });
});
