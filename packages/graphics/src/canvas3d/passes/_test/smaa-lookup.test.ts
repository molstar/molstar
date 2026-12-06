/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { crc } from '@molstar/core/util/zip/checksum';
import { deflate } from '@molstar/core/util/zip/zip';
import { decodeLookupPng, getLookupImage } from '../smaa-lookup.js';

/** A PNG of `pixels` (`channels` 1: grey, 3: RGB), row `y` filtered by `filters[y % 5]` */
async function encodePng(pixels: Uint8Array, width: number, height: number, channels: 1 | 3, filters: number[]) {
  const stride = width * channels;
  const raw = new Uint8Array((stride + 1) * height);
  const at = (x: number, y: number) => (x < 0 || y < 0 ? 0 : pixels[y * stride + x]);
  for (let y = 0; y < height; ++y) {
    const filter = filters[y % filters.length];
    raw[y * (stride + 1)] = filter;
    for (let x = 0; x < stride; ++x) {
      const a = at(x - channels, y);
      const b = at(x, y - 1);
      const c = at(x - channels, y - 1);
      const p = a + b - c;
      const pa = Math.abs(p - a);
      const pb = Math.abs(p - b);
      const pc = Math.abs(p - c);
      const predictor = [0, a, b, (a + b) >> 1, pa <= pb && pa <= pc ? a : pb <= pc ? b : c][filter];
      raw[y * (stride + 1) + 1 + x] = (at(x, y) - predictor) & 0xff;
    }
  }
  const chunk = (type: string, data: Uint8Array) => {
    const out = new Uint8Array(12 + data.length);
    const view = new DataView(out.buffer);
    view.setUint32(0, data.length);
    for (let i = 0; i < 4; ++i) out[4 + i] = type.charCodeAt(i);
    out.set(data, 8);
    view.setUint32(8 + data.length, crc(out.subarray(4, 8 + data.length), 0, 4 + data.length) >>> 0);
    return out;
  };
  const header = new Uint8Array(13);
  const view = new DataView(header.buffer);
  view.setUint32(0, width);
  view.setUint32(4, height);
  header.set([8, channels === 1 ? 0 : 2, 0, 0, 0], 8);
  const parts = [
    new Uint8Array([137, 80, 78, 71, 13, 10, 26, 10]),
    chunk('IHDR', header),
    chunk('IDAT', await deflate(SyncRuntimeContext, raw)),
    chunk('IEND', new Uint8Array(0)),
  ];
  const png = new Uint8Array(parts.reduce((n, p) => n + p.length, 0));
  parts.reduce((o, p) => (png.set(p, o), o + p.length), 0);
  return png;
}

function pseudoRandom(n: number) {
  const out = new Uint8Array(n);
  let s = 12345;
  for (let i = 0; i < n; ++i) out[i] = (s = (s * 1103515245 + 12345) >>> 0) >>> 24;
  return out;
}

describe('SMAA lookup images', () => {
  it('decodes RGB and grey PNGs of every row filter into RGBA, alpha opaque', async () => {
    const [width, height] = [7, 10];
    const rgb = pseudoRandom(width * height * 3);
    const decoded = await decodeLookupPng(await encodePng(rgb, width, height, 3, [0, 1, 2, 3, 4]));
    expect([decoded.width, decoded.height]).toEqual([width, height]);
    for (let i = 0; i < width * height; ++i) {
      expect([...decoded.array.subarray(i * 4, i * 4 + 4)]).toEqual([rgb[i * 3], rgb[i * 3 + 1], rgb[i * 3 + 2], 255]);
    }
    const grey = pseudoRandom(width * height);
    const g = await decodeLookupPng(await encodePng(grey, width, height, 1, [4, 3, 2, 1, 0]));
    for (let i = 0; i < width * height; ++i) {
      expect([...g.array.subarray(i * 4, i * 4 + 4)]).toEqual([grey[i], grey[i], grey[i], 255]);
    }
  });

  it('decodes the area and search images as an image decoder does', async () => {
    // the RGBA bytes' CRC-32 of the images decoded by Pillow (`Image.convert('RGBA')`)
    const area = await getLookupImage('area');
    expect([area.width, area.height]).toEqual([160, 560]);
    expect(crc(area.array, 0, area.array.length) >>> 0).toBe(0x8f41c9c8);
    const search = await getLookupImage('search');
    expect([search.width, search.height]).toEqual([66, 33]);
    expect(crc(search.array, 0, search.array.length) >>> 0).toBe(0x5eb9f03e);
  });

  it('refuses what it does not decode', async () => {
    const png = await encodePng(new Uint8Array(4), 2, 2, 1, [0]);
    png[24] = 16; // the IHDR's bit depth
    await expect(decodeLookupPng(png)).rejects.toThrow('unsupported PNG');
  });
});
