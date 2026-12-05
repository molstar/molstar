/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import {
  applyGainMap,
  computeGainMap,
  type GainMapMetadata,
  isoGainMapMetadata,
  toFraction,
  writeGainMapJpeg,
} from '../gain-map-jpeg.js';

const srgbToLinear = (c: number) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);

/** A stand-in JPEG: SOI, a JFIF APP0, a few bytes of a quantization table, EOI */
function fakeJpeg(fill: number) {
  const jfif = [0xff, 0xe0, 0x00, 0x10, 0x4a, 0x46, 0x49, 0x46, 0x00, 1, 1, 0, 0, 1, 0, 1, 0, 0];
  return Uint8Array.from([0xff, 0xd8, ...jfif, 0xff, 0xdb, 0x00, 0x04, fill, fill, 0xff, 0xd9]);
}

/** The marker segments of a JPEG from its SOI to the first segment without a length (or the end) */
function segments(bytes: Uint8Array, start = 0) {
  const out: { marker: number; at: number; payload: Uint8Array }[] = [];
  let o = start + 2;
  while (o + 4 <= bytes.length && bytes[o] === 0xff) {
    const marker = bytes[o + 1];
    if (marker === 0xd9) break;
    const length = (bytes[o + 2] << 8) | bytes[o + 3];
    out.push({ marker, at: o, payload: bytes.subarray(o + 4, o + 2 + length) });
    o += 2 + length;
  }
  return out;
}

const text = (b: Uint8Array) => new TextDecoder().decode(b);
const startsWith = (b: Uint8Array, id: string) => text(b.subarray(0, id.length + 1)) === `${id}\0`;

describe('the gain-map JPEG', () => {
  it('maps the light above white per channel: recombined, the HDR rendition within a level', () => {
    // two pixels: an orange emitter (white in standard, above it in HDR), a grey the same in both
    const sdr = Uint8Array.from([255, 200, 120, 255, 128, 128, 128, 255]);
    const hdr = Float32Array.from([1.6, 1.25, 0.6, 1, 128 / 255, 128 / 255, 128 / 255, 1]);
    const map = computeGainMap(sdr, hdr, 2, 1)!;
    expect(map.width).toBe(2);
    expect(map.metadata.gainMapMax).toBeGreaterThan(0);
    expect(map.metadata.hdrCapacityMax).toBe(map.metadata.gainMapMax);
    expect(map.metadata.hdrCapacityMin).toBe(0);
    for (let p = 0; p < 2; ++p) {
      for (let c = 0; c < 3; ++c) {
        const s = srgbToLinear(sdr[p * 4 + c] / 255);
        const h = srgbToLinear(hdr[p * 4 + c]);
        const back = applyGainMap(s, map.data[p * 4 + c] / 255, map.metadata);
        // a level of the map: 1/255 of its log2 range
        const level = (map.metadata.gainMapMax - map.metadata.gainMapMin) / 255;
        expect(Math.abs(Math.log2((back + 1 / 64) / (h + 1 / 64))), `pixel ${p}, channel ${c}`).toBeLessThan(level);
      }
    }
    // at no headroom (a standard screen) the standard rendition
    const s = srgbToLinear(200 / 255);
    expect(applyGainMap(s, map.data[1] / 255, map.metadata, 0)).toBeCloseTo(s, 6);
  });

  it('is not made where nothing is brighter than standard; the boost clamped to the most kept', () => {
    const sdr = Uint8Array.from([255, 255, 255, 255]);
    expect(computeGainMap(sdr, Float32Array.from([1, 1, 1, 1]), 1, 1)).toBeUndefined();
    const bright = computeGainMap(sdr, Float32Array.from([10, 10, 10, 1]), 1, 1, { maxBoost: 4 })!;
    expect(bright.metadata.gainMapMax).toBeCloseTo(2, 6);
    expect(bright.data[0]).toBe(255);
  });

  it('averages a block of pixels at a smaller scale', () => {
    const sdr = new Uint8Array(4 * 4 * 4).fill(255);
    const hdr = new Float32Array(4 * 4 * 4).fill(1);
    hdr[0] = 2;
    const map = computeGainMap(sdr, hdr, 4, 4, { scale: 2 })!;
    expect([map.width, map.height]).toEqual([2, 2]);
    // the block with the bright pixel has the only gain above none
    expect(map.data[0]).toBeGreaterThan(map.data[4]);
  });

  it('writes the container: XMP, ISO 21496-1 and the MPF index pointing at the gain map', () => {
    const metadata: GainMapMetadata = {
      gainMapMin: -0.5,
      gainMapMax: 2,
      gamma: 1,
      offsetSdr: 1 / 64,
      offsetHdr: 1 / 64,
      hdrCapacityMin: 0,
      hdrCapacityMax: 2,
    };
    const primary = fakeJpeg(1);
    const gainMap = fakeJpeg(2);
    const file = writeGainMapJpeg(primary, gainMap, metadata);

    const head = segments(file);
    expect(head.map((s) => s.marker)).toEqual([0xe0, 0xe1, 0xe2, 0xe2, 0xdb]);
    const xmp = text(head[1].payload);
    expect(startsWith(head[1].payload, 'http://ns.adobe.com/xap/1.0/')).toBe(true);
    expect(xmp).toContain('hdrgm:Version="1.0"');
    // the version-only ISO block: the identifier with its NUL and four zero bytes
    expect(startsWith(head[2].payload, 'urn:iso:std:iso:ts:21496:-1')).toBe(true);
    expect(Array.from(head[2].payload.subarray(28))).toEqual([0, 0, 0, 0]);

    // the MPF index: big-endian, the primary at 0 with its size, the gain map where it starts
    const mpf = head[3];
    expect(text(mpf.payload.subarray(0, 4))).toBe('MPF\0');
    const view = new DataView(mpf.payload.buffer, mpf.payload.byteOffset, mpf.payload.length);
    expect(view.getUint16(4)).toBe(0x4d4d);
    const tiff = mpf.at + 8;
    const primarySize = view.getUint32(58);
    const gainMapSize = view.getUint32(74);
    const gainMapOffset = view.getUint32(78);
    expect(tiff + gainMapOffset).toBe(primarySize);
    expect(primarySize + gainMapSize).toBe(file.length);
    expect([file[primarySize], file[primarySize + 1]]).toEqual([0xff, 0xd8]);
    // the primary's rest unchanged, ending before the gain map
    expect([file[primarySize - 2], file[primarySize - 1]]).toEqual([0xff, 0xd9]);
    expect(xmp).toContain(`Item:Length="${gainMapSize}"`);

    // the gain map: its hdrgm XMP and ISO metadata, then its own segments
    const tail = segments(file, primarySize);
    expect(tail.map((s) => s.marker)).toEqual([0xe1, 0xe2, 0xe0, 0xdb]);
    const gainXmp = text(tail[0].payload);
    expect(gainXmp).toContain('hdrgm:GainMapMin="-0.5"');
    expect(gainXmp).toContain('hdrgm:GainMapMax="2"');
    expect(gainXmp).toContain('hdrgm:OffsetSDR="0.015625"');
    expect(gainXmp).toContain('hdrgm:HDRCapacityMax="2"');
    expect(gainXmp).toContain('hdrgm:BaseRenditionIsHDR="False"');
    expect(Array.from(tail[1].payload.subarray(28))).toEqual(Array.from(isoGainMapMetadata(metadata)));
  });

  it('writes ISO 21496-1 fractions, big-endian, that read back as the metadata', () => {
    const metadata: GainMapMetadata = {
      gainMapMin: -0.25,
      gainMapMax: 1.7,
      gamma: 1,
      offsetSdr: 1 / 64,
      offsetHdr: 1 / 64,
      hdrCapacityMin: 0,
      hdrCapacityMax: 1.7,
    };
    const bytes = isoGainMapMetadata(metadata);
    expect(bytes.length).toBe(61);
    const view = new DataView(bytes.buffer);
    expect([view.getUint16(0), view.getUint16(2), bytes[4]]).toEqual([0, 0, 0x40]);
    const unsigned = (o: number) => view.getUint32(o) / view.getUint32(o + 4);
    const signed = (o: number) => view.getInt32(o) / view.getUint32(o + 4);
    expect(unsigned(5)).toBe(0);
    expect(unsigned(13)).toBeCloseTo(1.7, 6);
    expect(signed(21)).toBe(-0.25);
    expect(signed(29)).toBeCloseTo(1.7, 6);
    expect(unsigned(37)).toBe(1);
    expect([view.getInt32(45), view.getUint32(49)]).toEqual([1, 64]);
    expect([view.getInt32(53), view.getUint32(57)]).toEqual([1, 64]);
  });

  it('finds fractions as libultrahdr does: exact where it can be', () => {
    expect(toFraction(1 / 64, 0x7fffffff)).toEqual([1, 64]);
    expect(toFraction(0, 0xffffffff)).toEqual([0, 1]);
    expect(toFraction(-2.5, 0x7fffffff)).toEqual([-5, 2]);
    const [n, d] = toFraction(Math.log2(3), 0x7fffffff);
    expect(n / d).toBeCloseTo(Math.log2(3), 9);
  });

  it('keeps a signed numerator within int32 below 1 too: its sign and value as written', () => {
    // a gain of log2(1.9) and others in (0.5, 1): a denominator up to 2^32 - 1 overflowed the numerator
    const view = new DataView(new ArrayBuffer(8));
    for (const v of [Math.log2(1.9), -Math.log2(1.9), 0.8, -0.6, 0.999, -0.501, Math.log2(1.7)]) {
      const [n, d] = toFraction(v, 0x7fffffff);
      expect(Math.abs(n)).toBeLessThanOrEqual(0x7fffffff);
      view.setInt32(0, n);
      view.setUint32(4, d);
      expect(view.getInt32(0) / view.getUint32(4), `${v}`).toBeCloseTo(v, 9);
    }
  });
});
