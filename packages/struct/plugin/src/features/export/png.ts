/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A PNG encoder for RGBA pixels (plugin › Canvas › Image, step 4): the same bytes in the browser and in Node, with core's
// deflate and checksum (no native module). 8-bit RGBA, no filter: what an image of a molecule compresses well enough.

import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { crc } from '@molstar/core/util/zip/checksum';
import { deflate } from '@molstar/core/util/zip/zip';

const Signature = [0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a];

function chunk(type: string, data: Uint8Array): Uint8Array {
  const out = new Uint8Array(12 + data.length);
  const view = new DataView(out.buffer);
  view.setUint32(0, data.length);
  for (let i = 0; i < 4; ++i) out[4 + i] = type.charCodeAt(i);
  out.set(data, 8);
  view.setUint32(8 + data.length, crc(out, 4, 4 + data.length) >>> 0);
  return out;
}

/** `pixels` (RGBA, rows top to bottom) as PNG bytes. */
export async function encodePng(pixels: Uint8Array, width: number, height: number): Promise<Uint8Array> {
  const header = new Uint8Array(13);
  const hv = new DataView(header.buffer);
  hv.setUint32(0, width);
  hv.setUint32(4, height);
  header[8] = 8; // bit depth
  header[9] = 6; // RGBA
  // compression, filter and interlace: 0
  const row = width * 4;
  const raw = new Uint8Array((row + 1) * height);
  for (let y = 0; y < height; ++y) raw.set(pixels.subarray(y * row, (y + 1) * row), y * (row + 1) + 1);
  const data = await deflate(SyncRuntimeContext, raw);
  const parts = [
    new Uint8Array(Signature),
    chunk('IHDR', header),
    chunk('IDAT', data),
    chunk('IEND', new Uint8Array()),
  ];
  const out = new Uint8Array(parts.reduce((s, p) => s + p.length, 0));
  let o = 0;
  for (const p of parts) {
    out.set(p, o);
    o += p.length;
  }
  return out;
}
