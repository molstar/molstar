/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * Radiance's picture (`.hdr`, `.pic`): light of any brightness, a pixel three mantissas and the exponent they share.
 * Kept as those bytes, a quarter of three floats and an alpha, and read by row (`readHdrRow`)
 */
export interface HdrFile {
  readonly width: number;
  readonly height: number;
  /** Red, green, blue and the exponent of each pixel, row by row from the top, each from the left */
  readonly rgbe: Uint8Array;
  /** What the light was scaled by to the values here (the header's `EXPOSURE`s, 1 without) */
  readonly exposure: number;
}

/** What a mantissa is scaled by, by the exponent (0: black) */
const Scales = Float32Array.from({ length: 256 }, (_, e) => (e ? 2 ** (e - 136) : 0));

/** Row `y` (from the top) as red, green and blue in linear light into `out`, three floats a pixel */
export function readHdrRow(out: Float32Array, file: HdrFile, y: number) {
  const { width, rgbe } = file;
  for (let x = 0, i = y * width * 4, o = 0; x < width; ++x, i += 4, o += 3) {
    const scale = Scales[rgbe[i + 3]];
    out[o] = rgbe[i] * scale;
    out[o + 1] = rgbe[i + 1] * scale;
    out[o + 2] = rgbe[i + 2] * scale;
  }
  return out;
}
