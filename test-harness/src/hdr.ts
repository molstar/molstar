/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

type Light = readonly [r: number, g: number, b: number];

/** A Radiance picture (`.hdr`, not run-length encoded) of the light `getLight` has at each pixel, from the top left */
export function createHdr(width: number, height: number, getLight: (x: number, y: number) => Light) {
  const header = new TextEncoder().encode(`#?RADIANCE\nFORMAT=32-bit_rle_rgbe\n\n-Y ${height} +X ${width}\n`);
  const out = new Uint8Array(header.length + width * height * 4);
  out.set(header);
  for (let y = 0, o = header.length; y < height; ++y) {
    for (let x = 0; x < width; ++x, o += 4) {
      const light = getLight(x, y);
      const most = Math.max(...light);
      if (most <= 0) continue;
      let exponent = Math.floor(Math.log2(most)) + 1;
      // (a mantissa of 256, rounded)
      if (Math.round(most * 2 ** (8 - exponent)) > 255) exponent += 1;
      for (let c = 0; c < 3; ++c) out[o + c] = Math.round(light[c] * 2 ** (8 - exponent));
      out[o + 3] = exponent + 128;
    }
  }
  return out;
}

/**
 * That of all directions (equirectangular), `width` pixels around: `getLight` by the unit direction, the middle of the
 * picture at -z, +x a quarter to the right of it, +y at the top
 */
export function createHdrPanorama(width: number, getLight: (x: number, y: number, z: number) => Light) {
  const height = width / 2;
  return createHdr(width, height, (x, y) => {
    const around = ((x + 0.5) / width - 0.5) * 2 * Math.PI;
    const down = ((y + 0.5) / height) * Math.PI;
    const r = Math.sin(down);
    return getLight(r * Math.sin(around), Math.cos(down), -r * Math.cos(around));
  });
}
