/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { DecodedImage } from '@molstar/io/common/image';
import { type HdrFile, readHdrRow } from '@molstar/io/reader/hdr/schema';
import { type EnvironmentLight, EnvironmentSize, filterLight, forEachTexel, type Slices } from './environment-light.js';

// Images as the light around the scene (`_spec/environment.md §4`): a picture of all directions, or the six faces of a
// skybox, averaged in linear light to about the texels that are mirrored, then filtered as the rooms are.

/** Images as the light of `RendererProps.environment` (`Renderer.setEnvironmentImage`) */
export interface EnvironmentImage {
  /** in linear light, as filtered */
  readonly light: EnvironmentLight;
  /** the turn of the skybox it is, in degrees */
  readonly rotation?: { readonly x: number; readonly y: number; readonly z: number };
}

/** Red, green and blue in linear light (any scale), row by row from the top, each from the left */
export interface LightImage {
  readonly width: number;
  readonly height: number;
  /** Row `y` into `out`, three numbers a pixel */
  readonly readRow: (out: Float32Array, y: number) => void;
}

/** What the bytes of an image stand for in linear light (sRGB) */
const LinearOfByte = Float32Array.from({ length: 256 }, (_, i) => {
  const v = i / 255;
  return v <= 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4;
});

/** The light of a picture for screens: its white is the brightest there is */
export function fromDecodedImage({ width, height, data }: DecodedImage): LightImage {
  return {
    width,
    height,
    readRow: (out, y) => {
      for (let i = y * width * 4, o = 0, ol = width * 3; o < ol; i += 4, o += 3) {
        out[o] = LinearOfByte[data[i]];
        out[o + 1] = LinearOfByte[data[i + 1]];
        out[o + 2] = LinearOfByte[data[i + 2]];
      }
    },
  };
}

/** The light of a Radiance picture, of any brightness */
export function fromHdrFile(file: HdrFile): LightImage {
  return { width: file.width, height: file.height, readRow: (out, y) => readHdrRow(out, file, y) };
}

/** A small image, its rows from the top, `rgb` */
export interface Pixels {
  readonly width: number;
  readonly height: number;
  readonly rgb: Float32Array;
}

/** Pixels a slice of the average reads */
const SlicePixels = 1 << 19;

/**
 * `image` at no more than `maxWidth` by `maxHeight` pixels, each the mean of what it covers. Why not fewer pixels read:
 * a lamp or the sun is small, and carries much of the light
 */
export function* averageImage(image: LightImage, maxWidth: number, maxHeight: number): Slices<Pixels> {
  const width = Math.min(image.width, maxWidth);
  const height = Math.min(image.height, maxHeight);
  // the pixel each column falls into, and how much of the column does; the rest falls into the next
  const [sx, sy] = [width / image.width, height / image.height];
  const getShare = (i: number, s: number) => {
    const into = Math.floor(i * s + 1e-9);
    return [into, Math.min((into + 1 - i * s) / s, 1)] as const;
  };
  const columns = Array.from({ length: image.width }, (_, x) => getShare(x, sx));
  const into = Int32Array.from(columns, ([o]) => o * 3);
  const share = Float64Array.from(columns, ([, w]) => w);

  // a row and a column more, for a rest of nothing
  const sums = new Float64Array((width + 1) * (height + 1) * 3);
  const row = new Float32Array(image.width * 3);
  const rowSums = new Float64Array((width + 1) * 3);
  const rows = Math.max(Math.floor(SlicePixels / image.width), 1);
  for (let y = 0; y < image.height; ++y) {
    image.readRow(row, y);
    rowSums.fill(0);
    for (let x = 0, i = 0; x < image.width; ++x, i += 3) {
      const o = into[x];
      const a = share[x];
      for (let c = 0; c < 3; ++c) {
        const v = row[i + c];
        rowSums[o + c] += v * a;
        rowSums[o + 3 + c] += v * (1 - a);
      }
    }
    const [to, a] = getShare(y, sy);
    const o = to * (width + 1) * 3;
    const next = o + (width + 1) * 3;
    for (let i = 0; i < rowSums.length; ++i) {
      sums[o + i] += rowSums[i] * a;
      sums[next + i] += rowSums[i] * (1 - a);
    }
    if (y % rows === rows - 1) yield;
  }

  const rgb = new Float32Array(width * height * 3);
  for (let y = 0, o = 0; y < height; ++y) {
    for (let i = y * (width + 1) * 3, il = i + width * 3; i < il; ++i, ++o) rgb[o] = sums[i] * sx * sy;
  }
  return { width, height, rgb };
}

/** Adds to `out` what `image` is at `x`, `y` (0 the center of the first pixel) by the four pixels around, around its sides or held there */
function addAt(out: Float64Array, { width, height, rgb }: Pixels, x: number, y: number, isAround: boolean) {
  const x0 = Math.floor(x);
  const y0 = Math.floor(y);
  const [fx, fy] = [x - x0, y - y0];
  const column = (i: number) => (isAround ? (i + width) % width : Math.min(Math.max(i, 0), width - 1));
  const a = column(x0) * 3;
  const b = column(x0 + 1) * 3;
  const top = Math.min(Math.max(y0, 0), height - 1) * width * 3;
  const bottom = Math.min(Math.max(y0 + 1, 0), height - 1) * width * 3;
  for (let c = 0; c < 3; ++c) {
    out[c] +=
      (rgb[top + a + c] * (1 - fx) + rgb[top + b + c] * fx) * (1 - fy) +
      (rgb[bottom + a + c] * (1 - fx) + rgb[bottom + b + c] * fx) * fy;
  }
}

/** The most pixels a side a face of a skybox is averaged to: the texels that are mirrored */
export const SkyboxFaceSize = EnvironmentSize;

/**
 * The light of a skybox's `faces` (+x, -x, +y, -y, +z, -z, as a cube texture is given them), averaged to at most
 * `SkyboxFaceSize` pixels a side
 */
export function* createSkyboxLight(faces: readonly Pixels[]): Slices<EnvironmentLight> {
  const out = new Float32Array(EnvironmentSize * EnvironmentSize * 6 * 4);
  const c = new Float64Array(3);
  let i = 0;
  for (const face of faces) {
    for (let y = 0; y < EnvironmentSize; ++y) {
      for (let x = 0; x < EnvironmentSize; ++x, i += 4) {
        const at = (v: number, size: number) => ((v + 0.5) * size) / EnvironmentSize - 0.5;
        addAt(c.fill(0), face, at(x, face.width), at(y, face.height), false);
        out.set(c, i);
      }
    }
  }
  yield;
  return yield* filterLight(out);
}

/** The most pixels a picture of all directions is averaged to: about two for a texel that is mirrored */
export const PanoramaSize = [8 * EnvironmentSize, 4 * EnvironmentSize] as const;

/** Samples a texel takes along each side: closer than the pixels, so that the light of a single one counts as it is */
const PanoramaSamples = 3;

/**
 * The light of a picture of all directions (equirectangular: around from left to right, up at the top), averaged to at
 * most `PanoramaSize`. Its middle is in front, where the default camera looks (-z), right of it is +x
 */
export function* createPanoramaLight(panorama: Pixels): Slices<EnvironmentLight> {
  const { width, height } = panorama;
  const out = new Float32Array(EnvironmentSize * EnvironmentSize * 6 * 4);
  const c = new Float64Array(3);
  const size = EnvironmentSize * PanoramaSamples;
  const add = (x: number, y: number, z: number, i: number) => {
    const u = 0.5 + Math.atan2(x, -z) / (2 * Math.PI);
    const v = Math.acos(Math.min(Math.max(y, -1), 1)) / Math.PI;
    addAt(c.fill(0), panorama, u * width - 0.5, v * height - 0.5, true);
    const row = Math.floor(Math.floor(i / size) / PanoramaSamples);
    const o = (row * EnvironmentSize + Math.floor((i % size) / PanoramaSamples)) * 4;
    for (let j = 0; j < 3; ++j) out[o + j] += c[j];
  };
  const rows = 48;
  for (let row = 0; row < 6 * size; row += rows) {
    forEachTexel(size, add, row, row + rows);
    yield;
  }
  return yield* filterLight(out);
}
