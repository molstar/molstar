/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { forEachTexel, type Slices } from '@molstar/graphics/gl/renderer/environment-light';
import type { DecodedImage } from '@molstar/io/common/image';
import { readHdrRow } from '@molstar/io/reader/hdr/schema';
import type { ImageFile } from '../image-file.js';

// A panorama as a skybox (`_spec/environment.md §4`): the faces of a cube, so that it is drawn, turned and blurred as
// one, without a seam where its sides meet or a pinch at its poles.

/** Texels a side of a face at most: 100 MB, a third more with its mipmaps */
const MaxFaceSize = 2048;

/** Pixels or texels a slice makes */
const SlicePixels = 1 << 16;

/** What light is as a value for screens, by its 16 bits; brighter than white is white */
let displayBytes: Uint8Array | undefined;
function getDisplayBytes() {
  return (displayBytes ??= Uint8Array.from({ length: 1 << 16 }, (_, i) => {
    const v = i / 0xffff;
    return Math.round(255 * (v <= 0.0031308 ? v * 12.92 : 1.055 * v ** (1 / 2.4) - 0.055));
  }));
}

/** `image` as a picture for screens */
function* toDisplay(image: ImageFile): Slices<DecodedImage> {
  if ('data' in image) return image;
  const { width, height } = image;
  const bytes = getDisplayBytes();
  const data = new Uint8Array(width * height * 4);
  const row = new Float32Array(width * 3);
  const rows = Math.ceil(SlicePixels / width);
  for (let y = 0, o = 0; y < height; ++y) {
    readHdrRow(row, image, y);
    for (let i = 0; i < row.length; i += 3, o += 4) {
      for (let c = 0; c < 3; ++c) data[o + c] = bytes[(Math.min(row[i + c], 1) * 0xffff + 0.5) | 0];
    }
    if (y % rows === rows - 1) yield;
  }
  return { width, height, data };
}

/** `image` at half its size, each pixel the mean of four */
function* halve(image: DecodedImage): Slices<DecodedImage> {
  const width = image.width >> 1;
  const height = image.height >> 1;
  const stride = image.width * 4;
  const from = image.data;
  const data = new Uint8Array(width * height * 4);
  const rows = Math.ceil(SlicePixels / width);
  for (let y = 0, o = 0; y < height; ++y) {
    for (let x = 0, i = 2 * y * stride; x < width; ++x, i += 8, o += 4) {
      for (let c = 0; c < 3; ++c) {
        const a = i + c;
        data[o + c] = (from[a] + from[a + 4] + from[a + stride] + from[a + stride + 4] + 2) >> 2;
      }
    }
    if (y % rows === rows - 1) yield;
  }
  return { width, height, data };
}

/**
 * The faces of a picture of all directions (`CubeLevels`), in the directions that its light comes from
 * (`createPanoramaLight`): of about its pixels in the middle of a face, where the texels are the widest
 */
export function* createPanoramaFaces(image: ImageFile): Slices<Uint8Array> {
  let panorama = yield* toDisplay(image);
  const getFaceSize = () => Math.max(Math.round(panorama.width / Math.PI), 1);
  while (getFaceSize() >= 2 * MaxFaceSize) panorama = yield* halve(panorama);
  const size = Math.min(getFaceSize(), MaxFaceSize);

  const { width, height, data: from } = panorama;
  const data = new Uint8Array(size * size * 6 * 4);
  const setTexel = (x: number, y: number, z: number, i: number) => {
    const u = (0.5 + Math.atan2(x, -z) / (2 * Math.PI)) * width - 0.5;
    const v = (Math.acos(y) / Math.PI) * height - 0.5;
    const u0 = Math.floor(u);
    const v0 = Math.floor(v);
    const fu = u - u0;
    const fv = v - v0;
    const left = (u0 < 0 ? width - 1 : u0) * 4;
    const right = (u0 + 1 < width ? u0 + 1 : 0) * 4;
    const top = Math.max(v0, 0) * width * 4;
    const bottom = Math.min(v0 + 1, height - 1) * width * 4;
    const o = i * 4;
    for (let c = 0; c < 3; ++c) {
      const a = from[top + left + c] * (1 - fu) + from[top + right + c] * fu;
      const b = from[bottom + left + c] * (1 - fu) + from[bottom + right + c] * fu;
      data[o + c] = a * (1 - fv) + b * fv + 0.5;
    }
    data[o + 3] = 255;
  };
  const rows = Math.ceil(SlicePixels / size);
  for (let row = 0; row < 6 * size; row += rows) {
    forEachTexel(size, setTexel, row, Math.min(row + rows, 6 * size));
    yield;
  }
  return data;
}
