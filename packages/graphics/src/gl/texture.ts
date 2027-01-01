/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ValueCell } from '@molstar/core/util';
import { idFactory } from '@molstar/core/util/id-factory';
import type { ValueOf } from '@molstar/core/util/type-helpers';
import type { GraphicsCapabilities } from './capabilities.js';
import type { GraphicsContext } from './context.js';
import type { DataArray, TextureImage, TextureVolume } from './renderable/util.js';

/** shared by all backends, texture ids are used as cache keys */
export const getNextTextureId = idFactory();

export type TextureKindValue = {
  'image-uint8': TextureImage<Uint8Array>;
  'image-float32': TextureImage<Float32Array>;
  'image-float16': TextureImage<Float32Array>;
  'image-int32': TextureImage<Int32Array>;
  'image-depth': TextureImage<Uint8Array>; // TODO should be Uint32Array
  'volume-uint8': TextureVolume<Uint8Array>;
  'volume-float32': TextureVolume<Float32Array>;
  'volume-float16': TextureVolume<Float32Array>;
  texture: Texture;
};
export type TextureValueType = ValueOf<TextureKindValue>;
export type TextureKind = keyof TextureKindValue;
/** for `depth`/`depth-stencil` formats a precision preference, backends fall back to the best supported type */
export type TextureType = 'ubyte' | 'ushort' | 'float' | 'fp16' | 'int' | 'float-stencil' | 'uint24-8';
/** `r` textures are sampled as `(value, 0, 0, 1)` or `(value, value, value, 1)`, read them from `.r` */
export type TextureFormat = 'r' | 'rg' | 'rgba' | 'depth' | 'depth-stencil';
/** Numbers are shortcuts for color attachment */
export type TextureAttachment =
  | 'depth'
  | 'stencil'
  | 'depth-stencil'
  | 'color0'
  | 'color1'
  | 'color2'
  | 'color3'
  | 'color4'
  | 'color5'
  | 'color6'
  | 'color7'
  | 0
  | 1
  | 2
  | 3
  | 4
  | 5
  | 6
  | 7;
export type TextureFilter = 'nearest' | 'linear';

export interface Texture {
  readonly id: number;

  getWidth: () => number;
  getHeight: () => number;
  getDepth: () => number;

  getByteCount: () => number;

  define: (width: number, height: number, depth?: number) => void;
  /**
   * The `sub` option requires an existing allocation on the GPU, that is, either
   * `define` or `load` without `sub` must have been called before. Images (`rgba` `ubyte` textures) are uploaded as
   * decoded, not premultiplied nor color converted; an `ImageBitmap` is not kept as the source (`getSource`): its owner
   * may close it once uploaded.
   */
  load: (image: TextureImage<any> | TextureVolume<any> | HTMLImageElement | ImageBitmap, sub?: boolean) => void;
  /**
   * Writes the data array `data` (`DataSpec`) at element `offset` of the texture of `width` × `height` texels (allocated
   * at that size where it is another), an element per texel row by row: its element `ranges` (`[start, end)` pairs, see
   * `TextureChanges`), all where undefined. A backend's data texture (WebGL)
   */
  loadData?: (data: DataArray<any>, width: number, height: number, offset?: number, ranges?: readonly number[]) => void;
  /**
   * Writes the `rows` (`[start, end)` pairs) of the 2d `image` into the texture that holds an earlier state of it at its
   * size (`TextureChanges.writeRows`), the other rows kept; `image` stays the texture's source. Loads all of it where
   * the texture holds another size, or the image is flipped
   */
  loadRows?: (image: TextureImage<any>, rows: readonly number[]) => void;
  /**
   * Writes `count` layers of a 3d texture of a defined size (`define`) from layer `z`, an element per texel and x
   * fastest (half floats as their bits). The array is not kept (`getSource`), the caller may write it again: a large
   * grid is filled a few layers at a time through one small array
   */
  loadLayers?: (array: ArrayBufferView<ArrayBuffer> & ArrayLike<number>, z: number, count: number) => void;
  /** no-op where unsupported (non-power-of-two sizes on WebGL1) */
  mipmap: () => void;
  /**
   * Copies a region of the 2D texture `source` to `dstX`, `dstY` of this 2D texture (rectangles with a top-left
   * origin), both of the same format (a blit on WebGL2), not affected by scissor, write masks or blending
   */
  copyFromTexture: (
    source: Texture,
    x: number,
    y: number,
    width: number,
    height: number,
    dstX: number,
    dstY: number,
  ) => void;

  /** How the texture was created and the data of its last `load`, see `transferTexture` */
  getSource?: () => TextureSource;

  /**
   * Frees the GPU storage, keeping the size: the next write allocates it again (`define`, lazy storage), the contents
   * are lost. For render targets of passes that stopped drawing into them.
   */
  releaseStorage: () => void;

  /**
   * Changes the type of a 2d colour texture (`ubyte`, `fp16`, `float`; its kind with it), keeping the size and the
   * texture: as a `define` of another size, the storage is released and allocated again of the new type by the next
   * write, the contents are lost, the holders of the texture keep it (a render target switched between 8-bit and
   * half-float). Where absent, the texture's type is fixed
   */
  setType?: (type: ColorTextureType) => void;

  destroy: () => void;
}

/** The types a colour texture can be switched between (`Texture.setType`) */
export type ColorTextureType = 'ubyte' | 'fp16' | 'float';

export function isColorTextureType(type: TextureType): type is ColorTextureType {
  return type === 'ubyte' || type === 'fp16' || type === 'float';
}

/** The kind of a 2d colour texture of `type` */
export function getColorTextureKind(type: ColorTextureType): TextureKind {
  return type === 'fp16' ? 'image-float16' : type === 'float' ? 'image-float32' : 'image-uint8';
}

/**
 * The creation arguments of a texture and the data of its last full `load` (undefined where the contents were rendered
 * or computed, or loaded in part)
 */
export interface TextureSource {
  readonly kind: TextureKind;
  readonly format: TextureFormat;
  readonly type: TextureType;
  readonly filter: TextureFilter;
  readonly data: TextureImage<any> | TextureVolume<any> | HTMLImageElement | undefined;
  readonly mipmap: boolean;
}

/**
 * A texture of `graphics` with the contents of `texture` (of another context, e.g. after a backend switch) where they
 * were loaded from data, undefined where they were rendered or computed
 */
export function transferTexture(texture: Texture, graphics: GraphicsContext): Texture | undefined {
  const source = texture.getSource?.();
  if (!source?.data) return;
  // a 3d texture on a context without them (WebGL1): its producer makes what the context has
  if (source.kind.startsWith('volume-') && !graphics.capabilities.texture3d) return;
  const t = graphics.resources.texture(source.kind, source.format, source.type, source.filter);
  t.load(source.data);
  if (source.mipmap) t.mipmap();
  return t;
}

export type TextureValues = { [k: string]: ValueCell<TextureValueType> };
export type Textures = [string, Texture][];

export function getBytesPerElement(format: TextureFormat, type: TextureType): number {
  return getFormatSize(format) * getTypeSize(type);
}

function getFormatSize(format: TextureFormat) {
  switch (format) {
    case 'r':
      return 1;
    case 'rg':
      return 2;
    case 'rgba':
      return 4;
    case 'depth':
      return 1;
    case 'depth-stencil':
      return 2;
  }
}

function getTypeSize(type: TextureType): number {
  switch (type) {
    case 'ubyte':
      return 1;
    case 'ushort':
      return 2;
    case 'float':
      return 4;
    case 'fp16':
      return 2;
    case 'int':
      return 4;
    case 'float-stencil':
      return 4;
    case 'uint24-8':
      return 2;
  }
}

//

const NullTextures = new WeakSet<Texture>();

/** The bytes of a texture of `byteCount` with its mip levels, each half the one before along every axis */
export function getMipmapByteCount(byteCount: number, is3d: boolean): number {
  return Math.round(byteCount * (is3d ? 8 / 7 : 4 / 3));
}

export function isNullTexture(texture: Texture) {
  return NullTextures.has(texture);
}

/** Placeholder without GPU allocation, backends bind it as an empty texture */
export function createNullTexture(): Texture {
  const texture: Texture = {
    id: getNextTextureId(),

    getWidth: () => 0,
    getHeight: () => 0,
    getDepth: () => 0,
    getByteCount: () => 0,

    define: () => {},
    load: () => {},
    mipmap: () => {},
    copyFromTexture: () => {
      throw new Error('cannot copy to null-texture');
    },

    releaseStorage: () => {},
    destroy: () => {},
  };
  NullTextures.add(texture);
  return texture;
}

/**
 * Decodes the image at `source` (a URL or data URL), see `GraphicsResources.loadImage`.
 * This will not work on node.js without a polyfill for `HTMLImageElement`.
 */
export async function decodeImage(source: string): Promise<HTMLImageElement> {
  // biome-ignore lint/style/noRestrictedGlobals: decodes the bytes its caller resolved (a Blob, or their data URL)
  const img = new Image();
  img.src = source;
  await img.decode();
  return img;
}

/**
 * Whether float cube textures of data are filtered and read by level (`GraphicsResources.cubeLevelsTexture`): half
 * floats, else (WebGL1) floats
 */
export function hasCubeLevelsTexture(capabilities: GraphicsCapabilities) {
  return capabilities.textureLod && (capabilities.halfFloatTextureLinear || capabilities.floatTextureLinear);
}

/**
 * The levels of a cube texture in linear light, each a mipmap of the one before, or the first alone in bytes, its mipmaps
 * made of it: `rgba` of six faces (+x, -x, +y, -y, +z, -z), rows from the top
 */
export type CubeLevels = readonly Float32Array[] | readonly [Uint8Array];

/** Texels a side of the first of `levels` */
export const getCubeSize = ([first]: CubeLevels) => Math.sqrt(first.length / 24);

export type CubeSide = 'nx' | 'ny' | 'nz' | 'px' | 'py' | 'pz';

export type CubeFaces = {
  [k in CubeSide]: string | File | Promise<Blob>;
};
