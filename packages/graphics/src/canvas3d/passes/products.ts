/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Texture } from '@molstar/graphics/gl/texture';

/**
 * What a frame drew, by name:
 * - `color`: the finished image before marking (what marking composes over), in the passes' targets
 * - `depth`: the opaque depth, the helpers' (debug, pointer) included where drawn
 * - `transparentDepth`: the front transparent layer's depth and alpha
 * - `ssao`, `ssaoTransparent`: the ambient occlusion of the opaque and the transparent layers, with depth
 */
export type FrameProductKey = 'color' | 'depth' | 'transparentDepth' | 'ssao' | 'ssaoTransparent';
export const FrameProductKeys: readonly FrameProductKey[] = [
  'color',
  'depth',
  'transparentDepth',
  'ssao',
  'ssaoTransparent',
];

export type FrameProductKind = 'color' | 'depth' | 'normal' | 'id' | 'data';

/**
 * How a product's texels read. Depth is reversed (near 1, far and cleared 0, see `DepthRangeTag`), window depth of the
 * frame's projection (its near and far fitted to the scene: compares only within it):
 * - `premultiplied-rgba8`, `-rgba16f`, `-rgba32f`: colour, premultiplied by alpha
 * - `depth-float`: a depth texture
 * - `depth-packed-rgba8`: depth packed into rgba8 (`packDepthToRGBA`), where there are no depth textures
 * - `depth-alpha-packed-rgba8`: depth and alpha packed into rgba8 (`packDepthWithAlphaToRGBA`)
 * - `ssao-packed-rgba8`: the occlusion in r and the view z in gba, 24 bits linear from the far plane (0, the
 *   background) to the near plane (`packSsaoViewZ`)
 */
export type FrameProductEncoding =
  | 'premultiplied-rgba8'
  | 'premultiplied-rgba16f'
  | 'premultiplied-rgba32f'
  /** linear light (`RendererProps.colorSpace` linear, before the output step's encode to sRGB), half-float */
  | 'premultiplied-linear-rgba16f'
  /** linear light, float */
  | 'premultiplied-linear-rgba32f'
  | 'depth-float'
  | 'depth-packed-rgba8'
  | 'depth-alpha-packed-rgba8'
  | 'ssao-packed-rgba8';

export interface FrameProduct {
  readonly texture: Texture;
  readonly kind: FrameProductKind;
  readonly encoding: FrameProductEncoding;
  /** the frame that drew it (`RenderContext.frameId`): an earlier one where kept for this one (illumination's input) */
  readonly frameId: number;
  /** the generation of the texture's storage (`PassTargets.generationOf`): a handle of another is stale */
  readonly generation: number;
}

/**
 * The products of a frame (`DrawPass.plan`, `IlluminationPass.plan`): a product the frame did not draw is absent, not
 * a texture holding an earlier frame's. Valid until the passes draw the next frame
 */
export interface FrameProducts {
  /** the frame (`RenderContext.frameId`) */
  readonly frameId: number;
  get(key: FrameProductKey): FrameProduct | undefined;
  has(key: FrameProductKey): boolean;
  forEach(f: (product: FrameProduct, key: FrameProductKey) => void): void;
}

/** The colour encoding of `texture`, by its type */
/**
 * The encoding of a colour image in `texture` by its type; `linear`: in linear light (before the output step, in the
 * linear colour space), sRGB values otherwise. An 8-bit image is never linear (the output step's)
 */
export function colorEncoding(texture: Texture, linear = false): FrameProductEncoding {
  const type = texture.getSource?.().type;
  if (type === 'fp16') return linear ? 'premultiplied-linear-rgba16f' : 'premultiplied-rgba16f';
  if (type === 'float') return linear ? 'premultiplied-linear-rgba32f' : 'premultiplied-rgba32f';
  return 'premultiplied-rgba8';
}

type MutableProduct = { -readonly [K in keyof FrameProduct]: FrameProduct[K] };

/**
 * A pass's products, written per frame drawn (`clear`, then `set`): the entries are reused, no allocation per frame
 */
export class FrameProductTable implements FrameProducts {
  private _frameId = 0;
  get frameId() {
    return this._frameId;
  }
  private readonly entries = new Map<FrameProductKey, MutableProduct>();
  private readonly present = new Set<FrameProductKey>();

  /** Starts the table of frame `frameId`: no product */
  clear(frameId: number) {
    this._frameId = frameId;
    this.present.clear();
  }

  set(
    key: FrameProductKey,
    texture: Texture,
    kind: FrameProductKind,
    encoding: FrameProductEncoding,
    generation: number,
    frameId = this._frameId,
  ) {
    let entry = this.entries.get(key);
    if (!entry) {
      entry = { texture, kind, encoding, frameId, generation };
      this.entries.set(key, entry);
    } else {
      entry.texture = texture;
      entry.kind = kind;
      entry.encoding = encoding;
      entry.frameId = frameId;
      entry.generation = generation;
    }
    this.present.add(key);
  }

  delete(key: FrameProductKey) {
    this.present.delete(key);
  }

  get(key: FrameProductKey): FrameProduct | undefined {
    return this.present.has(key) ? this.entries.get(key) : undefined;
  }

  has(key: FrameProductKey) {
    return this.present.has(key);
  }

  forEach(f: (product: FrameProduct, key: FrameProductKey) => void) {
    for (const key of this.present) f(this.entries.get(key)!, key);
  }

  /** `products` copied in (their frame and entries) */
  copyFrom(products: FrameProducts) {
    this.clear(products.frameId);
    for (const key of FrameProductKeys) {
      const p = products.get(key);
      if (p) this.set(key, p.texture, p.kind, p.encoding, p.generation, p.frameId);
    }
  }

  /**
   * Whether `products` has the same products in the same textures of the same generations and encodings, of any
   * frame: where not, a holder of their handles reads them again (`Canvas3D.productsChanged`)
   */
  sameResources(products: FrameProducts) {
    for (const key of FrameProductKeys) {
      const p = products.get(key);
      const e = this.get(key);
      if (!p || !e) {
        if (p !== e) return false;
      } else if (e.texture !== p.texture || e.generation !== p.generation || e.encoding !== p.encoding) return false;
    }
    return true;
  }
}
