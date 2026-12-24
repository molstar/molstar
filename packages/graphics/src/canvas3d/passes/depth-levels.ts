/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { type CopyRenderable, createCopyRenderable } from '@molstar/graphics/gl/compute/util';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { createNullTexture, type Texture } from '@molstar/graphics/gl/texture';
import type { PassBuilder } from './pass-builder.js';
import type { PassTargets } from './pass-targets.js';

/** The most levels past the full depth (level `j`: a texel of `2^j` full ones) */
export const MaxDepthLevels = 10;

/** The levels' rectangles in their atlas, in its texels (`DepthLevels.layout`) */
export interface DepthLevelLayout {
  readonly width: number;
  readonly height: number;
  /** level `j` (1 ..) at `[j - 1]`: `[x, y, width, height]`, y from the texture's first row */
  readonly rects: readonly (readonly [number, number, number, number])[];
}

/**
 * A depth's pyramid in one texture (an atlas: a texture unit for every level), level `j` a texel of `2^j` texels of the
 * full depth, the frame's pixel at its center: its cells whole texels of `2^j` from the frame's first texel (`plan`'s
 * `offset`, a tile's in its frame), so that a tile has the frame's cells of every level at any offset; a level holds
 * one cell more a side than the depth's whole ones (a tile's first and last in part). The levels side by side in a row,
 * from the top-left on WebGPU, from the bottom-left on WebGL (`fromBottom`: where a target's texels start, its first row
 * the texture's). Level 0 is the depth itself, not in the atlas
 */
export class DepthLevels {
  private readonly target: RenderTarget;
  private copy: CopyRenderable | undefined;
  private _layout: DepthLevelLayout = { width: 1, height: 1, rects: [] };
  private depthWidth = 0;
  private depthHeight = 0;
  private maxLevels = 0;

  get texture(): Texture {
    return this.target.texture;
  }
  get layout() {
    return this._layout;
  }
  /** the levels past the full depth */
  get count() {
    return this._layout.rects.length;
  }

  constructor(
    private readonly targets: PassTargets,
    /** the levels packed RGBA (`packDepth`: the source's red channel packed), else float (red) */
    readonly packed: boolean,
    private readonly packDepth: boolean,
    private readonly fromBottom: boolean,
  ) {
    this.target = packed
      ? targets.createRenderTarget(1, 1, 'none', 'uint8', 'nearest', 'rgba')
      : targets.createRenderTarget(1, 1, 'none', 'float32', 'nearest', 'r');
  }

  /**
   * The levels of a `width` × `height` depth, at most `maxLevels`: while a level has a whole cell a side, each the
   * whole cells and one more (a tile's cells start at its offset's, `plan`); in a row of the first level's height, each
   * at the row's top (a target's first row: its top on WebGPU, its bottom on WebGL)
   */
  static layout(width: number, height: number, maxLevels: number, fromBottom: boolean): DepthLevelLayout {
    const rects: [number, number, number, number][] = [];
    let x = 0;
    const h1 = Math.floor(height / 2) + 1;
    for (let j = 1; j <= maxLevels; ++j) {
      if (Math.floor(width / 2 ** j) < 1 || Math.floor(height / 2 ** j) < 1) break;
      const w = Math.floor(width / 2 ** j) + 1;
      const h = Math.floor(height / 2 ** j) + 1;
      rects.push([x, fromBottom ? h1 - h : 0, w, h]);
      x += w;
    }
    return { width: Math.max(1, x), height: rects.length ? h1 : 1, rects };
  }

  /**
   * Sizes the atlas for a `width` × `height` depth, at most `maxLevels` levels: a reduced pass's size in its texels,
   * fractional where the frame's last texel is in part (`SsaoPass.defineTargets`), a level's texels then `2^j` of them
   * exactly
   */
  setSize(width: number, height: number, maxLevels = MaxDepthLevels) {
    if (width === this.depthWidth && height === this.depthHeight && maxLevels === this.maxLevels) return;
    this.depthWidth = width;
    this.depthHeight = height;
    this.maxLevels = maxLevels;
    this._layout = DepthLevels.layout(width, height, maxLevels, this.fromBottom);
    this.target.setSize(this._layout.width, this._layout.height);
  }

  /**
   * Plans the levels' copies from `depth` (`width` × `height`, as `setSize`), its first texel `offset` texels from the
   * frame's (whole: a tile's in its frame, from the target's first texel; none for a whole frame): level `j`'s texel
   * `i` the frame's cell `i + floor(offset / 2^j)`, the depth's pixel at its center (`pixelScale`: the depth's pixels
   * a texel); the first `count` levels only (the ones read: the others keep what they held)
   */
  plan(b: PassBuilder, depth: Texture, offset: ArrayLike<number> = [0, 0], pixelScale = 1, count = MaxDepthLevels) {
    const { graphics } = this.targets;
    const copy = (this.copy ??= createCopyRenderable(graphics, createNullTexture(), this.packDepth));
    ValueCell.updateIfChanged(copy.values.tColor, depth);
    copy.update();
    const { rects, height: atlasHeight } = this._layout;
    for (let j = 1; j <= Math.min(count, rects.length); ++j) {
      const [x, y, w, h] = rects[j - 1];
      // the level's texel i at the depth's (i + 0.5) * 2^j - (offset mod 2^j), the center of its cell in the frame, read
      // at that pixel's center (`pixelScale`: the depth's pixels a texel; on a texels' boundary which one a nearest read
      // takes is rounding, changed by the target's size): the copy reads `(fragment + offset) / size`, the fragment's
      // rows counted from the top on WebGPU (the viewport's y below is from the top on both)
      const top = this.fromBottom ? atlasHeight - y - h : y;
      if (b.drawing) {
        const k = 2 ** j;
        const sx = (0.5 / pixelScale - (((offset[0] % k) + k) % k)) / k;
        const sy = (0.5 / pixelScale - (((offset[1] % k) + k) % k)) / k;
        ValueCell.update(
          copy.values.uTexSize,
          Vec2.set(copy.values.uTexSize.ref.value, this.depthWidth / k, this.depthHeight / k),
        );
        ValueCell.update(copy.values.uTexOffset, Vec2.set(copy.values.uTexOffset.ref.value, sx - x, sy - y));
        graphics.setViewport(x, top, w, h);
        graphics.setScissor(x, top, w, h);
      }
      b.begin(this.target, { label: `depth level ${j}` });
      b.quad(copy, RenderState.Default);
    }
  }

  getByteCount() {
    return this.target.getByteCount();
  }

  destroy() {
    this.target.destroy();
    this.copy?.dispose();
  }
}
