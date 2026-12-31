/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { ValueCell } from '@molstar/core/util/value-cell';
import { createHiZRenderable, type HiZRenderable, type HiZSchema } from '@molstar/graphics/gl/compute/hi-z';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { ComputeRenderable } from '@molstar/graphics/gl/renderable';
import type { Values } from '@molstar/graphics/gl/renderable/schema';
import type { Texture } from '@molstar/graphics/gl/texture';
import { Viewport } from '../camera/util.js';
import type { PassBuilder } from './pass-builder.js';

/** The first level's size: the power of two below the viewport's larger side (`HiZLevels.define`) */
export function getHiZLevelZeroSize(width: number, height: number) {
  const levels = Math.ceil(Math.log(Math.max(width, height, 2)) / Math.log(2));
  return Math.pow(2, levels - 1);
}

/**
 * The first level's texel in the drawing buffer's uv (`uInvSize` of the level shaders), of a level `size` across: the
 * level spans the viewport alone, as the tests read it (a rectangle in [0, 1] of the viewport: `occludedIn`,
 * `isOccluded`). Why: stepped by the drawing buffer's size, a viewport framed in it (a panel docked beside the view)
 * had its levels span the drawing buffer, and a sphere was tested against the depth of another part of the screen
 */
export function getHiZLevelZeroInvSize(
  out: Vec2,
  viewport: Viewport,
  drawingBuffer: { readonly width: number; readonly height: number },
  size: number,
) {
  return Vec2.set(out, viewport.width / drawingBuffer.width / size, viewport.height / drawingBuffer.height / size);
}

/** `viewport` in the drawing buffer's uv: x, y, width, height */
export function getViewportRect(
  out: Vec4,
  viewport: Viewport,
  drawingBuffer: { readonly width: number; readonly height: number },
) {
  return Vec4.set(
    out,
    viewport.x / drawingBuffer.width,
    viewport.y / drawingBuffer.height,
    viewport.width / drawingBuffer.width,
    viewport.height / drawingBuffer.height,
  );
}

export interface HiZLevel {
  readonly texture: Texture;
  readonly target: RenderPassAttachments;
  readonly size: Vec2;
  readonly invSize: Vec2;
  /** where it begins in `HiZLevels.texture` */
  readonly offset: number;
}

/** what draws a first level: its texel's farthest of the depth it reads (`HiZSchema`) */
export type HiZFirstRenderable = ComputeRenderable<Values<typeof HiZSchema>>;

/**
 * The levels of a hierarchical depth buffer (`OcclusionPyramid`): each half the size of the one before, a texel the
 * smallest of those it covers
 */
export class HiZLevels {
  /** from the finest on */
  readonly all: HiZLevel[] = [];
  /** the levels from the lowest kept on, side by side: what the tests read */
  readonly texture: Texture;
  /** the lowest level kept, as `all` were made */
  private minLevel = -1;
  /** a level of the one before; the first of a depth texture too (`draw`) */
  private readonly renderable: HiZRenderable;
  private readonly levelZeroInvSize = Vec2();

  getByteCount() {
    return this.texture.getByteCount() + this.all.reduce((sum, l) => sum + l.texture.getByteCount(), 0);
  }

  /** Those of a viewport's size, the tests' from `minLevel` on; whether they were made again (what they held gone) */
  define(width: number, height: number, minLevel: number) {
    const count = Math.ceil(Math.log(Math.max(width, height)) / Math.log(2));
    if (count === this.all.length && this.minLevel === minLevel) return false;
    this.minLevel = minLevel;
    this.free();
    this.texture.define(Math.pow(2, count - minLevel), Math.pow(2, count - 1 - minLevel));
    let offset = 0;
    for (let i = 0; i < count; ++i) {
      const levelSize = Math.pow(2, count - i - 1);
      const size = Vec2.create(levelSize, levelSize);
      const invSize = Vec2.create(1 / levelSize, 1 / levelSize);
      const texture = this.graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
      texture.define(levelSize, levelSize);
      const target = createRenderPassAttachments(this.graphics.resources, [texture]);
      this.all.push({ texture, target, size, invSize, offset: i >= minLevel ? offset : 0 });
      if (i >= minLevel) offset += levelSize;
    }
    return true;
  }

  /**
   * Draws them, the first of `depth` over `viewport` by `first` (none: its smallest, as every level's; preparing: the
   * first and one after it, each of the level before)
   */
  draw(b: PassBuilder, viewport: Viewport, depth: Texture, first?: HiZFirstRenderable, label = 'hi-z') {
    const { graphics } = this;
    const drawingBuffer = graphics.getDrawingBufferSize();
    const count = b.drawing ? this.all.length : Math.min(this.all.length, 2);
    if (b.drawing) {
      graphics.setRenderState(RenderState.Default);
      graphics.disableScissor();
    }
    for (let i = 0; i < count; ++i) {
      const { target, texture, size, invSize, offset } = this.all[i];
      const r: HiZFirstRenderable = i === 0 && first ? first : this.renderable;
      const v = r.values;
      b.begin(target, { label });
      ValueCell.update(v.uTexSize, size);
      if (i > 0) {
        ValueCell.update(v.uInvSize, invSize);
        ValueCell.update(v.uRect, Vec4.set(v.uRect.ref.value, 0, 0, 1, 1));
        ValueCell.update(v.tPreviousLevel, this.all[i - 1].texture);
      } else {
        // a vector of its own: the cell holds a level's `invSize` after that level, set in place it would change it
        const texel = getHiZLevelZeroInvSize(this.levelZeroInvSize, viewport, drawingBuffer, size[0]);
        ValueCell.update(v.uInvSize, texel);
        // the level covers the viewport, from its corner in the drawing buffer
        ValueCell.update(v.uRect, getViewportRect(v.uRect.ref.value, viewport, drawingBuffer));
        ValueCell.update(v.tPreviousLevel, depth);
      }
      if (b.drawing) {
        graphics.setViewport(0, 0, size[0], size[1]);
        graphics.clear({ color: [0, 0, 0, 0] });
      }
      r.update();
      b.quad(r, RenderState.Default);
      if (b.drawing && i >= this.minLevel) {
        this.texture.copyFromTexture(texture, 0, 0, size[0], size[1], offset, 0);
      }
    }
  }

  private free() {
    for (const { target, texture } of this.all) {
      target.destroy();
      texture.destroy();
    }
    this.all.length = 0;
  }

  destroy() {
    this.free();
    this.texture.destroy();
    this.renderable.dispose();
  }

  constructor(
    private readonly graphics: GraphicsContext,
    depth: Texture,
  ) {
    this.texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
    this.renderable = createHiZRenderable(graphics, depth);
  }
}
