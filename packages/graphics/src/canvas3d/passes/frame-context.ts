/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2, type Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { type CopyRenderable, createCopyRenderable } from '@molstar/graphics/gl/compute/util';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { RenderTargetType } from '@molstar/graphics/gl/context';
import type { Texture } from '@molstar/graphics/gl/texture';
import { DepthLevels } from './depth-levels.js';
import type { ImageRect } from './image-tiles.js';
import type { PassBuilder } from './pass-builder.js';
import type { PassTargets } from './pass-targets.js';

/**
 * The frame extended by `guard` frame pixels a side (its guard band, `FrameContext.guard`) in uv of a `width` ×
 * `height` target the viewport of `crop` fills: window coordinates (a `bounds` window rect, `UniformSpec.windowRect`)
 */
export function setFrameBounds(
  out: Vec4,
  crop: { readonly fullWidth: number; readonly fullHeight: number; readonly offsetX: number; readonly offsetY: number },
  width: number,
  height: number,
  guard = 0,
) {
  out[0] = (-crop.offsetX - guard) / width;
  out[1] = (-crop.offsetY - guard) / height;
  out[2] = (crop.fullWidth - crop.offsetX + guard) / width;
  out[3] = (crop.fullHeight - crop.offsetY + guard) / height;
  return out;
}

/** What a context is captured from: a draw pass's depths after a whole render at the context's size */
export interface FrameContextSource {
  readonly packedDepth: boolean;
  readonly depthTextureOpaque: Texture;
  readonly depthTextureTransparent: Texture;
}

/**
 * The context of a tiled image: the whole frame rendered once at a power-of-two fraction of its size
 * (`ImageTiles.contextScale`, its sides rounded up: `contextView`), its depths kept while the tiles render. A tile's
 * pass reads it where its reads leave the tile but stay in the frame (SSAO's far samples), a frame's uv mapped to its
 * (`uv`). The opaque depth in the format of SSAO's depth levels (packed RGBA where float targets or depth textures are
 * missing, else float), the transparent depth packed with its alpha (the draw pass's); read texel by texel (nearest).
 * See `effects.md §2`
 */
export class FrameContext {
  /** the opaque depth: packed RGBA where `packedLevels`, else float (red) */
  private readonly depthTarget: RenderTarget;
  private readonly depthTransparentTarget: RenderTarget;
  private depthCopy: CopyRenderable | undefined;
  private depthTransparentCopy: CopyRenderable | undefined;
  /** what effects keep of the context's render for the tiles (`target`), by name */
  private readonly targetsByName = new Map<string, RenderTarget>();

  /** whether the opaque depth is packed RGBA (SSAO's `dPackedDepthLevels`) */
  readonly packedLevels: boolean;
  /** the depths' pyramids (`DepthLevels`): an SSAO sample past a tile reads the context's level as wide */
  readonly levels: DepthLevels;
  readonly levelsTransparent: DepthLevels;
  /** the context's scale: its pixels per frame pixel */
  scale = 1;
  /**
   * What of its reach a compose producer reading the context keeps in the tile (`ReachView.budget`: the tiles' overlap
   * budget less the output chain's reach), in frame pixels
   */
  budget = Number.POSITIVE_INFINITY;
  /** the frame's size, in its pixels */
  frameWidth = 0;
  frameHeight = 0;
  /**
   * The guard band, frame pixels a side the context covers past the frame (`ImageTiles.context`): what reads past the
   * frame reads there (SSAO's samples, the shadows' rays), a tile and the whole frame alike
   */
  guard = 0;
  /**
   * The image's guard band (`ImageTiles.grid`'s `band`), frame pixels a side the tiles on the frame's edges render past
   * it: bloom's frame levels cover it
   */
  band = 0;
  /** whether the frame's depths are rendered (`plan`): SSAO reads them past a tile */
  rendered = false;
  /**
   * The tiles' first pass (bloom's coarser levels reaching past the overlap): each keeps its part of what the frame's
   * coarser levels are made from (`target`), its image not read
   */
  gathering = false;
  /** the tile rendering: the part it contributes and the part it renders, in frame pixels (top-left origin) */
  tile: ImageRect | undefined = undefined;
  outer: ImageRect | undefined = undefined;
  /** what effects did once for the tiles of the image (bloom's frame chain), by name */
  readonly done = new Set<string>();
  /** what a frame's uv (from a target's first texel) maps to the context's by (`ImageTiles.contextView`) */
  readonly uv: [number, number, number, number] = [1, 1, 0, 0];

  get depth() {
    return this.depthTarget.texture;
  }
  get depthTransparent() {
    return this.depthTransparentTarget.texture;
  }
  get width() {
    return this.depthTarget.getWidth();
  }
  get height() {
    return this.depthTarget.getHeight();
  }

  constructor(
    private readonly targets: PassTargets,
    packedDepth: boolean,
  ) {
    const { floatRenderTarget } = targets.graphics.capabilities;
    this.packedLevels = packedDepth || !floatRenderTarget;
    this.depthTarget = this.packedLevels
      ? targets.createRenderTarget(1, 1, 'none', 'uint8', 'nearest', 'rgba')
      : targets.createRenderTarget(1, 1, 'none', 'float32', 'nearest', 'r');
    this.depthTransparentTarget = targets.createRenderTarget(1, 1, 'none', 'uint8', 'nearest', 'rgba');
    const fromBottom = targets.graphics.capabilities.backend !== 'webgpu';
    // from the copies, already in the levels' format
    this.levels = new DepthLevels(targets, this.packedLevels, false, fromBottom);
    this.levelsTransparent = new DepthLevels(targets, true, false, fromBottom);
  }

  /** Starts an image of `width` × `height`: nothing rendered, gathered or done for it yet */
  begin(width: number, height: number, budget: number, guard = 0, band = 0) {
    this.frameWidth = width;
    this.frameHeight = height;
    this.budget = budget;
    this.guard = guard;
    this.band = band;
    this.rendered = false;
    this.gathering = false;
    this.tile = undefined;
    this.outer = undefined;
    this.done.clear();
  }

  setSize(width: number, height: number, scale: number, uv: readonly [number, number, number, number]) {
    this.scale = scale;
    for (let i = 0; i < 4; ++i) this.uv[i] = uv[i];
    this.depthTarget.setSize(width, height);
    this.depthTransparentTarget.setSize(width, height);
    this.levels.setSize(width, height);
    this.levelsTransparent.setSize(width, height);
  }

  /**
   * A target of `name` kept with the context (made at its first use, sized `width` × `height`): what an effect keeps
   * for the tiles to read (bloom's frame levels)
   */
  target(name: string, width: number, height: number, type: RenderTargetType) {
    let target = this.targetsByName.get(name);
    if (!target) {
      target = this.targets.createRenderTarget(width, height, 'none', type, 'linear');
      this.targetsByName.set(name, target);
    } else if (target.getWidth() !== width || target.getHeight() !== height) {
      target.setSize(width, height);
    }
    return target;
  }

  /** The target of `name` (`target`), when kept */
  getTarget(name: string): RenderTarget | undefined {
    return this.targetsByName.get(name);
  }

  /** Plans the copy of `source`'s depths, of a whole render at the context's size, into the context */
  plan(b: PassBuilder, source: FrameContextSource) {
    const { graphics } = this.targets;
    const w = this.width;
    const h = this.height;
    // the opaque depth packed where the levels are and the source is not (SSAO's half level copy)
    const packDepth = this.packedLevels && !source.packedDepth;
    this.depthCopy ??= createCopyRenderable(graphics, source.depthTextureOpaque, packDepth);
    this.depthTransparentCopy ??= createCopyRenderable(graphics, source.depthTextureTransparent);
    for (const [copy, texture] of [
      [this.depthCopy, source.depthTextureOpaque],
      [this.depthTransparentCopy, source.depthTextureTransparent],
    ] as const) {
      ValueCell.updateIfChanged(copy.values.tColor, texture);
      const size = copy.values.uTexSize.ref.value;
      if (size[0] !== w || size[1] !== h) ValueCell.update(copy.values.uTexSize, Vec2.set(size, w, h));
    }
    if (this.depthCopy.values.dPackDepth.ref.value !== packDepth)
      ValueCell.update(this.depthCopy.values.dPackDepth, packDepth);
    this.depthCopy.update();
    this.depthTransparentCopy.update();

    for (const [target, copy, label] of [
      [this.depthTarget, this.depthCopy, 'frame context depth'],
      [this.depthTransparentTarget, this.depthTransparentCopy, 'frame context transparent depth'],
    ] as const) {
      b.begin(target, { label });
      if (b.drawing) {
        graphics.setViewport(0, 0, w, h);
        graphics.setScissor(0, 0, w, h);
      }
      b.quad(copy, RenderState.Default);
    }
    this.levels.plan(b, this.depthTarget.texture);
    this.levelsTransparent.plan(b, this.depthTransparentTarget.texture);
    if (b.drawing) this.rendered = true;
  }

  getByteCount() {
    return (
      this.depthTarget.getByteCount() +
      this.depthTransparentTarget.getByteCount() +
      this.levels.getByteCount() +
      this.levelsTransparent.getByteCount() +
      [...this.targetsByName.values()].reduce((sum, t) => sum + t.getByteCount(), 0)
    );
  }

  destroy() {
    this.depthTarget.destroy();
    this.depthTransparentTarget.destroy();
    this.depthCopy?.dispose();
    this.depthTransparentCopy?.dispose();
    this.levels.destroy();
    this.levelsTransparent.destroy();
    for (const t of this.targetsByName.values()) t.destroy();
    this.targetsByName.clear();
  }
}
