/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { updateBounds } from '../effects/effect.js';
import type { PassBuilder } from './pass-builder.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { type CopyRenderable, createCopyRenderable } from '@molstar/graphics/gl/compute/util';
import { TextureSpec, UniformSpec, DefineSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext, RenderTargetType } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { Scene } from '@molstar/graphics/gl/scene';
import { type Texture, createNullTexture } from '@molstar/graphics/gl/texture';
import { Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { Viewport } from '../camera/util.js';
import { Camera, type ICamera } from '../camera.js';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { isTimingMode } from '@molstar/core/util/debug';
import type { FrameContext } from './frame-context.js';
import type { PostprocessingProps } from './postprocessing.js';
import type { PassTargets } from './pass-targets.js';
import { BloomParams, type BloomProps } from './params.js';
import { BloomMaxLevels as MaxLevels, isBloomActive, isBloomEnabled } from '../effects/params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/bloom.glsl-programs.js';
import './programs/bloom.wgsl-programs.js';

export { BloomParams, type BloomProps };

/** The levels the image's height takes: halved until a level is about 4 texels high, 1 to `MaxLevels` */
export function getBloomLevelCount(height: number) {
  return Math.max(1, Math.min(MaxLevels, Math.floor(Math.log2(Math.max(1, height) / 4))));
}

/**
 * The levels drawn and the up chain's tap spread for `reach`, the glow's extent in heights of the image
 * (`BloomParams.reach`, a quantity of the image, not of this chain: graphics spec, effects.md §1), in an image `height`
 * pixels high of `levelCount` levels. Level `k` spans about `2^k` pixels: `x = log2(reach · height)`, from 1 (a single
 * level) to `levelCount` (the chain's depth: a large image may reach less than asked); the levels `floor(x)`, the spread
 * `0.75 + 0.75 * fract(x)` texels (the reach continuous between level counts); `x` too, the chain's average scaled by
 * it (`getBloomGain`)
 */
export function getBloomReach(reach: number, levelCount: number, height: number) {
  const x = Math.max(1, Math.min(levelCount, Math.log2(Math.max(1, reach * height))));
  const levels = Math.min(levelCount, Math.floor(x));
  return { levels, spread: 0.75 + 0.75 * (x - levels), x };
}

/**
 * How far the chain of `levels` levels and its up spread (`getBloomReach`) reads past a pixel, in pixels of the
 * image: each down pass to level `i` (texels of `2^(i + 1)` pixels) about a texel of it, each up pass and the
 * composite `spread + 1` texels of the coarser level (its taps and their filtering)
 */
export function getBloomPixelReach(levels: number, spread: number) {
  return Math.ceil((spread + 3) * 2 ** (levels + 1));
}

/**
 * The levels a tile draws itself of a chain of `levels` (and its `spread`) reaching past what a tile overlaps: as many
 * as reach within `budget` (`getBloomPixelReach`: the down chain to the next level within it too), at least one. The
 * coarser are the frame's (`BloomPass`: a first pass over the tiles gathers the next level, the chain from it runs
 * once on the whole frame)
 */
export function getBloomTileLevels(levels: number, spread: number, budget: number) {
  let t = 1;
  while (t < levels && getBloomPixelReach(t + 1, spread) <= budget) ++t;
  return Math.min(t, levels);
}

/** The names of the frame's levels bloom keeps with a tiled frame's context (`FrameContext.target`) */
const FrameDown = (i: number) => `bloom down ${i}`;
const FrameUp = (i: number) => `bloom up ${i}`;

/**
 * A level's weight in the sum: five levels as bright as three.js's UnrealBloom's (its weights 1 to 0.2, summing to 3),
 * the near glow kept as the reach grows (the coarse levels add a wide, faint halo)
 */
const LevelWeight = 0.6;

/** scratch for `Camera.getFrame` */
const tmpFrame = Viewport.zero();

/**
 * The last up pass's scale of the chain's average (`getBloomReach`'s `x`): the levels' sum by `x`, not by their count,
 * so the brightness grows with the reach, no step where a level is added (each level about as much light as the next)
 */
export function getBloomGain(strength: number, x: number) {
  return strength * LevelWeight * x;
}

/**
 * Bloom: the bright (luminosity, with a soft knee) or emissive parts, then a dual-filter chain (Bjørge 2015) whose reach
 * follows the image's size: down by halves to as many levels as `reach` asks of the height's (`getBloomLevelCount`),
 * the first Karis-weighted; up again, each level a tent of the coarser one plus its own; the last up pass to the full
 * size scaled by the strength. A level each way, no per-level kernel
 */
export class BloomPass {
  private readonly graphics: GraphicsContext;
  static isEnabled(props: PostprocessingProps) {
    return isBloomEnabled(props);
  }

  /** Whether bloom draws: enabled, and in emissive mode (the default) something in the scene is emissive */
  static isActive(scene: Scene, props: PostprocessingProps) {
    return isBloomActive(scene, props);
  }

  readonly compositeTarget: RenderTarget;

  private readonly luminosityTarget: RenderTarget;
  /** level `i` at `1 / 2^(i + 1)` of the size */
  private readonly downTargets: RenderTarget[] = [];
  /** the up chain at the sizes of `downTargets` (the coarsest level is its own) */
  private readonly upTargets: RenderTarget[] = [];

  private readonly luminosityRenderable: LuminosityRenderable;
  private readonly downRenderable: DownRenderable;
  private readonly upRenderable: UpRenderable;
  /** the up pass reading the coarser level from the frame's (`dContextInput`), made at its first use */
  private contextUpRenderable: UpRenderable | undefined;
  /** a tile's part of a level copied into the frame's (`gather`), made at its first use */
  private copyRenderable: CopyRenderable | undefined;

  private reach = { levels: 1, spread: 0.75, x: 1 };
  /**
   * Of a tile reaching past its overlap (`getBloomTileLevels`): the levels it draws itself, and the tiled frame's
   * context (`FrameContext`) keeping the frame's coarser levels
   */
  private split = 0;
  private context: FrameContext | undefined;
  private strength = 1;

  constructor(targets: PassTargets, width: number, height: number) {
    const graphics = (this.graphics = targets.graphics);
    // half-float where it is rendered into and filtered: a faint, wide halo without banding (8-bit elsewhere)
    const type = getBloomTargetType(graphics);
    this.luminosityTarget = targets.createRenderTarget(width, height, 'none', type, 'linear');
    this.compositeTarget = targets.createRenderTarget(width, height, 'none', type, 'linear');

    for (let i = 0; i < MaxLevels; ++i) {
      const [w, h] = levelSize(width, height, i);
      this.downTargets[i] = targets.createRenderTarget(w, h, 'none', type, 'linear');
      if (i < MaxLevels - 1) this.upTargets[i] = targets.createRenderTarget(w, h, 'none', type, 'linear');
    }

    const nullTexture = createNullTexture();
    this.luminosityRenderable = getLuminosityRenderable(
      graphics,
      nullTexture,
      nullTexture,
      nullTexture,
      nullTexture,
      nullTexture,
    );
    this.downRenderable = getDownRenderable(graphics, nullTexture);
    this.upRenderable = getUpRenderable(graphics, nullTexture);
    // the size drawn at, not the placeholder's: `setSize` updates it only when the size changes
    ValueCell.update(this.luminosityRenderable.values.uTexSizeInv, Vec2.create(1 / width, 1 / height));
  }

  /** Frees its programs and the targets it made */
  dispose() {
    this.luminosityRenderable.dispose();
    this.downRenderable.dispose();
    this.upRenderable.dispose();
    this.contextUpRenderable?.dispose();
    this.copyRenderable?.dispose();
    this.luminosityTarget.destroy();
    this.compositeTarget.destroy();
    for (const target of [...this.downTargets, ...this.upTargets]) target.destroy();
  }

  getByteCount() {
    return (
      this.luminosityTarget.getByteCount() +
      this.compositeTarget.getByteCount() +
      this.downTargets.reduce((sum, t) => sum + t.getByteCount(), 0) +
      this.upTargets.reduce((sum, t) => sum + t.getByteCount(), 0)
    );
  }

  setSize(width: number, height: number) {
    const w = this.luminosityTarget.getWidth();
    const h = this.luminosityTarget.getHeight();

    if (width !== w || height !== h) {
      this.luminosityTarget.setSize(width, height);
      this.compositeTarget.setSize(width, height);
      for (let i = 0; i < MaxLevels; ++i) {
        const [lw, lh] = levelSize(width, height, i);
        this.downTargets[i].setSize(lw, lh);
        this.upTargets[i]?.setSize(lw, lh);
      }
      ValueCell.update(
        this.luminosityRenderable.values.uTexSizeInv,
        Vec2.set(this.luminosityRenderable.values.uTexSizeInv.ref.value, 1 / width, 1 / height),
      );
    }
  }

  update(
    colorOpaque: Texture,
    colorTransparent: Texture,
    /** the emissive render (the compose's, `EmissiveRenders`); undefined in luminosity mode, which reads none */
    emissive: Texture | undefined,
    depthOpaque: Texture,
    depthTransparent: Texture,
    props: BloomProps,
    camera: ICamera,
    opaqueFogged: boolean,
    /** whether the transparent color and depth are composited in (read), as in the postprocessing compose */
    blendTransparency: boolean,
    /**
     * the input in linear light (the linear colour space): blurred in display values (encoded here, decoded where
     * composed), so the halo is as in display
     */
    linear = false,
    /** a tiled frame's context (`DrawPass.frameContext`): it keeps the frame's coarser levels, a tile its part */
    context?: FrameContext,
  ) {
    let luminosityNeedsUpdate = false;
    ValueCell.updateIfChanged(this.luminosityRenderable.values.uDisplayValues, linear);

    if (this.luminosityRenderable.values.tColorOpaque.ref.value !== colorOpaque) {
      ValueCell.update(this.luminosityRenderable.values.tColorOpaque, colorOpaque);
      luminosityNeedsUpdate = true;
    }

    if (this.luminosityRenderable.values.tColorTransparent.ref.value !== colorTransparent) {
      ValueCell.update(this.luminosityRenderable.values.tColorTransparent, colorTransparent);
      luminosityNeedsUpdate = true;
    }

    // unread in luminosity mode, but bound: a texture of the backend (WebGPU binds every slot)
    const emissiveTexture = emissive ?? colorOpaque;
    if (this.luminosityRenderable.values.tEmissive.ref.value !== emissiveTexture) {
      ValueCell.update(this.luminosityRenderable.values.tEmissive, emissiveTexture);
      luminosityNeedsUpdate = true;
    }

    if (this.luminosityRenderable.values.tDepthOpaque.ref.value !== depthOpaque) {
      ValueCell.update(this.luminosityRenderable.values.tDepthOpaque, depthOpaque);
      luminosityNeedsUpdate = true;
    }

    if (this.luminosityRenderable.values.tDepthTransparent.ref.value !== depthTransparent) {
      ValueCell.update(this.luminosityRenderable.values.tDepthTransparent, depthTransparent);
      luminosityNeedsUpdate = true;
    }

    if (this.luminosityRenderable.values.dBlendTransparency.ref.value !== blendTransparency) {
      ValueCell.update(this.luminosityRenderable.values.dBlendTransparency, blendTransparency);
      luminosityNeedsUpdate = true;
    }

    if (this.luminosityRenderable.values.dMode.ref.value !== props.mode) {
      ValueCell.update(this.luminosityRenderable.values.dMode, props.mode);
      luminosityNeedsUpdate = true;
    }

    ValueCell.updateIfChanged(this.luminosityRenderable.values.uLuminosityThreshold, props.threshold);
    ValueCell.updateIfChanged(this.luminosityRenderable.values.uKnee, props.knee);
    ValueCell.updateIfChanged(this.luminosityRenderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(this.luminosityRenderable.values.uFar, camera.far);
    ValueCell.updateIfChanged(this.luminosityRenderable.values.uIsOrtho, camera.state.mode === 'orthographic' ? 1 : 0);
    ValueCell.updateIfChanged(this.luminosityRenderable.values.uFogNear, camera.fogNear);
    ValueCell.updateIfChanged(this.luminosityRenderable.values.uFogFar, camera.fogFar);
    ValueCell.updateIfChanged(this.luminosityRenderable.values.uOpaqueFogged, opaqueFogged);

    if (luminosityNeedsUpdate) {
      this.luminosityRenderable.update();
    }

    // the frame's height (`Camera.getFrame`: a tile's whole frame), not the target's: its levels and reach are of the
    // image, a tile draws the frame's; a view of a part of the target (a relative frame) reaches a part of its own
    const frame = Camera.getFrame(tmpFrame, camera);
    const cropped = !!camera.crop?.enabled;
    const height = cropped ? frame.height : Math.min(frame.height, this.luminosityTarget.getHeight());
    this.reach = getBloomReach(props.reach, getBloomLevelCount(height), height);
    this.strength = props.strength;

    // a tile reaching past its overlap: its finer levels, the frame's coarser (`render`)
    const { levels, spread } = this.reach;
    const split = cropped && context?.tile ? getBloomTileLevels(levels, spread, context.budget) : levels;
    this.split = split;
    this.context = split < levels ? context : undefined;
    if (this.context) {
      // the frame's levels cover its guard band (`FrameContext.band`): the frame extended by it
      const b = this.context.band;
      this.setFrameInput(Viewport.set(tmpFrame, frame.x - b, frame.y - b, frame.width + 2 * b, frame.height + 2 * b));
    }
  }

  /**
   * The tile's uv mapped to the frame's (the levels of the whole frame sampled by its uv, as the whole render's), the
   * tile from the frame's first texel (its top-left on WebGPU, else its bottom-left; `Camera.getFrame`: the frame's
   * origin in the target's, a tile's viewport the whole target)
   */
  private setFrameInput(frame: Viewport) {
    const v = this.getContextUpRenderable().values;
    const tw = this.luminosityTarget.getWidth();
    const th = this.luminosityTarget.getHeight();
    const top = -frame.y;
    const oy = this.graphics.capabilities.backend === 'webgpu' ? top : frame.height - top - th;
    Vec4.set(v.uInputUv.ref.value, tw / frame.width, th / frame.height, -frame.x / frame.width, oy / frame.height);
    ValueCell.update(v.uInputUv, v.uInputUv.ref.value);
    Vec4.set(v.uInputBounds.ref.value, 0, 0, 1, 1);
    ValueCell.update(v.uInputBounds, v.uInputBounds.ref.value);
  }

  private getContextUpRenderable() {
    this.contextUpRenderable ??= getUpRenderable(this.graphics, createNullTexture(), true);
    return this.contextUpRenderable;
  }

  /** Writes bloom to `compositeTarget`; caller blends it. */
  render(b: PassBuilder, viewport: Viewport) {
    const { graphics } = this;
    const timing = isTimingMode && b.drawing;
    if (timing) graphics.timer.group('BloomPass.render');
    const { x, y, width, height } = viewport;
    const state = RenderState.Default;
    const { levels, spread } = this.reach;
    const { split, context } = this;
    ValueCell.updateIfChanged(this.upRenderable.values.uSpread, spread);
    if (this.contextUpRenderable) ValueCell.updateIfChanged(this.contextUpRenderable.values.uSpread, spread);

    // a tile reading the frame's coarser levels: the chain from the gathered level, once on the whole frame
    if (context && !context.gathering && !context.done.has('bloom')) {
      this.renderFrameLevels(b, context);
      if (b.drawing) context.done.add('bloom');
    }

    if (b.drawing) {
      graphics.setViewport(x, y, width, height);
      graphics.setScissor(x, y, width, height);
    }
    b.begin(this.luminosityTarget, { label: 'bloom luminosity' });
    b.quad(this.luminosityRenderable, state);

    // the levels are of the whole target, the view's rectangle in uv the same at each: every read within it
    if (b.drawing) {
      const w = this.luminosityTarget.getWidth();
      const h = this.luminosityTarget.getHeight();
      updateBounds(this.downRenderable.values.uBounds, viewport, w, h);
      updateBounds(this.upRenderable.values.uBounds, viewport, w, h);
      if (this.contextUpRenderable) updateBounds(this.contextUpRenderable.values.uBounds, viewport, w, h);
    }

    // the down chain: the whole, or a tile's levels to `split` (and the next, its part kept, when gathering)
    const gathering = !!context?.gathering;
    const drawn = context ? split + (gathering ? 1 : 0) : levels;
    for (let i = 0; i < drawn; ++i) {
      const input = i === 0 ? this.luminosityTarget.texture : this.downTargets[i - 1].texture;
      this.downLevel(b, input, this.downTargets[i], i === 0);
    }
    if (context && gathering) {
      this.gather(b, context, this.downTargets[split]);
      if (timing) graphics.timer.groupEnd('BloomPass.render');
      return;
    }

    // each level of the up chain: the average of the coarser level's tent (`m` levels) and the down chain's at its size;
    // a tile's coarsest from the frame's up chain
    const up = this.upRenderable;
    const frameUp = context
      ? split === levels - 1
        ? context.getTarget(FrameDown(split))
        : context.getTarget(FrameUp(split))
      : undefined;
    let coarse = frameUp ? frameUp.texture : this.downTargets[levels - 1].texture;
    for (let i = frameUp ? split - 1 : levels - 2; i >= 0; --i) {
      const target = this.upTargets[i];
      const m = levels - 1 - i;
      this.setLevel(b, target);
      const r = frameUp && i === split - 1 ? this.getContextUpRenderable() : up;
      this.setUp(r, coarse, this.downTargets[i].texture, target.texture, m / (m + 1), 1 / (m + 1));
      b.begin(target, { label: 'bloom up' });
      b.quad(r, state);
      coarse = target.texture;
    }

    // to the full size, by the strength: the levels' average by `x` (`getBloomGain`), each weighted
    if (b.drawing) {
      graphics.setViewport(x, y, width, height);
      graphics.setScissor(x, y, width, height);
    }
    this.setUp(up, coarse, coarse, this.compositeTarget.texture, getBloomGain(this.strength, this.reach.x), 0);
    b.begin(this.compositeTarget, { label: 'bloom composite' });
    b.quad(up, state);

    if (timing) graphics.timer.groupEnd('BloomPass.render');
  }

  private downLevel(b: PassBuilder, input: Texture, target: RenderTarget, karis: boolean) {
    const down = this.downRenderable;
    this.setLevel(b, target);
    ValueCell.update(down.values.tInput, input);
    setTexSizeInv(down.values.uTexSizeInv, target.texture);
    setTexSizeInv(down.values.uInputTexSizeInv, input);
    ValueCell.updateIfChanged(down.values.uKaris, karis);
    down.update();
    b.begin(target, { label: 'bloom down' });
    b.quad(down, RenderState.Default);
  }

  /** The frame's level `i` (`FrameDown`, `FrameUp`), sized as the whole render's of the frame and its guard band */
  private frameLevel(context: FrameContext, i: number, name: string) {
    const b = 2 * context.band;
    const [w, h] = levelSize(context.frameWidth + b, context.frameHeight + b, i);
    return context.target(name, w, h, getBloomTargetType(this.graphics));
  }

  /**
   * Copies the tile's inner part (`FrameContext.tile`, on the frame's edges with the guard band past them) of its level
   * `split` (`level`) into the frame's: whole texels of it, the tiles aligned to the chain's grid (`BloomPeriod`)
   */
  private gather(b: PassBuilder, context: FrameContext, level: RenderTarget) {
    const { split } = this;
    const target = this.frameLevel(context, split, FrameDown(split));
    const copy = (this.copyRenderable ??= createCopyRenderable(this.graphics, createNullTexture(), false, {
      unclamped: true,
    }));
    const f = 2 ** (split + 1);
    // in the frame extended by its guard band (`FrameContext.band`): a tile on the frame's edge keeps the band's part
    const g = context.band;
    const W = context.frameWidth + 2 * g;
    const H = context.frameHeight + 2 * g;
    const fw = target.getWidth();
    const fh = target.getHeight();
    const inner = context.tile!;
    const x0b = inner.x === 0 ? 0 : inner.x + g;
    const y0b = inner.y === 0 ? 0 : inner.y + g;
    const x1b = inner.x + inner.width >= context.frameWidth ? W : inner.x + inner.width + g;
    const y1b = inner.y + inner.height >= context.frameHeight ? H : inner.y + inner.height + g;
    const tile = { x: x0b, y: y0b, width: x1b - x0b, height: y1b - y0b };
    const o = context.outer!;
    const outer = { x: o.x + g, y: o.y + g, width: o.width, height: o.height };
    const fromBottom = this.graphics.capabilities.backend !== 'webgpu';
    // in texels of the frame's level from its first texel (the frame's top-left on WebGPU, else its bottom-left; the
    // tiles aligned from it), an edge at the frame's far edge its last texel
    const edge = (p: number, full: number, n: number) => (p >= full ? n : Math.round(p / f));
    const firstRow = (r: { y: number; height: number }) => (fromBottom ? H - r.y - r.height : r.y);
    const x0 = edge(tile.x, W, fw);
    const x1 = edge(tile.x + tile.width, W, fw);
    const y0 = edge(firstRow(tile), H, fh);
    const y1 = edge(firstRow(tile) + tile.height, H, fh);
    // the viewport's rows from the top on both backends
    const top = fromBottom ? fh - y1 : y0;
    // the tile's first texel in the frame's level (the copy reads `(fragment + offset) / size`, from the first texel)
    const ox = Math.round(outer.x / f);
    const oy = Math.round(firstRow(outer) / f);
    if (b.drawing) {
      ValueCell.update(
        copy.values.uTexSize,
        Vec2.set(copy.values.uTexSize.ref.value, level.getWidth(), level.getHeight()),
      );
      ValueCell.update(copy.values.uTexOffset, Vec2.set(copy.values.uTexOffset.ref.value, -ox, -oy));
      this.graphics.setViewport(x0, top, x1 - x0, y1 - y0);
      this.graphics.setScissor(x0, top, x1 - x0, y1 - y0);
    }
    ValueCell.updateIfChanged(copy.values.tColor, level.texture);
    copy.update();
    b.begin(target, { label: 'bloom gather' });
    b.quad(copy, RenderState.Default);
  }

  /**
   * The frame's chain past the tiles' levels: down from the gathered level (`FrameDown(split)`) to the coarsest, up
   * again to the level the tiles read (`FrameUp(split)`), the whole render's targets' sizes and weights
   */
  private renderFrameLevels(b: PassBuilder, context: FrameContext) {
    const { levels } = this.reach;
    const { split } = this;
    const state = RenderState.Default;
    const full = Vec4.create(0, 0, 1, 1);
    // the frame's levels are its whole target: no view to keep within
    ValueCell.update(this.downRenderable.values.uBounds, Vec4.copy(this.downRenderable.values.uBounds.ref.value, full));
    ValueCell.update(this.upRenderable.values.uBounds, Vec4.copy(this.upRenderable.values.uBounds.ref.value, full));
    const downs: RenderTarget[] = [];
    downs[split] = this.frameLevel(context, split, FrameDown(split));
    for (let i = split + 1; i < levels; ++i) {
      downs[i] = this.frameLevel(context, i, FrameDown(i));
      this.downLevel(b, downs[i - 1].texture, downs[i], false);
    }
    const up = this.upRenderable;
    let coarse = downs[levels - 1].texture;
    for (let i = levels - 2; i >= split; --i) {
      const target = this.frameLevel(context, i, FrameUp(i));
      const m = levels - 1 - i;
      this.setLevel(b, target);
      this.setUp(up, coarse, downs[i].texture, target.texture, m / (m + 1), 1 / (m + 1));
      b.begin(target, { label: 'bloom frame up' });
      b.quad(up, state);
      coarse = target.texture;
    }
  }

  private setLevel(b: PassBuilder, target: RenderTarget) {
    if (!b.drawing) return;
    const w = target.getWidth();
    const h = target.getHeight();
    this.graphics.setViewport(0, 0, w, h);
    this.graphics.setScissor(0, 0, w, h);
  }

  private setUp(
    r: UpRenderable,
    input: Texture,
    level: Texture,
    output: Texture,
    inputWeight: number,
    levelWeight: number,
  ) {
    const { values } = r;
    ValueCell.update(values.tInput, input);
    ValueCell.update(values.tLevel, level);
    setTexSizeInv(values.uTexSizeInv, output);
    setTexSizeInv(values.uInputTexSizeInv, input);
    ValueCell.updateIfChanged(values.uInputWeight, inputWeight);
    ValueCell.updateIfChanged(values.uLevelWeight, levelWeight);
    r.update();
  }
}

/** The type of bloom's targets: half-float where the context renders into it and filters it, else 8-bit */
export function getBloomTargetType(graphics: GraphicsContext): RenderTargetType {
  const { halfFloatRenderTarget, halfFloatTextureLinear } = graphics.capabilities;
  return halfFloatRenderTarget && halfFloatTextureLinear ? 'fp16' : 'uint8';
}

/** level `i`'s size: `1 / 2^(i + 1)` of the image's, at least a texel */
function levelSize(width: number, height: number, i: number): [number, number] {
  const f = 2 ** (i + 1);
  return [Math.max(1, Math.round(width / f)), Math.max(1, Math.round(height / f))];
}

function setTexSizeInv(cell: ValueCell<Vec2>, texture: Texture) {
  ValueCell.update(cell, Vec2.set(cell.ref.value, 1 / texture.getWidth(), 1 / texture.getHeight()));
}

//

export const LuminositySchema = {
  ...QuadSchema,
  tColorOpaque: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tColorTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tEmissive: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tDepthOpaque: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),

  uLuminosityThreshold: UniformSpec('f'),
  /** the soft knee, a part of the threshold */
  uKnee: UniformSpec('f'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uIsOrtho: UniformSpec('f'),
  uFogNear: UniformSpec('f'),
  uFogFar: UniformSpec('f'),
  uOpaqueFogged: UniformSpec('b'),
  /** the input encoded to sRGB (the linear colour space): blurred in display values, as in display */
  uDisplayValues: UniformSpec('b'),
  dBlendTransparency: DefineSpec('boolean'),
  dMode: DefineSpec('string', ['luminosity', 'emissive']),
};
export const LuminosityShaderCode = ShaderCode('Bloom Luminosity');
type LuminosityRenderable = ComputeRenderable<Values<typeof LuminositySchema>>;

function getLuminosityRenderable(
  ctx: GraphicsContext,
  colorOpaqueTexture: Texture,
  colorTransparentTexture: Texture,
  emissiveTexture: Texture,
  depthOpaqueTexture: Texture,
  depthTransparentTexture: Texture,
): LuminosityRenderable {
  const width = colorOpaqueTexture.getWidth();
  const height = colorOpaqueTexture.getHeight();

  const values: Values<typeof LuminositySchema> = {
    ...QuadValues,
    tColorOpaque: ValueCell.create(colorOpaqueTexture),
    tColorTransparent: ValueCell.create(colorTransparentTexture),
    tEmissive: ValueCell.create(emissiveTexture),
    tDepthOpaque: ValueCell.create(depthOpaqueTexture),
    tDepthTransparent: ValueCell.create(depthTransparentTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),

    uLuminosityThreshold: ValueCell.create(0),
    uKnee: ValueCell.create(0.5),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uIsOrtho: ValueCell.create(0),
    uFogNear: ValueCell.create(10000),
    uFogFar: ValueCell.create(10000),
    uOpaqueFogged: ValueCell.create(true),
    uDisplayValues: ValueCell.create(false),
    dBlendTransparency: ValueCell.create(true),
    dMode: ValueCell.create('emissive'),
  };

  const schema = { ...LuminositySchema };
  const renderItem = ctx.createComputeRenderItem('triangles', LuminosityShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

//

export const DownSchema = {
  ...QuadSchema,
  tInput: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  /** the input's texel size: the diagonal reads a texel off, every read inset by half of it */
  uInputTexSizeInv: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the first level: each read weighted by `1 / (1 + luma)` */
  uKaris: UniformSpec('b'),
};
export const DownShaderCode = ShaderCode('Bloom Down');
type DownRenderable = ComputeRenderable<Values<typeof DownSchema>>;

function getDownRenderable(ctx: GraphicsContext, inputTexture: Texture): DownRenderable {
  const values: Values<typeof DownSchema> = {
    ...QuadValues,
    tInput: ValueCell.create(inputTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uInputTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uKaris: ValueCell.create(false),
  };
  const renderItem = ctx.createComputeRenderItem('triangles', DownShaderCode, { ...DownSchema }, values);
  return createComputeRenderable(renderItem, values);
}

//

export const UpSchema = {
  ...QuadSchema,
  /** the coarser level */
  tInput: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  /** the down chain's level at the output's size, added */
  tLevel: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  uInputTexSizeInv: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the tent's reach in the coarser level's texels */
  uSpread: UniformSpec('f'),
  uInputWeight: UniformSpec('f'),
  /** 0: the last pass, to the full size */
  uLevelWeight: UniformSpec('f'),
  /** `dContextInput`: the output's uv to the input's, `uv * xy + zw` */
  uInputUv: UniformSpec('v4'),
  /** `dContextInput`: the frame in the input's uv, its reads within it */
  uInputBounds: UniformSpec('v4'),
  /** the coarser level from a tiled frame's context (`FrameContext`), not the chain's own */
  dContextInput: DefineSpec('boolean'),
};
export const UpShaderCode = ShaderCode('Bloom Up');
type UpRenderable = ComputeRenderable<Values<typeof UpSchema>>;

function getUpRenderable(ctx: GraphicsContext, inputTexture: Texture, contextInput = false): UpRenderable {
  const values: Values<typeof UpSchema> = {
    ...QuadValues,
    tInput: ValueCell.create(inputTexture),
    tLevel: ValueCell.create(inputTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uInputTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uSpread: ValueCell.create(1),
    uInputWeight: ValueCell.create(1),
    uLevelWeight: ValueCell.create(1),
    uInputUv: ValueCell.create(Vec4.create(1, 1, 0, 0)),
    uInputBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    dContextInput: ValueCell.create(contextInput),
  };
  const renderItem = ctx.createComputeRenderItem('triangles', UpShaderCode, { ...UpSchema }, values);
  return createComputeRenderable(renderItem, values);
}
