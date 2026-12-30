/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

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
 * size scaled by the strength. A level each way, no per-level kernel. A view of part of the canvas has the levels of an
 * image of its size, in the corner of theirs (`levelView`), whatever its offset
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
  /** level `i` at `1 / 2^(i + 1)` of the size, a view's in its top left corner (`levelView`) */
  private readonly downTargets: RenderTarget[] = [];
  /** the up chain at the sizes of `downTargets` (the coarsest level is its own) */
  private readonly upTargets: RenderTarget[] = [];

  private readonly luminosityRenderable: LuminosityRenderable;
  private readonly downRenderable: DownRenderable;
  private readonly upRenderable: UpRenderable;
  /** a tile's part of a level copied into the frame's (`gather`), made at its first use */
  private copyRenderable: CopyRenderable | undefined;

  private reach = { levels: 1, spread: 0.75, x: 1 };
  /**
   * Of a tile reaching past its overlap (`getBloomTileLevels`): the levels it draws itself, and the tiled frame's
   * context (`FrameContext`) keeping the frame's coarser levels
   */
  private split = 0;
  private context: FrameContext | undefined;
  /** where the tile is in the frame's levels, in their uv (`uInputRect`) */
  private readonly frameRect = Vec4();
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
      const width = frame.width + 2 * b;
      const height = frame.height + 2 * b;
      // `Camera.getFrame`: the frame's origin in the target's, a tile's viewport the whole target
      const tw = this.luminosityTarget.getWidth();
      const th = this.luminosityTarget.getHeight();
      Vec4.set(this.frameRect, (b - frame.x) / width, (b - frame.y) / height, tw / width, th / height);
    }
  }

  /** Writes bloom to `compositeTarget`; caller blends it. */
  render(b: PassBuilder, viewport: Viewport) {
    const { graphics } = this;
    const timing = isTimingMode && b.drawing;
    if (timing) graphics.timer.group('BloomPass.render');
    const state = RenderState.Default;
    const { levels, spread } = this.reach;
    const { split, context } = this;
    const up = this.upRenderable;
    ValueCell.updateIfChanged(up.values.uSpread, spread);

    // a tile reading the frame's coarser levels: the chain from the gathered level, once on the whole frame
    if (context && !context.gathering && !context.done.has('bloom')) {
      this.renderFrameLevels(b, context);
      if (b.drawing) context.done.add('bloom');
    }

    this.setView(b, viewport);
    b.begin(this.luminosityTarget, { label: 'bloom luminosity' });
    b.quad(this.luminosityRenderable, state);

    // the down chain: the whole, or a tile's levels to `split` (and the next, its part kept, when gathering)
    const gathering = !!context?.gathering;
    const drawn = context ? split + (gathering ? 1 : 0) : levels;
    for (let i = 0; i < drawn; ++i) {
      const input = i === 0 ? this.luminosityTarget.texture : this.downTargets[i - 1].texture;
      const inputView = i === 0 ? viewport : levelView(tmpInputView, viewport, i - 1);
      this.downLevel(b, input, inputView, this.downTargets[i], levelView(tmpView, viewport, i), i === 0);
    }
    if (context && gathering) {
      this.gather(b, context, this.downTargets[split]);
      if (timing) graphics.timer.groupEnd('BloomPass.render');
      return;
    }

    // each level of the up chain: the average of the coarser level's tent (`m` levels) and the down chain's at its size;
    // a tile's coarsest from the frame's up chain
    const frameUp = context
      ? split === levels - 1
        ? context.getTarget(FrameDown(split))
        : context.getTarget(FrameUp(split))
      : undefined;
    let coarse = frameUp ? frameUp.texture : this.downTargets[levels - 1].texture;
    for (let i = frameUp ? split - 1 : levels - 2; i >= 0; --i) {
      const target = this.upTargets[i];
      const m = levels - 1 - i;
      const view = levelView(tmpView, viewport, i);
      this.setView(b, view);
      if (frameUp && i === split - 1) setInputRect(up.values, this.frameRect, FullBounds);
      else setInputView(up.values, coarse, levelView(tmpInputView, viewport, i + 1), target.texture, view);
      this.setUp(coarse, this.downTargets[i].texture, target.texture, m / (m + 1), 1 / (m + 1));
      b.begin(target, { label: 'bloom up' });
      b.quad(up, state);
      coarse = target.texture;
    }

    // to the full size, by the strength: the levels' average by `x` (`getBloomGain`), each weighted
    this.setView(b, viewport);
    const composite = this.compositeTarget.texture;
    setInputView(up.values, coarse, levelView(tmpInputView, viewport, 0), composite, viewport);
    this.setUp(coarse, coarse, composite, getBloomGain(this.strength, this.reach.x), 0);
    b.begin(this.compositeTarget, { label: 'bloom composite' });
    b.quad(up, state);

    if (timing) graphics.timer.groupEnd('BloomPass.render');
  }

  /** Halves `inputView` of `input` into `view` of `target` */
  private downLevel(
    b: PassBuilder,
    input: Texture,
    inputView: Viewport,
    target: RenderTarget,
    view: Viewport,
    karis: boolean,
  ) {
    const down = this.downRenderable;
    this.setView(b, view);
    ValueCell.update(down.values.tInput, input);
    setInputView(down.values, input, inputView, target.texture, view);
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
    // the frame's levels are its whole targets
    const whole = (out: Viewport, target: RenderTarget) => {
      return Viewport.set(out, 0, 0, target.getWidth(), target.getHeight());
    };
    const downs: RenderTarget[] = [];
    downs[split] = this.frameLevel(context, split, FrameDown(split));
    for (let i = split + 1; i < levels; ++i) {
      downs[i] = this.frameLevel(context, i, FrameDown(i));
      const inputView = whole(tmpInputView, downs[i - 1]);
      this.downLevel(b, downs[i - 1].texture, inputView, downs[i], whole(tmpView, downs[i]), false);
    }
    const up = this.upRenderable;
    setInputRect(up.values, FullBounds, FullBounds);
    let coarse = downs[levels - 1].texture;
    for (let i = levels - 2; i >= split; --i) {
      const target = this.frameLevel(context, i, FrameUp(i));
      const m = levels - 1 - i;
      this.setView(b, whole(tmpView, target));
      this.setUp(coarse, downs[i].texture, target.texture, m / (m + 1), 1 / (m + 1));
      b.begin(target, { label: 'bloom frame up' });
      b.quad(up, state);
      coarse = target.texture;
    }
  }

  /** Draws within `view` of the next target */
  private setView(b: PassBuilder, { x, y, width, height }: Viewport) {
    if (!b.drawing) return;
    this.graphics.setViewport(x, y, width, height);
    this.graphics.setScissor(x, y, width, height);
  }

  private setUp(input: Texture, level: Texture, output: Texture, inputWeight: number, levelWeight: number) {
    const { values } = this.upRenderable;
    ValueCell.update(values.tInput, input);
    ValueCell.update(values.tLevel, level);
    setTexSizeInv(values.uTexSizeInv, output);
    setTexSizeInv(values.uInputTexSizeInv, input);
    ValueCell.updateIfChanged(values.uInputWeight, inputWeight);
    ValueCell.updateIfChanged(values.uLevelWeight, levelWeight);
    this.upRenderable.update();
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

/**
 * Where `view` of the canvas is in level `i`: the level of an image of its size, at the level's top left corner. The
 * levels' texels are the view's own at any offset, no texel of them holds pixels past its edges
 */
export function levelView(out: Viewport, view: Viewport, i: number) {
  const [width, height] = levelSize(view.width, view.height, i);
  return Viewport.set(out, 0, 0, width, height);
}

/** scratch for `levelView`: a pass' output's and its input's */
const tmpView = Viewport.zero();
const tmpInputView = Viewport.zero();
const FullBounds: Readonly<Vec4> = Vec4.create(0, 0, 1, 1);
const tmpRect = Vec4();
const tmpBounds = Vec4();

type InputValues = Values<typeof InputSchema>;

/** The input's reads: `rect` of it (`uInputRect`), within `bounds` */
function setInputRect(values: InputValues, rect: Readonly<Vec4>, bounds: Readonly<Vec4>) {
  ValueCell.update(values.uInputRect, Vec4.copy(values.uInputRect.ref.value, rect as Vec4));
  ValueCell.update(values.uInputBounds, Vec4.copy(values.uInputBounds.ref.value, bounds as Vec4));
}

/** The reads of a pass drawing `outputView` of `output` from `inputView` of `input`, stretched over it */
function setInputView(values: InputValues, input: Texture, inputView: Viewport, output: Texture, outputView: Viewport) {
  const iw = input.getWidth();
  const ih = input.getHeight();
  const sx = (inputView.width * output.getWidth()) / (outputView.width * iw);
  const sy = (inputView.height * output.getHeight()) / (outputView.height * ih);
  const x = inputView.x / iw;
  const y = inputView.y / ih;
  Vec4.set(tmpRect, x - (outputView.x / output.getWidth()) * sx, y - (outputView.y / output.getHeight()) * sy, sx, sy);
  Vec4.set(tmpBounds, x, y, x + inputView.width / iw, y + inputView.height / ih);
  setInputRect(values, tmpRect, tmpBounds);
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

/** What a level is drawn from */
const InputSchema = {
  /** the level drawn from */
  tInput: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  /** its texel size: the reads' offsets, every read inset by half of it */
  uInputTexSizeInv: UniformSpec('v2'),
  /** the rectangle of it that the output's target covers, in its uv: the output's uv to the input's */
  uInputRect: { ...UniformSpec('v4'), windowRect: 'rect' as const },
  /** the view in it, every read within: no texel of what another view, or a larger one before, left there */
  uInputBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
};

export const DownSchema = {
  ...QuadSchema,
  ...InputSchema,
  uTexSizeInv: UniformSpec('v2'),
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
    uInputRect: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uInputBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uKaris: ValueCell.create(false),
  };
  const renderItem = ctx.createComputeRenderItem('triangles', DownShaderCode, { ...DownSchema }, values);
  return createComputeRenderable(renderItem, values);
}

//

export const UpSchema = {
  ...QuadSchema,
  /** the coarser level: the chain's own, or a tiled frame's (`FrameContext`) */
  ...InputSchema,
  /** the down chain's level at the output's size, added */
  tLevel: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  /** the tent's reach in the coarser level's texels */
  uSpread: UniformSpec('f'),
  uInputWeight: UniformSpec('f'),
  /** 0: the last pass, to the full size */
  uLevelWeight: UniformSpec('f'),
};
export const UpShaderCode = ShaderCode('Bloom Up');
type UpRenderable = ComputeRenderable<Values<typeof UpSchema>>;

function getUpRenderable(ctx: GraphicsContext, inputTexture: Texture): UpRenderable {
  const values: Values<typeof UpSchema> = {
    ...QuadValues,
    tInput: ValueCell.create(inputTexture),
    tLevel: ValueCell.create(inputTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uInputTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uInputRect: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uInputBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uSpread: ValueCell.create(1),
    uInputWeight: ValueCell.create(1),
    uLevelWeight: ValueCell.create(1),
  };
  const renderItem = ctx.createComputeRenderItem('triangles', UpShaderCode, { ...UpSchema }, values);
  return createComputeRenderable(renderItem, values);
}
