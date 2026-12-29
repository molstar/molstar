/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PassBuilder } from './pass-builder.js';
import { ImageTiles } from './image-tiles.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { TextureSpec, type Values, UniformSpec, DefineSpec } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { Texture } from '@molstar/graphics/gl/texture';
import { ValueCell } from '@molstar/core/util';
import { createComputeRenderable, type ComputeRenderable } from '@molstar/graphics/gl/renderable';
import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Camera, type ICamera } from '../camera.js';
import { getTargetProjection, Viewport } from '../camera/util.js';
import type { Scene } from '@molstar/graphics/gl/scene';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import { isTimingMode } from '@molstar/core/util/debug';
import type { PostprocessingProps } from './postprocessing.js';
import { PCG } from '@molstar/core/data/util/hash-functions';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PassTargets } from './pass-targets.js';
import { type FrameContext, setFrameBounds } from './frame-context.js';
import { type DepthLevelLayout, DepthLevels, MaxDepthLevels } from './depth-levels.js';
import { SsaoParams, SsaoMultiScaleParams, MaxSamples, getSsaoBlurTexels, type SsaoProps } from './params.js';
import { isSsaoEnabled, isTransparentSsaoEnabled } from '../effects/params.js';
import { type OcclusionUpsampleValues, updateOcclusionUpsample } from './occlusion-upsample.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/ssao.glsl-programs.js';
import './programs/ssao.wgsl-programs.js';

export { type OcclusionUpsampleValues, updateOcclusionUpsample };

export { SsaoParams, SsaoMultiScaleParams, type SsaoProps };

const DefaultResolutionScale = SsaoParams.resolutionScale.defaultValue;

/**
 * A sample past twice this from its pixel (SSAO texels) reads the depth level whose texels are at most 1/this of its
 * offset wide (the shaders' `LevelTexels`): within it the full depth
 */
export const SsaoLevelTexels = 16;

/**
 * Single-scale SSAO blurs taps beyond the nearest only within this view space distance (Å), against over-blurring the
 * occlusion's detail at larger view distances
 */
const BlurMaxDistance = 0.8;

/** a blur bound that bounds nothing */
const MaxBlurBound = 1e30;

/**
 * How far in front of a sample a surface is to occlude it (Å, scaled as the kernel's radius is by the camera's scale):
 * against the depth's rounding on a flat surface
 */
const SampleBias = 0.025;

/** max. multi-scale levels a pixel runs, see `getLevelCount` */
const MaxLevels = 16;

/**
 * The smallest multi-scale level on screen, in CSS pixels and in SSAO texels (the larger applies): half of the kernel's
 * samples lie within a third of its radius (`getSamples`), and a level only measures occlusion with them at least ~2.5
 * texels out, beyond the pixel's own upsampling footprint and rotation tile; 16 CSS pixels are those 8 texels at the
 * default resolution scale and a pixel ratio of 1, so that the levels don't change with the pixel ratio
 */
const NearCssPixels = 16;
const NearTexels = 8;

/**
 * The tallest frame (CSS pixels) the multi-scale level count allows for, so that a resize doesn't recompile; a taller
 * one (an image export) has the far threshold of this one
 */
const MaxViewportCssPixels = 4000;

/**
 * Multi-scale blurs taps beyond the nearest only within this size on screen (CSS pixels): wider (the default kernel's
 * 7 texels at half resolution and a pixel ratio of 1) the blur measured twice as far off the full-resolution image
 */
const BlurMaxCssPixels = 10;

/** ... but at least this many texels, so that it averages the kernel's 4x4 rotation tile */
const BlurMinTexels = 2;

const tmpFrame = Viewport.zero();

const MultiScaleOnParams = SsaoMultiScaleParams;
type MultiScaleOnProps = PD.Values<typeof SsaoMultiScaleParams>;

/**
 * The multi-scale props as the pass uses them: each missing or not finite one its default, each within its param's
 * bounds. Not every path normalizes the props (a viewport file, `setProps`, a snapshot's precompile), and a state from
 * before the lattice has a `levels` list and pixel thresholds instead: without this the level count would be NaN, a
 * shader that does not compile
 */
export function getMultiScaleProps(props: Partial<MultiScaleOnProps> | undefined): MultiScaleOnProps {
  const value = (name: keyof MultiScaleOnProps) => {
    const param = MultiScaleOnParams[name];
    const v = props?.[name];
    if (typeof v !== 'number' || !Number.isFinite(v)) return param.defaultValue;
    return Math.min(param.max ?? v, Math.max(param.min ?? v, v));
  };
  return { baseDistance: value('baseDistance'), spacing: value('spacing'), reach: value('reach') };
}

/**
 * The window of the multi-scale levels' sizes on screen (CSS pixels): from `NearCssPixels` (or `NearTexels`) to
 * `reach` frame heights (the frame at most `MaxViewportCssPixels` tall), and at least `spacing + 2` octaves wide: a
 * level is at full weight from an octave above the near end to an octave below the far end, and one of every `spacing`
 * octaves falls there, so that at any pixel size a level is at full weight
 */
export function getLevelWindow(reach: number, spacing: number, texelsPerCssPixel: number, frameCssHeight: number) {
  const near = Math.max(NearCssPixels, NearTexels / texelsPerCssPixel);
  const far = Math.max(near * Math.pow(2, spacing + 2), reach * Math.min(frameCssHeight, MaxViewportCssPixels));
  return { near, far };
}

/**
 * How far multi-scale occlusion's samples land from their pixel, in frame pixels, for a frame of `frameWidth` ×
 * `frameHeight` with `devicePerCssPixel` of its pixels a CSS pixel of the canvas (`getCssPixels`), its SSAO at `scale`
 * and a perspective of `fov` (radians, vertical; 0: orthographic). A level runs while its radius on screen is within
 * the window's far end (`getLevelWindow`: at least `spacing + 2` octaves past the near end, not only `reach` frame
 * heights), at the pixel's depth `z`; a sample within that radius `r` but nearer the camera lands farther on screen:
 * at most `r·√(1 + a²) / (z − r)` (`a` the frame's widest tangent off its axis), past the whole frame where `r ≥ z`
 */
export function getMultiScaleReach(
  props: Partial<MultiScaleOnProps> | undefined,
  scale: number,
  frameWidth: number,
  frameHeight: number,
  devicePerCssPixel: number,
  fov = 0,
) {
  const mp = getMultiScaleProps(props);
  const css = devicePerCssPixel > 0 ? devicePerCssPixel : 1;
  const { far } = getLevelWindow(mp.reach, mp.spacing, scale * css, frameHeight / css);
  const px = far * css;
  if (!(fov > 0)) return px;
  const t = Math.tan(fov / 2);
  // the radius over the depth: the window's far end over the frame's height at any depth
  const k = (px * 2 * t) / frameHeight;
  if (k >= 1) return Number.POSITIVE_INFINITY;
  const a = t * Math.max(1, frameWidth / frameHeight);
  return (px * Math.sqrt(1 + a * a)) / (1 - k);
}

/**
 * The canvas's CSS pixels as the multi-scale levels count them: SSAO texels per CSS pixel and the frame's height in CSS
 * pixels, from the SSAO target's height (`texHeight`) over the drawing buffer's (`height`), the frame's height
 * (`frameHeight`, a crop's whole frame), the device's pixel ratio and the screen scale (`SsaoPass.screenScale`: how many
 * times taller the frame is than the canvas). An image of `n` times the canvas's height at scale `n` counts as the
 * canvas, whatever the pixel ratio
 */
export function getCssPixels(
  texHeight: number,
  height: number,
  frameHeight: number,
  pixelRatio: number,
  screenScale: number,
) {
  const devicePerCssPixel = pixelRatio * (screenScale > 0 ? screenScale : 1);
  return {
    texelsPerCssPixel: height > 0 ? (texHeight / height) * devicePerCssPixel : 1,
    frameCssHeight: (frameHeight > 0 ? frameHeight : height) / devicePerCssPixel,
  };
}

/**
 * How many levels of the depth pyramid the samples of a kernel of `radius` (view space) can read, of `count`: a sample
 * `d` texels from its pixel reads level `floor(log2(d / SsaoLevelTexels))` past `2 * SsaoLevelTexels`. A sample is at
 * most `radius` from a surface, which is at `near` or farther: on screen at most `radius * sqrt(1 + t^2) / (near -
 * radius)` focal lengths away (`t`: the tangent of the widest angle off the axis), a view space distance of `radius`
 * with an orthographic projection. All of them where the kernel reaches the camera. Zoomed out none: the pyramid is
 * not built then (`DepthLevels.plan`; `effects.md` §3). `width`, `height`: the view's, in texels
 */
export function getLevelsInReach(
  projection: ArrayLike<number>,
  near: number,
  radius: number,
  width: number,
  height: number,
  count: number,
) {
  // texels a unit of the projection plane: the larger of the axes'
  const focal = Math.max((Math.abs(projection[0]) * width) / 2, (Math.abs(projection[5]) * height) / 2);
  let texels: number;
  if (projection[15] !== 0) {
    texels = focal * radius;
  } else {
    if (near <= radius * 1.01) return count;
    const tx = (1 + Math.abs(projection[8])) / Math.abs(projection[0]);
    const ty = (1 + Math.abs(projection[9])) / Math.abs(projection[5]);
    texels = (focal * radius * Math.sqrt(1 + tx * tx + ty * ty)) / (near - radius);
  }
  // a margin for rounding
  texels = texels * 1.05 + 2;
  if (!(texels > 2 * SsaoLevelTexels)) return 0;
  return Math.min(count, Math.floor(Math.log2(texels / SsaoLevelTexels)));
}

/**
 * How many lattice radii, `spacing` octaves apart, fit into the widest window (`getLevelWindow`: the smallest near
 * threshold, the tallest frame, or the least width): the levels a pixel runs, those outside a narrower window skipped
 * by their weight
 */
export function getLevelCount(reach: number, spacing: number) {
  const octaves = Math.max(spacing + 2, Math.log2((reach * MaxViewportCssPixels) / NearCssPixels));
  return Math.min(MaxLevels, Math.floor(octaves / spacing) + 1);
}

export class SsaoPass {
  private readonly graphics: GraphicsContext;

  /**
   * How many times taller the frame is than the view as laid out (an image pass: its frame's height by the view's; the
   * canvas: the scale the view is shown at), as the screen layer's `pixelScale`: the multi-scale levels and their blur
   * count CSS pixels of the canvas, so that an image looks as the canvas does whatever its size and the device's pixel
   * ratio
   */
  screenScale = 1;
  /**
   * which kernel the pass samples with (`getSamples`), 0 the frame's: multi-sampling gives each of its samples one of
   * its own, so that what it accumulates has the noise of as many times the samples, not of one frame's
   */
  kernel = 0;
  static isEnabled(props: PostprocessingProps) {
    return isSsaoEnabled(props);
  }

  static isTransparentEnabled(scene: Scene, props: SsaoProps) {
    return isTransparentSsaoEnabled(scene, props);
  }

  /** the passes' targets: the occlusion (opaque, transparent; the blur's second pass writes it back) and the blur proxy */
  private readonly ssaoTarget: RenderPassAttachments;
  private readonly ssaoTransparentTarget: RenderPassAttachments;
  private readonly blurTarget: RenderPassAttachments;

  /** no depth textures, the opaque depth itself is packed */
  private readonly packedDepth: boolean;
  /** the depth levels are packed into RGBA8, without float render targets */
  private readonly packedDepthLevels: boolean;

  /** the depth pyramids (opaque, transparent) the far samples read, at the pass's resolution (`DepthLevels`) */
  private readonly levels: DepthLevels;
  private readonly levelsTransparent: DepthLevels;
  /** the target's first texel in the frame, in the pass's texels (`uLevelOffset`): the levels' cells the frame's */
  private readonly levelOffset = Vec2();

  readonly ssaoDepthTexture: Texture;
  readonly ssaoDepthTransparentTexture: Texture;

  private readonly depthBlurProxyTexture: Texture;

  private depthTextureOpaque: Texture;
  private depthTextureTransparent: Texture;

  private readonly renderable: SsaoRenderable;
  private readonly blurFirstPassRenderable: SsaoBlurRenderable;
  private readonly blurSecondPassRenderable: SsaoBlurRenderable;

  private nSamples: number;
  private samplesKernel = 0;
  /**
   * a depth bias of 0 turns the blur off, its passes skipped: single scale it would blur nothing (no tap within it),
   * multi-scale the bias is only the least under the one that grows with the slope
   */
  private blur = true;
  private texSize: [number, number];
  private invProjection = Mat4.identity();

  private ssaoScale: number;
  /** `SsaoProps.resolutionScale` of the last update */
  private resolutionScale = DefaultResolutionScale;
  /** the context of the tiled image a tile is rendered for (`DrawPass.frameContext`), read in `update` */
  frameContext: FrameContext | undefined = undefined;
  private calcSsaoScale(resolutionScale: number) {
    // at most the resolution of CSS pixels for high pixel ratios; a power of two (`ImageTiles.reducedScale`)
    return ImageTiles.reducedScale(Math.min(1, resolutionScale, 1 / this.graphics.pixelRatio));
  }

  // the SSAO pass reads the full-resolution depth at any SSAO resolution: a downsampled copy (nearest texels) widens
  // silhouettes, more samples near them would hit the object and the occlusion would grow with lower resolutions
  private getDepthTexture() {
    return this.depthTextureOpaque;
  }

  private getTransparentDepthTexture() {
    return this.depthTextureTransparent;
  }

  private updatePackedDepth() {
    ValueCell.updateIfChanged(this.renderable.values.dPackedDepth, this.packedDepth);
  }

  /**
   * The targets of the frame at `ssaoScale`: `ceil(width · scale)` texels a side, each `1 / scale` pixels exactly (the
   * last in part), so that a tile's texels are the whole frame's; the passes map by the frame's size in texels
   * (`width · scale`, the SSAO pass's `uTexSize`), not the targets'
   */
  private defineTargets() {
    const [w, h] = this.texSize;
    const gw = w * this.ssaoScale;
    const gh = h * this.ssaoScale;
    const sw = Math.max(1, Math.ceil(gw));
    const sh = Math.max(1, Math.ceil(gh));
    this.ssaoDepthTexture.define(sw, sh);
    this.ssaoDepthTransparentTexture.define(sw, sh);
    this.depthBlurProxyTexture.define(sw, sh);

    this.updateLevels(gw, gh);

    ValueCell.update(this.renderable.values.uTexSize, Vec2.set(this.renderable.values.uTexSize.ref.value, gw, gh));
    for (const { values } of [this.blurFirstPassRenderable, this.blurSecondPassRenderable]) {
      ValueCell.update(values.uTexSize, Vec2.set(values.uTexSize.ref.value, sw, sh));
      ValueCell.update(values.uGridSize, Vec2.set(values.uGridSize.ref.value, gw, gh));
    }
  }

  /** the levels the samples can read (`getLevelsInReach`): the ones built and the shader's last */
  private levelsInReach = MaxDepthLevels;

  /** the levels of a pass of `gw` × `gh` texels (fractional at the far edges), their rectangles in the atlases */
  private updateLevels(gw: number, gh: number) {
    this.levels.setSize(gw, gh);
    this.levelsTransparent.setSize(gw, gh);
    const v = this.renderable.values;
    setLevelRects(v.uLevelRects, this.levels.layout);
    ValueCell.updateIfChanged(v.uLevelCount, Math.min(this.levels.count, this.levelsInReach));
    ValueCell.update(
      v.uLevelsSize,
      Vec2.set(v.uLevelsSize.ref.value, this.levels.layout.width, this.levels.layout.height),
    );
  }

  constructor(
    targets: PassTargets,
    width: number,
    height: number,
    packedDepth: boolean,
    depthTextureOpaque: Texture,
    depthTextureTransparent: Texture,
  ) {
    const graphics = (this.graphics = targets.graphics);
    const { floatRenderTarget } = graphics.capabilities;

    this.packedDepth = packedDepth;
    this.packedDepthLevels = packedDepth || !floatRenderTarget;

    this.depthTextureOpaque = depthTextureOpaque;
    this.depthTextureTransparent = depthTextureTransparent;

    this.nSamples = 1;
    this.ssaoScale = this.calcSsaoScale(this.resolutionScale);
    this.texSize = [width, height];

    const sw = Math.max(1, Math.ceil(width * this.ssaoScale));
    const sh = Math.max(1, Math.ceil(height * this.ssaoScale));

    // a target's texels from its bottom-left on WebGL: the levels' rows too
    const fromBottom = graphics.capabilities.backend !== 'webgpu';
    const depthTexture = this.getDepthTexture();
    this.levels = new DepthLevels(targets, this.packedDepthLevels, this.packedDepthLevels && !packedDepth, fromBottom);
    const transparentDepthTexture = this.getTransparentDepthTexture();
    this.levelsTransparent = new DepthLevels(targets, true, false, fromBottom);

    this.ssaoDepthTexture = targets.texture('image-uint8', 'rgba', 'ubyte', 'linear');
    this.ssaoDepthTexture.define(sw, sh);
    this.ssaoTarget = createRenderPassAttachments(graphics.resources, [this.ssaoDepthTexture]);

    this.ssaoDepthTransparentTexture = targets.texture('image-uint8', 'rgba', 'ubyte', 'linear');
    this.ssaoDepthTransparentTexture.define(sw, sh);
    this.ssaoTransparentTarget = createRenderPassAttachments(graphics.resources, [this.ssaoDepthTransparentTexture]);

    this.depthBlurProxyTexture = targets.texture('image-uint8', 'rgba', 'ubyte', 'linear');
    this.depthBlurProxyTexture.define(sw, sh);
    this.blurTarget = createRenderPassAttachments(graphics.resources, [this.depthBlurProxyTexture]);

    this.renderable = getSsaoRenderable(
      graphics,
      depthTexture,
      this.levels.texture,
      transparentDepthTexture,
      this.levelsTransparent.texture,
      this.packedDepthLevels,
    );
    this.blurFirstPassRenderable = getSsaoBlurRenderable(graphics, this.ssaoDepthTransparentTexture, 'horizontal');
    this.blurSecondPassRenderable = getSsaoBlurRenderable(graphics, this.depthBlurProxyTexture, 'vertical');

    this.updatePackedDepth();
    this.renderable.update();

    // the sizes of the level copies, the passes and the blur as after any resize (the renderables above take the sizes
    // of their inputs)
    this.texSize = [0, 0];
    this.setSize(width, height);
  }

  /** Frees its programs, the targets and textures it made (not the depths it reads) */
  dispose() {
    this.renderable.dispose();
    this.blurFirstPassRenderable.dispose();
    this.blurSecondPassRenderable.dispose();
    this.levels.destroy();
    this.levelsTransparent.destroy();
    for (const attachments of [this.ssaoTarget, this.ssaoTransparentTarget, this.blurTarget]) attachments.destroy();
    this.ssaoDepthTexture.destroy();
    this.ssaoDepthTransparentTexture.destroy();
    this.depthBlurProxyTexture.destroy();
  }

  getByteCount() {
    return (
      this.levels.getByteCount() +
      this.levelsTransparent.getByteCount() +
      this.ssaoDepthTexture.getByteCount() +
      this.ssaoDepthTransparentTexture.getByteCount() +
      this.depthBlurProxyTexture.getByteCount()
    );
  }

  setSize(width: number, height: number) {
    const [w, h] = this.texSize;
    const ssaoScale = this.calcSsaoScale(this.resolutionScale);
    if (width !== w || height !== h || this.ssaoScale !== ssaoScale) {
      this.texSize.splice(0, 2, width, height);
      this.ssaoScale = ssaoScale;
      this.defineTargets();

      const depthTexture = this.getDepthTexture();
      const transparentDepthTexture = this.getTransparentDepthTexture();

      ValueCell.update(this.renderable.values.tDepth, depthTexture);
      ValueCell.update(this.renderable.values.tDepthTransparent, transparentDepthTexture);

      this.renderable.update();
    }
  }

  update(camera: ICamera, scene: Scene, props: SsaoProps, illuminationMode = false) {
    let needsUpdateSsao = false;
    let needsUpdateSsaoBlur = false;

    const orthographic = camera.state.mode === 'orthographic' ? 1 : 0;

    const [w, h] = this.texSize;
    const v = camera.viewport;

    // onto the target, not onto the view's part of it: the shaders go by the target's uv (graphics spec, effects.md §5)
    const projection = getTargetProjection(this.renderable.values.uProjection.ref.value, camera.projection, v, w, h);
    const invProjection = Mat4.invert(this.invProjection, projection);
    ValueCell.update(this.renderable.values.uProjection, projection);
    ValueCell.update(this.renderable.values.uInvProjection, invProjection);
    ValueCell.updateIfChanged(this.renderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(this.renderable.values.uFar, camera.far);

    // the viewport's texels, in the frame's uv (the pass's) and in the target's (the blur's)
    const s = this.ssaoScale;
    const x0 = Math.floor(v.x * s);
    const y0 = Math.floor(v.y * s);
    const x1 = Math.ceil((v.x + v.width) * s);
    const y1 = Math.ceil((v.y + v.height) * s);
    const b = this.renderable.values.uBounds;
    ValueCell.update(b, Vec4.set(b.ref.value, x0 / (w * s), y0 / (h * s), x1 / (w * s), y1 / (h * s)));
    for (const { values } of [this.blurFirstPassRenderable, this.blurSecondPassRenderable]) {
      const [sw, sh] = values.uTexSize.ref.value;
      ValueCell.update(values.uBounds, Vec4.set(values.uBounds.ref.value, x0 / sw, y0 / sh, x1 / sw, y1 / sh));
    }

    // a tile's offset in its frame from the frame's bottom-left (the crop's is from its top-left), in SSAO texels:
    // whole where the tile's origin is a multiple of the texel (rounded otherwise); rows from the target's bottom
    // where its texels start at its top (WebGPU): the frame's last row in part, so up
    const crop = camera.crop;
    const fo = this.renderable.values.uFrameOffset.ref.value;
    const fx = crop?.enabled ? Math.round(crop.offsetX * s) : 0;
    const fy = crop?.enabled ? Math.ceil((crop.fullHeight - crop.offsetY - v.height) * s) : 0;
    if (fo[0] !== fx || fo[1] !== fy) ValueCell.update(this.renderable.values.uFrameOffset, Vec2.set(fo, fx, fy));
    ValueCell.updateIfChanged(this.renderable.values.uSampleShift, (s - 1) / 2);

    // the levels' cells the frame's (`DepthLevels.plan`): the tile's offset from the target's first texel (its top-left
    // on WebGPU, else bottom-left), whole texels (the tiles aligned to them, `ImagePass.tileAlign`); the cells whole
    // within the frame and its band, as the whole render's
    const ox = crop?.enabled ? Math.round(crop.offsetX * s) : 0;
    const oy = crop?.enabled
      ? Math.round(
          (this.graphics.capabilities.backend === 'webgpu' ? crop.offsetY : crop.fullHeight - crop.offsetY - v.height) *
            s,
        )
      : 0;
    Vec2.set(this.levelOffset, ox, oy);
    const lo = this.renderable.values.uLevelOffset.ref.value;
    if (lo[0] !== ox || lo[1] !== oy) ValueCell.update(this.renderable.values.uLevelOffset, Vec2.set(lo, ox, oy));
    const band = crop?.enabled ? (crop.band ?? 0) * s : 0;
    const lb = this.renderable.values.uLevelBounds;
    if (crop?.enabled) {
      ValueCell.update(lb, Vec4.set(lb.ref.value, -band, -band, crop.fullWidth * s + band, crop.fullHeight * s + band));
    } else {
      ValueCell.update(lb, Vec4.set(lb.ref.value, 0, 0, w * s, h * s));
    }

    // a tile's samples past it read the frame's context (`FrameContext`), the frame in the tile's uv
    const context = crop?.enabled && this.frameContext?.rendered ? this.frameContext : undefined;
    if (this.renderable.values.dFrameContext.ref.value !== !!context) {
      needsUpdateSsao = true;
      ValueCell.update(this.renderable.values.dFrameContext, !!context);
    }
    if (context && crop) {
      if (this.renderable.values.tContextDepth.ref.value !== context.depth) {
        needsUpdateSsao = true;
        ValueCell.update(this.renderable.values.tContextDepth, context.depth);
      }
      if (this.renderable.values.tContextDepthTransparent.ref.value !== context.depthTransparent) {
        needsUpdateSsao = true;
        ValueCell.update(this.renderable.values.tContextDepthTransparent, context.depthTransparent);
      }
      if (this.renderable.values.tContextLevels.ref.value !== context.levels.texture) {
        needsUpdateSsao = true;
        ValueCell.update(this.renderable.values.tContextLevels, context.levels.texture);
      }
      if (this.renderable.values.tContextLevelsTransparent.ref.value !== context.levelsTransparent.texture) {
        needsUpdateSsao = true;
        ValueCell.update(this.renderable.values.tContextLevelsTransparent, context.levelsTransparent.texture);
      }
      const cv = this.renderable.values;
      setLevelRects(cv.uContextLevelRects, context.levels.layout);
      ValueCell.updateIfChanged(cv.uContextLevelCount, context.levels.count);
      const { width: lw, height: lh } = context.levels.layout;
      ValueCell.update(cv.uContextLevelsSize, Vec2.set(cv.uContextLevelsSize.ref.value, lw, lh));
      ValueCell.update(cv.uContextSize, Vec2.set(cv.uContextSize.ref.value, context.width, context.height));
      ValueCell.update(cv.uContextUv, Vec4.set(cv.uContextUv.ref.value, ...context.cellUv));
      // a level j texel is 2^j / s frame pixels, a context level c one 2^c / scale: c = j + log2(scale / s)
      ValueCell.updateIfChanged(cv.uContextLevelShift, Math.round(Math.log2(context.scale / s)));
      const fb = this.renderable.values.uFrameBounds;
      ValueCell.update(fb, setFrameBounds(fb.ref.value, crop, w, h));
      // the samples clamped to the frame and its guard band (the context's, or the image's rendered past the frame's
      // edges: `Camera.Crop`'s band), past the tile read from the context
      const rb = this.renderable.values.uReadBounds;
      ValueCell.update(rb, setFrameBounds(rb.ref.value, crop, w, h, Math.max(context.guard, crop.band ?? 0)));
    }

    ValueCell.updateIfChanged(this.blurFirstPassRenderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(this.blurSecondPassRenderable.values.uNear, camera.near);

    ValueCell.updateIfChanged(this.blurFirstPassRenderable.values.uFar, camera.far);
    ValueCell.updateIfChanged(this.blurSecondPassRenderable.values.uFar, camera.far);

    ValueCell.update(this.blurFirstPassRenderable.values.uInvProjection, invProjection);
    ValueCell.update(this.blurSecondPassRenderable.values.uInvProjection, invProjection);

    ValueCell.update(this.blurFirstPassRenderable.values.uBlurDepthBias, props.blurDepthBias * camera.scale);
    ValueCell.update(this.blurSecondPassRenderable.values.uBlurDepthBias, props.blurDepthBias * camera.scale);
    this.blur = props.blurDepthBias > 0;

    if (this.blurFirstPassRenderable.values.dOrthographic.ref.value !== orthographic) {
      needsUpdateSsaoBlur = true;
      ValueCell.update(this.blurFirstPassRenderable.values.dOrthographic, orthographic);
      ValueCell.update(this.blurSecondPassRenderable.values.dOrthographic, orthographic);
    }

    const includeTransparent = SsaoPass.isTransparentEnabled(scene, props);
    if (this.renderable.values.dIncludeTransparent.ref.value !== includeTransparent) {
      needsUpdateSsao = true;

      ValueCell.update(this.renderable.values.dIncludeTransparent, includeTransparent);
    }

    if (this.renderable.values.dIllumination.ref.value !== illuminationMode) {
      needsUpdateSsao = true;

      ValueCell.update(this.renderable.values.dIllumination, illuminationMode);
    }

    if (this.nSamples !== Math.min(props.samples, MaxSamples)) {
      needsUpdateSsao = true;

      this.nSamples = Math.min(props.samples, MaxSamples);
      this.samplesKernel = this.kernel;
      ValueCell.update(this.renderable.values.uSamples, getSamples(this.nSamples, this.kernel));
      ValueCell.updateIfChanged(this.renderable.values.dNSamples, this.nSamples);
    } else if (this.samplesKernel !== this.kernel) {
      // a uniform: no new program
      this.samplesKernel = this.kernel;
      ValueCell.update(this.renderable.values.uSamples, getSamples(this.nSamples, this.kernel));
    }

    const multiScale = props.multiScale.name === 'on';
    if (this.renderable.values.dMultiScale.ref.value !== multiScale) {
      needsUpdateSsao = true;

      ValueCell.update(this.renderable.values.dMultiScale, multiScale);
    }

    if (!multiScale) {
      ValueCell.updateIfChanged(this.renderable.values.uRadius, props.distance * camera.scale);
    }
    ValueCell.updateIfChanged(this.renderable.values.uBias, props.bias);
    ValueCell.updateIfChanged(this.renderable.values.uSampleBias, SampleBias * camera.scale);

    this.resolutionScale = props.resolutionScale;
    const ssaoScale = this.calcSsaoScale(props.resolutionScale);
    if (this.ssaoScale !== ssaoScale) {
      needsUpdateSsao = true;

      this.ssaoScale = ssaoScale;
      this.defineTargets();

      const depthTexture = this.getDepthTexture();
      ValueCell.update(this.renderable.values.tDepth, depthTexture);
      this.updatePackedDepth();
      ValueCell.update(this.renderable.values.tDepthTransparent, this.getTransparentDepthTexture());
    }

    // the multi-scale thresholds count CSS pixels of the canvas, the pass's pixel size is an SSAO texel's: by the
    // texels per drawing buffer pixel, the pixel ratio and the screen scale, so that the levels depend neither on the
    // SSAO resolution, the pixel ratio nor an image's size (down to 0.5 texels per CSS pixel, the default at a pixel
    // ratio of 1; below it `NearTexels` raises the near end)
    // the frame the field of view spans (`Camera.getFrame`), not the drawn part of a crop: the pixel sizes are the
    // projection's, of the frame
    const { texelsPerCssPixel, frameCssHeight } = getCssPixels(
      this.renderable.values.uTexSize.ref.value[1],
      h,
      Camera.getFrame(tmpFrame, camera).height,
      this.graphics.pixelRatio,
      this.screenScale,
    );
    ValueCell.updateIfChanged(this.renderable.values.uPixelScale, texelsPerCssPixel);

    // the levels of the depth pyramid in reach of the kernel: the others are not built (multi-scale: its radii follow
    // the size on screen, every level in reach)
    this.levelsInReach = multiScale
      ? MaxDepthLevels
      : getLevelsInReach(
          camera.projection,
          camera.near,
          props.distance * camera.scale,
          v.width * this.ssaoScale,
          v.height * this.ssaoScale,
          MaxDepthLevels,
        );
    ValueCell.updateIfChanged(this.renderable.values.uLevelCount, Math.min(this.levels.count, this.levelsInReach));

    if (props.multiScale.name === 'on') {
      const mp = getMultiScaleProps(props.multiScale.params);
      const levelCount = getLevelCount(mp.reach, mp.spacing);
      if (this.renderable.values.dLevels.ref.value !== levelCount) {
        needsUpdateSsao = true;

        ValueCell.update(this.renderable.values.dLevels, levelCount);
      }
      ValueCell.updateIfChanged(this.renderable.values.uBaseRadius, mp.baseDistance * camera.scale);
      ValueCell.updateIfChanged(this.renderable.values.uSpacing, mp.spacing);

      const levelWindow = getLevelWindow(mp.reach, mp.spacing, texelsPerCssPixel, frameCssHeight);
      ValueCell.updateIfChanged(this.renderable.values.uNearThreshold, levelWindow.near);
      ValueCell.updateIfChanged(this.renderable.values.uFarThreshold, levelWindow.far);
    }

    // multi-scale levels are chosen by their size on screen, so is the blur: its taps within a size on screen
    // (`BlurMaxCssPixels`), not within a view space distance, and a depth bias that grows on sloped surfaces (to about
    // 63°) rather than a fixed one (far away a pixel is wider than it)
    const blurMaxDistance = multiScale ? MaxBlurBound : BlurMaxDistance;
    const blurMaxTexels = multiScale ? Math.max(BlurMinTexels, BlurMaxCssPixels * texelsPerCssPixel) : MaxBlurBound;
    const blurDepthSlope = multiScale ? 2 : 0;
    // its size in heights of the frame (`Camera.getFrame`: a tile's whole frame), in the pass's texels
    const blurTexels = getSsaoBlurTexels(props.blurReach, Camera.getFrame(tmpFrame, camera).height, this.ssaoScale);
    ValueCell.updateIfChanged(this.blurFirstPassRenderable.values.uBlurTexels, blurTexels);
    ValueCell.updateIfChanged(this.blurSecondPassRenderable.values.uBlurTexels, blurTexels);
    updateBlurBounds(this.blurFirstPassRenderable.values, blurMaxDistance, blurMaxTexels, blurDepthSlope);
    updateBlurBounds(this.blurSecondPassRenderable.values, blurMaxDistance, blurMaxTexels, blurDepthSlope);

    if (needsUpdateSsao) {
      this.renderable.update();
    }

    if (needsUpdateSsaoBlur) {
      this.blurFirstPassRenderable.update();
      this.blurSecondPassRenderable.update();
    }
  }

  render(b: PassBuilder, camera: ICamera) {
    const { graphics } = this;
    const timing = isTimingMode && b.drawing;
    if (timing) graphics.timer.group('SSAO.render');

    const { x, y, width, height } = camera.viewport;
    const state = RenderState.Default;

    const includeTransparent = this.renderable.values.dIncludeTransparent.ref.value;

    // the camera viewport scaled to a target, its pixels covered and never beyond the target: Safari rejects viewports
    // past the attachment (Chrome crops them)
    const setScaledViewport = (scale: number, target: { getWidth(): number; getHeight(): number }) => {
      const x0 = Math.floor(x * scale);
      const y0 = Math.floor(y * scale);
      const x1 = Math.min(Math.ceil((x + width) * scale), target.getWidth());
      const y1 = Math.min(Math.ceil((y + height) * scale), target.getHeight());
      graphics.setViewport(x0, y0, x1 - x0, y1 - y0);
      graphics.setScissor(x0, y0, x1 - x0, y1 - y0);
    };

    if (b.drawing) setScaledViewport(this.ssaoScale, this.ssaoDepthTexture);

    // the depth pyramids (`DepthLevels`) the far samples read, the viewports their levels'
    if (timing) graphics.timer.group('SSAO.levels');
    this.levels.plan(b, this.getDepthTexture(), this.levelOffset, 1 / this.ssaoScale, this.levelsInReach);
    if (includeTransparent)
      this.levelsTransparent.plan(
        b,
        this.getTransparentDepthTexture(),
        this.levelOffset,
        1 / this.ssaoScale,
        this.levelsInReach,
      );
    if (timing) graphics.timer.groupEnd('SSAO.levels');

    // restore full-scale viewport for SSAO + blur passes
    if (b.drawing) setScaledViewport(this.ssaoScale, this.ssaoDepthTexture);

    ValueCell.update(this.renderable.values.uTransparencyFlag, 0);
    b.begin(this.ssaoTarget, { label: 'ssao' });
    b.quad(this.renderable, state);

    if (this.blur) {
      if (timing) graphics.timer.group('SSAO.blurOpaque');
      ValueCell.update(this.blurFirstPassRenderable.values.tSsaoDepth, this.ssaoDepthTexture);
      this.blurFirstPassRenderable.update();
      b.begin(this.blurTarget, { label: 'ssao blur' });
      b.quad(this.blurFirstPassRenderable, state);

      b.begin(this.ssaoTarget, { label: 'ssao blur' });
      b.quad(this.blurSecondPassRenderable, state);
      if (timing) graphics.timer.groupEnd('SSAO.blurOpaque');
    }
    if (includeTransparent) {
      ValueCell.update(this.renderable.values.uTransparencyFlag, 1);
      b.begin(this.ssaoTransparentTarget, { label: 'ssao transparent' });
      b.quad(this.renderable, state);

      if (this.blur) {
        if (timing) graphics.timer.group('SSAO.blurTransparent ');
        ValueCell.update(this.blurFirstPassRenderable.values.tSsaoDepth, this.ssaoDepthTransparentTexture);
        this.blurFirstPassRenderable.update();
        b.begin(this.blurTarget, { label: 'ssao blur transparent' });
        b.quad(this.blurFirstPassRenderable, state);

        b.begin(this.ssaoTransparentTarget, { label: 'ssao blur transparent' });
        b.quad(this.blurSecondPassRenderable, state);
        if (timing) graphics.timer.groupEnd('SSAO.blurTransparent ');
      }
    }
    if (timing) graphics.timer.groupEnd('SSAO.render');
  }
}

export const SsaoSchema = {
  ...QuadSchema,
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  /** the depth pyramid (`DepthLevels`) the far samples read: level j (1 ..) at `uLevelRects[j - 1]`, in its texels */
  tDepthLevels: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uLevelRects: UniformSpec('v4[]', undefined, undefined, MaxDepthLevels),
  uLevelCount: UniformSpec('i'),
  uLevelsSize: UniformSpec('v2'),
  /**
   * the target's first texel in the frame, in its texels (whole: a tile's offset, from the target's first texel: its
   * top-left on WebGPU, else bottom-left; none untiled): the levels' cells the frame's (`DepthLevels.plan`)
   */
  uLevelOffset: UniformSpec('v2'),
  /** the frame and its band in the pass's texels, as `uLevelOffset` counts them: the levels' cells whole within it */
  uLevelBounds: UniformSpec('v4'),
  dPackedDepth: DefineSpec('boolean'),
  dPackedDepthLevels: DefineSpec('boolean'),

  dIllumination: DefineSpec('boolean'),
  uTransparencyFlag: UniformSpec('i'),
  dIncludeTransparent: DefineSpec('boolean'),
  tDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tDepthLevelsTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),

  uSamples: UniformSpec('v3[]', undefined, undefined, MaxSamples, 'dNSamples'),
  dNSamples: DefineSpec('number'),

  uProjection: { ...UniformSpec('m4'), depthRange: 'projection' as const },
  uInvProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the near and far plane, for the linear depth of the output */
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),

  /**
   * the frame's size in SSAO texels (its size times the scale, fractional at the far edges: `SsaoPass.defineTargets`):
   * a fragment's uv in the frame is its coordinates over it
   */
  uTexSize: UniformSpec('v2'),
  /**
   * what a texel's coordinates from the target's bottom-left add to be the frame's, in SSAO texels (0 but in a tile of
   * an image, `Camera.Crop`): the kernel's rotation is the frame's, a tile rotates as the whole frame
   */
  uFrameOffset: UniformSpec('v2'),
  /**
   * what a texel's center adds to be at the center of the first full-resolution pixel it covers, in SSAO texels
   * (`(scale - 1) / 2`): at a reduced scale the center falls between pixels, the pixel read there decided by
   * rounding, which a tile's size changes
   */
  uSampleShift: UniformSpec('f'),

  uRadius: UniformSpec('f'),
  uBias: UniformSpec('f'),
  /** how far in front of a sample a surface is to occlude it (view space, `SampleBias` at the camera's scale) */
  uSampleBias: UniformSpec('f'),

  dMultiScale: DefineSpec('boolean'),
  /** the levels a pixel runs (`getLevelCount`), of the lattice `uBaseRadius * 2^(k * uSpacing)` */
  dLevels: DefineSpec('number'),
  uBaseRadius: UniformSpec('f'),
  uSpacing: UniformSpec('f'),
  /** the window of the levels' sizes on screen, in CSS pixels (`getLevelWindow`) */
  uNearThreshold: UniformSpec('f'),
  uFarThreshold: UniformSpec('f'),
  /** SSAO texels per CSS pixel */
  uPixelScale: UniformSpec('f'),

  /**
   * the context of a tiled image (`FrameContext`): a sample outside the tile (`uBounds`) and inside the frame
   * (`uFrameBounds`) reads its depths, at the frame's uv
   */
  dFrameContext: DefineSpec('boolean'),
  tContextDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tContextDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  /** the frame in the tile's uv, as `uBounds` (a sample is clamped to it) */
  uFrameBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the frame and its guard band (`FrameContext.guard`) in the tile's uv: a sample is clamped to it */
  uReadBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the context's pyramid, as `tDepthLevels`; its level 0 `tContextDepth` */
  tContextLevels: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tContextLevelsTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uContextLevelRects: UniformSpec('v4[]', undefined, undefined, MaxDepthLevels),
  uContextLevelCount: UniformSpec('i'),
  uContextLevelsSize: UniformSpec('v2'),
  /** the context's size, in its texels */
  uContextSize: UniformSpec('v2'),
  /** what the frame's uv maps to the context's cells by: `uv * xy + zw` (`FrameContext.cellUv`) */
  uContextUv: UniformSpec('v4'),
  /** the context's level of the pass's level j: j + `uContextLevelShift` (its texel as wide in the frame) */
  uContextLevelShift: UniformSpec('i'),
};
export const SsaoShaderCode = ShaderCode('ssao');

/** `cell` (`uLevelRects`) the rectangles of `layout`'s levels, updated where they changed */
function setLevelRects(cell: ValueCell<number[]>, layout: DepthLevelLayout) {
  const a = cell.ref.value;
  let changed = false;
  for (let i = 0; i < MaxDepthLevels; ++i) {
    const r = layout.rects[i];
    for (let k = 0; k < 4; ++k) {
      const v = r ? r[k] : 0;
      if (a[i * 4 + k] !== v) {
        a[i * 4 + k] = v;
        changed = true;
      }
    }
  }
  if (changed) ValueCell.update(cell, a);
}

type SsaoRenderable = ComputeRenderable<Values<typeof SsaoSchema>>;

function getSsaoRenderable(
  ctx: GraphicsContext,
  depthTexture: Texture,
  depthLevelsTexture: Texture,
  transparentDepthTexture: Texture,
  transparentDepthLevelsTexture: Texture,
  packedDepthLevels: boolean,
): SsaoRenderable {
  const drawingBufferSize = ctx.getDrawingBufferSize();
  const values: Values<typeof SsaoSchema> = {
    ...QuadValues,
    tDepth: ValueCell.create(depthTexture),
    tDepthLevels: ValueCell.create(depthLevelsTexture),
    uLevelRects: ValueCell.create(new Array(MaxDepthLevels * 4).fill(0)),
    uLevelCount: ValueCell.create(0),
    uLevelsSize: ValueCell.create(Vec2.create(1, 1)),
    uLevelOffset: ValueCell.create(Vec2()),
    uLevelBounds: ValueCell.create(Vec4()),
    dPackedDepth: ValueCell.create(false),
    dPackedDepthLevels: ValueCell.create(packedDepthLevels),

    dIllumination: ValueCell.create(false),
    dIncludeTransparent: ValueCell.create(true),
    uTransparencyFlag: ValueCell.create(0),
    tDepthTransparent: ValueCell.create(transparentDepthTexture),
    tDepthLevelsTransparent: ValueCell.create(transparentDepthLevelsTexture),

    uSamples: ValueCell.create(getSamples(32)),
    dNSamples: ValueCell.create(32),

    uProjection: ValueCell.create(Mat4.identity()),
    uInvProjection: ValueCell.create(Mat4.identity()),
    uBounds: ValueCell.create(Vec4()),

    uTexSize: ValueCell.create(Vec2.create(drawingBufferSize.width, drawingBufferSize.height)),
    uFrameOffset: ValueCell.create(Vec2()),
    uSampleShift: ValueCell.create(0),

    uRadius: ValueCell.create(Math.pow(2, 5)),
    uBias: ValueCell.create(0.8),
    uSampleBias: ValueCell.create(SampleBias),

    dMultiScale: ValueCell.create(false),
    dLevels: ValueCell.create(4),
    uBaseRadius: ValueCell.create(4),
    uSpacing: ValueCell.create(3),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uNearThreshold: ValueCell.create(NearCssPixels),
    uFarThreshold: ValueCell.create(3000),
    uPixelScale: ValueCell.create(1),

    dFrameContext: ValueCell.create(false),
    tContextDepth: ValueCell.create(depthLevelsTexture),
    tContextDepthTransparent: ValueCell.create(transparentDepthLevelsTexture),
    uFrameBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uReadBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    tContextLevels: ValueCell.create(depthLevelsTexture),
    tContextLevelsTransparent: ValueCell.create(transparentDepthLevelsTexture),
    uContextLevelRects: ValueCell.create(new Array(MaxDepthLevels * 4).fill(0)),
    uContextLevelCount: ValueCell.create(0),
    uContextLevelsSize: ValueCell.create(Vec2.create(1, 1)),
    uContextSize: ValueCell.create(Vec2.create(1, 1)),
    uContextUv: ValueCell.create(Vec4.create(1, 1, 0, 0)),
    uContextLevelShift: ValueCell.create(0),
  };

  const schema = { ...SsaoSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', SsaoShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

export const SsaoBlurSchema = {
  ...QuadSchema,
  tSsaoDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  /** the target's size; `uBounds` in its uv */
  uTexSize: UniformSpec('v2'),
  /** the frame's size in texels (`SsaoPass.defineTargets`): a texel's size in the frame */
  uGridSize: UniformSpec('v2'),

  /**
   * the blur's taps a side, a Gaussian of a third of its size (`getSsaoBlurTexels`, at most `MaxBlurReach`: the
   * shaders' loop's bound); a uniform, not a define: it follows the frame's height, and a resize recompiles nothing
   */
  uBlurTexels: UniformSpec('i'),
  uBlurDepthBias: UniformSpec('f'),
  /** view space distance of the taps beyond the nearest, see `BlurMaxDistance` */
  uBlurMaxDistance: UniformSpec('f'),
  /** the taps' distance in texels beyond the nearest */
  uBlurMaxTexels: UniformSpec('f'),
  /** the depth bias of a tap at least this times its distance (view space), 0 for the bias alone */
  uBlurDepthSlope: UniformSpec('f'),

  uBlurDirectionX: UniformSpec('f'),
  uBlurDirectionY: UniformSpec('f'),

  uInvProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  dOrthographic: DefineSpec('number'),
};
export const SsaoBlurShaderCode = ShaderCode('ssao_blur');

type SsaoBlurRenderable = ComputeRenderable<Values<typeof SsaoBlurSchema>>;

function getSsaoBlurRenderable(
  ctx: GraphicsContext,
  ssaoDepthTexture: Texture,
  direction: 'horizontal' | 'vertical',
): SsaoBlurRenderable {
  const values: Values<typeof SsaoBlurSchema> = {
    ...QuadValues,
    tSsaoDepth: ValueCell.create(ssaoDepthTexture),
    uTexSize: ValueCell.create(Vec2.create(ssaoDepthTexture.getWidth(), ssaoDepthTexture.getHeight())),
    uGridSize: ValueCell.create(Vec2.create(ssaoDepthTexture.getWidth(), ssaoDepthTexture.getHeight())),

    uBlurTexels: ValueCell.create(7),
    uBlurDepthBias: ValueCell.create(0.5),
    uBlurMaxDistance: ValueCell.create(BlurMaxDistance),
    uBlurMaxTexels: ValueCell.create(MaxBlurBound),
    uBlurDepthSlope: ValueCell.create(0),

    uBlurDirectionX: ValueCell.create(direction === 'horizontal' ? 1 : 0),
    uBlurDirectionY: ValueCell.create(direction === 'vertical' ? 1 : 0),

    uInvProjection: ValueCell.create(Mat4.identity()),
    uNear: ValueCell.create(0.0),
    uFar: ValueCell.create(10000.0),
    uBounds: ValueCell.create(Vec4()),
    dOrthographic: ValueCell.create(0),
  };

  const schema = { ...SsaoBlurSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', SsaoBlurShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

function updateBlurBounds(
  values: Values<typeof SsaoBlurSchema>,
  maxDistance: number,
  maxTexels: number,
  slope: number,
) {
  ValueCell.updateIfChanged(values.uBlurMaxDistance, maxDistance);
  ValueCell.updateIfChanged(values.uBlurMaxTexels, maxTexels);
  ValueCell.updateIfChanged(values.uBlurDepthSlope, slope);
}

const pcg = new PCG();
function getRandomHemisphereVector(): Vec3 {
  const v = Vec3();
  while (true) {
    const x = pcg.float() * 2 - 1;
    const y = pcg.float() * 2 - 1;
    if (x * x + y * y < 1) {
      const z = 2 * Math.sqrt(1 - x * x - y * y) * (pcg.float() < 0.5 ? -1 : 1);
      Vec3.set(v, x, y, z);
      Vec3.normalize(v, v);
      Vec3.scale(v, v, pcg.float());
      break;
    }
  }
  if (v[2] < 0) v[2] = -v[2];
  return v;
}

/**
 * `out` grown to `count` vectors, each the farthest from the ones before it of some candidates: how many by the
 * vector's place, not by `count`, so that the vectors are the same in whatever steps they are asked for
 */
function generateBlueNoiseVectors(count: number, out: Vec3[]) {
  if (out.length >= count) return out;
  if (out.length === 0) out.push(getRandomHemisphereVector());

  for (let i = out.length; i < count; i++) {
    const candidateCount = Math.max(10, Math.min(30, Math.floor((i + 1) / 10)));
    let bestCandidate: Vec3;
    let bestDistance = -1;

    for (let j = 0; j < candidateCount; j++) {
      const candidate = getRandomHemisphereVector();

      let minDistance = Infinity;
      for (const existingVector of out) {
        const distance = Vec3.distance(candidate, existingVector);
        minDistance = Math.min(minDistance, distance);
      }

      if (minDistance > bestDistance) {
        bestDistance = minDistance;
        bestCandidate = candidate;
      }
    }

    out.push(bestCandidate!);
  }

  return out;
}

let _RandomHemisphereVectors: Vec3[] = [];
function getRandomHemisphereVectors(count: number): Vec3[] {
  if (_RandomHemisphereVectors.length < count) {
    _RandomHemisphereVectors = generateBlueNoiseVectors(count, _RandomHemisphereVectors);
  }
  return _RandomHemisphereVectors;
}

/** the golden ratio's fraction: its multiples are spread evenly over a turn, however many */
const GoldenFraction = 0.6180339887498949;

/**
 * The kernel `kernel` of `nSamples`, 0 the one a frame alone samples with. Another is other vectors of the blue noise
 * (the next `nSamples` of `MaxSamples`, around), turned about the normal: the shader turns the kernel by a sixteenth
 * of a turn a pixel (`getKernelRotation`), so a kernel is turned by a whole number of sixteenths (7 a kernel: every
 * pixel takes every angle in 16) and a fraction of one (the golden one: the angles of the kernels never line up).
 */
function getSamples(nSamples: number, kernel = 0): number[] {
  // a multi-sample asks for its kernel every frame
  const key = kernel * (MaxSamples + 1) + nSamples;
  let samples = _Samples.get(key);
  if (samples === undefined) {
    if (_Samples.size >= MaxKernels) _Samples.clear();
    samples = createSamples(nSamples, kernel);
    _Samples.set(key, samples);
  }
  return samples;
}

/** the kernels kept (`getSamples`): the multi-samples of a frame at a few sample counts */
const MaxKernels = 256;
const _Samples = new Map<number, number[]>();

function createSamples(nSamples: number, kernel: number): number[] {
  const rhv = getRandomHemisphereVectors(kernel === 0 ? nSamples : MaxSamples);
  const turn = (((kernel * 7) % 16) + ((kernel * GoldenFraction) % 1)) / 16;
  const c = Math.cos(2 * Math.PI * turn);
  const s = Math.sin(2 * Math.PI * turn);
  const samples = [];
  for (let i = 0; i < nSamples; i++) {
    let scale = (i * i + 2.0 * i + 1) / (nSamples * nSamples);
    scale = 0.1 + scale * (1.0 - 0.1);

    const v = rhv[(kernel * nSamples + i) % rhv.length];
    samples.push((v[0] * c - v[1] * s) * scale);
    samples.push((v[0] * s + v[1] * c) * scale);
    samples.push(v[2] * scale);
  }

  return samples;
}
