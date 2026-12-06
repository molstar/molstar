/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import type { PassBuilder } from './pass-builder.js';
import { ImageTiles } from './image-tiles.js';
import { type CopyRenderable, createCopyRenderable, QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { TextureSpec, type Values, UniformSpec, DefineSpec } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { Texture } from '@molstar/graphics/gl/texture';
import { ValueCell } from '@molstar/core/util';
import { createComputeRenderable, type ComputeRenderable } from '@molstar/graphics/gl/renderable';
import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { Camera, type ICamera } from '../camera.js';
import { Viewport } from '../camera/util.js';
import type { Scene } from '@molstar/graphics/gl/scene';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import { isTimingMode } from '@molstar/core/util/debug';
import type { PostprocessingProps } from './postprocessing.js';
import { PCG } from '@molstar/core/data/util/hash-functions';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PassTargets } from './pass-targets.js';
import type { FrameContext } from './frame-context.js';
import { SsaoParams, SsaoMultiScaleParams, MaxSamples, MaxBlurKernelSize, type SsaoProps } from './params.js';
import { isSsaoEnabled, isTransparentSsaoEnabled } from '../effects/params.js';
import { type OcclusionUpsampleValues, updateOcclusionUpsample } from './occlusion-upsample.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/ssao.glsl-programs.js';
import './programs/ssao.wgsl-programs.js';

export { type OcclusionUpsampleValues, updateOcclusionUpsample };

export { SsaoParams, SsaoMultiScaleParams, type SsaoProps };

const DefaultResolutionScale = SsaoParams.resolutionScale.defaultValue;

/**
 * Single-scale SSAO blurs taps beyond the nearest only within this view space distance (Å), against over-blurring the
 * occlusion's detail at larger view distances
 */
const BlurMaxDistance = 0.8;

/** a blur bound that bounds nothing */
const MaxBlurBound = 1e30;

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
  return { baseRadius: value('baseRadius'), spacing: value('spacing'), reach: value('reach') };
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
   * How many times taller the frame is than the canvas it shows (an image pass: its frame's height by the canvas's; the
   * canvas: 1), as the screen layer's `pixelScale`: the multi-scale levels and their blur count CSS pixels of the
   * canvas, so that an image looks as the canvas does whatever its size and the device's pixel ratio
   */
  screenScale = 1;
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
  /** half and quarter depth targets are packed into RGBA8, without float render targets */
  private readonly packedDepthLevels: boolean;

  private readonly depthHalfTargetOpaque: RenderTarget;
  private readonly depthHalfRenderableOpaque: CopyRenderable;

  private readonly depthQuarterTargetOpaque: RenderTarget;
  private readonly depthQuarterRenderableOpaque: CopyRenderable;

  private readonly depthHalfTargetTransparent: RenderTarget;
  private readonly depthHalfRenderableTransparent: CopyRenderable;

  private readonly depthQuarterTargetTransparent: RenderTarget;
  private readonly depthQuarterRenderableTransparent: CopyRenderable;

  readonly ssaoDepthTexture: Texture;
  readonly ssaoDepthTransparentTexture: Texture;

  private readonly depthBlurProxyTexture: Texture;

  private depthTextureOpaque: Texture;
  private depthTextureTransparent: Texture;

  private readonly renderable: SsaoRenderable;
  private readonly blurFirstPassRenderable: SsaoBlurRenderable;
  private readonly blurSecondPassRenderable: SsaoBlurRenderable;

  private nSamples: number;
  private blurKernelSize: number;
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
    ValueCell.updateIfChanged(
      this.depthHalfRenderableOpaque.values.dPackDepth,
      this.packedDepthLevels && !this.packedDepth,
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
    const { floatRenderTarget, floatTextureLinear } = graphics.capabilities;

    this.packedDepth = packedDepth;
    this.packedDepthLevels = packedDepth || !floatRenderTarget;

    this.depthTextureOpaque = depthTextureOpaque;
    this.depthTextureTransparent = depthTextureTransparent;

    this.nSamples = 1;
    this.blurKernelSize = 1;
    this.ssaoScale = this.calcSsaoScale(this.resolutionScale);
    this.texSize = [width, height];

    const sw = Math.floor(width * this.ssaoScale);
    const sh = Math.floor(height * this.ssaoScale);

    const hw = Math.max(1, Math.floor(sw * 0.5));
    const hh = Math.max(1, Math.floor(sh * 0.5));

    const qw = Math.max(1, Math.floor(sw * 0.25));
    const qh = Math.max(1, Math.floor(sh * 0.25));

    const filter = floatTextureLinear ? 'linear' : 'nearest';
    const createDepthTarget = (w: number, h: number) =>
      this.packedDepthLevels
        ? targets.createRenderTarget(w, h, 'none', 'uint8', 'nearest', 'rgba')
        : targets.createRenderTarget(w, h, 'none', 'float32', filter, 'r');
    const depthTexture = this.getDepthTexture();
    this.depthHalfTargetOpaque = createDepthTarget(hw, hh);
    this.depthHalfRenderableOpaque = createCopyRenderable(graphics, depthTexture);

    this.depthQuarterTargetOpaque = createDepthTarget(qw, qh);
    this.depthQuarterRenderableOpaque = createCopyRenderable(graphics, this.depthHalfTargetOpaque.texture);

    const transparentDepthTexture = this.getTransparentDepthTexture();
    this.depthHalfTargetTransparent = targets.createRenderTarget(hw, hh, 'none', 'uint8', 'linear', 'rgba');
    this.depthHalfRenderableTransparent = createCopyRenderable(graphics, transparentDepthTexture);

    this.depthQuarterTargetTransparent = targets.createRenderTarget(qw, qh, 'none', 'uint8', 'linear', 'rgba');
    this.depthQuarterRenderableTransparent = createCopyRenderable(graphics, this.depthHalfTargetTransparent.texture);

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
      this.depthHalfTargetOpaque.texture,
      this.depthQuarterTargetOpaque.texture,
      transparentDepthTexture,
      this.depthHalfTargetTransparent.texture,
      this.depthQuarterTargetTransparent.texture,
      this.packedDepthLevels,
    );
    this.blurFirstPassRenderable = getSsaoBlurRenderable(graphics, this.ssaoDepthTransparentTexture, 'horizontal');
    this.blurSecondPassRenderable = getSsaoBlurRenderable(graphics, this.depthBlurProxyTexture, 'vertical');

    this.updatePackedDepth();
    this.renderable.update();
    this.depthHalfRenderableOpaque.update();

    // the sizes of the level copies, the passes and the blur as after any resize (the renderables above take the sizes
    // of their inputs)
    this.texSize = [0, 0];
    this.setSize(width, height);
  }

  /** Frees its programs, the targets and textures it made (not the depths it reads) */
  dispose() {
    for (const renderable of [
      this.depthHalfRenderableOpaque,
      this.depthQuarterRenderableOpaque,
      this.depthHalfRenderableTransparent,
      this.depthQuarterRenderableTransparent,
    ]) {
      renderable.dispose();
    }
    this.renderable.dispose();
    this.blurFirstPassRenderable.dispose();
    this.blurSecondPassRenderable.dispose();
    this.depthHalfTargetOpaque.destroy();
    this.depthQuarterTargetOpaque.destroy();
    this.depthHalfTargetTransparent.destroy();
    this.depthQuarterTargetTransparent.destroy();
    for (const attachments of [this.ssaoTarget, this.ssaoTransparentTarget, this.blurTarget]) attachments.destroy();
    this.ssaoDepthTexture.destroy();
    this.ssaoDepthTransparentTexture.destroy();
    this.depthBlurProxyTexture.destroy();
  }

  getByteCount() {
    return (
      this.depthHalfTargetOpaque.getByteCount() +
      this.depthQuarterTargetOpaque.getByteCount() +
      this.depthHalfTargetTransparent.getByteCount() +
      this.depthQuarterTargetTransparent.getByteCount() +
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

      const sw = Math.floor(width * this.ssaoScale);
      const sh = Math.floor(height * this.ssaoScale);
      this.ssaoDepthTexture.define(sw, sh);
      this.ssaoDepthTransparentTexture.define(sw, sh);
      this.depthBlurProxyTexture.define(sw, sh);

      const hw = Math.max(1, Math.floor(sw * 0.5));
      const hh = Math.max(1, Math.floor(sh * 0.5));
      const qw = Math.max(1, Math.floor(sw * 0.25));
      const qh = Math.max(1, Math.floor(sh * 0.25));

      this.depthHalfTargetOpaque.setSize(hw, hh);
      this.depthQuarterTargetOpaque.setSize(qw, qh);

      ValueCell.update(
        this.depthHalfRenderableOpaque.values.uTexSize,
        Vec2.set(this.depthHalfRenderableOpaque.values.uTexSize.ref.value, hw, hh),
      );
      ValueCell.update(
        this.depthQuarterRenderableOpaque.values.uTexSize,
        Vec2.set(this.depthQuarterRenderableOpaque.values.uTexSize.ref.value, qw, qh),
      );

      this.depthHalfTargetTransparent.setSize(hw, hh);
      this.depthQuarterTargetTransparent.setSize(qw, qh);

      ValueCell.update(
        this.depthHalfRenderableTransparent.values.uTexSize,
        Vec2.set(this.depthHalfRenderableTransparent.values.uTexSize.ref.value, hw, hh),
      );
      ValueCell.update(
        this.depthQuarterRenderableTransparent.values.uTexSize,
        Vec2.set(this.depthQuarterRenderableTransparent.values.uTexSize.ref.value, qw, qh),
      );

      ValueCell.update(this.renderable.values.uTexSize, Vec2.set(this.renderable.values.uTexSize.ref.value, sw, sh));
      ValueCell.update(
        this.blurFirstPassRenderable.values.uTexSize,
        Vec2.set(this.blurFirstPassRenderable.values.uTexSize.ref.value, sw, sh),
      );
      ValueCell.update(
        this.blurSecondPassRenderable.values.uTexSize,
        Vec2.set(this.blurSecondPassRenderable.values.uTexSize.ref.value, sw, sh),
      );

      const depthTexture = this.getDepthTexture();
      const transparentDepthTexture = this.getTransparentDepthTexture();

      ValueCell.update(this.depthHalfRenderableOpaque.values.tColor, depthTexture);
      ValueCell.update(this.depthHalfRenderableTransparent.values.tColor, transparentDepthTexture);

      ValueCell.update(this.renderable.values.tDepth, depthTexture);
      ValueCell.update(this.renderable.values.tDepthTransparent, transparentDepthTexture);

      this.depthHalfRenderableOpaque.update();
      this.depthHalfRenderableTransparent.update();
      this.renderable.update();
    }
  }

  update(camera: ICamera, scene: Scene, props: SsaoProps, illuminationMode = false) {
    let needsUpdateSsao = false;
    let needsUpdateSsaoBlur = false;
    let needsUpdateDepthHalf = false;

    const orthographic = camera.state.mode === 'orthographic' ? 1 : 0;
    const invProjection = Mat4.invert(this.invProjection, camera.projection);

    const [w, h] = this.texSize;
    const v = camera.viewport;

    ValueCell.update(this.renderable.values.uProjection, camera.projection);
    ValueCell.update(this.renderable.values.uInvProjection, invProjection);
    ValueCell.updateIfChanged(this.renderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(this.renderable.values.uFar, camera.far);

    const b = this.renderable.values.uBounds;
    const s = this.ssaoScale;
    Vec4.set(
      b.ref.value,
      Math.floor(v.x * s) / (w * s),
      Math.floor(v.y * s) / (h * s),
      Math.ceil((v.x + v.width) * s) / (w * s),
      Math.ceil((v.y + v.height) * s) / (h * s),
    );
    ValueCell.update(b, b.ref.value);
    ValueCell.update(this.blurFirstPassRenderable.values.uBounds, b.ref.value);
    ValueCell.update(this.blurSecondPassRenderable.values.uBounds, b.ref.value);

    // a tile's offset in its frame from the frame's bottom-left (the crop's is from its top-left), in SSAO texels:
    // whole where the tile's origin is a multiple of the texel (rounded otherwise)
    const crop = camera.crop;
    const fo = this.renderable.values.uFrameOffset.ref.value;
    const fx = crop?.enabled ? Math.round(crop.offsetX * s) : 0;
    const fy = crop?.enabled ? Math.round((crop.fullHeight - crop.offsetY - v.height) * s) : 0;
    if (fo[0] !== fx || fo[1] !== fy) ValueCell.update(this.renderable.values.uFrameOffset, Vec2.set(fo, fx, fy));
    ValueCell.updateIfChanged(this.renderable.values.uSampleShift, (s - 1) / 2);

    // a tile's samples past it read the frame's context (`FrameContext`), the frame in the tile's uv
    const context = crop?.enabled ? this.frameContext : undefined;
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
      const fb = this.renderable.values.uFrameBounds;
      Vec4.set(
        fb.ref.value,
        -crop.offsetX / w,
        -crop.offsetY / h,
        (crop.fullWidth - crop.offsetX) / w,
        (crop.fullHeight - crop.offsetY) / h,
      );
      ValueCell.update(fb, fb.ref.value);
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
      ValueCell.update(this.renderable.values.uSamples, getSamples(this.nSamples));
      ValueCell.updateIfChanged(this.renderable.values.dNSamples, this.nSamples);
    }

    const multiScale = props.multiScale.name === 'on';
    if (this.renderable.values.dMultiScale.ref.value !== multiScale) {
      needsUpdateSsao = true;

      ValueCell.update(this.renderable.values.dMultiScale, multiScale);
    }

    if (!multiScale) {
      ValueCell.updateIfChanged(this.renderable.values.uRadius, Math.pow(2, props.radius) * camera.scale);
    }
    ValueCell.updateIfChanged(this.renderable.values.uBias, props.bias);

    if (this.blurKernelSize !== Math.min(props.blurKernelSize, MaxBlurKernelSize)) {
      needsUpdateSsaoBlur = true;

      this.blurKernelSize = Math.min(props.blurKernelSize, MaxBlurKernelSize);
      const kernel = getBlurKernel(this.blurKernelSize);

      ValueCell.update(this.blurFirstPassRenderable.values.uKernel, kernel);
      ValueCell.update(this.blurSecondPassRenderable.values.uKernel, kernel);
      ValueCell.update(this.blurFirstPassRenderable.values.dOcclusionKernelSize, this.blurKernelSize);
      ValueCell.update(this.blurSecondPassRenderable.values.dOcclusionKernelSize, this.blurKernelSize);
    }

    this.resolutionScale = props.resolutionScale;
    const ssaoScale = this.calcSsaoScale(props.resolutionScale);
    if (this.ssaoScale !== ssaoScale) {
      needsUpdateSsao = true;
      needsUpdateDepthHalf = true;

      this.ssaoScale = ssaoScale;

      const sw = Math.floor(w * this.ssaoScale);
      const sh = Math.floor(h * this.ssaoScale);
      this.ssaoDepthTexture.define(sw, sh);
      this.ssaoDepthTransparentTexture.define(sw, sh);
      this.depthBlurProxyTexture.define(sw, sh);

      const hw = Math.max(1, Math.floor(sw * 0.5));
      const hh = Math.max(1, Math.floor(sh * 0.5));
      const qw = Math.max(1, Math.floor(sw * 0.25));
      const qh = Math.max(1, Math.floor(sh * 0.25));

      this.depthHalfTargetOpaque.setSize(hw, hh);
      this.depthQuarterTargetOpaque.setSize(qw, qh);

      const depthTexture = this.getDepthTexture();
      ValueCell.update(this.depthHalfRenderableOpaque.values.tColor, depthTexture);
      ValueCell.update(this.renderable.values.tDepth, depthTexture);
      this.updatePackedDepth();

      ValueCell.update(this.renderable.values.tDepthHalf, this.depthHalfTargetOpaque.texture);
      ValueCell.update(this.renderable.values.tDepthQuarter, this.depthQuarterTargetOpaque.texture);

      ValueCell.update(
        this.depthHalfRenderableOpaque.values.uTexSize,
        Vec2.set(this.depthHalfRenderableOpaque.values.uTexSize.ref.value, hw, hh),
      );
      ValueCell.update(
        this.depthQuarterRenderableOpaque.values.uTexSize,
        Vec2.set(this.depthQuarterRenderableOpaque.values.uTexSize.ref.value, qw, qh),
      );

      this.depthHalfTargetTransparent.setSize(hw, hh);
      this.depthQuarterTargetTransparent.setSize(qw, qh);

      const transparentDepthTexture = this.getTransparentDepthTexture();
      ValueCell.update(this.depthHalfRenderableTransparent.values.tColor, transparentDepthTexture);
      ValueCell.update(this.renderable.values.tDepthTransparent, transparentDepthTexture);

      ValueCell.update(this.renderable.values.tDepthHalfTransparent, this.depthHalfTargetTransparent.texture);
      ValueCell.update(this.renderable.values.tDepthQuarterTransparent, this.depthQuarterTargetTransparent.texture);

      ValueCell.update(
        this.depthHalfRenderableTransparent.values.uTexSize,
        Vec2.set(this.depthHalfRenderableTransparent.values.uTexSize.ref.value, hw, hh),
      );
      ValueCell.update(
        this.depthQuarterRenderableTransparent.values.uTexSize,
        Vec2.set(this.depthQuarterRenderableTransparent.values.uTexSize.ref.value, qw, qh),
      );

      ValueCell.update(this.renderable.values.uTexSize, Vec2.set(this.renderable.values.uTexSize.ref.value, sw, sh));
      ValueCell.update(
        this.blurFirstPassRenderable.values.uTexSize,
        Vec2.set(this.blurFirstPassRenderable.values.uTexSize.ref.value, sw, sh),
      );
      ValueCell.update(
        this.blurSecondPassRenderable.values.uTexSize,
        Vec2.set(this.blurSecondPassRenderable.values.uTexSize.ref.value, sw, sh),
      );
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

    if (props.multiScale.name === 'on') {
      const mp = getMultiScaleProps(props.multiScale.params);
      const levelCount = getLevelCount(mp.reach, mp.spacing);
      if (this.renderable.values.dLevels.ref.value !== levelCount) {
        needsUpdateSsao = true;

        ValueCell.update(this.renderable.values.dLevels, levelCount);
      }
      ValueCell.updateIfChanged(this.renderable.values.uBaseRadius, Math.pow(2, mp.baseRadius) * camera.scale);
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
    updateBlurBounds(this.blurFirstPassRenderable.values, blurMaxDistance, blurMaxTexels, blurDepthSlope);
    updateBlurBounds(this.blurSecondPassRenderable.values, blurMaxDistance, blurMaxTexels, blurDepthSlope);

    if (needsUpdateSsao) {
      this.renderable.update();
    }

    if (needsUpdateSsaoBlur) {
      this.blurFirstPassRenderable.update();
      this.blurSecondPassRenderable.update();
    }

    if (needsUpdateDepthHalf) {
      this.depthHalfRenderableOpaque.update();
      this.depthHalfRenderableTransparent.update();
    }
  }

  render(b: PassBuilder, camera: ICamera) {
    const { graphics } = this;
    const timing = isTimingMode && b.drawing;
    if (timing) graphics.timer.group('SSAO.render');

    const { x, y, width, height } = camera.viewport;
    const state = RenderState.Default;

    const includeTransparent = this.renderable.values.dIncludeTransparent.ref.value;
    const multiScale = this.renderable.values.dMultiScale.ref.value;

    // the camera viewport scaled to a target, its pixels covered and never beyond the target: the targets are the
    // drawing buffer's size scaled and floored, and Safari rejects viewports past the attachment (Chrome crops them)
    const setScaledViewport = (scale: number, target: { getWidth(): number; getHeight(): number }) => {
      const x0 = Math.floor(x * scale);
      const y0 = Math.floor(y * scale);
      const x1 = Math.min(Math.ceil((x + width) * scale), target.getWidth());
      const y1 = Math.min(Math.ceil((y + height) * scale), target.getHeight());
      graphics.setViewport(x0, y0, x1 - x0, y1 - y0);
      graphics.setScissor(x0, y0, x1 - x0, y1 - y0);
    };

    if (b.drawing) setScaledViewport(this.ssaoScale, this.ssaoDepthTexture);

    if (multiScale) {
      // half-resolution viewport (matches dimensions of depthHalfTarget*)
      if (b.drawing) setScaledViewport(this.ssaoScale * 0.5, this.depthHalfTargetOpaque);

      if (timing) graphics.timer.group('SSAO.half');
      b.begin(this.depthHalfTargetOpaque, { label: 'ssao half' });
      b.quad(this.depthHalfRenderableOpaque, state);
      if (includeTransparent) {
        b.begin(this.depthHalfTargetTransparent, { label: 'ssao half transparent' });
        b.quad(this.depthHalfRenderableTransparent, state);
      }
      if (timing) graphics.timer.groupEnd('SSAO.half');

      // quarter-resolution viewport (matches dimensions of depthQuarterTarget*)
      if (b.drawing) setScaledViewport(this.ssaoScale * 0.25, this.depthQuarterTargetOpaque);

      if (timing) graphics.timer.group('SSAO.quarter');
      b.begin(this.depthQuarterTargetOpaque, { label: 'ssao quarter' });
      b.quad(this.depthQuarterRenderableOpaque, state);
      if (includeTransparent) {
        b.begin(this.depthQuarterTargetTransparent, { label: 'ssao quarter transparent' });
        b.quad(this.depthQuarterRenderableTransparent, state);
      }
      if (timing) graphics.timer.groupEnd('SSAO.quarter');

      // restore full-scale viewport for SSAO + blur passes
      if (b.drawing) setScaledViewport(this.ssaoScale, this.ssaoDepthTexture);
    }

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
  tDepthHalf: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tDepthQuarter: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  dPackedDepth: DefineSpec('boolean'),
  dPackedDepthLevels: DefineSpec('boolean'),

  dIllumination: DefineSpec('boolean'),
  uTransparencyFlag: UniformSpec('i'),
  dIncludeTransparent: DefineSpec('boolean'),
  tDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tDepthHalfTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tDepthQuarterTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),

  uSamples: UniformSpec('v3[]', undefined, undefined, MaxSamples, 'dNSamples'),
  dNSamples: DefineSpec('number'),

  uProjection: { ...UniformSpec('m4'), depthRange: 'projection' as const },
  uInvProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the near and far plane, for the linear depth of the output */
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),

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
};
export const SsaoShaderCode = ShaderCode('ssao');

type SsaoRenderable = ComputeRenderable<Values<typeof SsaoSchema>>;

function getSsaoRenderable(
  ctx: GraphicsContext,
  depthTexture: Texture,
  depthHalfTexture: Texture,
  depthQuarterTexture: Texture,
  transparentDepthTexture: Texture,
  transparentDepthHalfTexture: Texture,
  transparentDepthQuarterTexture: Texture,
  packedDepthLevels: boolean,
): SsaoRenderable {
  const drawingBufferSize = ctx.getDrawingBufferSize();
  const values: Values<typeof SsaoSchema> = {
    ...QuadValues,
    tDepth: ValueCell.create(depthTexture),
    tDepthHalf: ValueCell.create(depthHalfTexture),
    tDepthQuarter: ValueCell.create(depthQuarterTexture),
    dPackedDepth: ValueCell.create(false),
    dPackedDepthLevels: ValueCell.create(packedDepthLevels),

    dIllumination: ValueCell.create(false),
    dIncludeTransparent: ValueCell.create(true),
    uTransparencyFlag: ValueCell.create(0),
    tDepthTransparent: ValueCell.create(transparentDepthTexture),
    tDepthHalfTransparent: ValueCell.create(transparentDepthHalfTexture),
    tDepthQuarterTransparent: ValueCell.create(transparentDepthQuarterTexture),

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

    dMultiScale: ValueCell.create(false),
    dLevels: ValueCell.create(4),
    uBaseRadius: ValueCell.create(Math.pow(2, 2)),
    uSpacing: ValueCell.create(3),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uNearThreshold: ValueCell.create(NearCssPixels),
    uFarThreshold: ValueCell.create(3000),
    uPixelScale: ValueCell.create(1),

    dFrameContext: ValueCell.create(false),
    tContextDepth: ValueCell.create(depthHalfTexture),
    tContextDepthTransparent: ValueCell.create(transparentDepthHalfTexture),
    uFrameBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
  };

  const schema = { ...SsaoSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', SsaoShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

export const SsaoBlurSchema = {
  ...QuadSchema,
  tSsaoDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSize: UniformSpec('v2'),

  uKernel: UniformSpec('f[]', undefined, undefined, MaxBlurKernelSize, 'dOcclusionKernelSize'),
  dOcclusionKernelSize: DefineSpec('number'),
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

    uKernel: ValueCell.create(getBlurKernel(15)),
    dOcclusionKernelSize: ValueCell.create(15),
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

function getBlurKernel(kernelSize: number): number[] {
  const sigma = kernelSize / 3.0;
  const halfKernelSize = Math.floor((kernelSize + 1) / 2);

  const kernel = [];
  for (let x = 0; x < halfKernelSize; x++) {
    kernel.push((1.0 / (Math.sqrt(2 * Math.PI) * sigma)) * Math.exp((-x * x) / (2 * sigma * sigma)));
  }

  return kernel;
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

function generateBlueNoiseVectors(count: number, out: Vec3[]) {
  if (out.length >= count) return out;
  if (out.length === 0) out.push(getRandomHemisphereVector());

  const candidateCount = Math.max(10, Math.min(30, Math.floor(count / 10)));

  for (let i = out.length; i < count; i++) {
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

function getSamples(nSamples: number): number[] {
  const rhv = getRandomHemisphereVectors(nSamples);
  const samples = [];
  for (let i = 0; i < nSamples; i++) {
    let scale = (i * i + 2.0 * i + 1) / (nSamples * nSamples);
    scale = 0.1 + scale * (1.0 - 0.1);

    samples.push(rhv[i][0] * scale);
    samples.push(rhv[i][1] * scale);
    samples.push(rhv[i][2] * scale);
  }

  return samples;
}
