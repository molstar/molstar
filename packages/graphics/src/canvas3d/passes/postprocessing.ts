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
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { TextureSpec, type Values, UniformSpec, DefineSpec } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import { type Texture, createNullTexture } from '@molstar/graphics/gl/texture';
import { ValueCell } from '@molstar/core/util';
import { createComputeRenderable, type ComputeRenderable } from '@molstar/graphics/gl/renderable';
import { Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { DrawPass } from './draw.js';
import type { ICamera } from '../camera.js';
import type { Scene } from '@molstar/graphics/gl/scene';
import { Color } from '@molstar/core/util/color';
import { isTimingMode } from '@molstar/core/util/debug';
import { BackgroundParams, BackgroundPass } from './background.js';
import { type ColorSpace, colorToVec3 } from '@molstar/graphics/gl/renderer';
import type { AssetManager } from '@molstar/core/util/assets';
import { ComposeProducers } from '../effects/compose.js';
import { readsProduct, type ScreenEffect, updateBounds } from '../effects/effect.js';
import {
  AntialiasingParam,
  BloomParam,
  DofParam,
  GlowLightParam,
  OcclusionParam,
  OutlineParam,
  ShadowParam,
  SharpeningParam,
  ToneMappingParam,
  isBloomActive,
  isGlowLightActive,
  isOutlineEnabled,
  isShadowEnabled,
  isSsaoEnabled,
  isTransparentSsaoEnabled,
} from '../effects/params.js';
import type { OutlineProps } from './outline.js';
import type { SsaoProps } from './ssao.js';

export const PostprocessingSchema = {
  ...QuadSchema,
  tSsaoDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tSsaoDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tTransparentColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  dBlendTransparency: DefineSpec('boolean'),
  tDepthOpaque: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tShadows: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tOutlines: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tBloom: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  /** the bloom blurred in display values, decoded where added (the linear colour space) */
  uBloomLinear: UniformSpec('b'),
  /**
   * the background left transparent (not composited beneath here): the bloom over it a premultiplied glow in the
   * linear colour space, its colour decoded, not its premultiplied value
   */
  uBloomTransparent: UniformSpec('b'),
  dBloomEnable: DefineSpec('boolean'),
  /** the light emissive objects cast on the opaque scene (`GlowLightProducer`), added */
  tGlowLight: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  dGlowLightEnable: DefineSpec('boolean'),
  /** the glow light target's size (half the canvas's, or the full), see `getGlowLight` */
  uGlowLightTexSize: UniformSpec('v2'),
  /** the canvas's size in the glow light's pixels (`GlowLightPass.gridSize`): its target's, rounded up, may hold more */
  uGlowLightGridSize: UniformSpec('v2'),
  /** the glow light on the transparent front surface, added to the transparent colour before its blend */
  tGlowLightTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  dGlowLightTransparent: DefineSpec('boolean'),
  uTexSize: UniformSpec('v2'),
  /** the view's rectangle in uv (`updateBounds`): the outlines' gather stays within it */
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },

  dOrthographic: DefineSpec('number'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uFogNear: UniformSpec('f'),
  uFogFar: UniformSpec('f'),
  uFogColor: UniformSpec('v3'),
  uOutlineColor: UniformSpec('v3'),
  /** the outlines' edges widened by this many pixels (`getOutlineRadius`) */
  uOutlineRadius: UniformSpec('i'),
  uOcclusionColor: UniformSpec('v3'),
  uTransparentBackground: UniformSpec('b'),

  dOcclusionEnable: DefineSpec('boolean'),
  dOcclusionSingleDepth: DefineSpec('boolean'),
  dOcclusionIncludeOpacity: DefineSpec('boolean'),
  dOcclusionIncludeTransparency: DefineSpec('boolean'),
  uOcclusionOffset: { ...UniformSpec('v2'), windowRect: 'offset' as const },
  /** the SSAO targets have a lower resolution, see `getSsaoUpsampled` */
  dOcclusionUpsample: DefineSpec('boolean'),
  uOcclusionTexSize: UniformSpec('v2'),
  /** the frame's size in the SSAO targets' texels (`updateOcclusionUpsample`) */
  uOcclusionGridSize: UniformSpec('v2'),

  dShadowEnable: DefineSpec('boolean'),

  dOutlineEnable: DefineSpec('boolean'),
  dTransparentOutline: DefineSpec('boolean'),
};
export const PostprocessingShaderCode = ShaderCode('postprocessing');
type PostprocessingRenderable = ComputeRenderable<Values<typeof PostprocessingSchema>>;

function getPostprocessingRenderable(
  ctx: GraphicsContext,
  colorTexture: Texture,
  transparentColorTexture: Texture,
  depthTextureOpaque: Texture,
  depthTextureTransparent: Texture,
  shadowsTexture: Texture,
  outlinesTexture: Texture,
  ssaoDepthTexture: Texture,
  ssaoDepthTransparentTexture: Texture,
  bloomTexture: Texture,
  transparentOutline: boolean,
): PostprocessingRenderable {
  const values: Values<typeof PostprocessingSchema> = {
    ...QuadValues,
    tSsaoDepth: ValueCell.create(ssaoDepthTexture),
    tSsaoDepthTransparent: ValueCell.create(ssaoDepthTransparentTexture),
    tColor: ValueCell.create(colorTexture),
    tTransparentColor: ValueCell.create(transparentColorTexture),
    dBlendTransparency: ValueCell.create(true),
    tDepthOpaque: ValueCell.create(depthTextureOpaque),
    tDepthTransparent: ValueCell.create(depthTextureTransparent),
    tShadows: ValueCell.create(shadowsTexture),
    tOutlines: ValueCell.create(outlinesTexture),
    tBloom: ValueCell.create(bloomTexture),
    uBloomLinear: ValueCell.create(false),
    uBloomTransparent: ValueCell.create(false),
    dBloomEnable: ValueCell.create(false),
    tGlowLight: ValueCell.create(bloomTexture),
    dGlowLightEnable: ValueCell.create(false),
    uGlowLightTexSize: ValueCell.create(Vec2.create(1, 1)),
    uGlowLightGridSize: ValueCell.create(Vec2.create(1, 1)),
    tGlowLightTransparent: ValueCell.create(bloomTexture),
    dGlowLightTransparent: ValueCell.create(false),
    uTexSize: ValueCell.create(Vec2.create(colorTexture.getWidth(), colorTexture.getHeight())),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),

    dOrthographic: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uFogNear: ValueCell.create(10000),
    uFogFar: ValueCell.create(10000),
    uFogColor: ValueCell.create(Vec3.create(1, 1, 1)),
    uOutlineColor: ValueCell.create(Vec3.create(0, 0, 0)),
    uOcclusionColor: ValueCell.create(Vec3.create(0, 0, 0)),
    uTransparentBackground: ValueCell.create(false),

    // off until the occlusion producer binds its result (`ComposeProducers.bind`)
    dOcclusionEnable: ValueCell.create(false),
    dOcclusionSingleDepth: ValueCell.create(false),
    dOcclusionIncludeOpacity: ValueCell.create(true),
    dOcclusionIncludeTransparency: ValueCell.create(false),
    uOcclusionOffset: ValueCell.create(Vec2.create(0, 0)),
    dOcclusionUpsample: ValueCell.create(false),
    uOcclusionTexSize: ValueCell.create(Vec2()),
    uOcclusionGridSize: ValueCell.create(Vec2()),

    dShadowEnable: ValueCell.create(false),

    dOutlineEnable: ValueCell.create(false),
    uOutlineRadius: ValueCell.create(0),
    dTransparentOutline: ValueCell.create(transparentOutline),
  };

  const schema = { ...PostprocessingSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', PostprocessingShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

export const PostprocessingParams = {
  enabled: PD.Boolean(true),
  occlusion: OcclusionParam,
  shadow: ShadowParam,
  outline: OutlineParam,
  dof: DofParam,
  antialiasing: AntialiasingParam,
  sharpening: SharpeningParam,
  background: PD.Group(BackgroundParams, { isFlat: true, hideIf: (p) => p.enabled === false }),
  bloom: BloomParam,
  glowLight: GlowLightParam,
  /** the output step's curve (off, a clamp where the light above 1 is kept) */
  toneMapping: ToneMappingParam,
  /**
   * The user's order of the output chain's effects where their groups and class constraints leave it open, by effect
   * id: in place of the effect's `order` (`orderEffects`); empty: the effects' own. A canvas's settings show a field
   * per listed effect (`getPostprocessingParams`)
   */
  priority: PD.Value<Readonly<Record<string, number>>>({}, { isHidden: true }),
};

export type PostprocessingProps = PD.Values<typeof PostprocessingParams>;

export class PostprocessingPass {
  /** Whether the pass draws: bloom only counts when it draws in `scene` (`BloomPass.isActive`) */
  static isEnabled(scene: Scene, props: PostprocessingProps) {
    return (
      props.enabled &&
      (isSsaoEnabled(props) ||
        isShadowEnabled(props) ||
        isOutlineEnabled(props) ||
        props.background.variant.name !== 'off' ||
        isBloomActive(scene, props) ||
        isGlowLightActive(scene, props))
    );
  }

  /**
   * Whether a pass reads the transparent depth, or an effect of `effects` (the view's chain: `readsProduct`). The target
   * is cleared then also for scenes without transparency, so the passes never read the depth of an earlier frame or
   * scene; transparent objects are only drawn into it if any.
   */
  static isTransparentDepthRequired(scene: Scene, props: PostprocessingProps, effects: readonly ScreenEffect[]) {
    return (
      props.enabled &&
      (readsProduct(effects, 'transparentDepth', props, scene) ||
        (isOutlineEnabled(props) && PostprocessingPass.isTransparentOutlineEnabled(props)) ||
        (isSsaoEnabled(props) && PostprocessingPass.isTransparentSsaoEnabled(scene, props)) ||
        // bloom reads it when it draws, with blended transparency only, see `BloomPass.update`
        ((isBloomActive(scene, props) || isGlowLightActive(scene, props)) && scene.opacityAverage < 1))
    );
  }

  static isTransparentOutlineEnabled(props: PostprocessingProps) {
    return (
      props.enabled && isOutlineEnabled(props) && ((props.outline.params as OutlineProps).includeTransparent ?? true)
    );
  }

  static isTransparentSsaoEnabled(scene: Scene, props: PostprocessingProps) {
    return (
      props.enabled && isSsaoEnabled(props) && isTransparentSsaoEnabled(scene, props.occlusion.params as SsaoProps)
    );
  }

  static isSsaoEnabled(props: PostprocessingProps) {
    return props.enabled && isSsaoEnabled(props);
  }

  readonly target: RenderTarget;

  private readonly renderable: PostprocessingRenderable;

  /** the compose program's producers (SSAO, outline, shadow, bloom), see `ComposeProducer` */
  readonly producers: ComposeProducers;
  readonly background: BackgroundPass;

  constructor(
    private readonly graphics: GraphicsContext,
    assetManager: AssetManager,
    readonly drawPass: DrawPass,
  ) {
    const { colorTarget, transparentColorTarget, depthTextureOpaque, depthTextureTransparent } = drawPass;
    const { targets } = drawPass;
    const width = colorTarget.getWidth();
    const height = colorTarget.getHeight();

    // needs to be linear for anti-aliasing pass
    this.target = targets.createRenderTarget(width, height, 'none', 'uint8', 'linear');

    // the view's (`DrawPass.useEffects`)
    this.producers = new ComposeProducers([], { drawPass, width, height });

    this.renderable = getPostprocessingRenderable(
      graphics,
      colorTarget.texture,
      transparentColorTarget.texture,
      depthTextureOpaque,
      depthTextureTransparent,
      // the producers' results, bound when they draw (`ComposeProducers.bind`)
      createNullTexture(),
      createNullTexture(),
      createNullTexture(),
      createNullTexture(),
      createNullTexture(),
      true,
    );

    this.background = new BackgroundPass(graphics, assetManager, width, height);
  }

  getByteCount() {
    return this.target.getByteCount() + this.producers.getByteCount();
  }

  setSize(width: number, height: number) {
    const [w, h] = this.renderable.values.uTexSize.ref.value;

    if (width !== w || height !== h) {
      this.target.setSize(width, height);
      ValueCell.update(
        this.renderable.values.uTexSize,
        Vec2.set(this.renderable.values.uTexSize.ref.value, width, height),
      );
    }

    this.producers.setSize(width, height);
    this.background.setSize(width, height);
  }

  updateState(
    camera: ICamera,
    scene: Scene,
    transparentBackground: boolean,
    backgroundColor: Color,
    colorSpace: ColorSpace,
    props: PostprocessingProps,
  ) {
    let needsUpdateMain = false;

    const orthographic = camera.state.mode === 'orthographic' ? 1 : 0;
    ValueCell.updateIfChanged(this.renderable.values.uFar, camera.far);
    ValueCell.updateIfChanged(this.renderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(this.renderable.values.uFogFar, camera.fogFar);
    ValueCell.updateIfChanged(this.renderable.values.uFogNear, camera.fogNear);
    ValueCell.update(
      this.renderable.values.uFogColor,
      colorToVec3(this.renderable.values.uFogColor.ref.value, backgroundColor, colorSpace),
    );
    ValueCell.updateIfChanged(this.renderable.values.uTransparentBackground, transparentBackground);

    if (this.renderable.values.dOrthographic.ref.value !== orthographic) {
      needsUpdateMain = true;
      ValueCell.update(this.renderable.values.dOrthographic, orthographic);
    }

    const blendTransparency = scene.opacityAverage < 1;
    if (this.renderable.values.dBlendTransparency.ref.value !== blendTransparency) {
      needsUpdateMain = true;
      ValueCell.update(this.renderable.values.dBlendTransparency, blendTransparency);
    }

    if (needsUpdateMain) {
      this.renderable.update();
    }
  }

  /**
   * `ScreenHelper.pixelScale` of what is drawn, set for each frame and image (views share a context's passes):
   * producers sized in CSS pixels (multi-scale occlusion's levels, `SsaoPass.screenScale`) read it
   */
  screenScale = 1;

  /**
   * the kernel the occlusion samples with (`SsaoPass.kernel`), 0 a frame's own: multi-sampling's samples that draw
   * their own occlusion take one each
   */
  occlusionKernel = 0;

  private occlusionOffset: [x: number, y: number] = [0, 0];
  /** whether the occlusion drawn is reused, shifted (`setOcclusionOffset`): multi-sampling's samples after the first */
  get reusesOcclusion() {
    return this.occlusionOffset[0] !== 0 || this.occlusionOffset[1] !== 0;
  }
  /**
   * shift in uv (top-left origin) of the occlusion rendered without jitter to the jittered image: an image jittered by
   * `j` pixels (`setJitter`) is the unjittered one read `j` pixels away
   */
  setOcclusionOffset(x: number, y: number) {
    this.occlusionOffset[0] = x;
    this.occlusionOffset[1] = y;
    ValueCell.update(
      this.renderable.values.uOcclusionOffset,
      Vec2.set(this.renderable.values.uOcclusionOffset.ref.value, x, y),
    );
  }

  private transparentBackground = false;
  setTransparentBackground(value: boolean) {
    this.transparentBackground = value;
  }

  render(
    b: PassBuilder,
    camera: ICamera,
    scene: Scene,
    transparentBackground: boolean,
    backgroundColor: Color,
    colorSpace: ColorSpace,
    props: PostprocessingProps,
  ) {
    const timing = isTimingMode && b.drawing;
    if (timing) this.graphics.timer.group('PostprocessingPass.render');
    this.updateState(camera, scene, transparentBackground, backgroundColor, colorSpace, props);
    this.background.setColorSpace(colorSpace);

    // the producers planned before (`producers.plan`), bound after the program's own state
    if (this.producers.bind(this.renderable.values)) this.renderable.update();

    // premultiplied scene composited over the background (cleared color or environment) with
    // premultiplied-over — keeps transparency weight (vs SRC_ALPHA's color*a^2) and lets bloom occlude
    const compositeBackground =
      this.background.isEnabled(props) || (this.producers.compositesBackground && !this.transparentBackground);
    ValueCell.updateIfChanged(this.renderable.values.uBloomTransparent, !compositeBackground);

    const { x, y, width, height } = camera.viewport;

    if (b.drawing) {
      this.graphics.setViewport(x, y, width, height);
      this.graphics.setScissor(x, y, width, height);
      const [w, h] = this.renderable.values.uTexSize.ref.value;
      updateBounds(this.renderable.values.uBounds, camera.viewport, w, h);
    }

    b.begin(this.target, { label: 'postprocessing' });

    if (b.drawing) {
      this.background.update(camera, props.background);
      this.background.clear(props.background, this.transparentBackground, backgroundColor);
      this.background.render(b, props.background);
    } else {
      // the props may be hypothetical (`Canvas3D.prepare`): the live background stays
      this.background.prepare(b, props.background);
    }

    b.quad(this.renderable, compositeBackground ? RenderState.Premultiplied : RenderState.Default);
    if (timing) this.graphics.timer.groupEnd('PostprocessingPass.render');
  }

  /** Frees its program on the context, which may outlive the pass (`Passes.destroy`); the pass is not drawn after */
  destroy() {
    this.renderable.dispose();
  }
}
