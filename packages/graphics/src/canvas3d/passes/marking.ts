/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Trina0224 <5771864+Trina0224@users.noreply.github.com>
 */

import { type PassBuilder } from './pass-builder.js';
import {
  type CopyRenderable,
  createCopyRenderable,
  getSharedCopyRenderable,
  QuadSchema,
  QuadValues,
} from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { DefineSpec, TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { Renderbuffer } from '@molstar/graphics/gl/renderbuffer';
import { Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Viewport } from '../camera/util.js';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { Color } from '@molstar/core/util/color';
import { isTimingMode } from '@molstar/core/util/debug';
import type { PostprocessingProps } from './postprocessing.js';
import { EffectChain } from '../effects/chain.js';
import { type EffectStage, type ScreenEffect, updateBounds } from '../effects/effect.js';
import { FrameProductTable } from './products.js';
import { Camera, type ICamera } from '../camera.js';
import { StereoCamera } from '../camera/stereo.js';
import type { RendererProps } from '@molstar/graphics/gl/renderer';
import { Scene } from '@molstar/graphics/gl/scene';
import { clearJitter, setJitter } from './jitter.js';
import type { RenderContext as BaseRenderContext } from '../util.js';
import { updateOcclusionUpsample } from './occlusion-upsample.js';
import type { PassTargets } from './pass-targets.js';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';

/** A mark's tone into its fill and edge uniforms (in place) */
function setTone(fill: ValueCell<Vec3>, edge: ValueCell<Vec3>, color: Color) {
  ValueCell.update(fill, Color.toVec3Normalized(fill.ref.value, color));
  ValueCell.update(edge, Color.toVec3Normalized(edge.ref.value, Color.darken(color, 1.0)));
}

/** scratch for `Camera.getFrame` */
const tmpFrame = Viewport.zero();

/**
 * The marking edge's width (`MarkingParams.edgeWidth`, in heights of the frame `frameHeight`, device pixels) as how far
 * apart in pixels the overlay reads the mask (`uEdgeScale`): the edge is the band where those reads straddle the
 * boundary, twice as wide; at least a pixel
 */
export function getMarkingEdgeOffset(edgeWidth: number, frameHeight: number) {
  return Math.max(1, (edgeWidth * frameHeight) / 2);
}

export const MarkingParams = {
  enabled: PD.Boolean(true),
  highlightEdgeColor: PD.Color(Color.darken(Color.fromNormalizedRgb(1.0, 0.4, 0.6), 1.0)),
  selectEdgeColor: PD.Color(Color.darken(Color.fromNormalizedRgb(0.2, 1.0, 0.1), 1.0)),
  // not master's `edgeScale` (CSS pixels, half the edge's width): a size of the image (graphics spec, effects.md §1)
  edgeWidth: PD.Numeric(
    0.0019,
    { min: 0, max: 0.006, step: 0.0001 },
    {
      description:
        'Width of the edge of what is highlighted or selected, in heights of the image (0.0019: 2 pixels at 1080 ' +
        'pixels); at least 2 pixels',
    },
  ),
  highlightEdgeStrength: PD.Numeric(1.0, { min: 0, max: 1, step: 0.1 }),
  selectEdgeStrength: PD.Numeric(1.0, { min: 0, max: 1, step: 0.1 }),
  ghostEdgeStrength: PD.Numeric(
    0.3,
    { min: 0, max: 1, step: 0.1 },
    {
      description:
        'Opacity of the hidden edges that are covered by other geometry. When set to 1 and not dimming, one less geometry render pass is done, but hidden parts are then also tinted.',
    },
  ),
  innerEdgeFactor: PD.Numeric(
    1.5,
    { min: 0, max: 3, step: 0.1 },
    { description: 'Factor to multiply the inner edge color with - for added contrast.' },
  ),
  transparentThreshold: PD.Numeric(
    0.4,
    { min: 0, max: 1, step: 0.05 },
    { description: 'Unmarked transparent objects less transparent than this hide marked ones behind them.' },
  ),
  markInvisible: PD.Boolean(true, {
    description: 'Outline marked parts that are fully transparent (opacity 0). Off: a hidden part shows no mark.',
  }),
  // on by default: the outline of what is seen of a mark closed, no lattice across narrow gaps (marking.md §2)
  occluderEdges: PD.Boolean(true, {
    label: 'Occluder edges',
    description:
      'Draw an edge where an unmarked object in front crosses a highlighted or selected part, closing the outline of what is seen of it.',
  }),
  closeGaps: PD.Boolean(true, {
    label: 'Close gaps',
    description:
      'Draw no edge across a gap between highlighted or selected parts narrower than about one edge, instead of a line between them.',
  }),
};
export type MarkingProps = PD.Values<typeof MarkingParams>;

export const SingleSample: number[][] = [[0, 0]];

/** Whether marked objects are tinted and unmarked ones dimmed in the material color instead of by the marking pass. */
export function isMaterialColorMarker(rendererProps: Pick<RendererProps, 'colorMarker'>, markingProps: MarkingProps) {
  return rendererProps.colorMarker && !markingProps.enabled;
}

type Props = {
  marking: MarkingProps;
  postprocessing: PostprocessingProps;
  transparentBackground: boolean;
  /** the renderer's props where they are not the live renderer's (preparing props a canvas is not set to) */
  renderer?: Partial<RendererProps>;
};

export type MarkingPresentOptions = {
  /** image to blend the marking over */
  base: RenderTarget;
  /** where the image goes (`RenderContext.output`), none: blended over `base` in place */
  output: RenderContext['output'];
  /** jitter offsets the layer is accumulated from */
  offsets: number[][];
  /** start the layer over instead of adding to it */
  restart: boolean;
  /** maximum number of samples to add */
  samples: number;
  /** how the base image was shaded, kept on tinted and dimmed objects */
  shading: MarkingShading | null;
  /** depth and alpha of the front transparent layer of the base image, null if it was not rendered */
  transparentDepth: Texture | null;
  /**
   * the opaque depth of the base image (a depth texture), null where it is not in one (packed) or holds more than the
   * scene (helpers): what hides marked fragments is read from it and `transparentDepth` instead of drawn again, see
   * `getSceneDepth`
   */
  opaqueDepth?: Texture | null;
  /** the camera jitter `opaqueDepth` was drawn with, in pixels (none if left out) */
  opaqueDepthJitter?: Vec2;
  /** draw as if all objects were marked, to prepare the pipelines of marking ahead (see `DrawPass.plan`) */
  asIfMarked?: boolean;
  /**
   * the base composed with a transparent background where the canvas's is not (`Props.transparentBackground`): an
   * underlay beneath the scene (`DrawPass.isSceneTransparent`); the tinted and dimmed objects' shading undone as there
   */
  sceneTransparent?: boolean;
  /**
   * the stereo camera whose eye the context's camera is: the samples jittered through it (`setJitter`: its eyes take its
   * view offset when it updates), an eye having no jitter of its own
   */
  stereo?: StereoCamera;
};

export type MarkingShading =
  /** the SSAO targets, upsampled depth-aware with the scene's opaque `depth` (packed without depth textures) */
  | { name: 'ssao'; ssao: Texture; ssaoTransparent: Texture | null; depth: Texture; packedDepth: boolean }
  /** the (denoised) base image relative to the direct `shaded` color gives the path traced occlusion and shadows */
  | { name: 'traced'; shaded: Texture };

type RenderContext = BaseRenderContext<ICamera | StereoCamera>;

/** no sharpening, it would break decoding the coverage from the mask */
const AntialiasStage: readonly EffectStage[] = ['antialias'];
/** the mask's antialiasing reads none */
const NoProducts = new FrameProductTable();

export class MarkingPass {
  private readonly graphics: GraphicsContext;
  static isEnabled(props: MarkingProps) {
    return props.enabled;
  }

  static hasMarking(scene: Scene, props: { marking: MarkingProps }) {
    return MarkingPass.isEnabled(props.marking) && scene.markerAverage > 0;
  }

  private readonly depthTarget: RenderTarget;
  private readonly maskTarget: RenderTarget;
  /** the depth and mask targets with the transparency depth-stencil */
  private readonly depthPass: RenderPassAttachments;
  private readonly maskPass: RenderPassAttachments;
  /** premultiplied marking, the running average of the samples taken so far */
  private readonly layerTarget: RenderTarget;

  private readonly overlay: OverlayRenderable;
  private readonly composite: CopyRenderable;
  /** the marking depth from the scene's (`getSceneDepth`), created on first use */
  private sceneDepth: MarkingDepthRenderable | null = null;
  /** where the sample drawn reads the scene's depth, in pixels from its own (their jitters' difference) */
  private readonly sceneDepthShift = Vec2();

  // the mask is antialiased with the same method as the rest of the image (the chain's antialias stage), created on
  // first use
  private antialiasing: EffectChain | null = null;

  /** coverage of the visible unmarked geometry, created on first use */
  private dim: { target: RenderTarget; aaTarget: RenderTarget; renderable: DimRenderable } | null = null;

  /** jitter offsets the layer is accumulated from */
  private offsets = SingleSample;
  /** number of offsets the layer holds samples for, 0 if it is not valid */
  private sampleCount = 0;

  /** image of the last render to an output, before marking was blended over it */
  private base: RenderTarget | undefined = undefined;
  /** the output `base` was presented to, where redraws go */
  private output: RenderContext['output'] = undefined;
  /** shading of `base` */
  private baseShading: MarkingShading | null = null;
  private baseTransparentDepth: Texture | null = null;
  private baseOpaqueDepth: Texture | null = null;
  private baseSceneTransparent = false;
  /** whether the base being marked was composed with a transparent background (`MarkingPresentOptions.sceneTransparent`) */
  private sceneTransparent = false;
  private readonly baseOpaqueDepthJitter = Vec2();

  private readonly renderBuilder: PassBuilder;

  /**
   * `depthStencil`: the depth-stencil buffer of the passes' size the depth and the mask are drawn with (depth cleared
   * per pass, stencil per solid interior cap), not read after; shared with passes that use it earlier in the frame
   */
  constructor(
    private readonly targets: PassTargets,
    width: number,
    height: number,
    depthStencil: Renderbuffer,
  ) {
    const graphics = (this.graphics = targets.graphics);
    const { floatBlend, halfFloatRenderTarget } = graphics.capabilities;
    this.depthTarget = targets.createRenderTarget(width, height, 'none', 'uint8', 'nearest');
    // linear so that it can be used as antialiasing input
    this.maskTarget = targets.createRenderTarget(width, height, 'none', 'uint8', 'linear');
    // with the transparency depth-stencil, for the depth impostors and the caps' stencil
    this.depthPass = createRenderPassAttachments(graphics.resources, [this.depthTarget.texture], depthStencil);
    this.maskPass = createRenderPassAttachments(graphics.resources, [this.maskTarget.texture], depthStencil);
    const layerType = halfFloatRenderTarget ? 'fp16' : floatBlend ? 'float32' : 'uint8';
    this.layerTarget = targets.createRenderTarget(width, height, 'none', layerType);

    this.overlay = getOverlayRenderable(graphics, this.maskTarget.texture);
    this.composite = createCopyRenderable(graphics, this.layerTarget.texture);
    this.renderBuilder = targets.createRenderBuilder();
  }

  getByteCount() {
    const dimByteCount = this.dim ? this.dim.target.getByteCount() + this.dim.aaTarget.getByteCount() : 0;
    return (
      this.depthTarget.getByteCount() +
      this.maskTarget.getByteCount() +
      this.layerTarget.getByteCount() +
      (this.antialiasing?.getByteCount() ?? 0) +
      dimByteCount
    );
  }

  private setViewport(viewport: Viewport) {
    const { x, y, width, height } = viewport;
    this.graphics.setViewport(x, y, width, height);
    this.graphics.setScissor(x, y, width, height);
  }

  setSize(width: number, height: number) {
    const w = this.depthTarget.getWidth();
    const h = this.depthTarget.getHeight();

    if (width !== w || height !== h) {
      this.depthTarget.setSize(width, height);
      this.maskTarget.setSize(width, height);
      this.layerTarget.setSize(width, height);
      this.antialiasing?.setSize(width, height);
      if (this.sceneDepth) {
        ValueCell.update(
          this.sceneDepth.values.uTexSizeInv,
          Vec2.set(this.sceneDepth.values.uTexSizeInv.ref.value, 1 / width, 1 / height),
        );
      }
      if (this.dim) {
        this.dim.target.setSize(width, height);
        this.dim.aaTarget.setSize(width, height);
        ValueCell.update(
          this.dim.renderable.values.uTexSizeInv,
          Vec2.set(this.dim.renderable.values.uTexSizeInv.ref.value, 1 / width, 1 / height),
        );
      }
      this.sampleCount = 0;
      this.invalidate();

      ValueCell.update(
        this.overlay.values.uTexSizeInv,
        Vec2.set(this.overlay.values.uTexSizeInv.ref.value, 1 / width, 1 / height),
      );
      ValueCell.update(
        this.composite.values.uTexSize,
        Vec2.set(this.composite.values.uTexSize.ref.value, width, height),
      );
    }
  }

  private update(
    props: Props,
    rendererProps: RendererProps,
    dim: boolean,
    depthTest: boolean,
    shading: MarkingShading | null,
    base: Texture,
    transparentDepth: Texture | null,
    camera: ICamera,
  ) {
    const {
      highlightEdgeColor,
      selectEdgeColor,
      edgeWidth,
      innerEdgeFactor,
      ghostEdgeStrength,
      highlightEdgeStrength,
      selectEdgeStrength,
      occluderEdges,
      closeGaps,
    } = props.marking;

    const { values: overlayValues } = this.overlay;
    // by the frame's height (`Camera.getFrame`: a tile's whole frame), not the target's (graphics spec, effects.md §2)
    const edgeOffset = getMarkingEdgeOffset(edgeWidth, Camera.getFrame(tmpFrame, camera).height);
    ValueCell.updateIfChanged(overlayValues.uEdgeScale, edgeOffset);
    ValueCell.update(
      overlayValues.uHighlightEdgeColor,
      Color.toVec3Normalized(overlayValues.uHighlightEdgeColor.ref.value, highlightEdgeColor),
    );
    ValueCell.update(
      overlayValues.uSelectEdgeColor,
      Color.toVec3Normalized(overlayValues.uSelectEdgeColor.ref.value, selectEdgeColor),
    );
    ValueCell.updateIfChanged(overlayValues.uInnerEdgeFactor, innerEdgeFactor);
    ValueCell.updateIfChanged(overlayValues.uGhostEdgeStrength, ghostEdgeStrength);
    ValueCell.updateIfChanged(overlayValues.uDepthTest, depthTest);
    ValueCell.updateIfChanged(overlayValues.uHighlightEdgeStrength, highlightEdgeStrength);
    ValueCell.updateIfChanged(overlayValues.uSelectEdgeStrength, selectEdgeStrength);

    const {
      colorMarker,
      highlightColor,
      markPrimaryColor,
      markSecondaryColor,
      selectColor,
      highlightStrength,
      selectStrength,
      dimColor,
      dimStrength,
      backgroundColor,
      colorSpace,
    } = rendererProps;
    const fill = colorMarker && !isMaterialColorMarker(rendererProps, props.marking);
    ValueCell.update(
      overlayValues.uHighlightFillColor,
      Color.toVec3Normalized(overlayValues.uHighlightFillColor.ref.value, highlightColor),
    );
    // a mark's tones: filled in their colors, edged by them darkened as the highlight's default edge is (`MarkingParams`)
    setTone(overlayValues.uMarkPrimaryFillColor, overlayValues.uMarkPrimaryEdgeColor, markPrimaryColor);
    setTone(overlayValues.uMarkSecondaryFillColor, overlayValues.uMarkSecondaryEdgeColor, markSecondaryColor);
    ValueCell.update(
      overlayValues.uSelectFillColor,
      Color.toVec3Normalized(overlayValues.uSelectFillColor.ref.value, selectColor),
    );
    ValueCell.updateIfChanged(overlayValues.uHighlightFillStrength, fill ? highlightStrength : 0);
    ValueCell.updateIfChanged(overlayValues.uSelectFillStrength, fill ? selectStrength : 0);
    ValueCell.update(overlayValues.uDimColor, Color.toVec3Normalized(overlayValues.uDimColor.ref.value, dimColor));
    ValueCell.updateIfChanged(overlayValues.uDimStrength, dim ? dimStrength : 0);

    const occlusionProps = props.postprocessing.occlusion;
    const shaded = dim || (fill && (highlightStrength > 0 || selectStrength > 0));
    const markingShading =
      !shaded || !shading
        ? 'off'
        : shading.name === 'traced'
          ? 'traced'
          : occlusionProps.name === 'on'
            ? 'ssao'
            : 'off';
    let needsUpdate = false;
    if (overlayValues.dMarkingShading.ref.value !== markingShading) {
      ValueCell.update(overlayValues.dMarkingShading, markingShading);
      needsUpdate = true;
    }
    if (shading?.name === 'ssao') {
      if (overlayValues.tSsaoDepth.ref.value !== shading.ssao || overlayValues.tDepth.ref.value !== shading.depth) {
        ValueCell.update(overlayValues.tSsaoDepth, shading.ssao);
        ValueCell.update(overlayValues.tDepth, shading.depth);
        needsUpdate = true;
      }
      if (overlayValues.dPackedDepth.ref.value !== shading.packedDepth) {
        ValueCell.update(overlayValues.dPackedDepth, shading.packedDepth);
        needsUpdate = true;
      }
      const width = 1 / overlayValues.uTexSizeInv.ref.value[0];
      const height = 1 / overlayValues.uTexSizeInv.ref.value[1];
      if (updateOcclusionUpsample(overlayValues, shading.ssao, Math.round(width), Math.round(height)))
        needsUpdate = true;
      ValueCell.updateIfChanged(overlayValues.uIsOrtho, camera.state.mode === 'orthographic' ? 1 : 0);
      ValueCell.updateIfChanged(overlayValues.uNear, camera.near);
      ValueCell.updateIfChanged(overlayValues.uFar, camera.far);
    }
    if (
      shading?.name === 'traced' &&
      (overlayValues.tBase.ref.value !== base || overlayValues.tShaded.ref.value !== shading.shaded)
    ) {
      ValueCell.update(overlayValues.tBase, base);
      ValueCell.update(overlayValues.tShaded, shading.shaded);
      needsUpdate = true;
    }
    const ssaoTransparent = shading?.name === 'ssao' ? shading.ssaoTransparent : null;
    ValueCell.updateIfChanged(overlayValues.uHasSsaoTransparent, !!ssaoTransparent);
    if (ssaoTransparent && overlayValues.tSsaoDepthTransparent.ref.value !== ssaoTransparent) {
      ValueCell.update(overlayValues.tSsaoDepthTransparent, ssaoTransparent);
      needsUpdate = true;
    }
    ValueCell.updateIfChanged(overlayValues.uHasTransparentDepth, !!transparentDepth);
    if (transparentDepth && overlayValues.tTransparentDepth.ref.value !== transparentDepth) {
      ValueCell.update(overlayValues.tTransparentDepth, transparentDepth);
      needsUpdate = true;
    }
    // the traced shading drawn in the scene's space (linear light where linear), the base encoded: compared in sRGB
    const shadedLinear = markingShading === 'traced' && colorSpace === 'linear';
    if (overlayValues.dShadedLinear.ref.value !== shadedLinear) {
      ValueCell.update(overlayValues.dShadedLinear, shadedLinear);
      needsUpdate = true;
    }
    // the edge rule's options compiled in or out (graphics spec, marking.md §2)
    if (overlayValues.dMarkingOccluderEdges.ref.value !== occluderEdges) {
      ValueCell.update(overlayValues.dMarkingOccluderEdges, occluderEdges);
      needsUpdate = true;
    }
    if (overlayValues.dMarkingCloseGaps.ref.value !== closeGaps) {
      ValueCell.update(overlayValues.dMarkingCloseGaps, closeGaps);
      needsUpdate = true;
    }
    if (needsUpdate) this.overlay.update();

    if (markingShading === 'ssao' && occlusionProps.name === 'on') {
      ValueCell.update(
        overlayValues.uOcclusionColor,
        Color.toVec3Normalized(overlayValues.uOcclusionColor.ref.value, occlusionProps.params.color),
      );
    }
    if (dim || markingShading !== 'off') {
      ValueCell.update(
        overlayValues.uFogColor,
        Color.toVec3Normalized(overlayValues.uFogColor.ref.value, backgroundColor),
      );
      ValueCell.updateIfChanged(overlayValues.uTransparentBackground, this.sceneTransparent);
    }
  }

  /** Forgets the base image, needed when the last render did not go through `present`. */
  invalidate() {
    this.base = undefined;
    this.output = undefined;
    this.baseShading = null;
    this.baseTransparentDepth = null;
    this.baseOpaqueDepth = null;
    this.baseSceneTransparent = false;
  }

  /** Whether `redraw` draws: a frame stored its base */
  get canRedraw() {
    return !!this.base;
  }

  /** Whether the layer is still missing samples that can be added by `redraw`. */
  get needsMoreSamples() {
    return !!this.base && this.sampleCount > 0 && this.sampleCount < this.offsets.length;
  }

  /**
   * Adds up to `samples` jittered samples to the marking layer (starting over if `restart`)
   * and blends it over `base`, either into the output (remembering `base` and the output for redraws)
   * or in place. Preparing (`b.drawing` false) leaves the layer and the remembered base as they are.
   */
  /**
   * Antialiases the mask with the antialias stage of `effects` from now on (a view's `EffectList.screen`, the draw
   * pass's `useEffects`); the others are not planned (no instances of theirs: on WebGL they compile on creation)
   */
  useEffects(effects: readonly ScreenEffect[]) {
    this.effects = effects;
    this.antialiasing?.use(effects);
  }

  private effects: readonly ScreenEffect[] = [];

  present(b: PassBuilder, ctx: RenderContext, props: Props, options: MarkingPresentOptions) {
    const { base, output, shading, transparentDepth } = options;
    const { viewport } = ctx.camera;
    const hasMarking = this.updateLayer(b, ctx, props, options);

    if (output) this.copyToOutput(b, base, output, viewport);
    else if (hasMarking) b.begin(base, { label: 'marking composite' });
    if (hasMarking) this.compositeLayer(b, viewport);

    if (!b.drawing) return;
    if (output && !(ctx.camera instanceof StereoCamera)) {
      this.base = base;
      this.output = output;
      this.baseShading = shading;
      this.baseTransparentDepth = transparentDepth;
      this.baseOpaqueDepth = options.opaqueDepth ?? null;
      this.baseSceneTransparent = !!options.sceneTransparent;
      if (options.opaqueDepthJitter) Vec2.copy(this.baseOpaqueDepthJitter, options.opaqueDepthJitter);
      else Vec2.set(this.baseOpaqueDepthJitter, 0, 0);
    } else {
      this.invalidate();
    }
  }

  /**
   * Redraws marking over the image of the last render to an output, into that output, without
   * re-rendering the scene. Returns false if that image is not available.
   */
  redraw(ctx: RenderContext, props: Props, offsets: number[][], restart: boolean, samples: number): boolean {
    if (!this.base) return false;

    // the objects another view was culled for since the last render (a ray's pick), or that changed: for this one again
    // as that render did, by its depth levels (the caller's: hidden marks shown as in it)
    const { renderer, camera, scene, frame } = ctx;
    if (!(camera instanceof StereoCamera) && MarkingPass.hasMarking(scene, props)) {
      renderer.update(camera, scene, frame);
      renderer.prepareCull(scene.primitives);
    }

    if (isTimingMode) this.graphics.timer.group('MarkingPass.redraw');
    this.present(this.renderBuilder, ctx, props, {
      base: this.base,
      output: this.output,
      offsets,
      restart,
      samples,
      shading: this.baseShading,
      transparentDepth: this.baseTransparentDepth,
      opaqueDepth: this.baseOpaqueDepth,
      opaqueDepthJitter: this.baseOpaqueDepthJitter,
      sceneTransparent: this.baseSceneTransparent,
    });
    this.graphics.flush();
    if (isTimingMode) this.graphics.timer.groupEnd('MarkingPass.redraw');
    return true;
  }

  /** Returns false if there is no marking. */
  private updateLayer(b: PassBuilder, ctx: RenderContext, props: Props, options: MarkingPresentOptions): boolean {
    const { base, offsets, restart, samples, shading, transparentDepth, asIfMarked, stereo } = options;
    const { renderer, camera, scene, frame } = ctx;
    if (camera instanceof StereoCamera || camera.disabled || !(asIfMarked || MarkingPass.hasMarking(scene, props))) {
      if (b.drawing) this.sampleCount = 0;
      return false;
    }

    const colorMarker = props.renderer?.colorMarker ?? renderer.props.colorMarker;
    const dimStrength = props.renderer?.dimStrength ?? renderer.props.dimStrength;
    // nothing to dim when everything is marked
    const dim = colorMarker && dimStrength > 0 && scene.markerAverage < 1;
    // dimming needs to know where marked objects are visible
    const depthTest = props.marking.ghostEdgeStrength < 1 || dim;
    // the base's background transparent as it was composed (an underlay beneath it), not only where the canvas's is
    this.sceneTransparent = props.transparentBackground || !!options.sceneTransparent;
    // Only a known solid background can supply the uncovered part of a silhouette (marking.md §2).
    const pp = props.postprocessing;
    const solid =
      !this.sceneTransparent && (!pp.enabled || (pp.background.variant.name === 'off' && pp.outline.name === 'off'));
    const aa = pp.enabled ? pp.antialiasing.name : 'off';
    ValueCell.updateIfChanged(
      this.overlay.values.uDimSilhouettes,
      dim && solid && (aa === 'smaa' || (aa === 'off' && offsets.length > 1)),
    );
    const depthJitter = options.opaqueDepthJitter;
    // the scene's depth read shifted (a sample's jitter other than the one it was drawn with)
    // a camera, or a stereo eye jittered through its stereo camera
    const jitterable = camera instanceof Camera || !!stereo;
    const shifted =
      (offsets.length > 1 && jitterable) || (!!depthJitter && (depthJitter[0] !== 0 || depthJitter[1] !== 0));
    const sceneDepth = this.getSceneDepth(scene, props, options.opaqueDepth ?? null, transparentDepth, dim, shifted);

    if (!b.drawing) {
      // the samples draw alike, one is enough to request their pipelines
      this.update(props, renderer.props, dim, depthTest, shading, base.texture, transparentDepth, camera);
      this.planSample(b, ctx, props, depthTest, dim, !!asIfMarked, 1, sceneDepth);
      return true;
    }

    if (restart || offsets !== this.offsets) {
      this.offsets = offsets;
      this.sampleCount = 0;
    }

    const end = Math.min(this.sampleCount + samples, offsets.length);
    if (this.sampleCount >= end) {
      // traced shading comes from the base image, which keeps converging; the textures of a single sample are still there
      if (shading?.name === 'traced' && offsets.length === 1) {
        this.update(props, renderer.props, dim, depthTest, shading, base.texture, transparentDepth, camera);
        this.renderOverlay(b, ctx.camera.viewport, 1);
      }
      return true;
    }

    if (isTimingMode) this.graphics.timer.group('MarkingPass.updateLayer');
    const jitter = offsets.length > 1 && jitterable;
    const jittered = (stereo ?? camera) as Camera | StereoCamera;
    const { x, y, width, height } = camera.viewport;

    renderer.setDrawingBufferSize(this.maskTarget.getWidth(), this.maskTarget.getHeight());
    renderer.setPixelRatio(ctx.helper.screen.pixelRatio);
    renderer.setViewport(x, y, width, height);
    this.update(props, renderer.props, dim, depthTest, shading, base.texture, transparentDepth, camera);

    for (; this.sampleCount < end; ++this.sampleCount) {
      const offset = offsets[this.sampleCount];
      if (jitter) setJitter(jittered, offset);
      renderer.update(camera, scene, frame);

      // the scene SSAO is computed without jitter, see `MultiSamplePass`: an image jittered by `j` is the unjittered one
      // read `j` pixels away (a top-left origin, `WindowRectTag` 'offset')
      ValueCell.update(
        this.overlay.values.uOcclusionOffset,
        Vec2.set(
          this.overlay.values.uOcclusionOffset.ref.value,
          jitter ? offset[0] / width : 0,
          jitter ? offset[1] / height : 0,
        ),
      );
      if (sceneDepth) {
        // the scene's depth at this sample's pixel: read the jitters' difference away
        const sx = jitter ? offset[0] : 0;
        const sy = jitter ? offset[1] : 0;
        Vec2.set(
          this.sceneDepthShift,
          sx - (depthJitter ? depthJitter[0] : 0),
          sy - (depthJitter ? depthJitter[1] : 0),
        );
      }
      this.planSample(b, ctx, props, depthTest, dim, !!asIfMarked, 1 / (this.sampleCount + 1), sceneDepth);
    }

    if (jitter) clearJitter(jittered);
    if (isTimingMode) this.graphics.timer.groupEnd('MarkingPass.updateLayer');
    return true;
  }

  /**
   * What hides marked fragments, read from the scene's depth instead of drawn again: its opaque depth (`opaqueDepth`)
   * and, where unmarked transparent objects are less transparent than `transparentThreshold`, its front transparent
   * layer (`transparentDepth`). Null where the scene's depth does not hold all of it: without an opaque depth texture,
   * with direct volumes (not in it), with transparent objects to hide marking and no transparent layer drawn, or to
   * dim (`dim`) and no transparent layer drawn (the dim pass takes the unmarked objects' coverage from the marking
   * depth, the overlay a transparent layer's from `transparentDepth`: without it, transparent objects the opaque depth
   * lacks were not dimmed, the default preset's water), or to dim with the depth read `shifted` (multi-sampled: the
   * farthest of the four texels around, right for the mask's test, erodes the unmarked objects' silhouettes by up to a
   * pixel, an undimmed rim); the marking depth pass then draws it
   */
  private getSceneDepth(
    scene: Scene,
    props: Props,
    opaqueDepth: Texture | null,
    transparentDepth: Texture | null,
    dim: boolean,
    shifted: boolean,
  ): SceneDepth | null {
    if (!opaqueDepth || scene.volumes.renderables.length > 0 || (dim && shifted)) return null;
    const transparent = scene.opacityAverage < 1;
    const transparentHides = transparent && scene.transparencyMin < props.marking.transparentThreshold;
    if ((transparentHides || (dim && transparent)) && !transparentDepth) return null;
    return { opaque: opaqueDepth, transparent: transparentHides ? transparentDepth : null };
  }

  /** The marking depth from `sceneDepth` (a quad), see `getSceneDepth` */
  private planSceneDepth(b: PassBuilder, props: Props, sceneDepth: SceneDepth, viewport: Viewport) {
    if (!this.sceneDepth) {
      this.sceneDepth = getMarkingDepthRenderable(this.graphics, this.depthTarget.texture, sceneDepth.opaque);
    }
    const renderable = this.sceneDepth;
    const { values } = renderable;
    let needsUpdate = false;
    if (values.tDepth.ref.value !== sceneDepth.opaque) {
      ValueCell.update(values.tDepth, sceneDepth.opaque);
      needsUpdate = true;
    }
    if (sceneDepth.transparent && values.tTransparentDepth.ref.value !== sceneDepth.transparent) {
      ValueCell.update(values.tTransparentDepth, sceneDepth.transparent);
      needsUpdate = true;
    }
    if (needsUpdate) renderable.update();
    ValueCell.updateIfChanged(values.uHasTransparentDepth, !!sceneDepth.transparent);
    ValueCell.updateIfChanged(values.uTransparentThreshold, props.marking.transparentThreshold);
    if (!Vec2.areEqual(values.uShift.ref.value, this.sceneDepthShift)) {
      ValueCell.update(values.uShift, Vec2.copy(values.uShift.ref.value, this.sceneDepthShift));
    }
    if (b.drawing) updateBounds(values.uBounds, viewport, this.depthTarget.getWidth(), this.depthTarget.getHeight());
    b.quad(renderable, RenderState.Default);
  }

  /** The depth and mask of a sample and its marking blended into the layer (`asIfMarked`: all objects) */
  private planSample(
    b: PassBuilder,
    ctx: RenderContext,
    props: Props,
    depthTest: boolean,
    dim: boolean,
    asIfMarked: boolean,
    weight: number,
    sceneDepth: SceneDepth | null,
  ) {
    const { renderer, scene } = ctx;
    const camera = ctx.camera as ICamera;
    // direct volumes write the depth where they look solid (their `surfaceOpacity`); none: no pass (a replay of an empty
    // list still costs)
    const volumes = this.graphics.capabilities.fragDepth && scene.volumes.renderables.length > 0;
    if (depthTest) {
      b.begin(this.depthPass, { label: 'marking depth' });
      if (b.drawing) renderer.clearDepth(true);
      if (sceneDepth) {
        if (b.drawing) this.setViewport(camera.viewport);
        this.planSceneDepth(b, props, sceneDepth, camera.viewport);
      } else if (asIfMarked || scene.markerAverage !== 1) {
        // when everything is marked there is nothing to occlude with, but the cleared depth is still needed
        b.renderer(
          { name: 'markingDepth' },
          scene.primitives,
          () => renderer.renderMarkingDepth(scene.primitives, camera),
          asIfMarked,
        );
        if (volumes) {
          b.renderer(
            { name: 'markingDepth' },
            scene.volumes,
            () => renderer.renderMarkingDepth(scene.volumes, camera),
            asIfMarked,
          );
        }
      }
    }

    b.begin(this.maskPass, { label: 'marking mask' });
    if (b.drawing) renderer.clear(false, true);
    // the mask draws marked objects only: as if marked, all objects
    b.renderer(
      { name: 'markingMask' },
      scene.primitives,
      () =>
        renderer.renderMarkingMask(
          scene.primitives,
          camera,
          depthTest ? this.depthTarget.texture : null,
          props.marking.markInvisible,
        ),
      asIfMarked,
    );
    if (volumes) {
      b.renderer(
        { name: 'markingMask' },
        scene.volumes,
        () =>
          renderer.renderMarkingMask(
            scene.volumes,
            camera,
            depthTest ? this.depthTarget.texture : null,
            props.marking.markInvisible,
          ),
        asIfMarked,
      );
    }

    this.renderSample(b, camera, scene, props.postprocessing, weight, dim);
  }

  /** the chain of the antialias stage's effects (built in or not: those listed and on draw, `antialias`) */
  private getAntialiasing(props: PostprocessingProps): EffectChain | null {
    if (!props.enabled) return null;

    if (!this.antialiasing) {
      // linear, as the overlay samples the mask between texels for the edges
      this.antialiasing = new EffectChain(
        this.targets,
        this.effects,
        this.maskTarget.getWidth(),
        this.maskTarget.getHeight(),
        'linear',
      );
    }
    return this.antialiasing;
  }

  /** Antialiases `input` into `output`, returns the texture to use. */
  private antialias(
    b: PassBuilder,
    camera: ICamera,
    scene: Scene,
    props: PostprocessingProps,
    input: RenderTarget,
    output: RenderTarget,
  ): Texture {
    const aa = this.getAntialiasing(props);
    const io = { input, output, products: NoProducts, camera, scene };
    return aa?.plan(b, io, props, AntialiasStage) ? output.texture : input.texture;
  }

  private getDim() {
    if (!this.dim) {
      const width = this.maskTarget.getWidth();
      const height = this.maskTarget.getHeight();
      this.dim = {
        // linear so that it can be used as antialiasing input
        target: this.targets.createRenderTarget(width, height, 'none', 'uint8', 'linear'),
        // Four bilinear samples at the pixel corners reach all eight neighbours in the overlay.
        aaTarget: this.targets.createRenderTarget(width, height, 'none', 'uint8', 'linear'),
        renderable: getDimRenderable(this.graphics, this.depthTarget.texture, this.maskTarget.texture),
      };
    }
    return this.dim;
  }

  /** Renders the antialiased coverage of the visible unmarked geometry, from the depth and raw mask of the current sample. */
  private renderDim(b: PassBuilder, camera: ICamera, scene: Scene, postprocessingProps: PostprocessingProps): Texture {
    const { target, aaTarget, renderable } = this.getDim();
    const { values } = renderable;
    ValueCell.updateIfChanged(values.uIsOrtho, camera.state.mode === 'orthographic' ? 1 : 0);
    ValueCell.updateIfChanged(values.uNear, camera.near);
    ValueCell.updateIfChanged(values.uFar, camera.far);
    ValueCell.updateIfChanged(values.uFogNear, camera.fogNear);
    ValueCell.updateIfChanged(values.uFogFar, camera.fogFar);

    b.begin(target, { label: 'marking dim' });
    if (b.drawing) {
      this.setViewport(camera.viewport);
      this.graphics.setRenderState(RenderState.Default);
      this.graphics.clear({ color: [0, 0, 0, 0] });
    }
    b.quad(renderable, RenderState.Default);

    return this.antialias(b, camera, scene, postprocessingProps, target, aaTarget);
  }

  /** Blends the marking of the current mask into the layer, with `weight` for the new sample. */
  private renderSample(
    b: PassBuilder,
    camera: ICamera,
    scene: Scene,
    postprocessingProps: PostprocessingProps,
    weight: number,
    dim: boolean,
  ) {
    const timing = isTimingMode && b.drawing;
    if (timing) this.graphics.timer.group('MarkingPass.renderSample');

    const dimTexture = dim ? this.renderDim(b, camera, scene, postprocessingProps) : this.maskTarget.texture;
    const aa = this.getAntialiasing(postprocessingProps);
    const maskTexture = aa
      ? this.antialias(b, camera, scene, postprocessingProps, this.maskTarget, aa.target)
      : this.maskTarget.texture;

    if (this.overlay.values.tMaskTexture.ref.value !== maskTexture) {
      ValueCell.update(this.overlay.values.tMaskTexture, maskTexture);
      this.overlay.update();
    }
    if (this.overlay.values.tDimTexture.ref.value !== dimTexture) {
      ValueCell.update(this.overlay.values.tDimTexture, dimTexture);
      this.overlay.update();
    }

    this.renderOverlay(b, camera.viewport, weight);
    if (timing) this.graphics.timer.groupEnd('MarkingPass.renderSample');
  }

  /** Blends the overlay of the current sample's textures into the layer, with `weight` for the new sample. */
  private renderOverlay(b: PassBuilder, viewport: Viewport, weight: number) {
    b.begin(this.layerTarget, { label: 'marking overlay' });
    if (b.drawing) {
      this.setViewport(viewport);
      updateBounds(this.overlay.values.uBounds, viewport, this.layerTarget.getWidth(), this.layerTarget.getHeight());
      // running average: the first sample (weight 1) replaces the previous content
      this.graphics.setBlendConstant(weight, weight, weight, weight);
    }
    b.quad(this.overlay, RenderState.Constant);
  }

  /** Blends the layer over the target of the open render pass. */
  private compositeLayer(b: PassBuilder, viewport: Viewport) {
    if (b.drawing) this.setViewport(viewport);
    b.quad(this.composite, RenderState.Premultiplied);
  }

  private copyToOutput(b: PassBuilder, src: RenderTarget, output: 'drawing-buffer' | RenderTarget, viewport: Viewport) {
    const copy = getSharedCopyRenderable(this.graphics, src.texture);
    b.begin(output, { label: 'copy' });
    if (b.drawing) this.setViewport(viewport);
    b.quad(copy, RenderState.Default);
  }

  /** Frees its programs on the context, which may outlive the pass (`Passes.destroy`); the pass is not drawn after */
  destroy() {
    this.overlay.dispose();
    this.composite.dispose();
    this.sceneDepth?.dispose();
    this.sceneDepth = null;
  }
}

//

/** What hides marked fragments in the scene's depth, see `MarkingPass.getSceneDepth` */
type SceneDepth = { readonly opaque: Texture; readonly transparent: Texture | null };

export const MarkingDepthSchema = {
  ...QuadSchema,
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tTransparentDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  uHasTransparentDepth: UniformSpec('b'),
  uTransparentThreshold: UniformSpec('f'),
  /** pixels, a top-left origin */
  uShift: { ...UniformSpec('v2'), windowRect: 'offset' as const },
};
export const MarkingDepthShaderCode = ShaderCode('marking-depth');
type MarkingDepthRenderable = ComputeRenderable<Values<typeof MarkingDepthSchema>>;

function getMarkingDepthRenderable(ctx: GraphicsContext, target: Texture, depth: Texture): MarkingDepthRenderable {
  const values: Values<typeof MarkingDepthSchema> = {
    ...QuadValues,
    tDepth: ValueCell.create(depth),
    // placeholder until a transparent layer is read
    tTransparentDepth: ValueCell.create(depth),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / target.getWidth(), 1 / target.getHeight())),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uHasTransparentDepth: ValueCell.create(false),
    uTransparentThreshold: ValueCell.create(0.4),
    uShift: ValueCell.create(Vec2()),
  };

  const schema = { ...MarkingDepthSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', MarkingDepthShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

export const DimSchema = {
  ...QuadSchema,
  tDepthTexture: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tMaskTexture: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  uIsOrtho: UniformSpec('f'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uFogNear: UniformSpec('f'),
  uFogFar: UniformSpec('f'),
};
export const DimShaderCode = ShaderCode('dim');
type DimRenderable = ComputeRenderable<Values<typeof DimSchema>>;

function getDimRenderable(ctx: GraphicsContext, depthTexture: Texture, maskTexture: Texture): DimRenderable {
  const width = maskTexture.getWidth();
  const height = maskTexture.getHeight();

  const values: Values<typeof DimSchema> = {
    ...QuadValues,
    tDepthTexture: ValueCell.create(depthTexture),
    tMaskTexture: ValueCell.create(maskTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),
    uIsOrtho: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uFogNear: ValueCell.create(1),
    uFogFar: ValueCell.create(10000),
  };

  const schema = { ...DimSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', DimShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

//

export const OverlaySchema = {
  ...QuadSchema,
  tMaskTexture: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tDimTexture: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  /** the mask is read within the view's rectangle: past it, it is not the view's (graphics spec, effects.md §5) */
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  uHighlightEdgeColor: UniformSpec('v3'),
  /** a mark's tones' edges: their fill colors darkened as the highlight's default edge */
  uMarkPrimaryEdgeColor: UniformSpec('v3'),
  uMarkSecondaryEdgeColor: UniformSpec('v3'),
  uSelectEdgeColor: UniformSpec('v3'),
  uHighlightEdgeStrength: UniformSpec('f'),
  uSelectEdgeStrength: UniformSpec('f'),
  uGhostEdgeStrength: UniformSpec('f'),
  uDepthTest: UniformSpec('b'),
  uInnerEdgeFactor: UniformSpec('f'),
  uEdgeScale: UniformSpec('f'),
  uHighlightFillColor: UniformSpec('v3'),
  uMarkPrimaryFillColor: UniformSpec('v3'),
  uMarkSecondaryFillColor: UniformSpec('v3'),
  uSelectFillColor: UniformSpec('v3'),
  uHighlightFillStrength: UniformSpec('f'),
  uSelectFillStrength: UniformSpec('f'),
  uDimColor: UniformSpec('v3'),
  uDimStrength: UniformSpec('f'),
  uDimSilhouettes: UniformSpec('b'),
  tSsaoDepth: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uOcclusionColor: UniformSpec('v3'),
  uFogColor: UniformSpec('v3'),
  uTransparentBackground: UniformSpec('b'),
  uOcclusionOffset: { ...UniformSpec('v2'), windowRect: 'offset' as const },
  /** the SSAO targets have a lower resolution, see `getSsaoUpsampled`; with the scene's opaque depth */
  dOcclusionUpsample: DefineSpec('boolean'),
  uOcclusionTexSize: UniformSpec('v2'),
  /** the frame's size in the SSAO targets' texels (`updateOcclusionUpsample`) */
  uOcclusionGridSize: UniformSpec('v2'),
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  dPackedDepth: DefineSpec('boolean'),
  uIsOrtho: UniformSpec('f'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  tBase: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tShaded: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  dMarkingShading: DefineSpec('string', ['off', 'ssao', 'traced']),
  /** `tShaded` in linear light (the linear colour space): encoded before compared with the base */
  dShadedLinear: DefineSpec('boolean'),
  tSsaoDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uHasSsaoTransparent: UniformSpec('b'),
  tTransparentDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uHasTransparentDepth: UniformSpec('b'),
  /** an edge where an unmarked occluder crosses a mark (`MarkingParams.occluderEdges`) */
  dMarkingOccluderEdges: DefineSpec('boolean'),
  /** no edge across a gap narrower than about one edge (`MarkingParams.closeGaps`) */
  dMarkingCloseGaps: DefineSpec('boolean'),
};
export const OverlayShaderCode = ShaderCode('overlay');
type OverlayRenderable = ComputeRenderable<Values<typeof OverlaySchema>>;

function getOverlayRenderable(ctx: GraphicsContext, maskTexture: Texture): OverlayRenderable {
  const width = maskTexture.getWidth();
  const height = maskTexture.getHeight();

  const values: Values<typeof OverlaySchema> = {
    ...QuadValues,
    tMaskTexture: ValueCell.create(maskTexture),
    // placeholder until dimming is used
    tDimTexture: ValueCell.create(maskTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uHighlightEdgeColor: ValueCell.create(Vec3()),
    uMarkPrimaryEdgeColor: ValueCell.create(Vec3()),
    uMarkSecondaryEdgeColor: ValueCell.create(Vec3()),
    uSelectEdgeColor: ValueCell.create(Vec3()),
    uHighlightEdgeStrength: ValueCell.create(1),
    uSelectEdgeStrength: ValueCell.create(1),
    uGhostEdgeStrength: ValueCell.create(0),
    uDepthTest: ValueCell.create(false),
    uInnerEdgeFactor: ValueCell.create(0),
    uEdgeScale: ValueCell.create(1),
    uHighlightFillColor: ValueCell.create(Vec3()),
    uMarkPrimaryFillColor: ValueCell.create(Vec3()),
    uMarkSecondaryFillColor: ValueCell.create(Vec3()),
    uSelectFillColor: ValueCell.create(Vec3()),
    uHighlightFillStrength: ValueCell.create(0),
    uSelectFillStrength: ValueCell.create(0),
    uDimColor: ValueCell.create(Vec3()),
    uDimStrength: ValueCell.create(0),
    uDimSilhouettes: ValueCell.create(false),
    // placeholders until marking shading is used
    tSsaoDepth: ValueCell.create(maskTexture),
    uOcclusionColor: ValueCell.create(Vec3()),
    uFogColor: ValueCell.create(Vec3()),
    uTransparentBackground: ValueCell.create(false),
    uOcclusionOffset: ValueCell.create(Vec2()),
    dOcclusionUpsample: ValueCell.create(false),
    uOcclusionTexSize: ValueCell.create(Vec2()),
    uOcclusionGridSize: ValueCell.create(Vec2()),
    tDepth: ValueCell.create(maskTexture),
    dPackedDepth: ValueCell.create(false),
    uIsOrtho: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    tBase: ValueCell.create(maskTexture),
    tShaded: ValueCell.create(maskTexture),
    dMarkingShading: ValueCell.create('off'),
    dShadedLinear: ValueCell.create(false),
    tSsaoDepthTransparent: ValueCell.create(maskTexture),
    uHasSsaoTransparent: ValueCell.create(false),
    tTransparentDepth: ValueCell.create(maskTexture),
    uHasTransparentDepth: ValueCell.create(false),
    dMarkingOccluderEdges: ValueCell.create(false),
    dMarkingCloseGaps: ValueCell.create(false),
  };

  const schema = { ...OverlaySchema };
  const renderItem = ctx.createComputeRenderItem('triangles', OverlayShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
