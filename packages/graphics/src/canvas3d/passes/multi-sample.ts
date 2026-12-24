/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type PassBuilder } from './pass-builder.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { GraphicsContext, RenderTargetType } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import { ValueCell } from '@molstar/core/util';
import { Vec2 } from '@molstar/core/math/linear-algebra';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { createComputeRenderable, type ComputeRenderable } from '@molstar/graphics/gl/renderable';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { PostprocessingProps } from './postprocessing.js';
import type { DrawPass } from './draw.js';
import { getHdrColorType } from './hdr.js';
import { OverlayPass } from './overlay.js';
import type { RenderContext } from '../util.js';
import type { MarkingPresentOptions, MarkingProps } from './marking.js';
import type { ClipGhostOption } from './clip-ghost.js';
import { isTimingMode } from '@molstar/core/util/debug';
import { clearJitter, getJitterOffsets, getTemporalSamplesPerFrame, setJitter } from './jitter.js';
import { StereoCamera } from '../camera/stereo.js';
import type { Viewport } from '../camera/util.js';
import { colorEncoding, FrameProductTable, type FrameProducts } from './products.js';
import type { PassTargets } from './pass-targets.js';
import { ViewHistory, type ViewHistoryEntry } from '../view-history.js';
import { MultiSampleParams, type MultiSampleProps } from './params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/multi-sample.glsl-programs.js';
import './programs/multi-sample.wgsl-programs.js';

export { MultiSampleParams, type MultiSampleProps };

export const ComposeSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSize: UniformSpec('v2'),
  uWeight: UniformSpec('f'),
};
export const ComposeShaderCode = ShaderCode('multi-sample-compose');
type ComposeRenderable = ComputeRenderable<Values<typeof ComposeSchema>>;

function getComposeRenderable(ctx: GraphicsContext, colorTexture: Texture): ComposeRenderable {
  const values: Values<typeof ComposeSchema> = {
    ...QuadValues,
    tColor: ValueCell.create(colorTexture),
    uTexSize: ValueCell.create(Vec2.create(colorTexture.getWidth(), colorTexture.getHeight())),
    uWeight: ValueCell.create(1.0),
  };

  const schema = { ...ComposeSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', ComposeShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

type Props = {
  multiSample: MultiSampleProps;
  postprocessing: PostprocessingProps;
  marking: MarkingProps;
  clipGhost: ClipGhostOption;
  transparentBackground: boolean;
  dpoitIterations: number;
  volumeResolutionScale: number;
};

/**
 * What multi-sampling keeps of a view across frames (`ViewHistory`): the average of the samples so far (temporal: over
 * frames) and whether it holds the first frame
 */
class MultiSampleHistory implements ViewHistoryEntry {
  readonly composeTarget: RenderTarget;
  /**
   * whether the compose target has the unjittered first frame (temporal): not where it was presented from the draw
   * pass's color target (to an output, as while the camera moves), copied from it when sample 1 follows
   */
  seeded = false;
  /**
   * another view drew the draw pass since this view's last frame (`MultiSamplePass.invalidateInput`): the first frame,
   * which a later frame seeds from and whose occlusion its samples reuse, is drawn again
   */
  inputStale = false;
  /**
   * whether the compose target holds the frame's image whole (the average of the samples drawn so far): what
   * `presentOutput` draws the output effects over; not after a lazy first frame (presented from the color target)
   */
  kept = false;

  constructor(targets: PassTargets, width: number, height: number, type: RenderTargetType) {
    this.composeTarget = targets.createRenderTarget(width, height, 'none', type);
  }

  setSize(width: number, height: number) {
    if (width === this.composeTarget.getWidth() && height === this.composeTarget.getHeight()) return;
    this.composeTarget.setSize(width, height);
  }

  getByteCount() {
    return this.composeTarget.getByteCount();
  }

  dispose() {
    this.composeTarget.destroy();
  }
}

export class MultiSamplePass {
  /** its programs: multi-sampling turned off where the backend lacks one (`limitToSupported`) */
  static readonly programs: readonly ShaderCode[] = [ComposeShaderCode];

  static isEnabled(props: MultiSampleProps) {
    return props.mode !== 'off';
  }

  /** The samples' order of a view (`MultiSampleHelper`): a canvas's */
  createHelper() {
    return new MultiSampleHelper(this);
  }

  /**
   * accumulated samples, marking is only blended into it when not rendering to an output; rendering to an
   * output, the compose target holds them
   */
  readonly colorTarget: RenderTarget;

  /** the view drawn (`use`): its compose target and seed */
  private current!: MultiSampleHistory;
  /** the history of frames drawn without a view's (`RenderContext.history`: an image's) */
  private readonly own = new ViewHistory();
  private get composeTarget() {
    return this.current.composeTarget;
  }
  /** made on first use (`compose`): its program linked only where multi-sampling draws */
  private _compose: ComposeRenderable | undefined;
  private get compose() {
    return (this._compose ??= getComposeRenderable(this.graphics, this.drawPass.colorTarget.texture));
  }
  private readonly renderBuilder: PassBuilder;
  /** what the last frame drawn drew: the image marking composes over, the rest the last sample's (jittered) */
  private readonly _products = new FrameProductTable();
  /**
   * the products an output-only frame plans its effects with (`presentOutput`): those of the last frame drawn
   * (`_products`), not the draw pass's last plan's, which a plan that drew nothing since replaced (a precompile, another
   * view's or other props' prepare)
   */
  private readonly keptProducts = new FrameProductTable();
  get products(): FrameProducts {
    return this._products;
  }

  constructor(
    private graphics: GraphicsContext,
    private drawPass: DrawPass,
  ) {
    const { floatBlend, halfFloatRenderTarget } = graphics.capabilities;
    const width = drawPass.colorTarget.getWidth();
    const height = drawPass.colorTarget.getHeight();
    this.colorTarget = drawPass.targets.createRenderTarget(width, height, 'none');
    this.composeType = halfFloatRenderTarget ? 'fp16' : floatBlend ? 'float32' : 'uint8';
    this.renderBuilder = drawPass.targets.createRenderBuilder();
  }

  private readonly composeType: RenderTargetType;

  /** The state of `history`'s view (the pass's own where undefined), made on first use, at the current size */
  private stateOf(history = this.own) {
    const { targets, colorTarget } = this.drawPass;
    const width = colorTarget.getWidth();
    const height = colorTarget.getHeight();
    const state = history.get(this, () =>
      targets.ownedBy(history, () => new MultiSampleHistory(targets, width, height, this.composeType)),
    );
    state.setSize(width, height);
    return state;
  }

  /** Draws for `history`'s view: the state the pass reads until the next `use` */
  private use(history?: ViewHistory) {
    this.current = this.stateOf(history);
    return this.current;
  }

  /** Bytes of the pass's targets and of its own history (the views' are theirs, `ViewHistory.getByteCount`) */
  getByteCount() {
    return this.colorTarget.getByteCount() + this.own.getByteCount();
  }

  /** The draw pass's targets were drawn by another view since `history`'s last frame */
  invalidateInput(history?: ViewHistory) {
    this.stateOf(history).inputStale = true;
  }

  syncSize() {
    const width = this.drawPass.colorTarget.getWidth();
    const height = this.drawPass.colorTarget.getHeight();

    if (width !== this.colorTarget.getWidth() || height !== this.colorTarget.getHeight()) {
      this.colorTarget.setSize(width, height);
    }
    const compose = this._compose;
    if (compose) {
      const [w, h] = compose.values.uTexSize.ref.value;
      if (width !== w || height !== h) {
        ValueCell.update(compose.values.uTexSize, Vec2.set(compose.values.uTexSize.ref.value, width, height));
      }
    }
  }

  render(sampleIndex: number, ctx: RenderContext, props: Props, forceOn: boolean) {
    return this.plan(this.renderBuilder, sampleIndex, ctx, props, forceOn);
  }

  /**
   * What `render` draws, see `PassBuilder`; preparing covers all samples (and both the first and the following frames
   * of temporal multi-sampling) and returns `sampleIndex` unchanged
   */
  plan(b: PassBuilder, sampleIndex: number, ctx: RenderContext, props: Props, forceOn: boolean) {
    this.syncSize();
    // the average's copy and the output effects' result: the light above 1 kept in the extended range
    b.setType(this.colorTarget, this.drawPass.extended ? getHdrColorType(this.graphics) : 'uint8');
    this.use(ctx.history);
    this.drawPass.useEffects(ctx.effects, props.postprocessing.priority);
    if (props.multiSample.mode === 'temporal' && !forceOn) {
      if (!b.drawing) {
        this.planTemporalMultiSample(b, -1, ctx, props);
        this.planTemporalMultiSample(b, 0, ctx, props);
        return sampleIndex;
      }
      return this.planTemporalMultiSample(b, sampleIndex, ctx, props);
    } else {
      this.planMultiSample(b, ctx, props);
      return -2;
    }
  }

  private planMultiSample(b: PassBuilder, ctx: RenderContext, props: Props) {
    const { camera, output } = ctx;
    // the samples stay in the draw pass's targets, without the chain's `output` effects (drawn on their average)
    const sampleCtx = { ...ctx, output: undefined, phase: 'sample' as const };
    const { compose, composeTarget, drawPass, graphics } = this;
    const timing = isTimingMode && b.drawing;
    if (timing) graphics.timer.group('MultiSamplePass.renderMultiSample');

    // based on the Multisample Anti-Aliasing Render Pass
    // contributed to three.js by bhouston / http://clara.io/
    //
    // This manual approach to MSAA re-renders the scene once for
    // each sample with camera jitter and accumulates the results.
    const offsetList = getJitterOffsets(props.multiSample.sampleLevel);

    const { x, y, width, height } = camera.viewport;
    const baseSampleWeight = 1.0 / offsetList.length;
    const roundingRange = 1 / 32;

    ValueCell.update(compose.values.tColor, drawPass.getColorTarget(ctx, props.postprocessing, 'sample').texture);
    compose.update();

    // render the scene multiple times, each slightly jitter offset
    // from the last and accumulate the results (preparing: the first sample draws as all of them)
    const sampleCount = b.drawing ? offsetList.length : 1;
    for (let i = 0; i < sampleCount; ++i) {
      const offset = offsetList[i];
      if (b.drawing) setJitter(camera, offset);

      // the theory is that equal weights for each sample lead to an accumulation of rounding
      // errors. The following equation varies the sampleWeight per sample so that it is uniformly
      // distributed across a range of values whose rounding errors cancel each other out.
      const uniformCenteredDistribution = -0.5 + (i + 0.5) / offsetList.length;
      const sampleWeight = baseSampleWeight + roundingRange * uniformCenteredDistribution;
      ValueCell.update(compose.values.uWeight, sampleWeight);

      // render scene
      if (i === 0 || !props.multiSample.reuseOcclusion) {
        drawPass.postprocessing.setOcclusionOffset(0, 0);
        // its own occlusion: with a kernel of its own, the samples' noise averages out
        drawPass.postprocessing.occlusionKernel = i;
      } else {
        drawPass.postprocessing.setOcclusionOffset(offset[0] / width, offset[1] / height);
      }
      drawPass.plan(b, sampleCtx, props, true);

      // compose rendered scene with compose target
      b.begin(composeTarget, { label: 'multi-sample compose' });
      if (b.drawing) {
        graphics.setRenderState(RenderState.Additive);
        graphics.setViewport(x, y, width, height);
        graphics.setScissor(x, y, width, height);
        if (i === 0) graphics.clear({ color: [0, 0, 0, 0] });
      }
      b.quad(compose, RenderState.Additive);
    }

    drawPass.postprocessing.setOcclusionOffset(0, 0);
    drawPass.postprocessing.occlusionKernel = 0;
    if (b.drawing) {
      clearJitter(camera);
      // every sample drawn again: what another view drew is replaced (`invalidateInput`)
      this.current.inputStale = false;
      this.current.kept = true;
    }

    // the output gets a copy of the compose target (`MarkingPass.present`); in place, marking needs a copy of
    // its own. The chain's `output` effects draw the average into the color target
    const effects = this.planOutputEffects(b, ctx, props, composeTarget);
    // the host's layer over the average (`afterChain`) goes into a copy: never into the compose target. Also while
    // preparing (the copy's pipeline) and collecting the targets used (the copy's target), though the layer is drawn only
    const host = ctx.helper.layers.has('afterChain');
    if (!effects && (!output || host)) this.copyToColorTarget(b, camera.viewport);

    const base = effects || !output || host ? this.colorTarget : composeTarget;
    if (b.drawing) this.setProducts(base, this.isLinear);
    drawPass.drawLayer(b, ctx, 'afterChain', base, 'read-only', this.products);
    this.presentMarking(b, ctx, props, {
      base,
      output,
      offsets: offsetList,
      restart: true,
      samples: offsetList.length,
      shading: drawPass.getMarkingShading(ctx.scene, props.postprocessing),
      transparentDepth: drawPass.getMarkingTransparentDepth(ctx.scene, props.postprocessing),
      opaqueDepth: drawPass.getMarkingOpaqueDepth(),
      opaqueDepthJitter: drawPass.getMarkingOpaqueDepthJitter(),
    });
    if (timing) graphics.timer.groupEnd('MultiSamplePass.renderMultiSample');
  }

  private planTemporalMultiSample(b: PassBuilder, sampleIndex: number, ctx: RenderContext, props: Props) {
    const { camera, output } = ctx;
    // the samples stay in the draw pass's targets, without the chain's `output` effects (drawn on their average)
    const sampleCtx = { ...ctx, output: undefined, phase: 'sample' as const };
    const { compose, composeTarget, drawPass, graphics } = this;
    const timing = isTimingMode && b.drawing;
    if (timing) graphics.timer.group('MultiSamplePass.renderTemporalMultiSample');

    // based on the Multisample Anti-Aliasing Render Pass
    // contributed to three.js by bhouston / http://clara.io/
    //
    // This manual approach to MSAA re-renders the scene once for
    // each sample with camera jitter and accumulates the results.
    const offsetList = getJitterOffsets(props.multiSample.sampleLevel);

    if (sampleIndex === -2 || sampleIndex >= offsetList.length) return -2;

    // another view drew the shared passes since this view's last frame: their marking layer is that view's
    const inputStale = b.drawing && this.current.inputStale;
    const { x, y, width, height } = camera.viewport;
    // preparing: one sample draws as all of them
    const samplesPerFrame = b.drawing ? getTemporalSamplesPerFrame(props.multiSample.sampleLevel) : 1;
    // the unjittered first frame is also the one rendered while the camera moves
    const firstFrame = sampleIndex === -1;
    // to an output, the first frame is presented from the draw pass's color target and copied into the
    // compose target only when sample 1 follows: a moving frame writes none (its color target stays until then, the
    // next draw of this draw pass being that sample's)
    // not with the host's layer over the image (`afterChain`): drawn into the color target, the seed would keep it
    // also while preparing and collecting the targets used, as in `planMultiSample`
    const host = ctx.helper.layers.has('afterChain');
    const lazy = firstFrame && !!output && !host;
    const firstColor = drawPass.getColorTarget(ctx, props.postprocessing, 'sample');

    /** the compose target of the first frame, from the draw pass's color target */
    const seed = () => {
      ValueCell.update(compose.values.uWeight, 1.0);
      ValueCell.update(compose.values.tColor, firstColor.texture);
      compose.update();
      b.begin(composeTarget, { label: 'multi-sample compose' });
      if (b.drawing) {
        graphics.setRenderState(RenderState.Default);
        graphics.setViewport(x, y, width, height);
        graphics.setScissor(x, y, width, height);
      }
      b.quad(compose, RenderState.Default);
      if (b.drawing) this.current.seeded = true;
    };

    if (firstFrame) {
      drawPass.plan(b, sampleCtx, props, true);
      if (lazy) {
        if (b.drawing) this.current.seeded = false;
      } else {
        seed();
      }
      // this frame is sample 0: its offset is none (every level's first), drawing it again would add nothing, so the
      // jittered samples go on from 1; the occlusion reused by them (`reuseOcclusion`) is this frame's, the offset none
      sampleIndex = 1;
    } else {
      const { current } = this;
      if (b.drawing && current.inputStale && (!current.seeded || props.multiSample.reuseOcclusion)) {
        // the first frame again, unjittered: what the seed copies and the samples' reused occlusion are another view's
        drawPass.plan(b, sampleCtx, props, true);
      }
      // preparing: planned too (its pipelines)
      if (!current.seeded || !b.drawing) seed();
      // render the scene multiple times, each slightly jitter offset
      // from the last and accumulate the results.
      for (let i = 0; i < samplesPerFrame; ++i) {
        const offset = offsetList[sampleIndex];
        if (b.drawing) setJitter(camera, offset);

        // render scene
        // the first, unjittered sample is the seed's frame: these reuse its occlusion where asked to
        if (!props.multiSample.reuseOcclusion) {
          drawPass.postprocessing.setOcclusionOffset(0, 0);
          // its own occlusion: with a kernel of its own, the samples' noise averages out
          drawPass.postprocessing.occlusionKernel = sampleIndex;
        } else {
          drawPass.postprocessing.setOcclusionOffset(offset[0] / width, offset[1] / height);
        }
        drawPass.plan(b, sampleCtx, props, true);

        // the running average of the samples so far: sample `k` blended in with `1 / (k + 1)` (as tracing and the
        // marking layer)
        const weight = 1 / (sampleIndex + 1);
        b.begin(composeTarget, { label: 'multi-sample compose' });
        if (b.drawing) {
          graphics.setViewport(x, y, width, height);
          graphics.setScissor(x, y, width, height);
          graphics.setBlendConstant(weight, weight, weight, weight);
        }
        ValueCell.update(compose.values.tColor, drawPass.getColorTarget(ctx, props.postprocessing, 'sample').texture);
        ValueCell.update(compose.values.uWeight, 1.0);
        compose.update();
        b.quad(compose, RenderState.Constant);

        sampleIndex += 1;
        if (sampleIndex >= offsetList.length) break;
      }
    }

    drawPass.postprocessing.setOcclusionOffset(0, 0);
    drawPass.postprocessing.occlusionKernel = 0;
    if (b.drawing) {
      clearJitter(camera);
      this.current.inputStale = false;
      this.current.kept = !lazy;
    }

    // the compose target holds the average of the samples so far; the output gets a copy of it
    // (`MarkingPass.present`), in place, marking needs a copy of its own. The lazy first frame: the draw pass's color
    // target is the image (the first sample whole). The chain's `output` effects draw the image into the color target
    const effects = this.planOutputEffects(b, ctx, props, lazy ? firstColor : composeTarget);
    // the host's layer over the average goes into a copy: never into the compose target
    if (!effects && !lazy && (!output || host)) this.copyToColorTarget(b, camera.viewport);

    const base = effects ? this.colorTarget : lazy ? firstColor : output && !host ? composeTarget : this.colorTarget;
    if (b.drawing) this.setProducts(base, this.isLinear);
    drawPass.drawLayer(b, ctx, 'afterChain', base, 'read-only', this.products);
    this.presentMarking(b, ctx, props, {
      base,
      output,
      offsets: offsetList,
      // the marking layer of another view drawn since: this view's samples so far drawn again
      restart: firstFrame || inputStale,
      samples: firstFrame ? 1 : inputStale ? sampleIndex : samplesPerFrame,
      shading: drawPass.getMarkingShading(ctx.scene, props.postprocessing),
      transparentDepth: drawPass.getMarkingTransparentDepth(ctx.scene, props.postprocessing),
      opaqueDepth: drawPass.getMarkingOpaqueDepth(),
      opaqueDepthJitter: drawPass.getMarkingOpaqueDepthJitter(),
    });
    if (timing) graphics.timer.groupEnd('MultiSamplePass.renderTemporalMultiSample');

    return sampleIndex >= offsetList.length ? -2 : sampleIndex;
  }

  /**
   * The chain's `output` effects drawn again over the kept average (a frame only they asked for,
   * `EffectView.requestOutputFrame`: a live background), then the host's layer and marking over them (its layer kept,
   * composited again); the accumulation as it was. False where nothing is kept (a lazy first frame, another view's
   * draws since) or no output effect draws: the caller draws a frame. `started` is called once it draws, before it
   * records
   */
  presentOutput(ctx: RenderContext, props: Props, started?: () => void): boolean {
    this.use(ctx.history);
    const { current } = this;
    if (!current.kept || current.inputStale) return false;
    const b = this.renderBuilder;
    this.syncSize();
    this.drawPass.useEffects(ctx.effects, props.postprocessing.priority);
    if (!this.hasOutputEffects(ctx, props)) return false;
    started?.();
    this.keptProducts.copyFrom(this._products);
    this.planOutputEffects(b, ctx, props, this.composeTarget, this.keptProducts);
    const { drawPass, colorTarget: base } = this;
    this.setProducts(base, this.isLinear);
    drawPass.drawLayer(b, ctx, 'afterChain', base, 'read-only', this.products);
    this.presentMarking(b, ctx, props, {
      base,
      output: ctx.output,
      offsets: getJitterOffsets(props.multiSample.sampleLevel),
      restart: false,
      samples: 0,
      shading: drawPass.getMarkingShading(ctx.scene, props.postprocessing),
      transparentDepth: drawPass.getMarkingTransparentDepth(ctx.scene, props.postprocessing),
      opaqueDepth: drawPass.getMarkingOpaqueDepth(),
      opaqueDepthJitter: drawPass.getMarkingOpaqueDepthJitter(),
    });
    return true;
  }

  /**
   * Marking over the accumulated `options.base`, after the chain's `output` effects (the samples draw none): a stereo
   * view once per eye (`present` marks one camera), each over its half, with all its samples at once (no per-eye counts
   * for temporal mode's samples over frames), its redraws off (the base forgotten, as `present` does for a stereo view)
   */
  private presentMarking(b: PassBuilder, ctx: RenderContext, props: Props, presentOptions: MarkingPresentOptions) {
    const { camera } = ctx;
    const { marking } = this.drawPass;
    // composed as if transparent under an underlay, not only with a transparent background
    const options = { ...presentOptions, sceneTransparent: this.drawPass.isSceneTransparent(ctx.scene, props) };
    if (!StereoCamera.is(camera)) {
      marking.present(b, ctx, props, options);
      return;
    }
    // each eye jittered through the stereo camera (an eye has no jitter of its own)
    const all = { ...options, restart: true, samples: options.offsets.length, stereo: camera };
    marking.present(b, { ...ctx, camera: camera.left }, props, all);
    marking.present(b, { ...ctx, camera: camera.right }, props, all);
    if (b.drawing) marking.invalidate();
  }

  /**
   * The chain's `output` effects (`ScreenEffect.phase`) on the accumulated `image`, into the color target, with
   * `products` (the last sample's, as just planned, where undefined; per eye, as the draw pass); false where none draws
   */
  private planOutputEffects(
    b: PassBuilder,
    ctx: RenderContext,
    props: Props,
    image: RenderTarget,
    products: FrameProducts = this.drawPass.plannedProducts,
  ) {
    const { drawPass, colorTarget } = this;
    const { camera } = ctx;
    const pp = props.postprocessing;
    if (!this.hasOutputEffects(ctx, props)) return false;
    if (StereoCamera.is(camera)) {
      drawPass.planChain(b, { ...ctx, camera: camera.left }, image, products, pp, colorTarget, 'output');
      drawPass.planChain(b, { ...ctx, camera: camera.right }, image, products, pp, colorTarget, 'output');
    } else {
      drawPass.planChain(b, { ...ctx, camera }, image, products, pp, colorTarget, 'output');
    }
    return true;
  }

  /** Whether an effect of the chain's `output` phase draws (`ScreenEffect.phase`) */
  private hasOutputEffects(ctx: RenderContext, props: Props) {
    const { chain } = this.drawPass;
    return chain.isEnabled(props.postprocessing, ctx.scene, undefined, 'output', OverlayPass.isEnabled(ctx.helper));
  }

  /**
   * Whether the image is in linear light: as the draw pass's last chain left it (`chainLinear`), the `output` effects'
   * (`effects`, their output step's encode) or else the samples', accumulated as they are: in display values where
   * the output step ran per sample (the helpers' overlay drawn, `EffectChain.phaseOf`), not only by the colour space
   */
  private get isLinear() {
    return this.drawPass.chainLinear;
  }

  /** The products of the last sample drawn, the image `base` (`linear`: in linear light) */
  private setProducts(base: RenderTarget, linear: boolean) {
    const products = this._products;
    products.copyFrom(this.drawPass.products);
    const { texture } = base;
    const encoding = colorEncoding(texture, linear);
    products.set('color', texture, 'color', encoding, this.drawPass.targets.generationOf(texture));
  }

  /** The compose target copied into the color target */
  private copyToColorTarget(b: PassBuilder, viewport: Viewport) {
    const { compose, composeTarget, graphics } = this;
    b.begin(this.colorTarget, { label: 'multi-sample output' });
    if (b.drawing) {
      graphics.setViewport(viewport.x, viewport.y, viewport.width, viewport.height);
      graphics.setScissor(viewport.x, viewport.y, viewport.width, viewport.height);
    }
    ValueCell.update(compose.values.uWeight, 1.0);
    ValueCell.update(compose.values.tColor, composeTarget.texture);
    compose.update();
    b.quad(compose, RenderState.Default);
  }

  /** Frees its program on the context, which may outlive the pass (`Passes.destroy`); the pass is not drawn after */
  destroy() {
    this._compose?.dispose();
    this._compose = undefined;
  }
}

export class MultiSampleHelper {
  private sampleIndex = -2;

  /**
   * Temporal multi-sampling's next sample (0 or more: accumulating; -1: starting over at the next frame), -2 where
   * done or not temporal
   */
  get nextSample() {
    return this.sampleIndex;
  }

  update(changed: boolean, props: MultiSampleProps) {
    if (changed) this.sampleIndex = -1;
    return props.mode === 'temporal' ? this.sampleIndex !== -2 : false;
  }

  /** Return `true` while more samples are needed */
  render(ctx: RenderContext, props: Props, forceOn?: boolean) {
    this.sampleIndex = this.multiSamplePass.render(this.sampleIndex, ctx, props, !!forceOn);
    return this.sampleIndex < 0;
  }

  /** What `render` draws, see `PassBuilder` */
  plan(b: PassBuilder, ctx: RenderContext, props: Props, forceOn?: boolean) {
    this.multiSamplePass.plan(b, this.sampleIndex, ctx, props, !!forceOn);
  }

  constructor(private multiSamplePass: MultiSamplePass) {}
}
