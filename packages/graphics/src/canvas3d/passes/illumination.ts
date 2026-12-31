/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type PassBuilder } from './pass-builder.js';
import { type CopyRenderable, QuadSchema, QuadValues, createCopyRenderable } from '@molstar/graphics/gl/compute/util';
import { DefineSpec, TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { type Texture, createNullTexture } from '@molstar/graphics/gl/texture';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { GraphicsContext, RenderTargetType } from '@molstar/graphics/gl/context';
import { ValueCell } from '@molstar/core/util';
import { isDebugMode, isTimingMode } from '@molstar/core/util/debug';
import { colorToVec3, type Renderer, type RendererProps } from '@molstar/graphics/gl/renderer';
import { Camera, type ICamera } from '../camera.js';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { PostprocessingPass, type PostprocessingProps } from './postprocessing.js';
import type { DrawPass } from './draw.js';
import { type MarkingPresentOptions, type MarkingProps, type MarkingShading, SingleSample } from './marking.js';
import { TraceShaderCode, TracingHistory, TracingPass } from './tracing.js';
import type { TraceInput } from './frame-context.js';
import { ViewHistory, type ViewHistoryEntry } from '../view-history.js';
import type { PassTargets } from './pass-targets.js';
import { getIterationSample, getJitterOffsets, setJitter, clearJitter } from './jitter.js';
import type { MultiSampleProps } from './multi-sample.js';
import type { RenderContext } from '../util.js';
import { DenoisePass, getDenoiseTolerance } from './denoise.js';
import type { ClipGhostOption } from './clip-ghost.js';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import { colorEncoding, FrameProductTable, type FrameProducts } from './products.js';
import { readsProduct, updateBounds } from '../effects/effect.js';
import type { ComposeIO } from '../effects/compose.js';
import { IlluminationParams, type IlluminationProps } from './params.js';
import { isBloomActive } from '../effects/params.js';
import { getHdrColorType, isHdrRequired } from './hdr.js';
// its programs, per backend: with the tracing pass's (`tracing.ts`), in one module per backend

export { IlluminationParams, type IlluminationProps };

let IlluminationWarningShown = false;

const IlluminationCapabilities = ['floatBlend', 'depthTexture', 'multipleRenderTargets'] as const;

/** Why illumination is not available, if it is not: programs or capabilities missing */
function getIlluminationUnsupportedReason(graphics: GraphicsContext): string | undefined {
  if (!graphics.isProgramSupported(TraceShaderCode) || !graphics.isProgramSupported(ComposeShaderCode)) {
    return 'programs not supported';
  }
  const missing = IlluminationCapabilities.filter((k) => !graphics.capabilities[k]);
  if (missing.length) return `missing ${missing.join(', ')}`;
}

function checkIlluminationSupport(graphics: GraphicsContext) {
  const reason = getIlluminationUnsupportedReason(graphics);
  if (reason && isDebugMode && !IlluminationWarningShown) {
    console.log(`"illumination" not supported: ${reason}`);
    IlluminationWarningShown = true;
  }
  return !reason;
}

type Props = {
  transparentBackground: boolean;
  dpoitIterations: number;
  volumeResolutionScale: number;
  illumination: IlluminationProps;
  renderer: RendererProps;
  postprocessing: PostprocessingProps;
  marking: MarkingProps;
  multiSample: MultiSampleProps;
  clipGhost: ClipGhostOption;
};

/**
 * What illumination keeps of a view across frames (`ViewHistory`): its iteration, the tracing's running average and
 * adapted quality, the multi-samples' average, what the input drew
 */
class IlluminationHistory implements ViewHistoryEntry {
  iteration = 0;
  prevSampleIndex = -1;
  /** another view drew the draw pass since the last iteration (`IlluminationPass.invalidateInput`) */
  inputStale = false;
  /** the frame that drew the input (the opaque depth the trace reads), kept by the iterations after it */
  inputFrameId = 0;
  /** whether the input drew the transparent depth (cleared: also without transparent objects), for its readers */
  transparentDepthDrawn = false;
  /** the camera jitter the input was drawn with, in pixels */
  readonly inputJitter = Vec2();
  /** whether the helpers drew into the input's opaque depth (`IlluminationPass.renderHelpers`) */
  helpersInDepth = false;
  readonly tracing: TracingHistory;
  /** the average of the samples so far, see `IlluminationPass.renderMultiSample` */
  readonly multiSampleComposeTarget: RenderTarget;
  /** whether that average is in linear light, as the chain of its samples left them (`DrawPass.chainLinear`) */
  multiSampleLinear = false;

  constructor(targets: PassTargets, width: number, height: number) {
    this.tracing = new TracingHistory(targets, width, height);
    this.multiSampleComposeTarget = targets.createRenderTarget(width, height, 'none', 'float32');
  }

  setSize(width: number, height: number) {
    this.tracing.setSize(width, height);
    const target = this.multiSampleComposeTarget;
    if (width !== target.getWidth() || height !== target.getHeight()) target.setSize(width, height);
  }

  getByteCount() {
    return this.tracing.getByteCount() + this.multiSampleComposeTarget.getByteCount();
  }

  dispose() {
    this.tracing.dispose();
    this.multiSampleComposeTarget.destroy();
  }
}

export class IlluminationPass {
  // made on first use (`init`): the trace's and the composes' programs linked only where illumination draws
  private tracing!: TracingPass;
  private denoise!: DenoisePass;

  private transparentTarget!: RenderTarget;
  /** the transparent target with the draw pass's opaque depth (blended transparency, helpers) */
  private transparentWithDepth!: RenderPassAttachments;
  private outputTarget!: RenderTarget;

  private copyRenderable!: CopyRenderable;
  private composeRenderable!: ComposeRenderable;

  /** the view drawn (`use`): its iteration, averages and input */
  private current!: IlluminationHistory;
  /** the history of frames drawn without a view's (`RenderContext.history`: an image's) */
  private readonly own = new ViewHistory();
  private get multiSampleComposeTarget() {
    return this.current.multiSampleComposeTarget;
  }
  private multiSampleCompose!: MultiSampleComposeRenderable;
  private renderBuilder: PassBuilder;
  /** whether `init` ran */
  private initialized = false;

  /** The iterations drawn for `history`'s view (the pass's own where undefined) since its restart */
  getIteration(history?: ViewHistory) {
    if (!this._supported) return 0;
    return this.stateOf(history).iteration;
  }

  private _colorTarget: RenderTarget;
  get colorTarget() {
    return this._colorTarget;
  }

  private markingShading!: MarkingShading;
  /** what the last iteration drawn drew: the image marking composes over, the depth of the input (`inputFrameId`) */
  private readonly _products = new FrameProductTable();
  /**
   * the products of the plan being made, drawing or preparing (what the chain's effects read); `products` gets them
   * when an iteration was drawn
   */
  private readonly planned = new FrameProductTable();
  /** whether `planned` holds an image drawn since the plan began (`setColorProduct`) */
  private plannedDrawn = false;
  get products(): FrameProducts {
    return this._products;
  }
  /**
   * what the compose producers read (`ComposeIO`): the lit colour (as the draw pass's colour), the transparent target
   * read (it may hold helpers, see `renderInput`); set per iteration
   */
  private composeIO!: { -readonly [K in keyof ComposeIO]: ComposeIO[K] };
  /** the same of the input being prepared (`plan` without drawing: the props may be other than the drawn ones) */
  private transparentDepthPrepared = false;

  private _supported = false;
  get supported() {
    return this._supported;
  }

  /** Bytes of the pass's targets and of its own history (the views' are theirs, `ViewHistory.getByteCount`) */
  getByteCount() {
    if (!this.initialized) return 0;
    return (
      this.tracing.getByteCount() +
      this.denoise.getByteCount() +
      this.transparentTarget.getByteCount() +
      this.outputTarget.getByteCount() +
      this.own.getByteCount()
    );
  }

  /** The state of `history`'s view (the pass's own where undefined), made on first use, at the current size */
  private stateOf(history = this.own) {
    const { targets, colorTarget } = this.drawPass;
    const width = colorTarget.getWidth();
    const height = colorTarget.getHeight();
    const state = history.get(this, () =>
      targets.ownedBy(history, () => new IlluminationHistory(targets, width, height)),
    );
    state.setSize(width, height);
    return state;
  }

  /** Draws for `history`'s view: the state the pass and its tracing read until the next `use` */
  private use(history?: ViewHistory) {
    this.current = this.stateOf(history);
    if (this.initialized) this.tracing.use(this.current.tracing);
    return this.current;
  }

  /**
   * What a ray reads where it hits (the tracing's input: colour, normal, the back faces' depth; with the draw pass's
   * opaque depth), for the frame's context of a tiled image (`FrameContext.plan`)
   */
  get traceInput(): TraceInput {
    if (!this.initialized) this.init();
    const t = this.tracing;
    return { color: t.colorTextureOpaque, normal: t.normalTextureOpaque, thickness: t.thicknessTexture };
  }

  getMaxIterations(props: IlluminationProps) {
    return Math.pow(2, props.maxIterations);
  }

  static getUnsupportedReason(graphics: GraphicsContext) {
    return getIlluminationUnsupportedReason(graphics);
  }

  static isSupported(graphics: GraphicsContext) {
    return checkIlluminationSupport(graphics);
  }

  static isEnabled(graphics: GraphicsContext, props: IlluminationProps) {
    return props.enabled && checkIlluminationSupport(graphics);
  }

  constructor(
    private readonly graphics: GraphicsContext,
    private readonly drawPass: DrawPass,
  ) {
    this._supported = IlluminationPass.isSupported(graphics);
    this.renderBuilder = drawPass.targets.createRenderBuilder();
  }

  /** Makes the targets and programs, on the first plan (`plan`), at the draw pass's size */
  private init() {
    this.initialized = true;
    const { graphics, drawPass } = this;
    const { colorTarget } = drawPass;
    const width = colorTarget.getWidth();
    const height = colorTarget.getHeight();

    this.tracing = new TracingPass(graphics, this.drawPass);
    this.markingShading = { name: 'traced', shaded: this.tracing.shadedTextureOpaque };

    this.transparentTarget = drawPass.targets.createRenderTarget(width, height, 'none', 'uint8', 'nearest');
    this.transparentWithDepth = createRenderPassAttachments(
      graphics.resources,
      [this.transparentTarget.texture],
      drawPass.depthTextureOpaque,
    );
    this.outputTarget = drawPass.targets.createRenderTarget(width, height, 'none', 'uint8', 'linear');

    this.copyRenderable = createCopyRenderable(graphics, this.transparentTarget.texture);
    this.composeIO = {
      path: 'illumination',
      phase: 'compose',
      input: 0,
      ignoreOutline: false,
      reuseOcclusion: false,
      renderer: undefined as unknown as Renderer,
      camera: undefined as unknown as ICamera,
      scene: undefined as unknown as Scene,
      color: this.tracing.shadedTextureOpaque,
      colorTarget: this.tracing.composeTarget,
      transparentColor: this.transparentTarget.texture,
      opaqueFogged: false,
      blendTransparency: true,
      clearTransparentDepth: false,
    };

    // a view's running average, bound per plan; made with one of its format (the pass's own view's, its storage
    // allocated where drawn)
    const light = this.stateOf().tracing.accumulateTarget.texture;
    this.denoise = new DenoisePass(
      graphics,
      drawPass.targets,
      light,
      this.tracing.normalTextureOpaque,
      drawPass.depthTextureOpaque,
      this.tracing.quarterTarget.texture,
    );
    this.composeRenderable = getComposeRenderable(
      graphics,
      light,
      this.tracing.colorTextureOpaque,
      this.tracing.normalTextureOpaque,
      this.tracing.shadedTextureOpaque,
      this.drawPass.depthTextureOpaque,
      this.drawPass.depthTargetTransparent.texture,
      createNullTexture(),
      this.transparentTarget.texture,
      createNullTexture(),
      createNullTexture(),
      // a producer's result, bound when it draws (`ComposeProducers.bind`)
      createNullTexture(),
      false,
    );

    this.multiSampleCompose = getMultiSampleComposeRenderable(graphics, this.outputTarget.texture);
  }

  private renderInput(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    props: Props,
    overlayEnabled: boolean,
    clipGhostEnabled: boolean,
    /** the host's layers' context (`Canvas3DLayers`) */
    layerContext: Pick<RenderContext<ICamera>, 'helper' | 'camera'>,
  ) {
    const timing = isTimingMode && b.drawing;
    if (timing) this.graphics.timer.group('IlluminationPass.renderInput');

    const hasTransparent = scene.opacityAverage < 1 || scene.volumes.renderables.length > 0;
    const depthOpaque = this.drawPass.depthTextureOpaque;

    b.begin(this.transparentTarget, {
      label: 'transparent clear',
      clear: { color: [0, 0, 0, 0] },
    });

    const outlineEnabled =
      PostprocessingPass.isTransparentOutlineEnabled(props.postprocessing) && !props.illumination.ignoreOutline;
    // an effect of the chain reading it (DOF)
    const effectReads = readsProduct(this.drawPass.screenEffects, 'transparentDepth', props.postprocessing, scene);
    const ssaoEnabled = PostprocessingPass.isTransparentSsaoEnabled(scene, props.postprocessing);
    const bloomEnabled = isBloomActive(scene, props.postprocessing);

    // the overlay's occlusion reads it too (`apply_occlusion`), and the ghost's composite
    const overlayOcclusion = (overlayEnabled || clipGhostEnabled) && scene.opacityAverage < 1;
    const transparentDepth = outlineEnabled || effectReads || ssaoEnabled || bloomEnabled || overlayOcclusion;
    if (b.drawing) this.current.transparentDepthDrawn = transparentDepth;
    else this.transparentDepthPrepared = transparentDepth;
    if (transparentDepth && b.drawing) {
      b.begin(this.drawPass.depthTargetTransparent, { label: 'transparent depth clear' });
      renderer.clearDepth(true);
    }

    // the host's opaque content (`afterOpaque`) into the transparent layer, composited over the trace: the traced
    // scene's depth read-only (the tracing reads it on); the passes below begin their own
    const linear = renderer.props.colorSpace === 'linear';
    this.drawPass.drawLayer(
      b,
      layerContext,
      'afterOpaque',
      this.transparentTarget,
      'read-only',
      undefined,
      true,
      linear,
    );

    if (hasTransparent) {
      // volumes under the transparent primitives (one layer, not split at their surfaces)
      if (scene.volumes.renderables.length > 0) {
        b.begin(this.transparentTarget, { label: 'volume' });
        b.renderer({ name: 'volume' }, scene.volumes, () => renderer.renderVolume(scene.volumes, camera, depthOpaque));
      }

      if (this.drawPass.transparency === 'wboit') {
        this.drawPass.wboit.bind(b);
        b.renderer({ name: 'wboitTransparent' }, scene.primitives, () =>
          renderer.renderWboitTransparent(scene.primitives, camera, depthOpaque),
        );

        b.begin(this.transparentTarget, { label: 'wboit evaluate' });
        this.drawPass.wboit.render(b);
      } else if (this.drawPass.transparency === 'dpoit') {
        const dpoitTextures = this.drawPass.dpoit.bind(b);
        b.renderer({ name: 'dpoitTransparent' }, scene.primitives, () =>
          renderer.renderDpoitTransparent(scene.primitives, camera, depthOpaque, dpoitTextures),
        );

        // preparing: one peeling layer draws as all of them
        const iterations = props.dpoitIterations;
        const layers = b.drawing ? iterations : Math.min(iterations, 1);
        for (let i = 0; i < layers; i++) {
          if (timing) this.graphics.timer.group('DpoitPass.layer');
          const dpoitTextures = this.drawPass.dpoit.bindDualDepthPeeling(b);
          b.renderer({ name: 'dpoitTransparent' }, scene.primitives, () =>
            renderer.renderDpoitTransparent(scene.primitives, camera, depthOpaque, dpoitTextures),
          );

          if (iterations > 1) {
            b.begin(this.transparentTarget, { label: 'dpoit blend back' });
            this.drawPass.dpoit.renderBlendBack(b);
          }
          if (timing) this.graphics.timer.groupEnd('DpoitPass.layer');
        }

        // evaluate dpoit
        b.begin(this.transparentTarget, { label: 'dpoit evaluate' });
        this.drawPass.dpoit.render(b);
      } else {
        b.begin(this.transparentWithDepth, { label: 'transparent' });
        b.renderer({ name: 'blendedTransparent' }, scene.primitives, () =>
          renderer.renderBlendedTransparent(scene.primitives, camera),
        );
      }

      // over the other transparency's composite, on the opaque depth: blended back to front
      if (scene.hasGaussianSplats) {
        b.begin(this.transparentWithDepth, { label: 'gaussian splats' });
        b.renderer({ name: 'gaussianSplats' }, scene.primitives, () =>
          renderer.renderGaussianSplats(scene.primitives, camera),
        );
      }
      this.drawPass.renderSplatLight(b, renderer, camera, scene, this.transparentTarget, false);

      if (outlineEnabled || effectReads || ssaoEnabled || bloomEnabled || overlayOcclusion) {
        b.begin(this.drawPass.depthTargetTransparent, { label: 'transparent depth' });
        if (scene.opacityAverage < 1) {
          b.renderer({ name: 'depthTransparent' }, scene.primitives, () =>
            renderer.renderDepthTransparent(scene.primitives, camera, depthOpaque),
          );
        }
      }

      if (ssaoEnabled) {
        // the producers drawn with the input (the transparent layer's SSAO), reused by the iterations
        const io = this.composeIO;
        io.phase = 'input';
        io.renderer = renderer;
        io.camera = camera;
        io.scene = scene;
        io.ignoreOutline = props.illumination.ignoreOutline;
        this.drawPass.postprocessing.producers.plan(b, io, props.postprocessing);
      }
    }

    //

    b.begin(this.tracing.composeTarget, {
      label: 'compose clear',
      clear: { color: [0, 0, 0, 0] },
    });
    if (timing) this.graphics.timer.groupEnd('IlluminationPass.renderInput');
  }

  private hasHelpers(helper: RenderContext<Camera>['helper']) {
    return helper.debug.isEnabled || helper.pointer.isEnabled;
  }

  private renderHelpers(b: PassBuilder, ctx: RenderContext<Camera>) {
    const { renderer, camera, helper, frame } = ctx;
    const hasHelpers = this.hasHelpers(helper);
    if (b.drawing) this.current.helpersInDepth = hasHelpers;
    b.begin(this.transparentTarget, { label: 'helpers' });
    if (hasHelpers) {
      b.begin(this.transparentWithDepth, { label: 'helpers' });
      // into the composite, before the output step: their colours in its space (decoded where linear)
      const linear = renderer.props.colorSpace === 'linear';
      if (helper.debug.isEnabled) {
        if (b.drawing) helper.debug.syncVisibility();
        for (const scene of helper.debug.scenes) {
          scene.setGlobals({ ...scene.globals, dLinearColor: linear });
          this.drawPass.renderBlended(b, renderer, scene, camera);
        }
      }
      if (helper.pointer.isEnabled) {
        helper.pointer.scene.setGlobals({ ...helper.pointer.scene.globals, dLinearColor: linear });
        if (b.drawing) {
          helper.pointer.setCamera(camera);
          renderer.update(helper.pointer.camera, helper.pointer.scene, frame);
        }
        this.drawPass.renderBlended(b, renderer, helper.pointer.scene, helper.pointer.camera);
      }
      b.begin(this.transparentTarget, { label: 'helpers' });
    }
  }

  /** Whether `history`'s view (the pass's own where undefined) draws more iterations */
  shouldRender(props: IlluminationProps, history?: ViewHistory) {
    return this._supported && props.enabled && this.getIteration(history) < this.getMaxIterations(props);
  }

  setSize(width: number, height: number) {
    if (!this._supported) return;
    if (!this.initialized) {
      this.drawPass.setSize(width, height);
      return;
    }

    const w = this.outputTarget.getWidth();
    const h = this.outputTarget.getHeight();

    if (width !== w || height !== h) {
      this.tracing.setSize(width, height);

      this.transparentTarget.setSize(width, height);
      this.outputTarget.setSize(width, height);
      this.denoise.setSize(width, height);

      ValueCell.update(
        this.copyRenderable.values.uTexSize,
        Vec2.set(this.copyRenderable.values.uTexSize.ref.value, width, height),
      );
      ValueCell.update(
        this.composeRenderable.values.uTexSize,
        Vec2.set(this.composeRenderable.values.uTexSize.ref.value, width, height),
      );

      ValueCell.update(
        this.multiSampleCompose.values.uTexSize,
        Vec2.set(this.multiSampleCompose.values.uTexSize.ref.value, width, height),
      );
    }

    this.drawPass.setSize(width, height);
  }

  /** The draw pass's targets were drawn by another view since `history`'s last iteration: the next draws the input */
  invalidateInput(history?: ViewHistory) {
    if (!this._supported) return;
    const h = this.stateOf(history);
    h.inputStale = true;
    // under multi-sampling the input is drawn where the sample changes
    h.prevSampleIndex = -1;
  }

  /** The quality adapted to the times of its frames starts over: `history`'s view's, or every view's */
  resetQuality(history?: ViewHistory) {
    if (!this.initialized) return;
    if (history) this.stateOf(history).tracing.quality.reset();
    else this.tracing.resetQuality();
  }

  /**
   * What takes the time (ms) of the frame of `history`'s view drawn last, which adapts its quality
   * (`TraceQuality.takeTimer`)
   */
  takeTimer(history?: ViewHistory) {
    return this.initialized ? this.stateOf(history).tracing.quality.takeTimer() : undefined;
  }

  /** `history`'s view (the pass's own where undefined) iterates again from the first */
  restart(history?: ViewHistory) {
    if (!this._supported) return;
    const h = this.use(history);
    h.iteration = 0;
    h.prevSampleIndex = -1;
    if (this.initialized) this.tracing.restart();
  }

  private renderInternal(
    b: PassBuilder,
    ctx: RenderContext<Camera>,
    props: Props,
    forceRenderInput: boolean,
    iteration: number,
    /** the trace's average starts over */
    startAverage = iteration === 0,
    /** no iteration goes on with it */
    endAverage = iteration + 1 >= this.getMaxIterations(props.illumination),
    /** the image is composed of the trace's average (`compose`), else the iteration traces only */
    composed = true,
    /** as `compose`'s */
    samples = 1,
  ) {
    if (
      b.drawing &&
      !(props.illumination.enabled && this.current.iteration < this.getMaxIterations(props.illumination))
    ) {
      return;
    }

    const timing = isTimingMode && b.drawing;
    if (timing) {
      this.graphics.timer.group('IlluminationPass.render', {
        note: `iteration ${iteration + 1} of ${this.getMaxIterations(props.illumination)}`,
      });
    }

    const clipGhost = this.drawPass.isClipGhostEnabled(props.clipGhost, ctx.scene);
    this.tracing.render(
      b,
      ctx,
      this.drawPass.isSceneTransparent(ctx.scene, props),
      props.illumination,
      iteration,
      forceRenderInput,
      startAverage,
      endAverage,
      clipGhost,
    );
    // (prepared in any case: a view that moves comes to need it at once)
    if (!b.drawing || this.tracing.isQuarter) {
      const { x, y, width, height } = ctx.camera.viewport;
      if (b.drawing) {
        this.graphics.setViewport(x, y, width, height);
        this.graphics.setScissor(x, y, width, height);
      }
      this.denoise.fill(b, ctx.camera, this.tracing.accumulateTarget);
    }
    const inputDrawn = iteration === 0 || forceRenderInput;
    // (its time would be the trace's without the denoise that a composed one has)
    if (b.drawing && !composed) this.current.tracing.quality.takeTimer();
    if (inputDrawn) this.renderComposeInput(b, ctx, props, clipGhost);
    if (composed) this.compose(b, ctx, props, inputDrawn, clipGhost, samples);

    if (!b.drawing) return;
    this.current.iteration += 1;
    if (timing) this.graphics.timer.groupEnd('IlluminationPass.render');

    this.graphics.flush();
  }

  private setupRenderer(ctx: RenderContext<Camera>, props: Props) {
    const { renderer, camera, scene, frame } = ctx;
    renderer.setTransparentBackground(this.drawPass.isSceneTransparent(scene, props));
    renderer.setDrawingBufferSize(this.tracing.composeTarget.getWidth(), this.tracing.composeTarget.getHeight());
    renderer.setPixelRatio(ctx.helper.screen.pixelRatio);
    const { x, y, width, height } = camera.viewport;
    renderer.setViewport(x, y, width, height);
    renderer.update(camera, scene, frame);
  }

  /** Draws what the image is composed of besides the trace, with the tracing's input: `compose` may follow later */
  private renderComposeInput(
    b: PassBuilder,
    ctx: RenderContext<Camera>,
    props: Props,
    /** `DrawPass.isClipGhostEnabled`, as `render` found it (a scan of the scene's objects) */
    clipGhostEnabled: boolean,
  ) {
    const { renderer, camera, scene } = ctx;
    if (b.drawing) {
      this.current.inputFrameId = ctx.frameId ?? 0;
      const { viewOffset } = camera;
      Vec2.set(
        this.current.inputJitter,
        viewOffset.enabled ? viewOffset.offsetX : 0,
        viewOffset.enabled ? viewOffset.offsetY : 0,
      );
      this.composeIO.input += 1;
    }
    // render color & depth
    if (b.drawing) this.setupRenderer(ctx, props);
    else renderer.setTransparentBackground(this.drawPass.isSceneTransparent(scene, props));
    this.renderInput(b, renderer, camera, scene, props, ctx.helper.overlay.isEnabled, clipGhostEnabled, ctx);
    // before the helpers, which leave the renderer to the pointer's camera
    if (clipGhostEnabled && props.clipGhost.name === 'on') {
      this.drawPass.clipGhost.render(b, renderer, camera, scene, props.clipGhost.params);
    }
    this.renderHelpers(b, ctx);
  }

  private compose(
    b: PassBuilder,
    ctx: RenderContext<Camera>,
    props: Props,
    /** the iteration drew the input */
    inputDrawn: boolean,
    /** as `renderComposeInput`'s */
    clipGhostEnabled: boolean,
    /** how many such images the one shown is the average of */
    samples: number,
  ) {
    const { renderer, camera, scene, frame } = ctx;
    const { x, y, width, height } = camera.viewport;

    if (b.drawing) {
      this.graphics.setRenderState(RenderState.Default);
      this.graphics.setViewport(x, y, width, height);
      this.graphics.setScissor(x, y, width, height);
    }

    // denoise

    const { denoise, denoiseTolerance } = props.illumination;
    const { rays, accumulateTarget } = this.tracing;
    let light = accumulateTarget.texture;
    // preparing: whatever the rays, a view's may be none yet
    const tolerance = getDenoiseTolerance(denoiseTolerance, b.drawing ? rays : 1, samples);
    if (denoise && tolerance > 0) light = this.denoise.render(b, camera, light, tolerance);

    //

    const orthographic = camera.state.mode === 'orthographic' ? 1 : 0;
    if (b.drawing) {
      const [w, h] = this.composeRenderable.values.uTexSize.ref.value;
      updateBounds(this.composeRenderable.values.uBounds, camera.viewport, w, h);
    }

    const hasTransparent = scene.opacityAverage < 1 || scene.volumes.renderables.length > 0;

    let needsUpdateCompose = false;
    if (this.composeRenderable.values.tLight.ref.value !== light) {
      ValueCell.update(this.composeRenderable.values.tLight, light);
      needsUpdateCompose = true;
    }

    // helpers (and the host's opaque content, `afterOpaque`) are drawn into the transparent target, so it must be
    // blended even without transparent geometry
    const blendTransparency = hasTransparent || this.hasHelpers(ctx.helper) || ctx.helper.layers.has('afterOpaque');
    if (this.composeRenderable.values.dBlendTransparency.ref.value !== blendTransparency) {
      needsUpdateCompose = true;
      ValueCell.update(this.composeRenderable.values.dBlendTransparency, blendTransparency);
    }

    ValueCell.updateIfChanged(this.composeRenderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(this.composeRenderable.values.uFar, camera.far);
    ValueCell.updateIfChanged(this.composeRenderable.values.uExposure, renderer.props.exposure);
    ValueCell.updateIfChanged(this.composeRenderable.values.uFogFar, camera.fogFar);
    ValueCell.updateIfChanged(this.composeRenderable.values.uFogNear, camera.fogNear);
    ValueCell.update(
      this.composeRenderable.values.uFogColor,
      colorToVec3(
        this.composeRenderable.values.uFogColor.ref.value,
        renderer.props.backgroundColor,
        renderer.props.colorSpace,
      ),
    );
    if (this.composeRenderable.values.dOrthographic.ref.value !== orthographic) {
      ValueCell.update(this.composeRenderable.values.dOrthographic, orthographic);
      needsUpdateCompose = true;
    }

    // bloom composite — compose applies it inline below

    if (b.drawing) {
      renderer.setDrawingBufferSize(this.tracing.composeTarget.getWidth(), this.tracing.composeTarget.getHeight());
      renderer.setPixelRatio(ctx.helper.screen.pixelRatio);
      renderer.setViewport(x, y, width, height);
      renderer.update(camera, scene, frame);
      // what was culled for the input may hold no longer in an iteration after it (a ray's pick culled since)
      renderer.prepareCullView(scene.primitives);
    }

    // the producers (outline, bloom; SSAO drawn with the input), drawn once per input, bound into the compose program
    const { producers } = this.drawPass.postprocessing;
    const io = this.composeIO;
    io.phase = 'compose';
    io.renderer = renderer;
    io.camera = camera;
    io.scene = scene;
    io.ignoreOutline = props.illumination.ignoreOutline;
    // transparent color is already cleared in renderInput and may hold helpers, so only reset depth
    io.clearTransparentDepth = scene.opacityAverage >= 1;
    producers.plan(b, io, props.postprocessing);
    if (producers.bind(this.composeRenderable.values)) needsUpdateCompose = true;

    // background

    // the image is always kept offscreen, so that marking can be redrawn over it without restarting
    b.begin(this.tracing.composeTarget, { label: 'compose' });
    this._colorTarget = this.tracing.composeTarget;

    const { background } = this.drawPass.postprocessing;
    // transparent where asked for or beneath an underlay (`DrawPass.isSceneTransparent`)
    const sceneTransparent = this.drawPass.isSceneTransparent(scene, props);
    if (b.drawing) {
      background.setColorSpace(renderer.props.colorSpace);
      background.update(camera, props.postprocessing.background);
      background.clear(props.postprocessing.background, sceneTransparent, renderer.props.backgroundColor);
      background.render(b, props.postprocessing.background);
    } else {
      // the props may be hypothetical (`Canvas3D.prepare`): the live background stays
      background.prepare(b, props.postprocessing.background);
    }

    // compose

    // premultiplied scene composited over the background (cleared color or environment) with
    // premultiplied-over — keeps transparency weight (vs SRC_ALPHA's color*a^2) and lets bloom occlude
    const backgroundVariant = this.drawPass.postprocessing.background.isEnabled(props.postprocessing);
    const compositeBackground = backgroundVariant || (producers.compositesBackground && !sceneTransparent);
    ValueCell.updateIfChanged(this.composeRenderable.values.uBloomTransparent, !compositeBackground);
    ValueCell.updateIfChanged(
      this.composeRenderable.values.uTransparentBackground,
      sceneTransparent || compositeBackground,
    );
    if (needsUpdateCompose) this.composeRenderable.update();
    b.quad(this.composeRenderable, compositeBackground ? RenderState.Premultiplied : RenderState.Default);

    // the ghost of what clip objects remove over the composite, as over the visible passes' image (before DOF, the
    // overlay and marking); its depth drawn with the input, which it changes with
    if (clipGhostEnabled && props.clipGhost.name === 'on') {
      const ghost = props.clipGhost.params;
      this.drawPass.clipGhost.composite(
        b,
        this._colorTarget,
        camera,
        this.drawPass.depthTextureOpaque,
        false,
        scene.opacityAverage < 1 ? this.drawPass.depthTextureTransparent : null,
        props.marking.transparentThreshold,
        ghost,
        renderer.props.colorSpace,
      );
    }

    // the chain's effects on the composite (DOF, antialiasing, sharpening: an edge DOF softened needs no smoothing, a
    // gizmo's does), the helpers' overlay after the image stage's (DOF), not traced and never blurred (see
    // `OverlayPass`); without image effects, on the composite before the chain
    const { overlay } = this.drawPass;
    this.setSceneProducts(ctx, b.drawing);
    if (!this.drawPass.chainDrawsHelpers(b, ctx, this._colorTarget, props.postprocessing)) {
      overlay.render(b, ctx, this._colorTarget, this.drawPass.depthTextureOpaque);
      this.drawPass.drawLayer(b, ctx, 'afterScene', this._colorTarget, 'read-only', this.planned, true);
    }
    const image = this.drawPass.planChain(
      b,
      ctx,
      this._colorTarget,
      this.planned,
      props.postprocessing,
      this.outputTarget,
      ctx.phase,
      true,
    );
    // never the drawing buffer: the output is a target
    this._colorTarget = image!;

    //

    // in 'on' mode, the products are the accumulated samples' and marking is blended over them instead
    if (props.multiSample.mode !== 'on') this.setColorProduct(this._colorTarget, b.drawing, this.drawPass.chainLinear);
    if (props.multiSample.mode === 'on' && !ctx.output) return;

    // the host's layer over the finished image, before marking stores it
    this.drawPass.drawLayer(b, ctx, 'afterChain', this._colorTarget, 'read-only', this.planned, true);
    this.drawPass.marking.present(b, ctx, props, {
      base: this._colorTarget,
      output: ctx.output,
      offsets: SingleSample,
      restart: inputDrawn,
      samples: 1,
      shading: this.markingShading,
      ...this.getMarkingDepths(ctx, b.drawing),
      sceneTransparent: this.drawPass.isSceneTransparent(ctx.scene, props),
    });
  }

  private renderMultiSample(b: PassBuilder, ctx: RenderContext<Camera>, props: Props, currentIteration: number) {
    const { camera } = ctx;
    // the samples stay in the pass's targets, without the chain's `output` effects (drawn on their average)
    const sampleCtx = { ...ctx, output: undefined, phase: 'sample' as const };
    const { multiSampleCompose, multiSampleComposeTarget, graphics } = this;

    // based on the Multisample Anti-Aliasing Render Pass
    // contributed to three.js by bhouston / http://clara.io/
    //
    // This manual approach to MSAA re-renders the scene once for
    // each sample with camera jitter and accumulates the results.
    const offsetList = getJitterOffsets(props.multiSample.sampleLevel);

    const maxIterations = this.getMaxIterations(props.illumination);
    const iteration = Math.min(currentIteration, maxIterations);

    const sample = getIterationSample(iteration, maxIterations, offsetList.length);
    const sampleIndex = sample.index;
    // a sample's image is composed once, of all it traced, so that all weigh the same (`effects.md §4`). Meanwhile the
    // samples before it show; the first where there is an output to show on, else as its first iteration left it
    const composed = !b.drawing || iteration === 0 || sample.last || (sampleIndex === 0 && !!ctx.output);

    const timing = isTimingMode && b.drawing;
    if (timing) {
      graphics.timer.group('IlluminationPass.renderMultiSample', {
        note: `sampleIndex ${sampleIndex + 1} of ${offsetList.length}`,
      });
    }

    const { x, y, width, height } = camera.viewport;

    // render the scene multiple times, each slightly jitter offset
    // from the last and accumulate the results.
    if (b.drawing && iteration > 0) setJitter(camera, offsetList[sampleIndex]);

    // render scene
    const forceRenderInput = !b.drawing || iteration === 0 || this.current.prevSampleIndex !== sampleIndex;
    // a canvas shows the samples so far, an image all of them
    const averaged = ctx.output ? sample.before + 1 : Math.min(offsetList.length, maxIterations);
    this.renderInternal(
      b,
      sampleCtx,
      props,
      forceRenderInput,
      iteration,
      sample.first,
      sample.last,
      composed,
      averaged,
    );
    if (b.drawing) this.current.prevSampleIndex = sampleIndex;

    if (b.drawing) {
      graphics.setViewport(x, y, width, height);
      graphics.setScissor(x, y, width, height);
    }
    if (composed) {
      // the compose target holds the average of the samples so far, `(s_0 + ... + s_k) / (k + 1)` after sample `k`: the
      // first sample written (again as it refines), each following one blended in with `1 / (k + 1)`
      b.begin(multiSampleComposeTarget, { label: 'multi-sample compose' });
      if (b.drawing) {
        this.current.multiSampleLinear = this.drawPass.chainLinear;
        const weight = 1 / (sample.before + 1);
        graphics.setBlendConstant(weight, weight, weight, weight);
      }
      ValueCell.update(multiSampleCompose.values.tColor, this._colorTarget.texture);
      ValueCell.update(multiSampleCompose.values.uWeight, 1.0);
      multiSampleCompose.update();
      // preparing: the first iteration as the first sample, the next as one following
      const first = b.drawing ? sample.before === 0 : iteration === 0;
      b.quad(multiSampleCompose, first ? RenderState.Default : RenderState.Constant);
    } else {
      // what the chain below reads as `compose` leaves it: the renderer (the helpers' overlay), the products
      this.setupRenderer(ctx, props);
      this.setSceneProducts(ctx, true);
    }

    // the chain's `output` effects (`ScreenEffect.phase`) on the average, into the output target; the host's layer
    // over it (`afterChain`) goes into a copy, never into the compose target
    const hostChain = b.drawing && ctx.helper.layers.has('afterChain');
    // asked with the chain set as for the average (its output step encodes linear light), not as the draw pass last
    // planned: this pass plans none of its frames
    const effects = this.drawPass.chainEnabledFor(b, ctx, multiSampleComposeTarget, props.postprocessing, 'output');
    if (effects) {
      const { postprocessing } = props;
      this.drawPass.planChain(
        b,
        ctx,
        multiSampleComposeTarget,
        this.planned,
        postprocessing,
        this.outputTarget,
        'output',
        true,
      );
      this._colorTarget = this.outputTarget;
    } else if (!ctx.output || hostChain) {
      b.begin(this.colorTarget, { label: 'multi-sample output' });
      if (this.copyRenderable.values.tColor.ref.value !== multiSampleComposeTarget.texture) {
        ValueCell.update(this.copyRenderable.values.tColor, multiSampleComposeTarget.texture);
        this.copyRenderable.update();
      }
      b.quad(this.copyRenderable, RenderState.Default);
    }

    if (b.drawing) clearJitter(camera);

    const base = effects || !ctx.output || hostChain ? this._colorTarget : multiSampleComposeTarget;
    this.setSceneProducts(ctx, b.drawing);
    // as the last chain left it: the output effects', else the samples' (encoded where the output step ran per sample,
    // the helpers' overlay drawn), not only by the colour space
    const linear = effects || !b.drawing ? this.drawPass.chainLinear : this.current.multiSampleLinear;
    this.setColorProduct(base, b.drawing, linear);
    // a single sample on the first iteration, which is also the one rendered while the camera moves; an image's with
    // the input of the same jitter, a canvas's one an iteration (`marking.md §3`)
    const following = ctx.output || sample.first ? Math.ceil(offsetList.length / maxIterations) : 0;
    const samples = iteration === 0 ? 1 : following;
    this.drawPass.drawLayer(b, ctx, 'afterChain', base, 'read-only', this.planned, true);
    this.drawPass.marking.present(b, ctx, props, {
      base,
      output: ctx.output,
      offsets: offsetList,
      restart: iteration === 0,
      samples,
      shading: this.markingShading,
      ...this.getMarkingDepths(ctx, b.drawing),
      sceneTransparent: this.drawPass.isSceneTransparent(ctx.scene, props),
    });
    if (timing) graphics.timer.groupEnd('IlluminationPass.renderMultiSample');
  }

  /**
   * The chain's output drawn again over the kept image (a frame only output-phase effects asked for,
   * `EffectView.requestOutputFrame`: a live background), then the host's layer and marking (its layer kept, composited
   * again); the iterations as they were. In 'on' multi-sampling the `output` effects over the samples' average, else
   * the chain over the last iteration's composite. False where nothing is kept (no iteration yet, another view's draws
   * since) or no effect draws: the caller draws a frame. `started` is called once it draws, before it records
   */
  presentOutput(ctx: RenderContext<Camera>, props: Props, started?: () => void): boolean {
    if (!this._supported || !this.initialized) return false;
    const current = this.use(ctx.history);
    if (current.iteration === 0 || current.inputStale) return false;
    const b = this.renderBuilder;
    const pp = props.postprocessing;
    const { drawPass } = this;
    drawPass.useEffects(ctx.effects, pp.priority);
    const multiSample = props.multiSample.mode === 'on';
    const phase = multiSample ? 'output' : undefined;
    const input = multiSample ? this.multiSampleComposeTarget : this.tracing.composeTarget;
    if (!drawPass.chainEnabledFor(b, ctx, input, pp, phase)) return false;
    started?.();
    // the renderer as an iteration's compose sets it (the helpers' overlay in the chain reads it): other passes (pick)
    // leave theirs
    this.setupRenderer(ctx, props);
    // the products of the last iteration drawn: a plan that did not draw since (the targets' release) cleared `planned`
    this.planned.copyFrom(this._products);
    const image = drawPass.planChain(b, ctx, input, this.planned, pp, this.outputTarget, phase, true);
    // never the drawing buffer: the output is a target
    this._colorTarget = image!;
    this.setColorProduct(this._colorTarget, true, drawPass.chainLinear);
    drawPass.drawLayer(b, ctx, 'afterChain', this._colorTarget, 'read-only', this.planned, true);
    drawPass.marking.present(b, ctx, props, {
      base: this._colorTarget,
      output: ctx.output,
      offsets: multiSample ? getJitterOffsets(props.multiSample.sampleLevel) : SingleSample,
      restart: false,
      samples: 0,
      shading: this.markingShading,
      ...this.getMarkingDepths(ctx, true),
      sceneTransparent: this.drawPass.isSceneTransparent(ctx.scene, props),
    });
    this._products.copyFrom(this.planned);
    return true;
  }

  /**
   * The input's depths marking reads in place of its depth pass (`MarkingPass.getSceneDepth`), those of the iterations
   * after it too. No opaque depth where the helpers drew into it: marking would take theirs for the scene's. Preparing:
   * of an input without a jitter (several samples read it shifted anyway)
   */
  private getMarkingDepths(
    ctx: RenderContext<Camera>,
    drawing: boolean,
  ): Pick<MarkingPresentOptions, 'transparentDepth' | 'opaqueDepth' | 'opaqueDepthJitter'> {
    const { current, drawPass } = this;
    const helpersInDepth = drawing ? current.helpersInDepth : this.hasHelpers(ctx.helper);
    const transparentDepth = drawing ? current.transparentDepthDrawn : this.transparentDepthPrepared;
    return {
      transparentDepth: transparentDepth ? drawPass.depthTextureTransparent : null,
      opaqueDepth: helpersInDepth || drawPass.packedDepth ? null : drawPass.depthTextureOpaque,
      opaqueDepthJitter: drawing ? current.inputJitter : undefined,
    };
  }

  /** The products of the iteration's scene: the depths of its input (`inputFrameId`), not the image yet */
  private setSceneProducts(ctx: RenderContext<Camera>, drawing: boolean) {
    const products = this.planned;
    const { targets, packedDepth } = this.drawPass;
    products.clear(ctx.frameId ?? 0);
    const depth = this.drawPass.depthTextureOpaque;
    const encoding = packedDepth ? 'depth-packed-rgba8' : 'depth-float';
    products.set('depth', depth, 'depth', encoding, targets.generationOf(depth), this.current.inputFrameId);
    if (drawing ? this.current.transparentDepthDrawn : this.transparentDepthPrepared) {
      const transparent = this.drawPass.depthTextureTransparent;
      const generation = targets.generationOf(transparent);
      products.set(
        'transparentDepth',
        transparent,
        'depth',
        'depth-alpha-packed-rgba8',
        generation,
        this.current.inputFrameId,
      );
    }
  }

  /** The image `base` as the iteration's `color` product */
  private setColorProduct(base: RenderTarget, drawing: boolean, linear: boolean) {
    if (drawing) this.plannedDrawn = true;
    const { texture } = base;
    const generation = this.drawPass.targets.generationOf(texture);
    this.planned.set('color', texture, 'color', colorEncoding(texture, linear), generation);
  }

  /** Draws an iteration; returns its products (`plan`) */
  render(ctx: RenderContext<Camera>, props: Props): FrameProducts {
    return this.plan(this.renderBuilder, ctx, props);
  }

  /**
   * What `render` draws, see `PassBuilder`; preparing covers the first and the following iterations (the input is
   * drawn on the first and when a multi-sample offset changes) and keeps the iteration and the output target. Returns
   * the products of the iteration drawn, or where none was (converged, not drawing) those of the last one
   */
  /**
   * The type of the colour targets the traced image is composed into (the tracer's compose target, the output, the
   * transparent layer), switched in place (`RenderTarget.setType`): half-float keeps the light above 1 to the chain's
   * output step
   */
  /** the type of the colour targets the traced image is composed into (`setColorType`) */
  get colorType(): RenderTargetType {
    return this.initialized ? this.tracing.composeTarget.getType() : 'uint8';
  }

  private setColorType(b: PassBuilder, type: RenderTargetType, linear: boolean) {
    if (!this.initialized) return;
    b.setType(this.tracing.composeTarget, type);
    b.setType(this.outputTarget, type);
    b.setType(this.transparentTarget, type);
    // the input's color at most 1: half-float only against banding in linear light. Its shading as the image it is
    // composed into: what a surface emits is in it, above 1
    this.tracing.setInputType(b, linear ? type : 'uint8', type);
  }

  plan(b: PassBuilder, ctx: RenderContext<Camera>, props: Props): FrameProducts {
    if (!this._supported) return this._products;
    if (!this.initialized) this.init();
    const { colorTarget: drawTarget } = this.drawPass;
    // the draw pass's size (`Passes.updateSize`)
    this.setSize(drawTarget.getWidth(), drawTarget.getHeight());
    // the range: the traced light (emitters and what they light, unclamped in the float accumulation)
    // kept above 1 to the chain's output step while it is made or mapped, as the draw pass's
    const linear = ctx.renderer.props.colorSpace === 'linear';
    const hdr = isHdrRequired(props.postprocessing, ctx.scene, true) || linear || this.drawPass.extended;
    this.setColorType(b, hdr ? getHdrColorType(this.graphics) : 'uint8', linear);
    this.use(ctx.history);
    this.drawPass.useEffects(ctx.effects, props.postprocessing.priority);

    if (b.drawing) {
      this.plannedDrawn = false;
      const inputStale = this.current.inputStale;
      this.current.inputStale = false;
      if (props.multiSample.mode === 'on') {
        this.renderMultiSample(b, ctx, props, this.current.iteration);
      } else {
        this.renderInternal(b, ctx, props, inputStale, this.current.iteration);
      }
      if (this.plannedDrawn) this._products.copyFrom(this.planned);
      return this._products;
    }

    const colorTarget = this._colorTarget;
    for (const iteration of [0, 1]) {
      if (props.multiSample.mode === 'on') {
        this.renderMultiSample(b, ctx, props, iteration);
      } else {
        this.renderInternal(b, ctx, props, iteration === 0, iteration);
      }
    }
    this._colorTarget = colorTarget;
    return this._products;
  }

  /** Frees its programs (made on first use) and the tracing pass's on the context, which may outlive the pass (`Passes.destroy`); the pass is not drawn after */
  destroy() {
    if (!this.initialized) return;
    this.tracing.destroy();
    this.denoise.destroy();
    this.copyRenderable.dispose();
    this.composeRenderable.dispose();
    this.multiSampleCompose.dispose();
  }
}

//

export const ComposeSchema = {
  ...QuadSchema,
  /** the light traced (`TracingHistory.accumulateTarget`), denoised */
  tLight: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  /** what it lights: the tracing's input */
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tNormal: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tShaded: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tTransparentColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  dBlendTransparency: DefineSpec('boolean'),
  tSsaoDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tSsaoDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  /** the SSAO targets have a lower resolution, see `getSsaoUpsampled` */
  dOcclusionUpsample: DefineSpec('boolean'),
  uOcclusionTexSize: UniformSpec('v2'),
  /** the frame's size in the SSAO targets' texels (`updateOcclusionUpsample`) */
  uOcclusionGridSize: UniformSpec('v2'),
  tDepthOpaque: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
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
  /** the renderer's, of what a surface emits (its shading has it) */
  uExposure: UniformSpec('f'),

  dOcclusionEnable: DefineSpec('boolean'),
  dOutlineEnable: DefineSpec('boolean'),
  dTransparentOutline: DefineSpec('boolean'),
};
export const ComposeShaderCode = ShaderCode('illumination-compose');
type ComposeRenderable = ComputeRenderable<Values<typeof ComposeSchema>>;

function getComposeRenderable(
  ctx: GraphicsContext,
  lightTexture: Texture,
  colorTexture: Texture,
  normalTexture: Texture,
  shadedTexture: Texture,
  depthTextureOpaque: Texture,
  depthTextureTransparent: Texture,
  outlinesTexture: Texture,
  transparentColorTexture: Texture,
  ssaoDepthOpaqueTexture: Texture,
  ssaoDepthTransparentTexture: Texture,
  bloomTexture: Texture,
  transparentOutline: boolean,
): ComposeRenderable {
  const values: Values<typeof ComposeSchema> = {
    ...QuadValues,
    tLight: ValueCell.create(lightTexture),
    tColor: ValueCell.create(colorTexture),
    tNormal: ValueCell.create(normalTexture),
    tShaded: ValueCell.create(shadedTexture),
    tTransparentColor: ValueCell.create(transparentColorTexture),
    dBlendTransparency: ValueCell.create(true),
    tSsaoDepth: ValueCell.create(ssaoDepthOpaqueTexture),
    tSsaoDepthTransparent: ValueCell.create(ssaoDepthTransparentTexture),
    dOcclusionUpsample: ValueCell.create(false),
    uOcclusionTexSize: ValueCell.create(Vec2()),
    uOcclusionGridSize: ValueCell.create(Vec2()),
    tDepthOpaque: ValueCell.create(depthTextureOpaque),
    tDepthTransparent: ValueCell.create(depthTextureTransparent),
    tOutlines: ValueCell.create(outlinesTexture),
    tBloom: ValueCell.create(bloomTexture),
    uBloomLinear: ValueCell.create(false),
    uBloomTransparent: ValueCell.create(false),
    dBloomEnable: ValueCell.create(false),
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
    uExposure: ValueCell.create(1),

    dOcclusionEnable: ValueCell.create(false),
    dOutlineEnable: ValueCell.create(false),
    uOutlineRadius: ValueCell.create(0),
    dTransparentOutline: ValueCell.create(transparentOutline),
  };

  const schema = { ...ComposeSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', ComposeShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

//

export const MultiSampleComposeSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSize: UniformSpec('v2'),
  uWeight: UniformSpec('f'),
};
export const MultiSampleComposeShaderCode = ShaderCode('illumination-multi-sample-compose');
type MultiSampleComposeRenderable = ComputeRenderable<Values<typeof MultiSampleComposeSchema>>;

function getMultiSampleComposeRenderable(ctx: GraphicsContext, colorTexture: Texture): MultiSampleComposeRenderable {
  const values: Values<typeof MultiSampleComposeSchema> = {
    ...QuadValues,
    tColor: ValueCell.create(colorTexture),
    uTexSize: ValueCell.create(Vec2.create(colorTexture.getWidth(), colorTexture.getHeight())),
    uWeight: ValueCell.create(1.0),
  };

  const schema = { ...MultiSampleComposeSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', MultiSampleComposeShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
