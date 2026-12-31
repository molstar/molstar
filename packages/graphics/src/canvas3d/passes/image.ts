/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { CanvasOutput, GraphicsContext, GraphicsLimits } from '@molstar/graphics/gl/context';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { type Renderer, RendererParams } from '@molstar/graphics/gl/renderer';
import { type Frame, createFrame } from '@molstar/graphics/gl/renderable';
import type { Scene } from '@molstar/graphics/gl/scene';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DrawPass } from './draw.js';
import { getHdrColorType } from './hdr.js';
import { PostprocessingParams } from './postprocessing.js';
import { BloomPeriod, isBloomActive, isBloomEnabled } from '../effects/params.js';
import type { MultiSamplePass, MultiSampleHelper } from './multi-sample.js';
import { ClipGhostOptionParams, IlluminationParams, MultiSampleParams } from './params.js';
import type { PassRegistry } from './pass-set.js';
import { createSupportedPropsLimiter } from './supported-props.js';
import type { CanvasEffect, EffectList } from '../effects/effect-list.js';
import { Camera } from '../camera.js';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Viewport } from '../camera/util.js';
import type { Helper } from '../helper/helper.js';
import { CameraAxes, CameraHelperParams } from '../helper/camera-helper.js';
import { ScaleLine } from '../helper/scale-line.js';
import { StatsDisplay } from '../helper/stats-display.js';
import { ScreenHelper } from '../helper/screen-helper.js';
import { getMarkingEdgeOffset, MarkingParams } from './marking.js';
import type { AssetManager } from '@molstar/core/util/assets';
import { FrameOccluder } from './frame-occluder.js';
import type { SceneOccluder } from '@molstar/graphics/gl/occluder-grid';
import type { IlluminationPass } from './illumination.js';
import type { RuntimeContext } from '@molstar/core/task';
import { isDebugMode, isTimingMode } from '@molstar/core/util/debug';
import { printTimerResults } from '@molstar/graphics/gl/timer';
import { settleLevels } from '../helper/settle-levels.js';
import { ShaderManager } from '../helper/shader-manager.js';
import type { RenderContext } from '../util.js';
import { createPrepareBuilder, type PassBuilder } from './pass-builder.js';
import { PassTargets } from './pass-targets.js';
import { type CopyRenderable, createCopyRenderable } from '@molstar/graphics/gl/compute/util';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { TextureReader } from '@molstar/graphics/gl/texture-reader';
import { ValueCell } from '@molstar/core/util';
import { Vec2 } from '@molstar/core/math/linear-algebra';
import { type ImageRect, type ImageTileGrid, ImageTiles } from './image-tiles.js';
import { chainReach, illuminationReach, type ReachView } from '../effects/reach.js';
import { FrameContext } from './frame-context.js';

export const ImageParams = {
  transparentBackground: PD.Boolean(false),
  dpoitIterations: PD.Numeric(2, { min: 1, max: 10, step: 1 }),
  volumeResolutionScale: PD.Numeric(
    0.5,
    { min: 0.25, max: 1, step: 0.05 },
    {
      description:
        'Resolution of direct volumes relative to the drawing buffer, rounded down to a power of two (0.5, 0.25), ' +
        'upsampled with the depth (volumes are smooth, their cost is per pixel)',
    },
  ),
  multiSample: PD.Group(MultiSampleParams),
  postprocessing: PD.Group(PostprocessingParams),
  marking: PD.Group(MarkingParams),
  clipGhost: ClipGhostOptionParams,
  illumination: PD.Group(IlluminationParams, { switchedBy: 'enabled' }),
  guardBand: PD.MappedStatic(
    'off',
    {
      off: PD.EmptyGroup(),
      auto: PD.EmptyGroup(),
      on: PD.Group({
        size: PD.Numeric(0.05, { min: 0.005, max: 0.125, step: 0.005 }, { description: "Of the frame's longer side" }),
      }),
    },
    {
      description:
        "Render past the frame's edges, so that effects reading there (occlusion, shadows, outlines, bloom, depth of " +
        'field, antialiasing) see what lies outside the view: `auto` as far as they reach, at most an eighth of the ' +
        "frame's longer side",
    },
  ),

  cameraHelper: PD.Group(CameraHelperParams),
  overlay: PD.Boolean(false, { description: 'Draw the overlay layer (gizmos) into the image' }),
  renderer: PD.Group(RendererParams),
};
export type ImageProps = PD.Values<typeof ImageParams>;

/** Renders of `ImagePass.render` after the first one, while renders start pending work */
const MaxRerenders = 3;
/**
 * The times an image waits (ms): `levelsMs`, for the finer levels of detail its view wants (`Scene.whenViewMade`), at
 * most, before it is rendered (`primeLevels`): since one was last made, where that is told
 * (`Scene.getViewMadeCount`); `Canvas3D.whenLevelsMade`'s by default too. Shorter in a test that waits for it (and set
 * back after)
 */
export const ImageWaitTimes = { levelsMs: 10_000 };
/** context changes (`setContext`) a render or read starts over for, before it gives up */
const MaxContextChanges = 3;
/**
 * The most pixels a read keeps the reader's buffers for, for the next read (a preview's, a canvas-sized screenshot's):
 * past it they are released after the read (an 8K screenshot's would hold about 132 MB until the pass is disposed)
 */
const MaxKeptReadPixels = 2560 * 1440;

/** How `ImagePass.getPixels` renders: the part of the frame it reads, and past which size it tiles */
export interface ImagePixelsOptions {
  /** The part of the frame read (window coordinates); default the whole frame */
  readonly region?: ImageRect;
  /**
   * The largest side of a render target: a frame past it renders as tiles (sub-frusta of the one camera,
   * `Camera.Crop`). Default and cap: the device's (`ImagePass.maxTargetSize`)
   */
  readonly maxTargetSize?: number;
  /** Pixels each tile renders past its own part, for screen-space effects; default `ImagePass.tileOverlap(props)` */
  readonly overlap?: number;
  /** Called before each tile renders (`done` of `of`); a rejection stops the render (an abort) */
  readonly onTile?: (done: number, of: number) => void | Promise<void>;
}

/** Pixels of an image, RGBA, rows top to bottom, not premultiplied */
export interface ImagePixels {
  readonly data: Uint8Array;
  readonly width: number;
  readonly height: number;
  /** The tiles the frame was rendered as: one when it fit the render target */
  readonly grid: ImageTileGrid;
}

/** How an image is read (`ImagePass.getPixels`) */
export interface ImageReadOptions {
  /** the reader's buffers released after the read (a single image, e.g. a server's), not kept for the next */
  readonly release?: boolean;
}

/** The part `viewport` of a `width` × `height` frame (top-left origin), the whole frame where none */
function regionOf(width: number, height: number, viewport?: Viewport): ImageRect {
  return viewport
    ? { x: viewport.x, y: viewport.y, width: viewport.width, height: viewport.height }
    : { x: 0, y: 0, width, height };
}

/** The overlap of tiles when no effect needs more, in pixels */
const MinTileOverlap = 16;

export class ImagePass {
  private _width = 0;
  private _height = 0;
  private _camera = new Camera();
  /** where the render is a tile of a larger frame (`getPixels`); disabled otherwise */
  private readonly _crop = Camera.Crop();
  /** the frame's context renders (`renderContext`): illumination traces once, for its input */
  private contextRender = false;
  /** bumped once per render() call, shared by every sub-render issued during that call */
  private _frame: Frame = createFrame();

  readonly props: ImageProps;

  private _colorTarget: RenderTarget;
  get colorTarget() {
    return this._colorTarget;
  }

  /** the targets of the passes, see `PassTargets` */
  private targets!: PassTargets;
  private drawPass!: DrawPass;
  /** the accumulating passes where the set has them, made on first use (`illuminationPass`, `multiSamplePass`) */
  private _illumination: IlluminationPass | undefined;
  private _multiSample: MultiSamplePass | undefined;
  private _multiSampleHelper: MultiSampleHelper | undefined;
  private get illuminationPass() {
    const Illumination = this.passes.get('illumination');
    if (!Illumination) return undefined;
    if (this._illumination?.constructor !== Illumination) {
      this._illumination = new Illumination(this.graphics, this.drawPass);
      this._illumination.setSize(this._width, this._height);
    }
    return this._illumination;
  }
  private get multiSamplePass() {
    const MultiSample = this.passes.get('multiSample');
    if (!MultiSample) return undefined;
    if (this._multiSample?.constructor !== MultiSample) {
      this._multiSample = new MultiSample(this.graphics, this.drawPass);
      this._multiSampleHelper = this._multiSample.createHelper();
    }
    return this._multiSample;
  }
  private get multiSampleHelper() {
    return this.multiSamplePass && this._multiSampleHelper;
  }
  private helper!: Helper;
  /** the canvas's screen layer: the scale its view is shown at */
  private canvasScreen!: ScreenHelper;
  private limitToSupported!: (props: ImageProps, effects?: Iterable<CanvasEffect>, passes?: PassRegistry) => void;
  /** the values of the effects not listed (`EffectList.apply`), applied once listed */
  private readonly keptEffects: Record<string, any> = {};
  private effectsVersion = -1;
  /** the image as `getImageData` reads it: straight alpha, rows stored top to bottom (see `readImage`) */
  private readTarget: RenderTarget | undefined;
  private readCopy: CopyRenderable | undefined;
  /** `readCopy` for the HDR read (`readHdrImage`): the light above white kept where unpremultiplied */
  private readCopyHdr: CopyRenderable | undefined;
  private reader: TextureReader | undefined;
  /** the image as `getHdrImagePixels` reads it: half-float, straight alpha, rows top to bottom; made on first use */
  private readTargetHdr: RenderTarget | undefined;
  /** the canvas a video frame is taken from (`getVideoFrame`) and the copy into it, made at its first use */
  private canvasOutput: CanvasOutput | undefined;
  private canvasCopy: CopyRenderable | undefined;
  /** the context of a tiled image (`renderContext`), made at its first use */
  private frameContext: FrameContext | undefined;

  get width() {
    return this._width;
  }
  get height() {
    return this._height;
  }

  constructor(
    private graphics: GraphicsContext,
    private assetManager: AssetManager,
    private renderer: Renderer,
    private scene: Scene,
    private camera: Camera,
    helper: Helper,
    props: Partial<ImageProps>,
    /** the optional passes drawn with (the canvas's context's, `Canvas3DContext.Attribs.passes`) */
    private readonly passes: PassRegistry,
    /** the effects drawn (a canvas's, `Canvas3D.effects`); none where undefined */
    private readonly effects?: EffectList,
    /**
     * commits what the scene and overlay hold uncommitted, applies values changed outside an update of their objects
     * and the marks no frame applied yet, true where there was any (`Canvas3D.commit`): what pending work `prepare`
     * waits for changed (a representation updated for a new context adds its objects, an arena surface's count read
     * back)
     */
    private commitScene?: () => boolean,
    /** what the visible objects hide by their content, as in a frame of the canvas (`RenderContext.occluder`) */
    private readonly getOccluder?: () => SceneOccluder | undefined,
  ) {
    this.props = { ...PD.getDefaultValues(ImageParams), ...props };
    this.init(helper);
    this.setSize(1024, 768);
  }

  /** the canvas's height as laid out, whatever scale it is shown at now (a pass is kept between renders) */
  private get laidOutCanvasHeight() {
    return ImageTiles.laidOutHeight(this.camera.viewport.height, this.canvasScreen.pixelScale);
  }

  private init(helper: Helper) {
    this.canvasScreen = helper.screen;
    const { graphics } = this;
    this.limitToSupported = createSupportedPropsLimiter(graphics);
    this.applyEffects();

    // the release the last targets scheduled cancelled: it would run on these (`holdingTargets`)
    this.targets?.cancelRelease();
    this.targets = new PassTargets(graphics);
    this.reader?.dispose();
    this.readTarget = this.readCopy = this.readCopyHdr = this.reader = this.readTargetHdr = undefined;
    this.canvasOutput?.destroy();
    this.canvasOutput = this.canvasCopy = undefined;
    this.frameContext?.destroy();
    this.frameContext = undefined;
    this.occluder?.dispose();
    this.occluder = undefined;
    this.isOccluderSet = false;
    this.drawPass = new DrawPass(this.targets, this.assetManager, 128, 128, this.scene.transparency, this.passes);
    // the accumulating passes made again on the new draw pass where used
    this._illumination = this._multiSample = this._multiSampleHelper = undefined;

    // a screen layer of the image's own: its axes and scale line as `cameraHelper` says, not the canvas's
    const screen = new ScreenHelper(graphics);
    const scaleLine = new ScaleLine(screen);
    scaleLine.setProps(this.props.cameraHelper.scale);
    this.helper = {
      screen,
      axes: new CameraAxes(screen, this.props.cameraHelper),
      scaleLine,
      // never in an image: left off
      stats: new StatsDisplay(screen, graphics),
      debug: helper.debug,
      pointer: helper.pointer,
      overlay: helper.overlay.withEnabled(() => this.props.overlay),
      // the host's layers in images too, drawn with the image's camera (`afterFrame` aside: images have no frame)
      layers: helper.layers,
    };
  }

  /**
   * Renders with `graphics`, `renderer` and `helper` from now on, the passes are created again (the graphics context
   * changed, see `Canvas3D.contextChanged`)
   */
  /**
   * The time of the images rendered from now on, in ms (`EffectIO.time`): for the effects running with the time (a
   * shader background) to move from one frame of an animation to the next, as a video's encoder sets it; undefined:
   * none, the effects keep the time of the canvas's last frame
   */
  time: number | undefined = undefined;

  /** advanced by `setContext`: a render or read awaited across it starts over on the new context */
  private contextVersion = 0;

  setContext(graphics: GraphicsContext, renderer: Renderer, helper: Helper) {
    this.contextVersion += 1;
    this.graphics = graphics;
    this.renderer = renderer;
    this.init(helper);
    const [width, height] = [this._width, this._height];
    this._width = 0;
    this._height = 0;
    this.setSize(width, height);
  }

  getByteCount() {
    return (
      this.drawPass.getByteCount() +
      (this._illumination?.getByteCount() ?? 0) +
      (this._multiSample?.getByteCount() ?? 0) +
      (this.frameContext?.getByteCount() ?? 0)
    );
  }

  /** Updates the background to the props and resolves when its images are loaded (pending work, see `render`) */
  async updateBackground() {
    this.drawPass.postprocessing.background.update(this.camera, this.props.postprocessing.background);
    await this.graphics.resources.pending.whenReady();
  }

  setSize(width: number, height: number) {
    if (width === this._width && height === this._height) return;

    this._width = width;
    this._height = height;

    this.drawPass.setSize(width, height);
    this._illumination?.setSize(width, height);
    this._multiSample?.syncSize();
    this.readTarget?.setSize(width, height);
    this.readTargetHdr?.setSize(width, height);
  }

  setProps(props: Partial<ImageProps> = {}) {
    Object.assign(this.props, props);
    this.applyEffects();
    if (props.cameraHelper) {
      this.helper.axes.setProps(props.cameraHelper);
      if (props.cameraHelper.scale) this.helper.scaleLine.setProps(props.cameraHelper.scale);
    }
  }

  /**
   * Renders the image (`colorTarget`); the targets' storage is released a while after the last render (see
   * `PassTargets.scheduleRelease`), so that an image pass kept for later screenshots takes no memory meanwhile
   */
  async render(runtime: RuntimeContext) {
    return this.holdingTargets(async () => {
      await this.primeLevels(runtime, this._width, this._height);
      await this.renderUnreleased(runtime);
    });
  }

  /**
   * The image's view (the whole `width` × `height` frame's) told what it wants of the finer levels of detail, nothing
   * drawn (`Renderer.primeView`), again till what it wants is made (`Scene.whenViewMade`), within
   * `ImageWaitTimes.levelsMs` (`settleLevels`): the image then rendered once, of the settled view; its renders
   * tell nothing (`LodView.still`: a tile's part of the view would have what the others want let go)
   * (`levels-of-detail.md §5`)
   */
  private async primeLevels(runtime: RuntimeContext, width: number, height: number) {
    const settled = await settleLevels(
      async () => {
        // what was made committed, the culling's kernels compiled (a cull on the GPU of none drawn: no records)
        this.commitScene?.();
        await this.prepare();
        this.renderer.primeView(this.getPrimeCamera(width, height), this.scene);
        return { made: this.scene.whenViewMade() };
      },
      ImageWaitTimes.levelsMs,
      async () => {
        if (runtime.shouldUpdate) await runtime.update({ message: 'Making levels of detail...' });
      },
      () => this.scene.getViewMadeCount(),
    );
    if (!settled && isDebugMode) console.warn('ImagePass: the levels of detail its view wants not made in time');
  }

  /**
   * layers handed over by size on screen as on the canvas as laid out, whatever the image's size and the scale the view is
   * shown at: it shows what the canvas does, shown whole
   */
  private setLayerScale() {
    this._camera.layerScale = Camera.getLayerScale(this.camera, this.canvasScreen.pixelRatio);
  }

  /** the camera of the whole `width` × `height` frame (no tile's crop): the view an image primes */
  private getPrimeCamera(width: number, height: number) {
    Camera.copySnapshot(this._camera.state, this.camera.state);
    Viewport.set(this._camera.viewport, 0, 0, width, height);
    this._camera.crop.enabled = false;
    this.setLayerScale();
    this._camera.update();
    return this._camera;
  }

  /**
   * `work` with the targets' storage kept until it is done, then released a while after (`PassTargets.scheduleRelease`):
   * a render and the read of its image in one, so that the release after the render does not come before a read that
   * waits long (a pipeline compiling, a busy GPU: the read was of released storage, zeros)
   */
  private async holdingTargets<T>(work: () => Promise<T>): Promise<T> {
    // the targets of now: a context change during `work` (`setContext`) replaces `this.targets`, whose storage the
    // release scheduled here must not free
    const targets = this.targets;
    targets.cancelRelease();
    this.isOccluderSet = false;
    try {
      return await work();
    } finally {
      targets.scheduleRelease(() => {
        targets.releaseAll();
        // the canvas video frames are copied into (`getVideoFrame`, at the export's size) and the grid's texture: made
        // again by the next one (an export's frames come within the delay); not one of a context made since (`init`)
        if (this.targets !== targets) return;
        this.canvasOutput?.destroy();
        this.canvasOutput = undefined;
        this.occluder?.dispose();
        this.occluder = undefined;
      });
    }
  }

  private async renderUnreleased(runtime: RuntimeContext) {
    // `prepare` makes what the render draws with ready, so that no draw is skipped while a WebGPU pipeline compiles;
    // should a render still start work (it may have settled during the render, e.g. between illumination
    // iterations), render again, so that the image is complete and doesn't depend on timing; the context changing
    // during the render (`setContext`: a backend switch or restore) starts it over on the new one
    let changes = 0;
    for (let i = 0; i <= MaxRerenders; ++i) {
      const version = this.contextVersion;
      await this.prepare();
      // what the pending work `prepare` waited for added committed, and made ready in turn
      if (this.commitScene?.()) await this.prepare();
      const { pending } = this.graphics.resources;
      const trackedCount = pending.trackedCount;
      if (version === this.contextVersion) {
        // its view primed before (`primeLevels`): its renders tell nothing (`LodView.still`)
        this.renderer.setStillViews(true);
        try {
          await this.renderOnce(runtime, version);
        } finally {
          this.renderer.setStillViews(false);
        }
        // what its culls counted read back: tracked work where a room was too small for it, rendered again then
        await pending.whenQuietSettled();
      }
      if (version !== this.contextVersion) {
        if (++changes > MaxContextChanges) {
          console.warn('ImagePass: the context kept changing during the render, the image may be incomplete');
          return;
        }
        i -= 1;
        continue;
      }
      if (pending.trackedCount === trackedCount) return;
      if (isDebugMode) {
        console.warn(
          `ImagePass: the render started work 'prepare' missed: ${pending.trackedSince(trackedCount).join(', ')}`,
        );
      }
    }
    if (isDebugMode) console.warn('ImagePass: rendering again started more work, the image may be incomplete');
  }

  /**
   * Makes the pipelines and resources `render` needs ready without drawing anything (see `PassBuilder`): the
   * programs of the scene's variants, the images of the background and lookups, and the pipelines of every pass the
   * props enable; resolves when they are
   */
  async prepare() {
    this.sync();
    this.setOccluder();
    this.drawPass.setTransparency(this.scene.transparency);
    ShaderManager.ensureRequired(this.graphics, this.scene, this.helper.overlay, this.passes, this.effects, this.props);
    // the background is updated before the render: the draw pass chooses its clear from the background's state
    // (`isEnabled`), which the postprocessing pass would only update during the render, and a loaded image enables
    // its draws
    await this.updateBackground();
    const b = createPrepareBuilder(this.graphics, this.renderer);
    this.plan(b, this.getRenderContext());
    await b.whenReady();
  }

  /**
   * What changed since the pass was made, before planning (`prepare`, `render`): the scene's transparency mode (it
   * follows the context's set of passes, a mode's pass added) and the canvas's effects
   */
  private sync() {
    if (this.drawPass.requestedMode !== this.scene.transparency) this.drawPass.setTransparency(this.scene.transparency);
    if (this.effects && this.effects.version !== this.effectsVersion) {
      this.effectsVersion = this.effects.version;
      this.applyEffects();
    }
  }

  /** The effects not listed turned off (kept), those listed applied, the unsupported turned off */
  private applyEffects() {
    const { effects } = this;
    if (effects) {
      // on a copy: the props' post-processing may be the caller's (`setProps`) or a shared default
      const postprocessing = { ...this.props.postprocessing };
      if (effects.apply(postprocessing, this.keptEffects)) this.props.postprocessing = postprocessing;
    }
    this.limitToSupported(this.props, effects?.all, this.passes);
  }

  private plan(b: PassBuilder, ctx: RenderContext<Camera>) {
    const { illuminationPass, multiSampleHelper } = this;
    if (illuminationPass?.supported && this.props.illumination.enabled) {
      illuminationPass.plan(b, ctx, this.props);
    } else if (multiSampleHelper && this.props.multiSample.mode !== 'off') {
      // forced on: an image is one render, `temporal` (the default) has no later frames to add its samples in, and its
      // helper (no `update` here) would draw none
      multiSampleHelper.plan(b, ctx, this.props, true);
    } else {
      this.drawPass.plan(b, ctx, this.props);
    }
  }

  /**
   * What the scene hides by its content as the image began, for all its iterations and tiles: the canvas draws between
   * them, by another grid where what it shows changed. A copy of the image's own, asked for once (`holdingTargets`)
   */
  private occluder?: FrameOccluder;
  private isOccluderSet = false;

  private setOccluder() {
    if (this.isOccluderSet) return;
    this.isOccluderSet = true;
    const occluder = this.getOccluder?.();
    if (occluder) this.occluder ??= new FrameOccluder(this.graphics);
    this.occluder?.set(occluder);
  }

  private getRenderContext(): RenderContext<Camera> {
    Camera.copySnapshot(this._camera.state, this.camera.state);
    // not in the snapshot: the image cut where the canvas is, cleared as its camera's is (`canvas.md §3`)
    this._camera.setFixedClip(this.camera.fixedClip);
    this.setLayerScale();
    Viewport.set(this._camera.viewport, 0, 0, this._width, this._height);
    // a tile: the sub-frustum of the frame's camera its part of the frame sees
    Camera.copyCrop(this._camera.crop, this._crop);
    this._camera.update();
    // the screen layer (the axes, the scale line) as large in the image as on the canvas shown as laid out: an image of
    // twice the canvas's height draws it twice as large (the frame's height: a tile's is a part of it)
    const canvasHeight = this.laidOutCanvasHeight;
    const frameHeight = this._crop.enabled ? this._crop.fullHeight : this._height;
    this.helper.screen.pixelScale = canvasHeight > 0 ? frameHeight / canvasHeight : 1;
    // multi-scale occlusion's levels as on the canvas, by the same scale: an image of twice the canvas's height runs
    // them twice as large in its pixels, the device's pixel ratio aside
    this.drawPass.postprocessing.screenScale = this.helper.screen.pixelScale;
    // the scale line at this camera (the image's size, not the canvas's)
    this.helper.scaleLine.update(this._camera, this.helper.screen.pixelRatio);
    this.clearOcclusion();
    this._frame = createFrame();
    this.sync();

    return {
      renderer: this.renderer,
      camera: this._camera,
      scene: this.scene,
      helper: this.helper,
      frame: this._frame,
      effects: this.effects,
      occluder: this.occluder?.current && this.occluder,
      mayHaveOccluder: () => !!this.occluder?.current,
      time: this.time,
    };
  }

  /**
   * culled against no levels: the canvas's are of its last frame's view, and an image has no second phase to bring back
   * what those hide here
   */
  private clearOcclusion() {
    this.renderer.setOcclusionTest(null);
    this.renderer.setOcclusionPyramid(null);
  }

  /**
   * The props an image traces with: full quality in every iteration, whatever the frame times (`targetFps` 0: the same
   * in every render and tile); a single ray for the frame's context (`renderContext`: its tracing input is what it
   * keeps) and for a tile's gathering pass (`FrameContext.gathering`: bloom reads the tracing input's shading, not the
   * traced light)
   */
  private illuminationProps(): ImageProps {
    const illumination = { ...this.props.illumination, targetFps: 0 };
    if (this.contextRender || this.drawPass.frameContext?.gathering) {
      illumination.maxIterations = 0;
      illumination.rendersPerFrame = [1, 1];
    }
    return { ...this.props, illumination };
  }

  /** Renders on the context of `version`, returning early when it changed (`setContext`) */
  private async renderOnce(runtime: RuntimeContext, version: number) {
    this.setOccluder();
    const ctx = this.getRenderContext();
    const { illuminationPass, multiSamplePass, multiSampleHelper } = this;
    if (illuminationPass?.supported && this.props.illumination.enabled) {
      const props = this.illuminationProps();
      await runtime.update({
        message: 'Tracing...',
        current: 1,
        max: illuminationPass.getMaxIterations(props.illumination),
      });
      illuminationPass.restart();
      while (illuminationPass.shouldRender(props.illumination)) {
        if (isTimingMode) this.graphics.timer.group('ImagePass.render', { captureStats: true });
        // the canvas draws between the iterations, by its own levels
        this.clearOcclusion();
        illuminationPass.render(ctx, props);
        if (isTimingMode) this.graphics.timer.groupEnd('ImagePass.render');
        if (runtime.shouldUpdate) {
          await runtime.update({ current: illuminationPass.getIteration() });
          if (version !== this.contextVersion) return;
        }
        await this.graphics.waitForGpuCommandsComplete();
        if (version !== this.contextVersion) return;
      }
      this._colorTarget = illuminationPass.colorTarget;
    } else {
      if (isTimingMode) this.graphics.timer.group('ImagePass.render', { captureStats: true });
      // the frame's context once, unjittered: its depths are what a tile reads, a sample's jitter (in context pixels,
      // `1 / scale` frame pixels) would move them off the frame's (`ImageTiles.contextView`)
      if (multiSamplePass && multiSampleHelper && this.props.multiSample.mode !== 'off' && !this.contextRender) {
        multiSampleHelper.render(ctx, this.props, true);
        this._colorTarget = multiSamplePass.colorTarget;
      } else {
        this.drawPass.render(ctx, this.props);
        this._colorTarget = this.drawPass.getColorTarget(ctx, this.props.postprocessing);
      }
      if (isTimingMode) this.graphics.timer.groupEnd('ImagePass.render');
    }

    if (isTimingMode) {
      const timerResults = this.graphics.timer.resolve();
      if (timerResults) {
        for (const result of timerResults) {
          printTimerResults([result]);
        }
      }
    }

    if (isDebugMode) {
      console.log(`image pass byte count ${(this.getByteCount() / 1024 / 1024).toFixed(3)} MiB`);
    }
  }

  /** The largest render target side of `graphics`: a frame past it renders as tiles (`getPixels`) */
  static maxTargetSize(graphics: { readonly resources: { readonly limits: GraphicsLimits } }) {
    const { maxRenderbufferSize, maxTextureSize } = graphics.resources.limits;
    return Math.min(maxRenderbufferSize, maxTextureSize);
  }

  /**
   * The background colour (0xRRGGBB) as an opaque image of `width` × `height` (rgba bytes) has it: its four corners'
   * where they agree within `tolerance` levels, else `fallback` (the renderer's background colour). Tone mapping and
   * the output step leave a background a value other than the one set, which a crop to what is drawn compares against
   */
  static backgroundIn(data: ArrayLike<number>, width: number, height: number, fallback: number, tolerance = 2) {
    const corners = [0, width - 1, (height - 1) * width, height * width - 1];
    const o = corners[0] * 4;
    for (const c of corners) {
      const p = c * 4;
      for (let k = 0; k < 3; ++k) if (Math.abs(data[p + k] - data[o + k]) > tolerance) return fallback;
    }
    return (data[o] << 16) | (data[o + 1] << 8) | data[o + 2];
  }

  /**
   * The coarsest grid, in frame pixels, of the passes in `props` that render at a reduced scale (`ImageTiles.grid`'s
   * `align`): occlusion at its scale (its depth's levels keyed by a tile's offset, `DepthLevels`), direct volumes when
   * `scene` has any, the clip ghost, bloom's mip chain, the glow light gathered at half the resolution (its cells are
   * the frame's at any offset: `GlowLightPass`); 1 when none. Bloom's at `bloomPeriod` (`guardAlign`)
   */
  static tileAlign(
    props: Pick<ImageProps, 'postprocessing' | 'volumeResolutionScale' | 'clipGhost'>,
    pixelRatio: number,
    scene?: Pick<Scene, 'volumes' | 'emissiveAverage'>,
    bloomPeriod: number = BloomPeriod,
  ): number {
    const pp = props.postprocessing;
    let align = 1;
    if (pp.enabled && pp.occlusion.name === 'on') {
      const o = pp.occlusion.params;
      const s = ImageTiles.reducedScale(Math.min(1, o.resolutionScale, 1 / pixelRatio));
      // its texels whole in the frame; its depth's levels the frame's cells at any whole offset (`DepthLevels`)
      align = Math.max(align, 1 / s);
    }
    if (!scene || scene.volumes.renderables.length > 0) {
      align = Math.max(align, 1 / ImageTiles.reducedScale(props.volumeResolutionScale));
    }
    if (props.clipGhost.name === 'on')
      align = Math.max(align, 1 / ImageTiles.reducedScale(props.clipGhost.params.resolution));
    const bloom = scene ? isBloomActive(scene as Scene, pp) : isBloomEnabled(pp);
    if (bloom) align = Math.max(align, bloomPeriod);
    if (pp.enabled && pp.glowLight.name === 'on' && pp.glowLight.params.halfResolution) align = Math.max(align, 2);
    return align;
  }

  /**
   * How far the passes on in `props` read past a pixel, in frame pixels, at `view`: the effects of `effects`
   * (`chainReach`: the compose producers side by side, the output chain's effects added), after the passes before
   * the chain: marking's edges, the clip ghost's edges at its resolution, the direct volumes' upsampling; with `scene`,
   * only what draws in it (volumes where it has any, bloom's emissive mode where something is emissive); an effect
   * reaching past `budget` that reads the frame's context counts what stays in the tile (`chainReach`; past
   * `gatherBudget` where its context is gathered from the tiles)
   */
  static tileReach(
    props: Pick<ImageProps, 'postprocessing' | 'marking' | 'clipGhost' | 'volumeResolutionScale'> & {
      readonly illumination?: ImageProps['illumination'];
    },
    effects: readonly CanvasEffect[],
    view: ReachView,
    scene?: Scene,
    budget = Number.POSITIVE_INFINITY,
    gatherBudget = budget,
  ) {
    let base = 0;
    if (props.marking.enabled)
      base = Math.max(base, Math.ceil(getMarkingEdgeOffset(props.marking.edgeWidth, view.frameHeight)) + 1);
    if (props.clipGhost.name === 'on')
      base = Math.max(base, 2 / ImageTiles.reducedScale(props.clipGhost.params.resolution));
    if (!scene || scene.volumes.renderables.length > 0)
      base = Math.max(base, 1 / ImageTiles.reducedScale(props.volumeResolutionScale));
    const reach = chainReach(effects, props.postprocessing, view, base, scene, budget, gatherBudget);
    const ill = props.illumination;
    if (!ill?.enabled) return reach;
    // illumination, a pass before the chain (`illuminationReach`): its paths past what the chain leaves of the budget
    // read the frame's context, past the frame its guard band; the denoise stays in the tile
    const { paths: rays, denoise } = illuminationReach(ill, view.ppu);
    let own = rays + denoise;
    if (own > budget - reach.chain) {
      own = denoise + 1;
      reach.context.push('illumination');
    }
    reach.reaches.illumination = own;
    return {
      ...reach,
      overlap: Math.max(reach.overlap - reach.chain, own) + reach.chain,
      guard: Math.max(reach.guard, rays),
    };
  }

  /**
   * The overlap tiles need for the passes on in `props` (`tileReach`, past `budget` reading the context), at least
   * `floor`, in pixels
   */
  static tileOverlap(
    props: Pick<ImageProps, 'postprocessing' | 'marking' | 'clipGhost' | 'volumeResolutionScale'>,
    effects: readonly CanvasEffect[],
    view: ReachView,
    scene?: Scene,
    floor = MinTileOverlap,
    budget?: number,
  ) {
    return Math.max(floor, ImagePass.tileReach(props, effects, view, scene, budget).overlap);
  }
  /**
   * The guard band of a `width` × `height` image (`ImageParams.guardBand`), frame pixels a side: `auto` the effects'
   * reach (`reach`, the tiles' overlap: `tileReach`), `on` a share of the frame's longer side; at most an eighth of it
   * (`ImageTiles.maxGuard`)
   */
  static guardBand(props: Pick<ImageProps, 'guardBand'>, width: number, height: number, reach: number) {
    const b = props.guardBand;
    const px = b.name === 'auto' ? reach : b.name === 'on' ? Math.round(b.params.size * Math.max(width, height)) : 0;
    return Math.max(0, Math.min(px, ImageTiles.maxGuard(width, height)));
  }

  /**
   * The period a guard band of `band` frame pixels is rounded up to (`ImageTiles.grid`'s `bandAlign`): the grids'
   * (`tileAlign`), with `auto` bloom's no coarser than the band rounded up to a power of two. Bloom's frame levels
   * cover the frame and its band at any band (`FrameContext.band`); only the level a tile gathers into them needs the
   * band in its period (`getBloomTileLevels`: at most an eighth of the target, where bloom reaches past the tile's
   * budget), and that power of two is within the band's: the band is that reach, or an eighth of a frame that tiles
   * with it (over 7/8 of the target where the band is under a sixteenth of it). The whole period (128) overshoots the
   * band up to twice (60 at 480² to 128); at 64 the edges read the same (bloom at reach 0.13 against the middle of a
   * frame larger by 128: no pixel off by more than 8 levels at 64 or 128, 2926 at 32), for two thirds the pixels
   */
  static guardAlign(
    props: Pick<ImageProps, 'postprocessing' | 'volumeResolutionScale' | 'clipGhost' | 'guardBand'>,
    pixelRatio: number,
    band: number,
    scene?: Pick<Scene, 'volumes' | 'emissiveAverage'>,
  ): number {
    if (props.guardBand.name !== 'auto' || !(band > 0)) return ImagePass.tileAlign(props, pixelRatio, scene);
    let period = 1;
    while (period < BloomPeriod && period < band) period *= 2;
    return ImagePass.tileAlign(props, pixelRatio, scene, period);
  }

  /**
   * The frame of `width` × `height` as pixels (`ImagePixels`): rendered whole, or past the render target's limit
   * (`options.maxTargetSize`) as tiles, each a sub-frustum of the one camera with an overlap (`options.overlap`) for
   * screen-space effects, stitched without seams. Read through a copy on the GPU (`readImage`), so whatever the type
   * of the rendered image (8-bit or half-float, the HDR colour chain). Every effect tiles (`tileReach`); one whose
   * reach passes what a tile can overlap and that reads no context is cut there, the caller's to turn off.
   */
  async getPixels(
    runtime: RuntimeContext,
    width: number,
    height: number,
    options?: ImagePixelsOptions & ImageReadOptions,
  ): Promise<ImagePixels> {
    return this.readTiled(
      runtime,
      width,
      height,
      options,
      (rect) => this.readImage(rect.x, rect.y, rect.width, rect.height),
      (length) => new Uint8Array(length),
    );
  }

  /** As `getPixels`, the part `viewport` of the frame (the whole where none) as `{ array, width, height }` */
  async getImagePixels(
    runtime: RuntimeContext,
    width: number,
    height: number,
    viewport?: Viewport,
    options?: Omit<ImagePixelsOptions, 'region'> & ImageReadOptions,
  ) {
    const {
      data,
      width: w,
      height: h,
    } = await this.getPixels(runtime, width, height, {
      ...options,
      region: regionOf(width, height, viewport),
    });
    return { array: data, width: w, height: h };
  }

  async getImageData(
    runtime: RuntimeContext,
    width: number,
    height: number,
    viewport?: Viewport,
    options?: Omit<ImagePixelsOptions, 'region'>,
  ) {
    const { array, width: w, height: h } = await this.getImagePixels(runtime, width, height, viewport, options);
    // a view of the bytes read, not a copy
    return new ImageData(new Uint8ClampedArray(array.buffer as ArrayBuffer, array.byteOffset, array.length), w, h);
  }

  /**
   * As `getImagePixels`, the image in the extended range (as a canvas shows it on an HDR screen: the
   * draw pass's `setExtended`, the light above white kept, the output step by the exposure alone): rgba floats, sRGB
   * encoded and extended past 1, straight alpha, rows top to bottom; tiled as `getPixels` past the render target's
   * limit. For an HDR export (a gain map's HDR rendition, beside `getImagePixels`' standard one). Undefined where the
   * context has no half-float targets
   */
  async getHdrImagePixels(
    runtime: RuntimeContext,
    width: number,
    height: number,
    viewport?: Viewport,
    options?: Omit<ImagePixelsOptions, 'region'> & ImageReadOptions,
  ) {
    const type = getHdrColorType(this.graphics);
    if (type === 'uint8') return undefined;
    this.drawPass.setExtended(true);
    try {
      const {
        data,
        width: w,
        height: h,
      } = await this.readTiled(
        runtime,
        width,
        height,
        { ...options, region: regionOf(width, height, viewport) },
        (rect) => this.readHdrImage(rect.x, rect.y, rect.width, rect.height),
        (length) => new Float32Array(length),
        // the setting on the draw pass of the context's passes (made again on a change)
        () => this.drawPass.setExtended(true),
      );
      return { array: data, width: w, height: h };
    } finally {
      this.drawPass.setExtended(false);
    }
  }

  /**
   * The frame read by `read`, whole or as tiles (`getPixels`), with the targets kept until read (`holdingTargets`);
   * `beforeRender` before each render (a setting on the draw pass, made again after a context change)
   */
  private readTiled<T extends Uint8Array | Float32Array>(
    runtime: RuntimeContext,
    width: number,
    height: number,
    options: (ImagePixelsOptions & ImageReadOptions) | undefined,
    read: (rect: ImageRect) => Promise<T>,
    create: (length: number) => T,
    beforeRender?: () => void,
  ): Promise<{ data: T; width: number; height: number; grid: ImageTileGrid }> {
    const region = options?.region ?? { x: 0, y: 0, width, height };
    const device = ImagePass.maxTargetSize(this.graphics);
    const maxSide = Math.min(options?.maxTargetSize ?? device, device);
    const s = this.camera.state;
    const ppu = ImageTiles.pixelsPerUnit({
      distance: Vec3.distance(s.position, s.target),
      radius: s.radius,
      near: this.camera.near,
      fov: s.fov,
      mode: s.mode,
      frameHeight: height,
    });
    const view = {
      ppu,
      pixelRatio: this.graphics.pixelRatio,
      frameWidth: width,
      frameHeight: height,
      // the canvas the frame's CSS pixels are counted by (`getRenderContext`'s screen scale)
      canvasHeight: this.laidOutCanvasHeight,
      fov: s.mode === 'perspective' ? s.fov : 0,
    };
    const most = ImageTiles.maxOverlap(maxSide);
    // the effects reaching past the overlap's budget read the frame's context where its one render covers them
    // (`FrameContext`), past what a tile can overlap where it is gathered from the tiles (bloom's levels, keeping the
    // budget's in the tile then); the budget raised to what the others take anyway (`ImageTiles.tileBudget`)
    const effects = this.effects?.all ?? [];
    const reachAt = (budget: number) => ImagePass.tileReach(this.props, effects, view, this.scene, budget, most);
    const budget = ImageTiles.tileBudget(
      maxSide,
      (b) => options?.overlap ?? Math.max(MinTileOverlap, reachAt(b).overlap),
    );
    const reach = reachAt(budget);
    const overlap = Math.min(options?.overlap ?? Math.max(MinTileOverlap, reach.overlap), most);
    const align = ImagePass.tileAlign(this.props, this.graphics.pixelRatio, this.scene);
    // WebGL's targets count texels from their bottom-left: the tiles keep the frame's grid from its bottom
    const fromBottom = this.graphics.capabilities.backend !== 'webgpu';
    // the guard band (`ImageParams.guardBand`): the frame rendered past its edges, as far as the effects reach (`auto`)
    // or a share of its longer side, at most an eighth of it; the tiles on its edges reach past it (whole: one tile)
    // (their whole reach, not what a tile keeps of it: the same band however the frame tiles)
    const full =
      this.props.guardBand.name === 'auto' ? ImagePass.tileReach(this.props, effects, view, this.scene) : reach;
    const band = ImagePass.guardBand(this.props, width, height, full.overlap);
    const bandAlign = ImagePass.guardAlign(this.props, this.graphics.pixelRatio, band, this.scene);
    const grid = ImageTiles.grid(width, height, maxSide, overlap, align, fromBottom, band, bandAlign);

    // the frame's context (`FrameContext`): its depths, rendered at a fraction of its size, where an effect reads them
    // past a tile, or past the frame and its band with the band on (the context's own band); bloom past the overlap
    // gathers its coarser levels by a first pass over every tile
    const tiled = grid.tiles.length > 1;
    const guard = band > 0 ? reach.guard : 0;
    const gather = tiled && reach.context.includes('bloom');
    const depths = guard > grid.band || (tiled && reach.context.some((id) => id !== 'bloom'));

    return this.holdingTargets(async () => {
      let context: FrameContext | undefined;
      // the whole frame's view, once: its context's and tiles' renders tell nothing
      await this.primeLevels(runtime, width, height);
      try {
        if (depths || gather) {
          context = this.frameContext ??= new FrameContext(this.targets, this.drawPass.packedDepth);
          const c = ImageTiles.context(width, height, maxSide, depths ? guard : 0);
          context.begin(width, height, budget - reach.chain, c.guard, grid.band);
          if (depths) await this.renderContext(runtime, context, width, height, c.scale, c.guard, beforeRender);
          this.drawPass.frameContext = context;
        }

        if (!tiled && grid.band === 0) {
          await options?.onTile?.(0, 1);
          // with a context, the whole frame as a crop of itself: its passes read the context past it
          if (context) Camera.setCrop(this._crop, width, height, 0, 0);
          const data = await this.renderAndRead(runtime, width, height, region, read, beforeRender);
          return { data, width: region.width, height: region.height, grid };
        }

        const out = create(region.width * region.height * 4);
        const tiles = grid.tiles.filter((t) => ImageTiles.intersect(t.inner, region));
        const total = (gather ? grid.tiles.length : 0) + tiles.length;
        if (context && gather) {
          context.gathering = true;
          for (let i = 0; i < grid.tiles.length; ++i) {
            const { inner, outer } = grid.tiles[i];
            await options?.onTile?.(i, total);
            Camera.setCrop(this._crop, width, height, outer.x, outer.y, grid.band);
            context.tile = inner;
            context.outer = outer;
            await this.renderOnly(runtime, outer.width, outer.height, beforeRender);
          }
          context.gathering = false;
        }
        const first = total - tiles.length;
        for (let i = 0; i < tiles.length; ++i) {
          const { inner, outer } = tiles[i];
          await options?.onTile?.(first + i, total);
          Camera.setCrop(this._crop, width, height, outer.x, outer.y, grid.band);
          if (context) {
            context.tile = inner;
            context.outer = outer;
          }
          const rect = { x: 0, y: 0, width: outer.width, height: outer.height };
          const pixels = await this.renderAndRead(runtime, outer.width, outer.height, rect, read, beforeRender);
          ImageTiles.blit(out, region, pixels, outer, ImageTiles.intersect(inner, region)!);
        }
        return { data: out, width: region.width, height: region.height, grid };
      } finally {
        this._crop.enabled = false;
        this.drawPass.frameContext = undefined;
        // the largest read: the region where whole, else at most a tile's
        const read = grid.tiles.length === 1 ? region.width * region.height : maxSide * maxSide;
        if (options?.release || read > MaxKeptReadPixels) {
          this.reader?.dispose();
          this.reader = undefined;
        }
      }
    });
  }

  /** Renders at `width` × `height`, nothing read: a tile's gathering pass (`FrameContext.gathering`: what bloom reads) */
  private async renderOnly(runtime: RuntimeContext, width: number, height: number, beforeRender?: () => void) {
    this.setSize(width, height);
    beforeRender?.();
    await this.renderUnreleased(runtime);
  }

  /**
   * Renders the whole `width` × `height` frame and its guard band (`guard` frame pixels a side) at the context's
   * `scale` (`ImageTiles.context`, `contextView`) and keeps its depths in `context` for the renders next (`FrameContext`)
   */
  private async renderContext(
    runtime: RuntimeContext,
    context: FrameContext,
    width: number,
    height: number,
    scale: number,
    guard: number,
    beforeRender?: () => void,
  ) {
    const fromBottom = this.graphics.capabilities.backend !== 'webgpu';
    const view = ImageTiles.contextView(width, height, scale, fromBottom, guard);
    const { width: w, height: h } = view;
    context.setSize(w, h, scale, view.uv, view.cellUv);
    for (let changes = 0; ; ++changes) {
      const version = this.contextVersion;
      // the context's own render reads none; the frame and its band at its scale, its sides rounded up (`contextView`)
      this.drawPass.frameContext = undefined;
      const c = view.crop;
      Camera.setCrop(this._crop, c.fullWidth, c.fullHeight, c.offsetX, c.offsetY);
      this.setSize(w, h);
      beforeRender?.();
      this.contextRender = true;
      try {
        await this.renderUnreleased(runtime);
      } finally {
        this.contextRender = false;
      }
      if (version !== this.contextVersion) {
        if (changes < MaxContextChanges) continue;
        return;
      }
      // with illumination, its tracing input too (rays past a tile read it)
      const { illuminationPass } = this;
      const trace =
        this.props.illumination.enabled && illuminationPass?.supported ? illuminationPass.traceInput : undefined;
      // the copies' pipelines ready (WebGPU compiles them on first use), then drawn
      const prepare = createPrepareBuilder(this.graphics, this.renderer);
      context.plan(prepare, this.drawPass, trace);
      await prepare.whenReady();
      if (version !== this.contextVersion) continue;
      context.plan(this.targets.createRenderBuilder(), this.drawPass, trace);
      return;
    }
  }

  private async renderAndRead<T>(
    runtime: RuntimeContext,
    width: number,
    height: number,
    rect: ImageRect,
    read: (rect: ImageRect) => Promise<T>,
    beforeRender?: () => void,
  ): Promise<T> {
    // a read in flight while the context changes (it may fail with the previous one) renders again on the new one
    for (let changes = 0; ; ++changes) {
      const version = this.contextVersion;
      this.setSize(width, height);
      beforeRender?.();
      await this.renderUnreleased(runtime);
      let array: T;
      try {
        array = await read(rect);
      } catch (e) {
        if (version === this.contextVersion || changes >= MaxContextChanges) throw e;
        continue;
      }
      if (version !== this.contextVersion && changes < MaxContextChanges) continue;
      return array;
    }
  }

  /**
   * The rendered image's rectangle as `readImage`, half-float: the copy into a half-float target (straight alpha, rows
   * top-down), read whole as floats (`GraphicsContext.readTextureData`), the rectangle taken on the CPU
   */
  private async readHdrImage(x: number, y: number, width: number, height: number) {
    const { graphics } = this;
    const source = this.colorTarget.texture;
    const unpremultiply = this.props.transparentBackground;
    const type = getHdrColorType(graphics);
    if (!this.readTargetHdr) {
      this.readTargetHdr = this.targets.createRenderTarget(this._width, this._height, 'none', type);
    }
    const target = this.readTargetHdr;
    // the light above white kept where unpremultiplied (the copy's own: `readImage`'s clamps)
    if (!this.readCopyHdr) {
      this.readCopyHdr = createCopyRenderable(graphics, source, false, {
        unpremultiply,
        unclamped: true,
        topDown: true,
      });
    }
    const copy = this.readCopyHdr;
    ValueCell.update(copy.values.tColor, source);
    ValueCell.update(copy.values.uTexSize, Vec2.set(copy.values.uTexSize.ref.value, this._width, this._height));
    if (copy.values.dUnpremultiply.ref.value !== unpremultiply) {
      ValueCell.update(copy.values.dUnpremultiply, unpremultiply);
    }
    copy.update();
    const plan = (b: PassBuilder) => {
      b.begin(target, { label: 'image hdr read copy' });
      if (b.drawing) {
        graphics.setViewport(0, 0, this._width, this._height);
        graphics.setScissor(0, 0, this._width, this._height);
      }
      b.quad(copy, RenderState.Default);
    };
    const prepare = createPrepareBuilder(graphics, this.renderer);
    plan(prepare);
    await prepare.whenReady();
    plan(this.targets.createRenderBuilder());
    const data = await graphics.readTextureData(target.texture);
    const out = new Float32Array(width * height * 4);
    for (let row = 0; row < height; ++row) {
      const from = ((y + row) * data.width + x) * 4;
      out.set(data.array.subarray(from, from + width * 4), row * width * 4);
    }
    return out;
  }

  /**
   * The image of `viewport` (top-left origin, of a `width` by `height` frame; the whole frame where none) as a
   * `VideoFrame` of `init`, taken from a canvas on the device (`GraphicsContext.createCanvasOutput`): no readback, the
   * frame stays on the GPU for the encoder. Opaque, the whole frame rendered and the viewport cut from it. Undefined
   * where it can't be (WebGL, no `VideoFrame`, a transparent background, a frame past the render target's limit,
   * `maxTargetSize`): read the image (`getImageData`, which tiles)
   */
  async getVideoFrame(
    runtime: RuntimeContext,
    width: number,
    height: number,
    viewport: Viewport | undefined,
    init: VideoFrameInit,
  ): Promise<VideoFrame | undefined> {
    if (typeof VideoFrame === 'undefined' || this.props.transparentBackground) return undefined;
    if (Math.max(width, height) > ImagePass.maxTargetSize(this.graphics)) return undefined;
    const w = viewport?.width ?? width;
    const h = viewport?.height ?? height;
    const x = viewport?.x ?? 0;
    const y = viewport?.y ?? 0;
    // the targets kept until copied
    return await this.holdingTargets(() => this.renderVideoFrame(runtime, width, height, w, h, x, y, init));
  }

  private async renderVideoFrame(
    runtime: RuntimeContext,
    width: number,
    height: number,
    w: number,
    h: number,
    x: number,
    y: number,
    init: VideoFrameInit,
  ) {
    for (let changes = 0; ; ++changes) {
      const version = this.contextVersion;
      const { graphics } = this;
      const output = (this.canvasOutput ??= graphics.createCanvasOutput?.(w, h));
      if (!output) return undefined;
      // the whole frame rendered and its part copied (as a screenshot reads it, `readImage`): what is laid out over
      // the view (a background's gradient or image, a vignette, a shader background) cut from the frame, not fitted to
      // the part
      this.setSize(width, height);
      output.setSize(w, h);
      if (changes === 0) await this.primeLevels(runtime, width, height);
      await this.renderUnreleased(runtime);
      if (version !== this.contextVersion && changes < MaxContextChanges) continue;
      // the copy's pipeline for the canvas's format ready (its texture taken again to draw: one taken before an await
      // may have expired)
      const copy = this.updateCanvasCopy(x, y);
      const prepare = createPrepareBuilder(graphics, this.renderer);
      this.planCanvasCopy(prepare, output.getTarget(), copy, w, h);
      await prepare.whenReady();
      if (version !== this.contextVersion && changes < MaxContextChanges) continue;
      // drawn, submitted and taken in one task: the canvas's texture valid till it ends
      this.planCanvasCopy(this.targets.createRenderBuilder(), output.getTarget(), copy, w, h);
      graphics.flush();
      return new VideoFrame(output.canvas, init);
    }
  }

  /**
   * the copy of the rendered image into the canvas (`getVideoFrame`): rows top-down, as a canvas's texture is; from
   * (`x`, `y`) of the image on (its top-left: a crop's)
   */
  private updateCanvasCopy(x = 0, y = 0) {
    const source = this.colorTarget.texture;
    const copy = (this.canvasCopy ??= createCopyRenderable(this.graphics, source, false, { topDown: true }));
    ValueCell.update(copy.values.tColor, source);
    ValueCell.update(copy.values.uTexSize, Vec2.set(copy.values.uTexSize.ref.value, this._width, this._height));
    ValueCell.update(copy.values.uTexOffset, Vec2.set(copy.values.uTexOffset.ref.value, x, y));
    copy.update();
    return copy;
  }

  /** the copy into the canvas's target, of `width` × `height` (the part of the image copied) */
  private planCanvasCopy(
    b: PassBuilder,
    target: RenderTarget,
    copy: CopyRenderable,
    width = this._width,
    height = this._height,
  ) {
    b.begin(target, { label: 'image canvas copy' });
    if (b.drawing) {
      this.graphics.setViewport(0, 0, width, height);
      this.graphics.setScissor(0, 0, width, height);
    }
    b.quad(copy, RenderState.Default);
  }

  /**
   * The rendered image's rectangle (top-left origin) as rgba8 with straight alpha, rows top to bottom: a copy on the
   * GPU divides by alpha where the background is transparent (an opaque image is straight already) and stores the
   * rows top-down, so the CPU neither divides nor flips
   */
  private async readImage(x: number, y: number, width: number, height: number) {
    const { graphics } = this;
    const source = this.colorTarget.texture;
    const unpremultiply = this.props.transparentBackground;
    if (!this.readTarget) this.readTarget = this.targets.createRenderTarget(this._width, this._height, 'none');
    if (!this.readCopy) this.readCopy = createCopyRenderable(graphics, source, false, { unpremultiply, topDown: true });
    const copy = this.readCopy;
    ValueCell.update(copy.values.tColor, source);
    ValueCell.update(copy.values.uTexSize, Vec2.set(copy.values.uTexSize.ref.value, this._width, this._height));
    if (copy.values.dUnpremultiply.ref.value !== unpremultiply) {
      ValueCell.update(copy.values.dUnpremultiply, unpremultiply);
    }
    copy.update();

    // the copy's pipeline ready (WebGPU compiles it on first use), then drawn
    const prepare = createPrepareBuilder(graphics, this.renderer);
    this.planReadCopy(prepare);
    await prepare.whenReady();
    this.planReadCopy(this.targets.createRenderBuilder());

    const reader = (this.reader ??= graphics.createTextureReader({ topDown: true }));
    const array = new Uint8Array(new ArrayBuffer(width * height * 4));
    const textures = [this.readTarget.texture];
    if (reader.synchronous) {
      reader.read(textures, x, y, width, height, [array]);
      return array;
    }
    reader.start(textures, x, y, width, height);
    // the copy done before polling: a read resolves right after, and nested timeouts are clamped to 4 ms
    await graphics.waitForGpuCommandsComplete();
    for (;;) {
      const status = reader.check([array]);
      if (status === 'resolved') return array;
      if (status === 'failed') throw new Error('ImagePass: reading the image failed');
      await new Promise((resolve) => setTimeout(resolve, 0));
    }
  }

  private planReadCopy(b: PassBuilder) {
    b.begin(this.readTarget!, { label: 'image read copy' });
    if (b.drawing) {
      this.graphics.setViewport(0, 0, this._width, this._height);
      this.graphics.setScissor(0, 0, this._width, this._height);
    }
    b.quad(this.readCopy!, RenderState.Default);
  }
}
