/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author Herman Bergwerf <post@hbergwerf.nl>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { BehaviorSubject, type Observable, Subject, debounceTime, merge } from 'rxjs';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { type Frame, createFrame } from '@molstar/graphics/gl/renderable';
import { getEnvironmentMode, type RendererStats } from '@molstar/graphics/gl/renderer';
import { MaxLightCount } from '@molstar/graphics/gl/renderable/schema';
import { Scene } from '@molstar/graphics/gl/scene';
import { type PrecompileList, PrecompileRecorder } from '@molstar/graphics/gl/precompile';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { EasingFunction } from '@molstar/core/math/easing';
import type { Sphere3D } from '@molstar/core/math/geometry';
import type { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { degToRad, radToDeg } from '@molstar/core/math/misc';
import { Loci } from '@molstar/model/model/loci';
import type { Representation } from '@molstar/graphics/repr/representation';
import { shallowEqual } from '@molstar/core/util';
import { addConsoleStatsProvider, isDebugMode, removeConsoleStatsProvider } from '@molstar/core/util/debug';
import { InputObserver } from '@molstar/core/util/input/input-observer';
import type { MarkerAction } from '@molstar/core/util/marker-action';
import { now } from '@molstar/core/util/now';
import { deepClone } from '@molstar/core/util/object';
import { produce } from '@molstar/core/util/produce';
import { Camera } from './camera.js';
import { StereoCamera } from './camera/stereo.js';
import type { CameraTransitionManager } from './camera/transition.js';
import type { TransitionTrajectory } from './camera/transition-functions.js';
import { Viewport } from './camera/util.js';
import {
  cancelAnimationFrame,
  requestAnimationFrame,
  setDrawnViewport,
  setViewFrame,
  untilPolled,
  syncCanvasBackground,
  untilAborted,
} from './util.js';
import { TrackballControls } from './controls/trackball.js';
import { isCameraAxesLoci } from './helper/camera-helper.js';
import type { DebugRegistry } from './helper/debug-registry.js';

import { Helper } from './helper/helper.js';
import {
  type Canvas3dClickEvent,
  type Canvas3dDragEvent,
  type Canvas3dHoverEvent,
  Canvas3dInteractionHelper,
} from './helper/interaction-events.js';
import { settleLevels } from './helper/settle-levels.js';
import type { DrawnLevels } from '@molstar/graphics/gl/drawn-levels';
import { XRManager } from './helper/xr-manager.js';

export { migrateCanvas3DProps } from './props-migration.js';
export {
  CameraFogParams,
  type Canvas3DAttribs,
  type Canvas3DOptions,
  Canvas3DParams,
  type Canvas3DPrecompileProps,
  type Canvas3DPrepareOptions,
  type Canvas3DProps,
  DefaultCanvas3DAttribs,
  DefaultCanvas3DParams,
  type DisplayRangeSetting,
  type PartialCanvas3DAttribs,
  type PartialCanvas3DProps,
  effectProps,
  getCanvas3DParams,
  getEffectValue,
  getPostprocessingParams,
  isHdrScreen,
  normalizeCanvas3DProps,
} from './canvas3d-params.js';
import {
  completeCanvas3DProps,
  type Canvas3DAttribs,
  type Canvas3DOptions,
  type Canvas3DPrecompileProps,
  type Canvas3DPrepareOptions,
  type Canvas3DProps,
  DefaultCanvas3DAttribs,
  type PartialCanvas3DAttribs,
  type PartialCanvas3DProps,
} from './canvas3d-params.js';
import { ImagePass, type ImageProps, ImageWaitTimes } from './passes/image.js';
import { isMaterialColorMarker } from './passes/marking.js';
import { createColorSpaceLimiter, createSupportedPropsLimiter } from './passes/supported-props.js';
import { EffectList } from './effects/effect-list.js';
import { createEffectPointer, readsPointer, releasePointer, updatePointer } from './effects/effect.js';
import type { MultiSampleHelper, MultiSamplePass } from './passes/multi-sample.js';
import { Passes } from './passes/passes.js';
import { FrameProductTable, type FrameProducts } from './passes/products.js';
import { createCanvas3DCameraReset } from './camera-reset.js';
import { createCanvas3DContextParts, disposeCanvas3DContextParts } from './context-parts.js';
import { createCanvas3DFrameRender, setVisibleOccluder } from './frame-render.js';
import { FrameRequests } from './frame-requests.js';
import type { PickQueryHit } from './helper/pick-helper.js';
import { getJitterOffsets } from './passes/jitter.js';
import { OverlayPass } from './passes/overlay.js';
import type { Canvas3DLayers } from './layers.js';
import { type Canvas3DFrame, createCanvas3DFrameEvents } from './frame-events.js';
import { EnvironmentImages } from './environment-images.js';
import type { Canvas3DParts } from './parts.js';
import { IdleRestMs } from './idle-precompile.js';
import { createCanvas3DPreparer, getSceneGlobals, MaxCommitHoldMs, MaxFrameHoldMs } from './prepare.js';
import { UnfinishedFrames } from './unfinished-frames.js';
import { logCanvas3DStats } from './console-stats.js';
import { createCanvas3DRepresentations } from './representations.js';
import { createCanvas3DMarks } from './marks.js';
import { type AsyncPickData, DefaultPickOptions, type PickResult } from './passes/pick.js';
import type { ViewPlan } from './passes/draw.js';
import { Canvas3DContext } from './canvas3d-context.js';

export { Canvas3DContext };
export { Canvas3D };

export interface Canvas3DCameraResetOptions {
  durationMs?: number;
  snapshot?: Camera.SnapshotProvider;
  keyframes?: CameraTransitionManager.TransitionKeyframes;
  easing?: EasingFunction;
  trajectory?: TransitionTrajectory;
  /** A frame of what runs on by itself (a spin, a rock): not a view chosen (`Camera.placements`) */
  runsOn?: boolean;
  /** `snapshot` fits the whole scene: no view chosen of it, as a reset without one (`Canvas3DAttribs.keepPlacedCamera`) */
  fits?: boolean;
}

interface Canvas3D {
  /** replaced when the context's backend changes, see `contextChanged` */
  readonly graphics: GraphicsContext;
  /**
   * After the graphics context changed (`Canvas3DContext.setBackend`) and the scene was rebuilt on it: render objects
   * are drawn again as they are (textures loaded from data transferred), representations create and update visuals
   * with the new context (`Representation.setGraphics`) and are updated, which creates again what was rendered or
   * computed with the previous context (e.g. GPU surfaces) and geometry relying on what the new context lacks; image
   * passes (`getImagePass`) follow. Render objects of no representation that hold such textures are not drawn anymore
   * (`dropped`).
   */
  readonly contextChanged: Subject<Canvas3D.ContextChange>;
  /** What the graphics context reports as not getting the GPU memory it needed (`GraphicsResources.outOfMemory`) */
  readonly outOfMemory: Subject<string>;
  /**
   * A representation the canvas updated itself that failed (for a new graphics context: `contextChanged`), and why:
   * not its owner's update (a state's reports its own), so its owner told here (an app's log)
   */
  readonly representationFailed: Subject<Canvas3D.RepresentationFailure>;

  add(repr: Representation.Any): void;
  remove(repr: Representation.Any): void;
  /**
   * This function must be called if animate() is not set up so that add/remove actions take place.
   */
  commit(isSynchronous?: boolean): void;
  /**
   * Function for external "animation" control
   * Calls commit. `manualDraw`: no frame drawn, a changed scene's neither; the caller draws (`renderView`). `mayWait`:
   * with illumination no frame is drawn while the GPU is behind, the canvas not idle till then (default: unless
   * `isSynchronous`, whose caller may take each frame; a loop says so itself)
   */
  tick(
    t: now.Timestamp,
    options?: {
      isSynchronous?: boolean;
      mayWait?: boolean;
      manualDraw?: boolean;
      updateControls?: boolean;
      xrFrame?: XRFrame;
    },
  ): void;
  /** in a fresh scene frame's `frameStarted` with `keepBoundingSphere`: drawn by that frame, no frame forced after */
  update(repr?: Representation.Any, keepBoundingSphere?: boolean): void;
  clear(): void;
  syncVisibility(): void;

  requestDraw(): void;
  /** Where frames go, see `setOutput` */
  readonly output: 'drawing-buffer' | RenderTarget;
  /**
   * Where frames go (`RenderContext.output`): the drawing buffer (the default), or a target of the drawing buffer's
   * size, e.g. over an outside texture (`GraphicsContext.wrapTarget`); a change draws the next frame whole. Marking's
   * redraws go where the last frame went. A context change (`contextChanged`) puts it back to the drawing buffer: the
   * target was the old context's, the host wraps its target of the new one and sets it again
   */
  setOutput(output: 'drawing-buffer' | RenderTarget): void;
  /**
   * What the last frame of the scene drew (`FrameProducts`: the image before marking, the depths, SSAO), valid until
   * the next; undefined before the first frame and after the context changed
   */
  readonly products: FrameProducts | undefined;
  /**
   * After a frame whose products are other textures, or of another storage generation, than the frame's before
   * (resized, released, other props, a new context): a holder of their handles reads them again
   */
  readonly productsChanged: Subject<FrameProducts>;
  /**
   * A host's draws at the points of the frame (`LayerPoint`); with the platform's handles only through
   * `createCanvas3DComposition`. A change draws from the next frame on: `requestDraw`
   */
  readonly layers: Canvas3DLayers;
  /**
   * Makes the pipelines and resources frames with the props draw ready without drawing anything (see `PassBuilder`);
   * resolves when they are
   */
  prepare(options?: Canvas3DPrepareOptions): Promise<void>;
  /**
   * Makes the programs and pipelines ready that frames with each of `props` (the current ones by default) draw the
   * objects of `list` with, before the objects exist (e.g. the snapshots of a state, before they are applied), including
   * the first interaction; as this device draws them (e.g. blended transparency where the props' mode is not supported).
   * The programs are kept until the next call; entries of unknown kinds are skipped. Resolves when they are ready
   */
  precompile(list: PrecompileList, props?: readonly Canvas3DPrecompileProps[]): Promise<void>;
  /**
   * Starts compiling, in the background, what the next frames with the current props need to draw objects of `list`
   * that `owner` (a representation) is building, e.g. its transform's signatures with its data before it builds, so
   * that compiling overlaps building. Requests until the caller awaits are planned together; their programs are kept
   * until each owner was added (`add`) and committed and the work is ready. Not where compiling blocks the main thread
   * (`parallelCompile`)
   */
  prepareObjects(owner: object, list: PrecompileList): void;
  /** The objects drawn since the last reset (`resetPrecompileList`), as signatures, see `precompile` */
  getPrecompileList(): PrecompileList;
  resetPrecompileList(): void;
  /**
   * Whether the last tick found nothing to do: nothing drawn, and nothing it would draw or complete next (`wantsFrames`
   * false); under `manualDraw` too, where the caller draws (`renderView`). A loop may stop asking for frames while it
   * stays idle (`PluginAnimationLoop`, `PluginConfig.General.PauseLoopWhenIdle`) and ask again on `wake`. Code that
   * changes the scene or the camera past this API must call `requestDraw`.
   */
  readonly isIdle: boolean;
  /** Fires once after an idle tick when something gives the next tick work: a draw requested, input, a scene, camera or props change. */
  readonly wake: Observable<void>;
  /**
   * Whether the canvas needs further ticks without a change from outside, now (not as of the last tick): a frame to
   * draw (requested, a resize, a camera transition, the controls moving, an interaction, an animation, the scene to
   * commit, the marks to resolve, accumulating: temporal multi-sampling, illumination, marking's samples, XR) or work a
   * tick completes (a hover pick, a Hi-Z readback, frames held for new props). A host driving the loop ticks while it
   * is true (`tick` with `manualDraw`, then `renderView`)
   */
  readonly wantsFrames: boolean;
  /**
   * The progress of an accumulating image (temporal multi-sampling's samples, illumination's iterations) drawn over
   * frames; undefined where none accumulates
   */
  readonly accumulation: { readonly done: number; readonly total: number } | undefined;
  /**
   * Before a frame records its passes: the frame (its views' cameras, without the samples' jitter), also for marking's
   * redraws over the last one (`Canvas3DFrame.kind`); one object filled per frame, valid in the callback only
   */
  readonly frameStarted: Observable<Canvas3DFrame>;
  /**
   * After a frame recorded its passes (not completed on the GPU: `GraphicsContext.waitForGpuCommandsComplete`), with
   * what it drew (`Canvas3DFrame.products`); as `frameStarted`, besides the timestamp-only `didDraw`
   */
  readonly frameDrawn: Observable<Canvas3DFrame>;
  /**
   * Draws a frame now where one is due (something changed, accumulating; `force`: in any case), recorded synchronously
   * (inside a host's frame scope, `GraphicsContext.beginFrame`), and runs the interaction's picks; returns whether it
   * drew. For a host's own loop after `tick(t, { manualDraw: true })`; `tick` without `manualDraw` calls it. `plan`: the
   * frame composed by the host of the draw pass's parts (`ViewPlan`, `DrawPass.planFrame`) in place of the default
   * one, drawn whole (no multi-sampling or illumination accumulated, no marking redrawn over an earlier image)
   */
  renderView(options?: { force?: boolean; isSynchronous?: boolean; plan?: ViewPlan }): boolean;
  /**
   * The ids drawn at `points` (window CSS pixels, top-left origin, as `identify`; exactly there), undefined where
   * nothing; batched: one pick drawn and read for all (at the pick resolution, `pickScale`), asynchronous on every
   * backend. Only what is pickable; a host's own content is the host's to resolve
   */
  queryIds(points: readonly Vec2[]): Promise<(PickingId | undefined)[]>;
  /**
   * The view depth at `points` (as `queryIds`): the distance along the view direction (an eye's in stereo) in the
   * world's units, undefined where nothing pickable is drawn; compare with an anchor's (`-(view * anchor).z`, the
   * frame's `Canvas3DFrameView.view`) to hide what is behind the molecule. From the pick pass's read, as `queryIds`
   * (called in one tick, both share it)
   */
  queryDepth(points: readonly Vec2[]): Promise<(number | undefined)[]>;

  /** Reset the timers, used by "animate" */
  resetTime(t: number): void;
  animate(): void;
  /**
   * Pause animation loop and optionally any rendering
   * @param noDraw pause any rendering (drawPaused = true)
   */
  pause(noDraw?: boolean): void;
  /** Sets drawPaused = false without starting the built in animation loop */
  resume(): void;
  /**
   * Frames wait until `until` settles (the last frame stays shown), for at most `maxMs` (1000), as they wait for new
   * props to be prepared: a change made in steps (a state update rebuilding representations, then their own transforms
   * put back) drawn once it is whole. The animation loop and any pause are left as they are.
   */
  holdFrames(until: Promise<unknown>, maxMs?: number): void;

  requestAnimationFrame(callback: FrameRequestCallback | XRFrameRequestCallback): number;
  cancelAnimationFrame(handle: number): void;

  /**
   * The pick data at `target`, `undefined` if nothing is there. Read in the same call where the backend reads
   * synchronously (WebGL); elsewhere (WebGPU) `'pending'` until a read started for the current scene and camera has
   * returned: `asyncIdentify(target)?.wait()` resolves then
   */
  identify(target: Vec2 | Ray3D): PickResult;
  /**
   * Starts reading the pick data at `target`, on every backend: poll the result with `tryGet` (e.g. per frame, as hover
   * and clicks do) or await it with `wait`
   */
  asyncIdentify(target: Vec2 | Ray3D): AsyncPickData | undefined;
  mark(loci: Representation.Loci, action: MarkerAction): void;
  getLoci(pickingId: PickingId | undefined): Representation.Loci;

  notifyDidDraw: boolean;
  readonly didDraw: BehaviorSubject<now.Timestamp>;
  readonly commited: BehaviorSubject<now.Timestamp>;
  readonly commitQueueSize: BehaviorSubject<number>;
  readonly reprCount: BehaviorSubject<number>;
  readonly resized: BehaviorSubject<any>;

  /**
   * The size the view is drawn at over the size it is laid out at, 1 by default: for an app that draws views again at the
   * size each is shown (a zoomable board of views on one canvas sets its zoom, as it sets their places). What is sized
   * in CSS pixels follows it (lines, fixed-size labels, gizmos, the axes and the scale line), so that a small view is
   * the large one made small; the levels of detail go by the pixels drawn. 1 where the canvas itself is stretched (a CSS
   * transform on it): the browser scales the picture whole. Where the page shows the view now, not how it looks: not in
   * `props`. Asks for a frame where it changes; ignored where not finite and above 0 (`canvas.md §4`)
   */
  setShownScale(scale: number): void;
  /** See `setShownScale` */
  readonly shownScale: number;
  handleResize(): void;
  /** performs handleResize on the next animation frame */
  requestResize(): void;
  /** Focuses camera on scene's bounding sphere, centered and zoomed. */
  requestCameraReset(options?: Canvas3DCameraResetOptions): void;
  readonly camera: Camera;
  readonly boundingSphere: Readonly<Sphere3D>;
  readonly boundingSphereVisible: Readonly<Sphere3D>;
  /**
   * Whether somebody placed the camera over something still seen, so that what comes does not move it
   * (`Canvas3DAttribs.keepPlacedCamera`); always false without the attribute
   */
  readonly isCameraPlaced: boolean;
  /**
   * Whether the camera's depth is a person's own clipping or a focus's, so that what comes beyond it is cut; else its
   * depth follows the scene
   */
  readonly clipsWhatComes: boolean;
  setProps(
    props: PartialCanvas3DProps | ((old: Canvas3DProps) => Partial<Canvas3DProps> | void),
    doNotRequestDraw?: boolean /* = false */,
  ): void;
  setAttribs(attribs: PartialCanvas3DAttribs): void;
  getImagePass(props: Partial<ImageProps>): ImagePass;
  getRenderObjects(): GraphicsRenderObject[];
  /**
   * Settles once the finer levels of detail the current view wants are made, the frames from then on drawing them:
   * whether they were, as an image waits by itself (`getImagePass`): given up once none is made for `maxMs` (default
   * `ImageWaitTimes.levelsMs`). The view is the camera's as it is now: a transition running goes on, what it comes to
   * wanted later. Needs no frames drawn (`tick`) meanwhile (`levels-of-detail.md §5`).
   * `anew`: what earlier views had made let go first (coarser levels drawn meanwhile), so that the view is drawn the
   * same however the camera came to it: for images compared, not for a view turned to
   */
  whenLevelsMade(options?: { maxMs?: number; anew?: boolean }): Promise<boolean>;
  /**
   * Settles once the finest level of detail of all that is visible, in the view or not, is made where it is made as a
   * view wants it (structures'; `MergedWants.holdFinest`): kept until the function given is called, whatever the memory
   * for levels. For what reads the render objects (`getRenderObjects` after it: a geometry export). Rejects where
   * `signal` aborts meanwhile, nothing held then
   */
  holdFinestLevels(signal?: AbortSignal): Promise<() => void>;
  /**
   * The copies in the current view at each level of detail, by the kind of geometry, nothing drawn: for debugging and
   * tests, a pass over the scene's objects and a read back. The levels as made now (`whenLevelsMade` before for the
   * settled view's), what hides a copy not looked at (`DrawnLevels`, `levels-of-detail.md §9`)
   */
  readDrawnLevels(): Promise<DrawnLevels>;

  /**
   * The effects the canvas draws (`Canvas3DOptions.effects`), each by its id, its key in `props.postprocessing`; to
   * add, remove or replace one. Of an effect not listed, the value is kept as given (in `props`) and drawn once listed
   */
  readonly effects: EffectList;

  /** Returns a copy of the current Canvas3D instance props */
  readonly props: Readonly<Canvas3DProps>;
  readonly attribs: Readonly<Canvas3DAttribs>;
  readonly input: InputObserver;
  readonly stats: RendererStats;
  readonly interaction: Canvas3dInteractionHelper['events'];

  readonly debugRegistry: DebugRegistry;

  readonly xr: {
    request(): Promise<void>;
    end(): Promise<void>;
    readonly isSupported: BehaviorSubject<boolean>;
    readonly isPresenting: BehaviorSubject<boolean>;
    readonly requestFailed: Subject<string>;
  };

  dispose(): void;
}

namespace Canvas3D {
  export interface ContextChange {
    readonly dropped: readonly GraphicsRenderObject[];
    /** `switch` (`Canvas3DContext.setBackend`) or `fallback` (the previous context was lost for good) */
    readonly reason: Canvas3DContext.ContextChange['reason'];
  }

  /** A representation the canvas updated itself that failed (`Canvas3D.representationFailed`) */
  export interface RepresentationFailure {
    readonly repr: Representation.Any;
    readonly error: unknown;
    /** `context`: updated for a new graphics context (`contextChanged`) */
    readonly reason: 'context';
  }

  export type HoverEvent = Canvas3dHoverEvent;
  export type DragEvent = Canvas3dDragEvent;
  export type ClickEvent = Canvas3dClickEvent;

  export function create(
    ctx: Canvas3DContext,
    props: PartialCanvas3DProps = {},
    attribs: Partial<Canvas3DAttribs> = {},
    options: Canvas3DOptions = {},
  ): Canvas3D {
    const { input, assetManager, contextLost } = ctx;
    let { graphics, passes, canvas } = ctx;
    /**
     * Passes replaced with a new context, disposed once the new ones drew (their background holding its assets by
     * then: released earlier, a skybox's or an image's would be removed and fetched again)
     */
    let retiredPasses: Passes | undefined;
    const removeInstance = ctx.addInstance?.(() => requestDraw());
    const p = completeCanvas3DProps(props);
    const effects = options.effects instanceof EffectList ? options.effects : new EffectList(options.effects);
    /** the values of the effects not listed (`EffectList.apply`), applied once listed; in `props` as given */
    const keptEffects: Record<string, any> = {};
    let supportedPropsLimiter = createSupportedPropsLimiter(graphics);
    /** the effects not listed turned off (kept), those listed applied, the features unsupported turned off */
    function limitToSupported(p: Canvas3DProps) {
      effects.apply(p.postprocessing, keptEffects);
      supportedPropsLimiter(p, effects.all, passes.set);
    }
    limitToSupported(p);
    let limitColorSpace = createColorSpaceLimiter(graphics);
    p.renderer = limitColorSpace(p.renderer);
    const a = { ...deepClone(DefaultCanvas3DAttribs), ...deepClone(attribs) };

    const reprCount = new BehaviorSubject(0);
    const interactionEvent = new Subject<void>();

    let startTime = now();
    const didDraw = new BehaviorSubject<now.Timestamp>(0 as now.Timestamp);
    const productsChanged = new Subject<FrameProducts>();
    /** the last frame's products (`Canvas3D.products`) */
    let products: FrameProducts | undefined;
    /** the resources of the products last announced (`productsChanged`) */
    const announcedProducts = new FrameProductTable();
    const commited = new BehaviorSubject<now.Timestamp>(0 as now.Timestamp);
    const commitQueueSize = new BehaviorSubject<number>(0);

    // the frame (`props.viewport`) and what of it is drawn: its part inside the drawing buffer (`updateViewport`)
    const viewFrame = Viewport.create(0, 0, 128, 128);
    const viewCrop = Camera.Crop();
    const drawn = Viewport.zero();
    let x = 0;
    let y = 0;
    let width = 128;
    let height = 128;

    /** the drawing buffer's size the viewport was last taken from (`updateViewport`) */
    let sizedWidth = 0;
    let sizedHeight = 0;

    const requests = new FrameRequests();
    let currentTime = 0;

    // The idle state (`isIdle`): set by a tick that found nothing to do, cleared, with one `wake`, by whatever gives the
    // next tick work.
    let idle = false;
    let drewInTick = false;
    /** when a frame was last drawn */
    let drawnAt = now();
    /** whether the last frame drawn was a host's (`renderView`'s `plan`) */
    let lastPlanned = false;
    const wake = new Subject<void>();
    const frameEvents = createCanvas3DFrameEvents();
    function busy() {
      if (!idle) return;
      idle = false;
      wake.next();
    }
    // bumped once per render() call; spans stereo eyes and multi-sample jitter
    // sub-renders of that call, so their cull results can be safely reused
    let frame: Frame = createFrame();
    let output: 'drawing-buffer' | RenderTarget = 'drawing-buffer';

    syncCanvasBackground(canvas, p);
    // (the passes with it: the canvas may have been sized since the context made them)
    updateViewport();
    const scene = Scene.create(graphics, passes.draw.transparency, {
      dColorMarker: isMaterialColorMarker(p.renderer, p.marking),
      dLightCount: Math.min(p.renderer.light.length, MaxLightCount),
      dLinearColor: p.renderer.colorSpace === 'linear',
      dEnvironment: getEnvironmentMode(graphics, p.renderer.environment),
    });

    function getSceneRadius() {
      return scene.boundingSphere.radius * p.sceneRadiusFactor;
    }

    const camera = new Camera(
      {
        position: Vec3.create(0, 0, 100),
        mode: p.camera.mode,
        fog: p.cameraFog.name === 'on' ? p.cameraFog.params.intensity : 0,
        clipNear: p.cameraClipping.near,
        clipFar: p.cameraClipping.far,
        minNear: p.cameraClipping.minNear,
        fov: degToRad(p.camera.fov),
      },
      { x, y, width, height },
    );
    const stereoCamera = new StereoCamera(camera, p.camera.stereo.params);

    const controls = TrackballControls.create(input, camera, scene, p.trackball, a.trackball);
    const helper = new Helper(graphics, scene, p);
    /** what changes what is shown but the camera and the scene's objects: props set, an animation's and XR's frames */
    let otherChanges = 0;
    /** the occlusion tests told what is shown now (a sum of counts, all advancing): as a frame starts, as it is culled */
    const tellShown = () => hiZ.setShown(camera.viewVersion + scene.contentVersion + otherChanges);
    /** the depth pyramid of the previous frame, for GPU culling (`Renderer.setOcclusionPyramid`) */
    const getOcclusionPyramid = () => {
      tellShown();
      return hiZ.gpuPyramid;
    };
    const pickOptions = {
      pickPadding: p.pickPadding,
      maxAsyncReadLag: DefaultPickOptions.maxAsyncReadLag,
      getFrame: () => frame,
    };
    /** the parts bound to the graphics context, made again by a context change (`setContext`) */
    let { hiZ, renderer, shaderManager, pickHelper, rayHelper, history } = createCanvas3DContextParts({
      graphics,
      passes,
      canvas,
      scene,
      helper,
      effects,
      hiZProps: p.hiZ,
      rendererProps: p.renderer,
      pickOptions,
      viewport: { x, y, width, height },
      getOcclusionPyramid,
    });
    // the pass's props are the props (`setProps` updates them), not a copy that goes stale
    p.hiZ = hiZ.props;
    shaderManager.updateRequired(p);
    const interactionHelper = new Canvas3dInteractionHelper(
      identify,
      asyncIdentify,
      (pickingId) => marks.getLoci(pickingId),
      input,
      camera,
      controls,
      p.interaction,
      pickHelper.synchronous,
      () => helper.screen.pixelScale,
    );
    // the corner axes at full alpha while hovered (`CameraAxes.setHovered`)
    const axesHoverSub = interactionHelper.events.hover.subscribe(({ current }) => {
      const over = isCameraAxesLoci(current.loci) && current.loci.data === helper.axes;
      if (!helper.axes.setHovered(over)) return;
      // opaque now, or transparent again: the scene's passes follow (`opacityAverage`, `hasOpaque`)
      for (const s of helper.screen.scenes) s.updateChanged(true);
      requestDraw();
    });
    // the viewport of the renderer, picking and Hi-Z from the start, not only after a resize (a headless canvas may
    // never have one)
    syncViewport();

    const environmentImages = new EnvironmentImages(graphics, assetManager, (i) => renderer.setEnvironmentImage(i));
    /** Loads the images of the background and of the environment light, drawn once they are there */
    const updateImages = (isDrawn = true) => {
      passes.draw.postprocessing.background.update(camera, p.postprocessing.background, (changed) => {
        if (changed && isDrawn) requestDraw();
      });
      environmentImages.update(p.renderer.environment, p.postprocessing.background);
    };
    updateImages();

    let resizeRequested = false;

    //

    function getNonXRProps() {
      return {
        transparency: ctx.props.transparency,
        transparentBackground: p.transparentBackground,
        hiZ: hiZ.props.enabled,
        postprocessing: p.postprocessing.enabled,
      };
    }
    const nonXRProps = getNonXRProps();

    function saveNonXRProps() {
      Object.assign(nonXRProps, getNonXRProps());
    }

    function loadNonXRProps() {
      p.postprocessing.enabled = nonXRProps.postprocessing;
      p.transparentBackground = nonXRProps.transparentBackground;
      ctx.setProps({ transparency: nonXRProps.transparency });
      hiZ.setProps({ enabled: nonXRProps.hiZ });
    }

    function setXRProps() {
      p.postprocessing.enabled = !xrManager.props.disablePostprocessing;
      ctx.setProps({ transparency: 'blended' });
      hiZ.setProps({ enabled: false });
      // the screen layer (the corner axes) is off in XR: no screen to anchor to (`ScreenHelper.isEnabled`)

      if (xrManager.session?.environmentBlendMode === 'alpha-blend') {
        p.transparentBackground = xrPassthrough;
      }
    }

    const xrManager = new XRManager(
      graphics,
      input,
      scene,
      camera,
      stereoCamera,
      helper.pointer,
      interactionHelper,
      p.xr,
      a.xr,
    );

    const xr = {
      request: async () => {
        try {
          await xrManager.request();
        } catch (e) {
          console.error(e);
          xr.requestFailed.next(e);
        }
      },
      end: () => xrManager.end(),
      isSupported: new BehaviorSubject(false),
      isPresenting: new BehaviorSubject(false),
      requestFailed: new Subject<string>(),
    };

    let xrPassthrough = false;

    const xrSubs = [
      xrManager.isSupported.subscribe((e) => xr.isSupported.next(e)),
      xrManager.togglePassthrough.subscribe(() => {
        if (xrManager.session?.environmentBlendMode === 'alpha-blend') {
          xrPassthrough = !p.transparentBackground;
        }
      }),
      xrManager.sessionChanged.subscribe(() => {
        resizeRequested = true;
        if (xrManager.session) {
          saveNonXRProps();
          xrPassthrough = xrManager.session?.environmentBlendMode === 'alpha-blend';
          setXRProps();
        } else {
          loadNonXRProps();
        }
        resume();
        busy();
        xr.isPresenting.next(!!xrManager.session);
      }),
    ];

    //

    let notifyDidDraw = true;

    function render(force: boolean, xrFrame?: XRFrame, plan?: ViewPlan) {
      if (graphics.isContextLost) return false;
      if (graphics.xr.session && !xrFrame) return false;

      let resized = false;
      if (resizeRequested) {
        handleResize(false);
        resizeRequested = false;
        resized = true;
      }

      const drs = graphics.getDrawingBufferSize();
      if (x > drs.width || x + width < 0 || y > drs.height || y + height < 0) return false;

      if (xrFrame) {
        setXRProps();
        p.transparentBackground = xrPassthrough;
      }

      // the frame's draw of them requested by what changed them (a read back settled: `requestDraw`), not forced here:
      // a mark's values are drawn by its marking alone. Before the marks, whose update takes every changed object's and
      // is no change of what is drawn (`Scene.contentVersion`)
      applyChangedValues();
      const markingUpdated = marks.resolve() && (renderer.props.colorMarker || p.marking.enabled);

      controls.update(currentTime);
      // moved since the last frame, also where an update outside of one found it (a host's, `prepareView`)
      const cameraChanged = camera.update() || history.hasMoved(camera);
      // the scale line at the camera, before the frame's passes (a few operations when unchanged)
      helper.scaleLine.update(camera, helper.screen.pixelRatio);
      const xrChanged = xrManager.update(xrFrame);
      if (!xrChanged && xrFrame) return false;

      const activeAnimation = renderer.props.enableAnimation && scene.hasAnimation;
      const shouldRender = requests.takeScene(force || cameraChanged || resized || xrChanged || activeAnimation);
      const outputOnly = requests.takeOutput() && !shouldRender;
      if (helper.stats.isEnabled) helper.stats.update(now());

      // only a new frameId when something that can affect culling actually changed, so idle
      // ticks (e.g. temporal multi-sample accumulation on a resting camera) reuse the last cull
      if (shouldRender) {
        frame = createFrame();
        if (isDebugMode) console.log('New frame');
      }
      if (activeAnimation || xrChanged) otherChanges += 1;
      tellShown();

      const didRender = renderFrame(shouldRender, cameraChanged, xrChanged, xrFrame, markingUpdated, plan, outputOnly);

      // a frame without the overlay: its next pick tests no depths of an earlier view
      if (didRender && !helper.overlay.isEnabled) helper.overlay.clearOccluder();

      if (didRender && retiredPasses) {
        retiredPasses.dispose();
        retiredPasses = undefined;
      }
      return didRender;
    }

    let forceDrawAfterAllCommited = false;
    let drawPaused = false;
    let isContextLost = false;
    /** set by `dispose`: idle callbacks queued before (warm-up, target release) do nothing */
    let canvasDisposed = false;

    const parts: Canvas3DParts = {
      get graphics() {
        return graphics;
      },
      get renderer() {
        return renderer;
      },
      get passes() {
        return passes;
      },
      get hiZ() {
        return hiZ;
      },
      get multiSampleHelper() {
        return getMultiSampleHelper();
      },
      get history() {
        return history;
      },
      effects,
      get pickHelper() {
        return pickHelper;
      },
      get shaderManager() {
        return shaderManager;
      },
      scene,
      helper,
      camera,
      stereoCamera,
      get frame() {
        return frame;
      },
      get output() {
        return output;
      },
      props: p,
      get illuminated() {
        return isIlluminated();
      },
      get illuminationAwaited() {
        return !!illuminationAwaited;
      },
      attribs: a,
      get disposed() {
        return canvasDisposed;
      },
      get contextLost() {
        return isContextLost || graphics.isContextLost;
      },
    };
    // the recorder made below, read when a prepare plans
    const preparer = createCanvas3DPreparer(
      parts,
      () => precompileRecorder.getList(),
      () => now() - drawnAt >= IdleRestMs && !wantsFrames() && graphics.resources.pending.isReady(),
    );
    /** the pointer over the canvas, for the effects reading it (`EffectView.pointer`) */
    const pointer = createEffectPointer();
    const renderFrame = createCanvas3DFrameRender({
      parts,
      getOcclusionPyramid,
      isActivelyInteracting: () => isActivelyInteracting,
      isControlsAnimating: () => controls.isAnimating,
      isMarkingHelperUpdated: () => marks.helperUpdated,
      requests,
      didMove: () => {
        frame = createFrame();
        helper.scaleLine.update(camera, helper.screen.pixelRatio);
      },
      requestOutputFrame: () => {
        requests.requestOutput();
        busy();
      },
      didDrawFrame: (drawn) => {
        products = drawn;
        if (announcedProducts.sameResources(drawn)) return;
        announcedProducts.copyFrom(drawn);
        productsChanged.next(drawn);
      },
      events: frameEvents,
      time: () => currentTime,
      pointer,
    });
    const cameraReset = createCanvas3DCameraReset({
      parts,
      controls,
      isXRPresenting: () => xr.isPresenting.value,
      resetXRScale: () => xrManager.resetScale(),
      getSceneRadius,
      getContent: () => reprs.content(),
    });

    /** prepares of new props, and holds (`holdFrames`), that frames wait for, see `holdFramesUntilPrepared` */
    let propsPreparing = 0;
    /** frames held after a commit while what it added compiles (`holdFramesWhileCompiling`) */
    let commitHolding = 0;
    /**
     * Frames with the current props wait until what they draw with is ready, when that is not the case yet (e.g.
     * WebGPU pipelines of illumination compiling, whose draws would be skipped): the last frame stays shown meanwhile,
     * instead of frames missing those draws (e.g. only the background); for at most `MaxFrameHoldMs`, so that work
     * that does not settle doesn't freeze the canvas
     */
    function holdFrames(until: Promise<unknown>, maxMs = MaxFrameHoldMs, commit = false) {
      if (commit) commitHolding += 1;
      else propsPreparing += 1;
      let held = true;
      const release = () => {
        if (!held) return;
        held = false;
        clearTimeout(limit);
        if (commit) commitHolding -= 1;
        else propsPreparing -= 1;
        requestDraw();
      };
      const limit = setTimeout(release, maxMs);
      until.then(release, release);
    }

    /** set while illumination is on and compiling, the frames drawn without it: settles once it may be drawn */
    let illuminationAwaited: Promise<void> | undefined;
    /** whether the last frame was illuminated; undefined before the context's first */
    let drawnLit: boolean | undefined;

    function isIlluminated() {
      return !!passes.illumination?.supported && p.illumination.enabled && !illuminationAwaited;
    }

    /** What the frames draw with is required: without illumination while that is awaited */
    function updateRequired() {
      shaderManager.updateRequired(
        illuminationAwaited ? { ...p, illumination: { ...p.illumination, enabled: false } } : p,
      );
    }

    /**
     * The frames are drawn without illumination until `ready`, or with it (undefined). Why: a trace or compose skipped
     * while it compiles is a black image, and holding the frames for seconds a frozen canvas
     */
    function awaitIllumination(ready: Promise<void> | undefined) {
      const wasAwaited = !!illuminationAwaited;
      illuminationAwaited = ready;
      if (wasAwaited !== !!ready) updateRequired();
      ready?.then(() => {
        // a later change awaits its own
        if (illuminationAwaited !== ready || canvasDisposed) return;
        illuminationAwaited = undefined;
        updateRequired();
        preparer.scheduleTargetRelease();
        requestDraw();
      });
    }

    /** whether the last frame drew the overlay (`OverlayHelper.isEnabled`) */
    let overlayDrawn = false;
    /** whether the frames with and without the overlay were prepared (`prepare`) since the last commit */
    let overlayPrepared = false;
    /**
     * The overlay drawn from the next frame on, or no more: other passes and targets, also of the scene. Nothing else asks
     * for them where a state alone changed, so the frames wait for what was not prepared yet instead of skipping it
     */
    function syncOverlayDrawn() {
      const drawn = helper.overlay.isEnabled;
      if (drawn === overlayDrawn) return;
      overlayDrawn = drawn;
      if (!overlayPrepared) holdFramesUntilPrepared();
    }

    /**
     * `inFlight`: also while work started before is pending, which may be what the frames need (an update whose
     * pipelines `prepareObjects` requested while it built)
     */
    function holdFramesUntilPrepared(inFlight = false) {
      if (isContextLost || graphics.isContextLost) return;
      // the frames wait for their own pipelines only: those of hovering (pick, marking) with the new props compiled in
      // idle time, before a hover would skip their draws
      preparer.scheduleWarmUp();
      const { pending } = graphics.resources;
      const trackedCount = pending.trackedCount;
      const unlit = preparer.prepareFrames(!!drawnLit);
      overlayPrepared = true;
      // without illumination where that shows the scene: the last frame did, or all it draws with is compiled
      const isAwaited = !!unlit && pending.isCompiling && (drawnLit === false || unlit.isCompiled);
      awaitIllumination(isAwaited ? pending.whenCompiled() : undefined);
      if (isAwaited && drawnLit === false) {
        // the view goes on as it was, held only for what it lacks itself
        if (unlit.jobs.length > 0) holdFrames(Promise.all(unlit.jobs.map((job) => job.start())));
        else if (!unlit.isCompiled) holdFrames(pending.whenCompiled(), MaxCommitHoldMs);
        return;
      }
      // (an illuminated one is held first, a short compile would else flash; what else it lacks would delay illumination)
      if (unlit) for (const job of unlit.jobs) job.drop();
      if (pending.trackedCount === trackedCount && !(inFlight && !pending.isReady())) return;
      // the work pending once prepared (what the props need, requested by the prepare), not what is tracked after:
      // waiting until nothing is pending (`whenReady`) never settled while a trajectory played (each frame's reads),
      // and every frame held to `MaxFrameHoldMs` while the hold was renewed by each commit (`commitScene`)
      const ready = pending.whenSettled();
      propsPreparing += 1;
      let held = true;
      const release = () => {
        if (!held) return;
        held = false;
        clearTimeout(limit);
        propsPreparing -= 1;
        requestDraw();
      };
      // cleared once ready, so it only outlives the hold when the work never settles
      const limit = setTimeout(release, MaxFrameHoldMs);
      ready.then(release);
    }

    /**
     * Frames wait while work already requested is pending, for at most `MaxCommitHoldMs`: after a commit, the pipelines
     * `prepareObjects` requested while the added objects built, so that they appear whole rather than in parts. Nothing
     * is planned or requested here: a prepare before the first frame would plan objects as they are before it (splats
     * before their first sort on the GPU) and compile what no frame draws
     */
    function holdFramesWhileCompiling() {
      if (isContextLost || graphics.isContextLost) return;
      const { pending } = graphics.resources;
      if (pending.isReady()) return;
      // the work requested so far (what the commit added), not what starts meanwhile; counted apart from the props'
      // holds, so that the next commit does not take this one for a props hold (and prepare the whole scene)
      holdFrames(pending.whenSettled(), MaxCommitHoldMs, true);
    }

    /** with illumination (`isPaced`) */
    const unfinished = new UnfinishedFrames();
    /** the drawing buffer as last drawn */
    const drawnSize = { width: 0, height: 0 };

    /** whether frames follow the GPU: with illumination, whose rest is long work, and a frame rate to reach */
    function isPaced() {
      return p.illumination.targetFps > 0 && isIlluminated();
    }

    /**
     * Whether the GPU is too far behind for another frame (`canvas.md §1`): an iteration waits for the one before, so
     * that a view taken over shows next; a new view for all but one, so that the GPU has work while the page draws
     */
    function isHeldBack() {
      if (unfinished.count === 0) return false;
      // sized anew, to the size it has too, it is cleared: drawn before that shows
      if (resizeRequested) return false;
      const { width, height } = graphics.getDrawingBufferSize();
      if (width !== drawnSize.width || height !== drawnSize.height) return false;
      // what moves the camera goes on: the next frame shows it where it is then
      controls.update(currentTime);
      if (camera.update() || history.hasMoved(camera)) requests.request();
      return unfinished.reaches(wantsNewFrame() ? 2 : 1);
    }

    interface DrawOptions {
      force?: boolean;
      isSynchronous?: boolean;
      xrFrame?: XRFrame;
      plan?: ViewPlan;
      /** `Canvas3D.tick`'s */
      mayWait?: boolean;
    }

    function draw(options?: DrawOptions) {
      if (drawPaused || isContextLost) return false;
      syncOverlayDrawn();
      if (propsPreparing > 0 || commitHolding > 0 || !shaderManager.finalizeRequired(options?.isSynchronous)) {
        requests.request();
        return false;
      }
      const paced = !options?.plan && !options?.xrFrame && isPaced();
      if (paced && options?.mayWait && isHeldBack()) return false;
      // a frame's time for its pace and, on the CPU, the stats display: read only for them
      const frameStart = paced || helper.stats.isEnabled ? now() : 0;
      const accumulationBefore = helper.stats.isEnabled ? getAccumulation() : undefined;
      if (render(!!options?.force, options?.xrFrame, options?.plan)) {
        if (helper.stats.isEnabled) {
          helper.stats.frame(frameStart, now() - frameStart);
          if (!options?.plan && !options?.xrFrame) measureStatsImage(frameStart, accumulationBefore);
        }
        if (paced) {
          unfinished.add(graphics, frameStart, passes.illumination?.takeTimer(history));
          Object.assign(drawnSize, graphics.getDrawingBufferSize());
        }
        drewInTick = true;
        drawnAt = now();
        if (!options?.plan && !options?.xrFrame) drawnLit = isIlluminated();
        lastPlanned = !!options?.plan;
        if (notifyDidDraw) didDraw.next((now() - startTime) as now.Timestamp);
        return true;
      }
      if (paced) unfinished.leaveOut();
      return false;
    }

    /** a frame of the canvas drawn where due, and the interaction's picks (`Canvas3D.renderView`) */
    function renderView(options?: DrawOptions) {
      if (isContextLost) return false;
      const drawn = draw(options);
      if (!camera.transition.inTransition && !graphics.isContextLost) {
        interactionHelper.tick(currentTime);
      }
      // a host's frame after a `manualDraw` tick found it idle: work it gave the next tick (a forced frame restarting an
      // accumulation) wakes the loop
      if (idle && wantsFrames()) busy();
      return drawn;
    }

    /** whether a tick would draw another view, scene or marks than the last: requested, changes pending, moving */
    function wantsNewFrame() {
      if (requests.isScenePending || forceDrawAfterAllCommited || cameraReset.requested || resizeRequested) return true;
      if (marks.pending || scene.needsCommit) return true;
      if (camera.transition.inTransition || controls.isAnimating || controls.isMoving || isActivelyInteracting) {
        return true;
      }
      if (graphics.xr.session) return true;
      return renderer.props.enableAnimation && scene.hasAnimation;
    }

    /** whether a tick would draw: a new frame, an output, or one accumulating (`Canvas3D.wantsFrames`) */
    function wantsDraw() {
      if (requests.isPending || wantsNewFrame()) return true;
      // a host's frame (`renderView`'s `plan`) accumulates nothing: no iterations or samples left to draw after one
      if (!lastPlanned && isAccumulating()) return true;
      // the marking pass's samples this view's only where it drew last (`Passes.claim`: another view's left are finished
      // when this one draws)
      return passes.lastView === history && passes.draw.marking.needsMoreSamples;
    }

    /** the samples' order of the canvas, made for the context's multi-sampling pass (none where its set has none) */
    let multiSampleHelper: MultiSampleHelper | undefined;
    let multiSampleHelperPass: MultiSamplePass | undefined;
    function getMultiSampleHelper() {
      const pass = passes.multiSample;
      if (pass !== multiSampleHelperPass) {
        multiSampleHelperPass = pass;
        multiSampleHelper = pass?.createHelper();
      }
      return multiSampleHelper;
    }

    /**
     * The stats display's time of an image after a frame started at `start`, `before` the accumulation before it: of
     * an image's first frame (`StatsDisplay.imageFrame`), not of one adding to an image accumulated over frames
     * (multi-sampling's samples, illumination's iterations)
     */
    function measureStatsImage(start: number, before: { readonly done: number } | undefined) {
      // none drawn yet (0 done): the frame is the image's first
      if (before && before.done > 0) return;
      helper.stats.imageFrame(start, graphics.waitForGpuCommandsComplete, now);
    }

    /** whether the next default frame adds to the image: illumination's iterations or temporal samples left */
    function isAccumulating() {
      const { illumination } = passes;
      if (!illumination || !isIlluminated()) return isTemporalAccumulating();
      if (!illumination.shouldRender(p.illumination, history)) return false;
      // past the first iteration the frame draws only with a scene, or with no wait after interacting (`renderFrame`)
      return scene.count > 0 || illumination.getIteration(history) === 0 || p.userInteractionReleaseMs === 0;
    }

    function isTemporalAccumulating() {
      const helper = getMultiSampleHelper();
      return p.multiSample.mode === 'temporal' && !!helper && helper.nextSample !== -2;
    }

    function wantsFrames() {
      if (isContextLost || graphics.isContextLost) return false;
      if (propsPreparing > 0 || commitHolding > 0) return true;
      // (a host's frame is not illuminated, whatever compiles)
      if (illuminationAwaited && !lastPlanned) return true;
      return wantsDraw() || hiZ.isPending || interactionHelper.isPending;
    }

    function getAccumulation() {
      const { illumination } = passes;
      if (illumination?.supported && p.illumination.enabled) {
        if (illuminationAwaited) return { done: 0, total: illumination.getMaxIterations(p.illumination) };
        // converged: none accumulates (as temporal multi-sampling's samples all in)
        if (!illumination.shouldRender(p.illumination, history)) return undefined;
        const total = illumination.getMaxIterations(p.illumination);
        return { done: Math.min(illumination.getIteration(history), total), total };
      }
      if (!isTemporalAccumulating()) return undefined;
      const total = getJitterOffsets(p.multiSample.sampleLevel).length;
      return { done: Math.max(0, getMultiSampleHelper()!.nextSample), total };
    }

    /** the points' pick data, one pick for all (`queryIds`, `queryDepth`) */
    function queryPoints(points: readonly Vec2[]): Promise<readonly (PickQueryHit | undefined)[]> {
      const none = () => points.map(() => undefined);
      if (graphics.isContextLost || points.length === 0) return Promise.resolve(none());
      syncPickSize();
      shaderManager.finalize(['pick'], true);
      const cam = p.camera.stereo.name === 'on' ? stereoCamera : camera;
      const poll = pickHelper.query(points, cam, frame);
      // the context lost meanwhile (and not restored, which disposes the helper and ends the poll): no read comes
      return untilPolled(() => (isContextLost || graphics.isContextLost ? undefined : poll())).then((r) => r ?? none());
    }

    function requestDraw() {
      requests.request();
      busy();
    }

    let animationFrameHandle = 0;

    function tick(
      t: now.Timestamp,
      options?: {
        isSynchronous?: boolean;
        mayWait?: boolean;
        manualDraw?: boolean;
        updateControls?: boolean;
        xrFrame?: XRFrame;
      },
    ) {
      if (isContextLost) return;
      if (graphics.xr.session && !options?.xrFrame) return;

      drewInTick = false;
      idle = false;
      currentTime = t;
      renderer.setTime((currentTime - startTime) / 1000);
      // a changed scene's frame is the one drawn below (the caller's under `manualDraw`), not one of its own before it:
      // geometry made as a view moves changes the scene most ticks, each would draw twice
      commit(options?.isSynchronous, true);

      // update the controler before the camera transition
      if (options?.updateControls) {
        controls.update(currentTime);
      }

      camera.transition.tick(currentTime);
      cameraReset.afterMove();
      hiZ.tick();
      // the last frame culled against older levels, these of its view arrived: drawn again (`HiZPass.noteCulled`)
      if (hiZ.takeCatchUp()) requests.requestFollowUp();

      // the caller draws (`renderView`): idle where nothing would be drawn or completed
      if (!options?.manualDraw) {
        const { isSynchronous, xrFrame } = options ?? {};
        renderView({ isSynchronous, xrFrame, mayWait: options?.mayWait ?? !isSynchronous });
      }
      idle = !drewInTick && !wantsFrames();
    }

    let animationFrameCB: FrameRequestCallback | XRFrameRequestCallback | undefined = undefined;

    function _requestAnimationFrame(callback: FrameRequestCallback | XRFrameRequestCallback): number {
      animationFrameCB = callback;
      return graphics.xr.session
        ? graphics.xr.session.requestAnimationFrame(callback)
        : requestAnimationFrame(callback as FrameRequestCallback);
    }

    function _cancelAnimationFrame(handle: number): void {
      animationFrameCB = undefined;
      graphics.xr.session ? graphics.xr.session.cancelAnimationFrame(handle) : cancelAnimationFrame(handle);
    }

    function _animate(_timestamp: number, xrFrame?: XRFrame) {
      tick(now(), { xrFrame });
      animationFrameHandle = _requestAnimationFrame(_animate);
    }

    function resetTime(t: now.Timestamp) {
      startTime = t;
      controls.start(t);
      interactionHelper.resetTime(t);
    }

    function animate() {
      drawPaused = false;
      const t = now();
      controls.start(t);
      interactionHelper.resetTime(t);
      if (animationFrameHandle === 0) _animate(0);
    }

    function pause(noDraw = false) {
      drawPaused = noDraw;
      // the wait is not a slow frame
      unfinished.leaveOut();
      if (animationFrameHandle !== 0) _cancelAnimationFrame(animationFrameHandle);
      animationFrameHandle = 0;
    }

    function resume() {
      drawPaused = false;
      if (animationFrameCB) _requestAnimationFrame(animationFrameCB);
    }

    function identify(target: Vec2 | Ray3D): PickResult {
      if (graphics.isContextLost) return undefined;
      syncPickSize();
      shaderManager.finalize(['pick'], true);

      if ('origin' in target) {
        return rayHelper.identify(target, camera, xrManager.session ? stereoCamera.left : undefined);
      } else {
        const cam = p.camera.stereo.name === 'on' ? stereoCamera : camera;
        return pickHelper.identify(target[0], target[1], cam, frame);
      }
    }

    function asyncIdentify(target: Vec2 | Ray3D): AsyncPickData | undefined {
      if (graphics.isContextLost) return undefined;
      syncPickSize();
      shaderManager.finalize(['pick'], true);

      if ('origin' in target) {
        return rayHelper.asyncIdentify(target, camera, xrManager.session ? stereoCamera.left : undefined);
      } else {
        const cam = p.camera.stereo.name === 'on' ? stereoCamera : camera;
        return pickHelper.asyncIdentify(target[0], target[1], cam, frame);
      }
    }

    const precompileRecorder = new PrecompileRecorder();

    /** `deferDraw`: the frame of a changed scene left to the `renderView` that follows (`tick`, its caller's) */
    function commit(isSynchronous: boolean = false, deferDraw = false) {
      // what representations changed alone since the last commit, synced once (`Canvas3DRepresentations.syncChanged`)
      reprs.syncChanged();
      const allCommited = commitScene(isSynchronous);
      updateRequired();
      // Only reset the camera after the full scene has been commited.
      if (allCommited) {
        cameraReset.resolve();
        if (forceDrawAfterAllCommited) {
          if (helper.debug.isEnabled) helper.debug.update();
          if (deferDraw) requests.request();
          else draw({ force: true });
          forceDrawAfterAllCommited = false;
        }
        commited.next(now());
      }
    }

    /** what changed committed */
    function commitChanged() {
      // what representations changed alone first: synced into the scene by a commit (`syncChanged`)
      reprs.syncChanged();
      const committing = scene.needsCommit || helper.overlay.scene.needsCommit;
      if (committing) commit(true);
      const changed = applyChangedValues();
      // marks no frame applied yet (a canvas without frames, headless): in the image, and in the next frame
      const marked = marks.pending && marks.resolve();
      if (marked) requestDraw();
      return committing || changed || marked;
    }

    /**
     * The camera's view as it is now ready to be culled, its objects committed, the kernels compiled; false without a
     * context
     */
    async function prepareView() {
      const gone = () => parts.disposed || isContextLost || graphics.isContextLost;
      if (gone()) return false;
      commitChanged();
      await preparer.prepare();
      if (gone()) return false;
      camera.update();
      return true;
    }

    /**
     * Merged objects' member cells changed outside an update of their objects, applied (`Scene.updateChangedMembers`):
     * e.g. an arena surface's count read back, or its triangles extracted again into another range, before a frame or
     * an image draws them; whether any were
     */
    function applyChangedValues() {
      return scene.updateChangedMembers(true);
    }

    const sceneCommitTimeoutMs = 250;
    /**
     * what the next commit takes is what representations changed alone (`Canvas3DRepresentationsHost.objectsChanged`:
     * geometry made as a view wants it, drawn once it is ready, another level of detail in its place till then): no
     * frame held for it
     */
    let commitAlone = false;
    function commitScene(isSynchronous: boolean) {
      const sceneChanged = scene.needsCommit;
      if (!commitMainScene(isSynchronous)) return false;
      const alone = commitAlone;
      commitAlone = false;
      // after the scene: a representation moved between the layers is removed from the scene (its renderable disposed,
      // with resources it may share with the new one) before the overlay creates its renderable
      const overlayCommitted = helper.overlay.scene.needsCommit;
      const overlayChanged = commitOverlay();
      const replaced = reprs.committed();
      if (sceneChanged || overlayChanged) {
        overlayPrepared = false;
        // what a commit adds is waited for as it compiles (below), an object of the overlay as one of the scene; one
        // shown by its state beside a commit of the scene alone is not added by it (`syncOverlayDrawn`)
        if (overlayCommitted) overlayDrawn = helper.overlay.isEnabled;
        preparer.releasePreparedObjects();
        // frames held for the props (`holdFramesUntilPrepared`) wait for the new scene too: the hold's prepare had the
        // previous one, so the first frame after it would compile (and skip) the draws of what was added meanwhile;
        // after the overlay, whose objects change the passes' targets (e.g. DOF's). Otherwise briefly while what was
        // added compiles (`holdFramesWhileCompiling`)
        // A commit that switches the colour targets' type (the first emitter: half-float) holds for a prepare of the whole
        // scene too: the objects drawn so far have no pipelines for the targets of the new type
        // And one while illumination is awaited: that is of the new objects too, planned with it alone
        if (propsPreparing > 0 || illuminationAwaited || colorTypeChanges()) holdFramesUntilPrepared();
        // what is drawn in place of other objects (a list switched from spheres to surfaces): the last frame stays shown
        // till it can be drawn, as for an update in place, not frames with neither
        else if (replaced && !alone) holdFramesUntilPrepared(true);
        else if (!alone) holdFramesWhileCompiling();
      }
      return true;
    }

    /** Whether the next frame draws into colour targets of another type than the last (`DrawPass.colorTypeFor`) */
    function colorTypeChanges() {
      const { colorSpace } = renderer.props;
      const next = passes.draw.colorTypeFor(p.postprocessing, scene, colorSpace);
      const { illumination } = passes;
      return next !== (illumination && isIlluminated() ? illumination.colorType : passes.draw.colorType);
    }

    /** The overlay and screen layers: few objects, out of the scene's bounds, committed at once without its camera reset */
    function commitOverlay() {
      // every tick: no arrays made
      let changed = commitLayerScene(helper.overlay.scene);
      // the frames with and without it, before a state shows or hides it
      if (changed) preparer.scheduleWarmUp();
      const screens = helper.screen.scenes;
      for (let i = 0, il = screens.length; i < il; ++i) changed = commitLayerScene(screens[i]) || changed;
      return changed;
    }

    function commitLayerScene(layerScene: Scene) {
      if (!layerScene.needsCommit) return false;
      layerScene.commit();
      precompileRecorder.record(layerScene.renderables);
      return true;
    }

    function commitMainScene(isSynchronous: boolean) {
      if (!scene.needsCommit) return true;

      // the bounds of the visible objects before, which a camera reset compares with
      cameraReset.beforeCommit();

      // clear hi-Z buffer when scene changes
      hiZ.clear();

      if (!scene.commit(isSynchronous ? void 0 : sceneCommitTimeoutMs)) {
        commitQueueSize.next(scene.commitQueueSize);
        return false;
      }
      commitQueueSize.next(0);
      precompileRecorder.record(scene.renderables);
      preparer.scheduleWarmUp();

      if (helper.debug.isEnabled) helper.debug.update();
      cameraReset.afterCommit(reprCount.value === 0);

      if (!p.camera.manualReset && scene.boundingSphere.radius > 0) {
        cameraReset.followDepth();
      }
      reprCount.next(reprs.getSceneCount());
      if (isDebugMode) consoleStats();

      return true;
    }

    const consoleStats = () => logCanvas3DStats(parts);

    const reprs = createCanvas3DRepresentations({
      parts,
      precompileRecorder,
      busy,
      holdFramesUntilPrepared,
      markPreparedObjectsAdded: preparer.markPreparedObjectsAdded,
      changing: cameraReset.changing,
      objectsChanged: (alone) => {
        if (!alone) commitAlone = false;
        else if (!scene.needsCommit) commitAlone = true;
      },
      changed: () => {
        forceDrawAfterAllCommited = true;
      },
      logStats: () => {
        if (isDebugMode) consoleStats();
      },
    });
    const marks = createCanvas3DMarks({ parts, reprs, busy, marked: () => interactionEvent.next() });

    function getProps(): Canvas3DProps {
      const radius =
        scene.boundingSphere.radius > 0
          ? 100 - Math.round((camera.transition.target.radius / cameraReset.reach) * 100)
          : 0;

      return {
        camera: {
          mode: camera.state.mode,
          helper: { ...helper.axes.props, scale: helper.scaleLine.props },
          stereo: { ...p.camera.stereo },
          fov: Math.round(radToDeg(camera.state.fov)),
          manualReset: !!p.camera.manualReset,
        },
        cameraFog:
          camera.state.fog > 0
            ? { name: 'on' as const, params: { intensity: camera.state.fog } }
            : { name: 'off' as const, params: {} },
        cameraClipping: {
          near: camera.state.clipNear,
          far: camera.state.clipFar,
          radius,
          minNear: camera.state.minNear,
        },
        cameraResetDurationMs: p.cameraResetDurationMs,
        cameraResetEasing: p.cameraResetEasing,
        cameraResetTrajectory: p.cameraResetTrajectory,
        sceneRadiusFactor: p.sceneRadiusFactor,
        transparentBackground: p.transparentBackground,
        checkeredTransparentBackground: p.checkeredTransparentBackground,
        dpoitIterations: p.dpoitIterations,
        volumeResolutionScale: p.volumeResolutionScale,
        pickPadding: p.pickPadding,
        userInteractionReleaseMs: p.userInteractionReleaseMs,
        viewport: p.viewport,

        postprocessing: { ...p.postprocessing, ...keptEffects },
        marking: { ...p.marking },
        clipGhost: p.clipGhost,
        multiSample: { ...p.multiSample },
        illumination: { ...p.illumination },
        hiZ: { ...hiZ.props },
        renderer: { ...renderer.props },
        trackball: { ...controls.props },
        interaction: { ...interactionHelper.props },

        pointer: { ...helper.pointer.props },
        stats: helper.stats.props,
        xr: { ...xrManager.props },
      };
    }

    const contextLostSub = contextLost?.subscribe(() => {
      isContextLost = true;
      pickHelper.dirty = true;
      preparer.cancelIdlePrecompile();
    });

    const resized = new BehaviorSubject<any>(0);

    function handleResize(draw = true) {
      busy();
      updateViewport();
      syncViewport();
      if (draw) requestDraw();
      resized.next(+new Date());
    }

    addConsoleStatsProvider(consoleStats);

    const effectsChangedSub = effects.changed.subscribe(() => {
      busy();
      limitToSupported(p);
      updateRequired();
      holdFramesUntilPrepared();
      preparer.scheduleTargetRelease();
      requestDraw();
    });

    // a point drawn or no longer (e.g. the image offscreen for `afterChain`): frames wait for the plan's pipelines
    const layersChangedSub = helper.layers.changed.subscribe(() => {
      holdFramesUntilPrepared();
      preparer.scheduleTargetRelease();
      requestDraw();
    });

    const ctxChangedSub = ctx.changed?.subscribe(() => {
      scene.setTransparency(passes.draw.transparency);
      // e.g. the pipelines of another transparency mode: frames wait for them as for a props change
      holdFramesUntilPrepared();
      // e.g. the targets of the transparency mode no longer drawn
      preparer.scheduleTargetRelease();
      requestDraw();
    });

    // e.g. images loaded into textures: drawn with placeholders until then
    const onPendingSettled = () => requestDraw();
    const outOfMemory = new Subject<string>();
    const representationFailed = new Subject<Canvas3D.RepresentationFailure>();
    const subscribeContext = () => [
      graphics.resources.pending.settled.subscribe(onPendingSettled),
      graphics.resources.outOfMemory.subscribe((message) => outOfMemory.next(message)),
    ];
    let contextSubs = subscribeContext();

    const contextChanged = new Subject<Canvas3D.ContextChange>();
    const imagePasses = new Set<WeakRef<ImagePass>>();

    /**
     * Rebuilds what is bound to the graphics context on the context of `ctx` (after `ctx.setBackend`): the renderer,
     * passes and helpers are created again with their props; the scene and helpers keep their render objects except
     * those holding resources of the previous context, which their owners create again (see `contextChanged`)
     */
    function setContext(change: Canvas3DContext.ContextChange) {
      const { renderer: rendererProps, hiZ: hiZProps } = getProps();
      preparer.cancelIdlePrecompile();
      preparer.destroyItems();
      disposeCanvas3DContextParts({ hiZ, renderer, shaderManager, pickHelper, rayHelper, history });
      for (const s of contextSubs) s.unsubscribe();

      graphics = ctx.graphics;
      // the passes replaced: their background's assets released once the new ones drew (their textures went with the
      // old context)
      if (passes !== ctx.passes) {
        retiredPasses?.dispose();
        retiredPasses = passes;
      }
      passes = ctx.passes;
      canvas = ctx.canvas;
      // of the previous context's passes
      products = undefined;
      // a target of the previous context (`setOutput`): frames go to the drawing buffer until the host sets one again
      output = 'drawing-buffer';

      // the corner axes are made again below, not by a representation
      const axesObjects = new Set(helper.axes.renderObjects);
      const dropped = [
        ...scene.setContext(graphics),
        ...helper.overlay.setContext(graphics),
        ...helper.screen.setContext(graphics).filter((o) => !axesObjects.has(o)),
      ];
      for (const o of dropped) reprs.drop(o);
      helper.debug.setContext(graphics);
      helper.axes.setProps(helper.axes.props);

      helper.pointer.setContext(graphics);
      helper.stats.setContext(graphics);
      xrManager.setContext(graphics);
      supportedPropsLimiter = createSupportedPropsLimiter(graphics);
      limitColorSpace = createColorSpaceLimiter(graphics);
      limitToSupported(p);
      // linear colour where the new context has half-float targets only (a fallback to one without: display)
      const limitedRenderer = limitColorSpace(rendererProps);
      p.renderer = limitColorSpace(p.renderer);
      scene.setGlobals({
        ...scene.globals,
        dLinearColor: limitedRenderer.colorSpace === 'linear',
        dEnvironment: getEnvironmentMode(graphics, limitedRenderer.environment),
      });

      ({ hiZ, renderer, shaderManager, pickHelper, rayHelper, history } = createCanvas3DContextParts({
        graphics,
        passes,
        canvas,
        scene,
        helper,
        effects,
        hiZProps,
        rendererProps: limitedRenderer,
        pickOptions: { ...pickOptions, pickPadding: p.pickPadding },
        viewport: { x, y, width, height },
        getOcclusionPyramid,
      }));
      p.hiZ = hiZ.props;
      syncViewport();
      interactionHelper.resetPicks(pickHelper.synchronous);
      environmentImages.setContext(graphics);
      updateImages();
      scene.setTransparency(passes.draw.transparency);
      contextSubs = subscribeContext();

      isContextLost = false;
      illuminationAwaited = undefined;
      drawnLit = undefined;
      unfinished.clear();
      syncCanvasBackground(canvas, p);
      handleResize(false);
      updateRequired();
      forceDrawAfterAllCommited = true;
      requestDraw();

      for (const ref of [...imagePasses]) {
        const pass = ref.deref();
        if (pass) pass.setContext(graphics, renderer, helper);
        else imagePasses.delete(ref);
      }

      // representations continue with the new context and update: visuals create again what was rendered or computed
      // with the previous context and geometry relying on what the new one lacks (see `GeometryUtils.isCompatible`),
      // the others change nothing
      // pending work (`resources.pending`) till each is done: an image waits for what they draw (`ImagePass`)
      for (const repr of reprs.keys()) {
        repr.setGraphics?.(graphics);
        const updating = repr
          .createOrUpdate()
          .run()
          .then(() => {
            if (reprs.has(repr)) reprs.add(repr);
          })
          .catch((e) => {
            console.error('Updating a representation for the new graphics context failed', e);
            representationFailed.next({ repr, error: e, reason: 'context' });
          });
        graphics.resources.pending.track(updating, 'representation update for the new context');
      }

      const unowned = dropped.filter((o) => reprs.isDropped(o) && !reprs.owns(o));
      contextChanged.next({ dropped: unowned, reason: change.reason });
    }

    const ctxContextChangedSub = ctx.contextChanged?.subscribe(setContext);

    /** a move of the pointer: the frame the effects reading it ask for (`readsPointer`) */
    function pointerMoved() {
      // in the chain's order, the helpers' overlay as drawn: it decides which effects run per sample
      const screen = effects.screenFor(p.postprocessing.priority);
      const reads = readsPointer(screen, p.postprocessing, scene, OverlayPass.isEnabled(helper));
      if (reads === 'frame') {
        requestDraw();
      } else if (reads === 'output') {
        requests.requestOutput();
        busy();
      }
    }

    // Monitor user interactions
    let isDragging = false;
    let isActivelyInteracting = false;
    const interactionSubs = [
      input.drag.subscribe(() => {
        isDragging = true;
      }),
      input.interactionEnd.subscribe(() => {
        isDragging = false;
      }),
      merge(input.drag, input.pinch, input.wheel, input.interactionEnd).subscribe(() => {
        interactionEvent.next();
      }),
      interactionEvent.subscribe(() => {
        isActivelyInteracting = true;
      }),
      interactionEvent.pipe(debounceTime(p.userInteractionReleaseMs)).subscribe(() => {
        // no requestDraw here: it would force a full illumination restart (flash) even
        // though the next animation frame already resumes accumulation on its own
        isActivelyInteracting = isDragging;
        busy();
      }),
      // any input may give the next tick work (controls, hover, picking): an idle loop asks for frames again
      merge(
        input.move,
        input.drag,
        input.interactionEnd,
        input.wheel,
        input.pinch,
        input.gesture,
        input.click,
        input.leave,
        input.enter,
        input.resize,
        input.modifiers,
        input.key,
        input.keyDown,
        input.keyUp,
        input.lock,
        input.trackedPointers,
      ).subscribe(busy),
      camera.stateChanged.subscribe(busy),
      // the pointer for the effects reading it: a frame again where one draws (`ScreenEffect.readsPointer`)
      input.move.subscribe((e) => {
        if (updatePointer(pointer, e.x, e.y, e.buttons, e.inside, input.pixelRatio)) pointerMoved();
      }),
      input.leave.subscribe(() => {
        if (!pointer.inside) return;
        pointer.inside = false;
        pointerMoved();
      }),
      input.interactionEnd.subscribe(() => {
        if (releasePointer(pointer)) pointerMoved();
      }),
    ];

    //

    if (isDebugMode && canvas) {
      let occlusionLoci: Loci | undefined = undefined;

      const printOcclusion = (loci: Loci | undefined) => {
        const s = loci && Loci.getBoundingSphere(Loci.normalize(loci, 'residue'));
        hiZ.debugOcclusion(s);
      };

      input.click.subscribe(async (e) => {
        if (!e.modifiers.control || e.button !== 2) return;

        const p = await asyncIdentify(Vec2.create(e.x, e.y))?.wait();
        if (!p) {
          occlusionLoci = undefined;
          printOcclusion(occlusionLoci);
          return;
        }

        const l = marks.getLoci(p.id);
        occlusionLoci = l.loci;
        printOcclusion(occlusionLoci);
      });

      didDraw.subscribe(() => {
        setTimeout(() => {
          printOcclusion(occlusionLoci);
        }, 100);
      });
    }

    //

    return {
      get graphics() {
        return graphics;
      },
      contextChanged,
      outOfMemory,
      representationFailed,

      add: (repr) => {
        // the first content: what tracing another took says nothing about it (off, it starts over once on: `setProps`)
        if (p.illumination.enabled && reprs.getSceneCount() === 0) passes.illumination?.resetQuality(history);
        reprs.add(repr);
      },
      remove: reprs.remove,
      commit,
      update: (repr, keepSphere) => {
        if (!reprs.update(repr, !!keepSphere)) return;
        // in a fresh scene frame's `frameStarted`, its passes draw the values: no frame forced after (canvas.md §1)
        if (keepSphere && frameEvents.startingFreshScene) return;
        forceDrawAfterAllCommited = true;
        busy();
      },
      clear: () => {
        reprs.clear();
        requestDraw();
        reprCount.next(reprs.getSceneCount());
      },
      syncVisibility: () => {
        if (camera.state.radiusMax === 0) cameraReset.requestImmediate();

        if (scene.syncVisibility()) {
          if (helper.debug.isEnabled) helper.debug.update();
        }
        helper.overlay.scene.syncVisibility();
        for (const s of helper.screen.scenes) s.syncVisibility();
        requestDraw();
      },

      requestDraw,
      prepare: preparer.prepare,
      precompile: preparer.precompile,
      prepareObjects: preparer.prepareObjects,
      getPrecompileList: () => precompileRecorder.getList(),
      resetPrecompileList: () => precompileRecorder.reset(),
      tick,
      animate,
      resetTime,
      pause,
      resume,
      holdFrames,

      requestAnimationFrame: _requestAnimationFrame,
      cancelAnimationFrame: _cancelAnimationFrame,

      identify,
      asyncIdentify,
      mark: marks.mark,
      getLoci: marks.getLoci,

      handleResize,
      requestResize: () => {
        resizeRequested = true;
        busy();
      },
      requestCameraReset: (options) => {
        cameraReset.request(options);
        busy();
      },
      camera,
      // getters: the scene computes its spheres when read (into the same objects), not where they changed
      get boundingSphere() {
        return scene.boundingSphere;
      },
      get boundingSphereVisible() {
        return scene.boundingSphereVisible;
      },
      get isCameraPlaced() {
        return cameraReset.isPlaced;
      },
      get clipsWhatComes() {
        return cameraReset.isDepthOwn;
      },
      get notifyDidDraw() {
        return notifyDidDraw;
      },
      set notifyDidDraw(v: boolean) {
        notifyDidDraw = v;
      },
      get isIdle() {
        return idle;
      },
      wake,
      get wantsFrames() {
        return wantsFrames();
      },
      get accumulation() {
        return getAccumulation();
      },
      frameStarted: frameEvents.frameStarted,
      frameDrawn: frameEvents.frameDrawn,
      renderView: (options) => renderView(options),
      queryIds: async (points) => (await queryPoints(points)).map((h) => h?.id),
      queryDepth: async (points) => (await queryPoints(points)).map((h) => h?.depth),
      didDraw,
      get products() {
        return products;
      },
      productsChanged,
      layers: helper.layers,
      commited,
      commitQueueSize,
      reprCount,
      resized,
      setProps: (properties, doNotRequestDraw = false) => {
        let props: PartialCanvas3DProps =
          typeof properties === 'function' ? produce(getProps(), properties as any) : properties;
        if (props.renderer?.colorSpace) props = { ...props, renderer: limitColorSpace(props.renderer) };
        otherChanges += 1;
        busy();

        if (props.sceneRadiusFactor !== undefined) {
          p.sceneRadiusFactor = props.sceneRadiusFactor;
          camera.setState({ radiusMax: cameraReset.reach }, 0);
        }

        const cameraState: Partial<Camera.Snapshot> = Object.create(null);
        if (props.camera && props.camera.mode !== undefined && props.camera.mode !== camera.state.mode) {
          cameraState.mode = props.camera.mode;
        }
        const oldFov = Math.round(radToDeg(camera.state.fov));
        if (props.camera && props.camera.fov !== undefined && props.camera.fov !== oldFov) {
          cameraState.fov = degToRad(props.camera.fov);
        }
        if (props.cameraFog !== undefined && props.cameraFog.params) {
          const newFog = props.cameraFog.name === 'on' ? props.cameraFog.params.intensity : 0;
          if (newFog !== camera.state.fog) cameraState.fog = newFog;
        }
        if (props.cameraClipping !== undefined) {
          if (props.cameraClipping.near !== undefined && props.cameraClipping.near !== camera.state.clipNear) {
            cameraState.clipNear = props.cameraClipping.near;
          }
          if (props.cameraClipping.far !== undefined && props.cameraClipping.far !== camera.state.clipFar) {
            cameraState.clipFar = props.cameraClipping.far;
          }
          if (props.cameraClipping.minNear !== undefined && props.cameraClipping.minNear !== camera.state.minNear) {
            cameraState.minNear = props.cameraClipping.minNear;
          }
          if (props.cameraClipping.radius !== undefined) {
            const radius = (cameraReset.reach / 100) * (100 - props.cameraClipping.radius);
            if (radius > 0 && radius !== cameraState.radius) {
              // if radius = 0, NaNs happen
              cameraState.radius = Math.max(radius, 0.01);
            }
          }
        }
        if (Object.keys(cameraState).length > 0) camera.setState(cameraState);

        if (props.camera?.helper) {
          helper.axes.setProps(props.camera.helper);
          if (props.camera.helper.scale) {
            helper.scaleLine.setProps(props.camera.helper.scale);
            requestDraw();
          }
        }
        if (props.camera?.manualReset !== undefined) p.camera.manualReset = props.camera.manualReset;
        if (props.camera?.stereo !== undefined) {
          Object.assign(p.camera.stereo, props.camera.stereo);
          stereoCamera.setProps(p.camera.stereo.params);
          // the frame is cropped outside stereo only
          updateViewport();
          syncViewport();
        }
        if (props.cameraResetDurationMs !== undefined) p.cameraResetDurationMs = props.cameraResetDurationMs;
        if (props.cameraResetEasing !== undefined) p.cameraResetEasing = props.cameraResetEasing;
        if (props.cameraResetTrajectory !== undefined) p.cameraResetTrajectory = props.cameraResetTrajectory;
        if (props.transparentBackground !== undefined) p.transparentBackground = props.transparentBackground;
        if (props.checkeredTransparentBackground !== undefined)
          p.checkeredTransparentBackground = props.checkeredTransparentBackground;
        if (props.dpoitIterations !== undefined) p.dpoitIterations = props.dpoitIterations;
        if (props.volumeResolutionScale !== undefined) p.volumeResolutionScale = props.volumeResolutionScale;
        if (props.pickPadding !== undefined) {
          p.pickPadding = props.pickPadding;
          pickHelper.setPickPadding(p.pickPadding);
        }
        if (props.userInteractionReleaseMs !== undefined) p.userInteractionReleaseMs = props.userInteractionReleaseMs;
        if (props.viewport !== undefined) {
          const doNotUpdate =
            p.viewport === props.viewport ||
            (p.viewport.name === props.viewport.name && shallowEqual(p.viewport.params, props.viewport.params));

          if (!doNotUpdate) {
            p.viewport = props.viewport;
            updateViewport();
            syncViewport();
          }
        }

        const { background } = props.postprocessing ?? {};
        if (background) Object.assign(p.postprocessing.background, background);
        if (props.postprocessing) Object.assign(p.postprocessing, props.postprocessing);
        if (props.marking) Object.assign(p.marking, props.marking);
        if (props.clipGhost) p.clipGhost = props.clipGhost;
        if (props.illumination) {
          const { enabled } = p.illumination;
          Object.assign(p.illumination, props.illumination);
          // (the scene may be another since it was on)
          if (!enabled && p.illumination.enabled) passes.illumination?.resetQuality(history);
        }
        if (props.multiSample) Object.assign(p.multiSample, props.multiSample);
        if (props.postprocessing || props.marking || props.multiSample) limitToSupported(p);
        if (props.hiZ) hiZ.setProps(props.hiZ);
        if (props.renderer || props.marking) {
          scene.setGlobals(getSceneGlobals({ graphics, renderer }, props.renderer, p.marking));
        }
        if (props.renderer) {
          renderer.setProps(props.renderer);
          // the frames' props as well: the passes take them over the live renderer's (the marking pass, so that
          // preparing can give props the canvas is not set to); stale, dimming set after the canvas was created was lost
          Object.assign(p.renderer, props.renderer);
        }
        if (props.renderer || background) updateImages(!doNotRequestDraw);
        if (props.trackball) controls.setProps(props.trackball);
        if (props.interaction) interactionHelper.setProps(props.interaction);

        if (props.pointer) helper.pointer.setProps(props.pointer);
        if (props.stats) {
          helper.stats.setProps(props.stats);
          requestDraw();
        }
        if (props.xr) xrManager.setProps(props.xr);

        if (cameraState.mode === 'orthographic') {
          p.camera.stereo.name = 'off';
        }

        if (
          'transparentBackground' in props ||
          'checkeredTransparentBackground' in props ||
          (props.renderer && 'backgroundColor' in props.renderer)
        ) {
          syncCanvasBackground(canvas, p);
        }

        updateRequired();
        holdFramesUntilPrepared();
        preparer.scheduleTargetRelease();
        if (!doNotRequestDraw) {
          requestDraw();
        }
      },
      setAttribs: (attribs: PartialCanvas3DAttribs) => {
        busy();
        if (attribs.trackball) controls.setAttribs(attribs.trackball);
        if (attribs.xr) xrManager.setAttribs(attribs.xr);
        if (attribs.warmUp !== undefined) a.warmUp = attribs.warmUp;
        if (attribs.idlePrecompile !== undefined && attribs.idlePrecompile !== a.idlePrecompile) {
          a.idlePrecompile = attribs.idlePrecompile;
          if (a.idlePrecompile) preparer.scheduleWarmUp();
          else preparer.cancelIdlePrecompile();
        }
        if (attribs.keepPlacedCamera !== undefined) a.keepPlacedCamera = attribs.keepPlacedCamera;
      },
      get output() {
        return output;
      },
      setShownScale: (scale: number) => {
        if (!Number.isFinite(scale) || scale <= 0 || scale === helper.screen.pixelScale) return;
        // the canvas's own helper: what views share takes it at each frame and pick
        helper.screen.pixelScale = scale;
        pickHelper.dirty = true;
        requestDraw();
      },
      get shownScale() {
        return helper.screen.pixelScale;
      },
      setOutput: (value: 'drawing-buffer' | RenderTarget) => {
        if (value === output) return;
        output = value;
        // marking's base was presented to the last output: not redrawn into this one
        passes.draw.marking.invalidate();
        // e.g. the image offscreen for an output from outside: frames wait for the plan's pipelines
        holdFramesUntilPrepared();
        preparer.scheduleTargetRelease();
        requestDraw();
      },
      getImagePass: (props: Partial<ImageProps> = {}) => {
        const pass = new ImagePass(
          graphics,
          assetManager,
          renderer,
          scene,
          camera,
          helper,
          props,
          passes.set,
          effects,
          commitChanged,
          () => {
            setVisibleOccluder(parts, false);
            return hiZ.frameOccluder?.current;
          },
        );
        imagePasses.add(new WeakRef(pass));
        return pass;
      },
      whenLevelsMade: async ({ maxMs = ImageWaitTimes.levelsMs, anew = false } = {}) => {
        let lost = false;
        let letGo = anew;
        const settled = await settleLevels(
          async () => {
            lost = !(await prepareView());
            if (lost) return { made: undefined };
            renderer.primeView(camera, scene);
            if (letGo) {
              // told of this view first: none of an earlier one's told after
              letGo = false;
              return { made: (scene.letGoViewMade() ?? Promise.resolve()).then(() => true) };
            }
            return { made: scene.whenViewMade() };
          },
          maxMs,
          undefined,
          scene.getViewMadeCount,
        );
        // what was made and the view (read above, its change no frame's) drawn by the next frame
        requestDraw();
        return settled && !lost;
      },
      holdFinestLevels: async (signal) => {
        signal?.throwIfAborted();
        if (!(await prepareView())) return () => {};
        const { made, release } = scene.holdFinest();
        try {
          await untilAborted(made, signal);
          // what was made in the scene and prepared
          await prepareView();
        } catch (e) {
          release();
          throw e;
        }
        requestDraw();
        return release;
      },
      readDrawnLevels: async () => {
        const ready = await prepareView();
        requestDraw();
        return ready ? renderer.readDrawnLevels(camera, scene) : {};
      },
      getRenderObjects(): GraphicsRenderObject[] {
        const renderObjects: GraphicsRenderObject[] = [];
        scene.forEach((_, ro) => renderObjects.push(ro));
        return renderObjects;
      },

      get props() {
        return getProps();
      },
      get attribs() {
        return {
          trackball: controls.attribs,
          xr: xrManager.attribs,
          warmUp: a.warmUp,
          idlePrecompile: a.idlePrecompile,
          keepPlacedCamera: a.keepPlacedCamera,
        };
      },
      get input() {
        return input;
      },
      get stats() {
        return renderer.stats;
      },
      get interaction() {
        return interactionHelper.events;
      },
      debugRegistry: helper.debug,
      xr,
      effects,
      dispose: () => {
        canvasDisposed = true;
        retiredPasses?.dispose();
        retiredPasses = undefined;
        removeInstance?.();
        preparer.cancelWarmUp();
        passes.targets.cancelRelease();
        contextLostSub?.unsubscribe();
        ctxChangedSub?.unsubscribe();
        ctxContextChangedSub?.unsubscribe();
        effectsChangedSub.unsubscribe();
        layersChangedSub.unsubscribe();
        for (const s of contextSubs) s.unsubscribe();

        for (const s of xrSubs) s.unsubscribe();
        xrSubs.length = 0;

        for (const s of interactionSubs) s.unsubscribe();
        interactionSubs.length = 0;

        cancelAnimationFrame(animationFrameHandle);
        animationFrameCB = undefined;

        marks.clear();

        scene.clear();
        helper.overlay.scene.clear();
        helper.screen.clear();
        helper.debug.clear();
        preparer.destroyItems();
        controls.dispose();
        environmentImages.dispose();
        renderer.dispose();
        axesHoverSub.unsubscribe();
        interactionHelper.dispose();
        hiZ.dispose();
        pickHelper.dispose();
        rayHelper.dispose();
        // nothing of this view finished later on the context's passes (`Passes.claim`)
        passes.release(history);
        history.dispose();
        xrManager.dispose();

        reprCount.complete();
        interactionEvent.complete();
        didDraw.complete();
        frameEvents.dispose();
        productsChanged.complete();
        wake.complete();
        resized.complete();
        commited.complete();
        commitQueueSize.complete();
        xr.isPresenting.complete();
        xr.isSupported.complete();
        xr.requestFailed.complete();
        contextChanged.complete();
        outOfMemory.complete();
        representationFailed.complete();

        removeConsoleStatsProvider(consoleStats);
      },
    };

    function updateViewport() {
      const oldX = x,
        oldY = y,
        oldWidth = width,
        oldHeight = height;
      const oldFrame = Viewport.clone(viewFrame);
      const drs = graphics.getDrawingBufferSize();
      // the targets with it (nothing where unchanged): props may come between a canvas's resize and its next frame,
      // and a pick then read past them
      passes.syncSize();
      sizedWidth = drs.width;
      sizedHeight = drs.height;

      setViewFrame(viewFrame, p.viewport, drs, graphics.pixelRatio);

      setDrawnViewport(drawn, viewCrop, viewFrame, drs, p.camera.stereo.name === 'on');
      ({ x, y, width, height } = drawn);

      if (
        oldX !== x ||
        oldY !== y ||
        oldWidth !== width ||
        oldHeight !== height ||
        !Viewport.equals(oldFrame, viewFrame)
      ) {
        requests.request();
      }
    }

    /**
     * The viewport by the drawing buffer as it is, before a pick: another canvas of the context may have sized the
     * targets they share since (`passes`), and this one's rectangle is read past them until its own resize
     */
    function syncPickSize() {
      if (graphics.xr.session) return;
      const drs = graphics.getDrawingBufferSize();
      if (drs.width === sizedWidth && drs.height === sizedHeight) return;
      updateViewport();
      syncViewport();
    }

    function syncViewport() {
      pickHelper.setViewport(x, y, width, height);
      renderer.setViewport(x, y, width, height);
      Viewport.set(camera.viewport, x, y, width, height);
      Camera.copyCrop(camera.crop, viewCrop);
      // the controls measure by the frame (`Camera.getFrame`)
      Viewport.copy(controls.viewport, viewFrame);
      hiZ.setViewport(x, y, width, height);
    }
  }
}
