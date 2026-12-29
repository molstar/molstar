/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isTimingMode } from '@molstar/core/util/debug';
import { getSceneOccluder, type OccluderObject } from '@molstar/graphics/gl/occluder-grid';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import type { Renderer } from '@molstar/graphics/gl/renderer';
import { Camera, type ICamera } from './camera.js';
import { StereoCamera } from './camera/stereo.js';
import type { Canvas3DParts } from './parts.js';
import { getJitterOffsets, getTemporalSamplesPerFrame } from './passes/jitter.js';
import { isMaterialColorMarker, SingleSample } from './passes/marking.js';
import { createRenderBuilder, type PassBuilder } from './passes/pass-builder.js';
import type { FrameProducts } from './passes/products.js';
import type { Canvas3DFrameEvents } from './frame-events.js';
import type { FrameRequests } from './frame-requests.js';
import type { ViewPlan } from './passes/draw.js';
import type { EffectPointer, EffectView } from './effects/effect.js';

/** What the frame render reads besides the canvas's parts */
export interface Canvas3DFrameRenderHost {
  readonly parts: Canvas3DParts;
  /** the GPU occlusion pyramid of the last frame, for the renderer's culling */
  readonly getOcclusionPyramid: NonNullable<Parameters<Renderer['setOcclusionPyramid']>[0]>;
  /** the user is interacting (illumination holds its iterations meanwhile) */
  isActivelyInteracting(): boolean;
  /** the controls animate the camera (no flicker reduction meanwhile) */
  isControlsAnimating(): boolean;
  /** the marks changed a helper's (no marking-only redraw over the last image) */
  isMarkingHelperUpdated(): boolean;
  /** what the next tick draws: another frame, also where nothing changed */
  readonly requests: FrameRequests;
  /** the camera was moved as a frame began (`frameStarted`): what follows is culled for the new view */
  didMove(): void;
  /** a frame of the output-phase effects at the next tick (`EffectView.requestOutputFrame`), waking an idle canvas */
  requestOutputFrame(): void;
  /** a frame of the scene was drawn (not a marking-only redraw over the last one), what it drew `products` */
  didDrawFrame(products: FrameProducts): void;
  /** the frame events, told of every frame drawn, marking's redraws included */
  readonly events: Canvas3DFrameEvents;
  /** the canvas's time of the tick */
  time(): number;
  /** the pointer over the canvas (`EffectView.pointer`), updated in place */
  readonly pointer: EffectPointer;
}

/**
 * Draws a frame of the canvas (`Canvas3D` render loop): a marking-only redraw over the last image where that is all
 * that changed, else illumination or the draw pass (multi-sampled where on), the Hi-Z levels of its depth, and more
 * marking samples while the scene rests; returns whether it drew. When to draw is the canvas's. What changed, as the
 * render loop found it (arguments, not an object: a frame each tick): `renderAsked` the scene is drawn again (forced,
 * the camera, a resize, an XR view or an animation changed), `xrChanged` the XR views (drawn with the stereo camera),
 * `markingUpdated` the marks changed what marking draws
 */
export function createCanvas3DFrameRender(host: Canvas3DFrameRenderHost) {
  const { parts, getOcclusionPyramid } = host;
  /**
   * the pyramid of the frame's views: of the main camera alone, or of stereo's eyes both (`OcclusionPyramid.second`);
   * after a switch between them none, as the next frame builds one
   */
  const getMonoPyramid = () => {
    const pyramid = getOcclusionPyramid();
    return pyramid?.second ? undefined : pyramid;
  };
  const getStereoPyramid = () => {
    const pyramid = getOcclusionPyramid();
    return pyramid?.second ? pyramid : undefined;
  };
  /** the GPU culling's second phase within the frame (`hiZ.twoPhase`), made once: frames draw every tick */
  const planOcclusion = (b: PassBuilder, c: ICamera, complete: boolean) => parts.hiZ.planFrame(b, c, complete);
  /** the frames of the scene drawn (`RenderContext.frameId`) */
  let frameId = 0;
  /** what the effects read of the view's frames (`EffectIO.view`): one object, set per frame (`viewOf`) */
  const view: { -readonly [K in keyof EffectView]: EffectView[K] } = {
    time: 0,
    viewProjection: Mat4(),
    previous: undefined,
    pointer: host.pointer,
    requestFrame: () => host.requests.request(),
    requestOutputFrame: () => host.requestOutputFrame(),
  };
  /**
   * the view at the frame's time, of `camera` as the frame begins (unjittered); its previous frame where the frame is of
   * the main camera (not stereo's eyes)
   */
  const viewOf = (mono: boolean, camera: ICamera) => {
    const { history } = parts;
    view.time = host.time();
    Mat4.copy(view.viewProjection as Mat4, camera.projectionView);
    view.previous = mono && history.hasPrevious ? history.previous : undefined;
    return view;
  };
  /** What the visible objects hide by their content (`OccluderGrid`): what the frame's levels are primed from */
  const setOccluder = (isXR: boolean) => {
    const { graphics, renderer, hiZ, scene, camera } = parts;
    // only of an object wholly opaque (no alpha, x-ray or transparent parts): what transparent content covers is seen
    const hiding: OccluderObject[] = [];
    for (const r of scene.renderables) {
      if (!r.state.visible || !r.state.opaque) continue;
      if (r.values.uAlpha.ref.value < 1 || r.values.transparencyAverage.ref.value > 0) continue;
      // being moved (a drag's preview transform): its grid at rest is not where it is drawn
      if (!Mat4.isIdentity(r.values.uObjectTransform.ref.value)) continue;
      hiding.push(r as unknown as OccluderObject);
    }
    // the distances drawn by the camera they were frozen at (`freezeLevels`) are not this view's
    const occluder = getSceneOccluder(
      hiding,
      renderer.props.freezeLevels,
      // an XR view's projection is its device's: ranges by size on screen hide nothing there
      isXR ? undefined : Camera.getLayerScale(camera, graphics.pixelRatio),
    );
    hiZ.setOccluder(occluder?.grid, occluder?.clip, occluder?.range);
  };
  /**
   * A frame of the scene begins, told to the hosts (`frameStarted`): the number of the view it is of
   * (`Camera.viewVersion`). Where one moved the camera in that, and updated it, the frame is of the new view: culled for
   * it, the eyes made again. A further sample or iteration (`isFresh` false) is over ones of the view before: its number
   * is that one's, so the next tick begins them again
   */
  const beginScene = (cam: Camera | StereoCamera, isFresh: boolean, isXR: boolean) => {
    const { camera } = parts;
    const before = camera.viewVersion;
    host.events.started('scene', frameId, host.time(), cam, parts.helper.screen.pixelRatio, parts.output, isFresh);
    const isMoved = !isXR && camera.viewVersion !== before;
    if (isMoved) {
      host.didMove();
      if (StereoCamera.is(cam)) cam.update();
      host.events.moved(cam);
    }
    setOccluder(isXR);
    return isMoved && !isFresh ? before : camera.viewVersion;
  };
  /** what the last scene frame drew: what a marking redraw is over */
  let lastProducts: FrameProducts | undefined;
  /** whether this view's last frame was a host's (`renderView` with a plan): its image and depth not the view's own */
  let lastFramePlanned = false;
  const drawing = { drawing: true };

  /** the drawing buffer's target and a builder drawing at once, for the screen layer's scenes after the frame */
  let afterFrameTarget: { graphics: unknown; target: ReturnType<Canvas3DParts['graphics']['createDrawTarget']> };
  let afterFrameBuilder: PassBuilder | undefined;

  /**
   * The screen layer's scenes drawn after the frame (`ScreenHelper.forEachAfterFrame`, e.g. the stats display): once
   * over the finished output, never into an accumulated image's samples (their average would blend a change of them);
   * of the main camera, also in stereo
   */
  function drawScreenAfterFrame(camera: Camera) {
    const { graphics, helper, renderer, frame, output } = parts;
    if (afterFrameTarget?.graphics !== graphics) {
      afterFrameTarget = { graphics, target: graphics.createDrawTarget() };
      afterFrameBuilder = createRenderBuilder(graphics);
    }
    const b = afterFrameBuilder!;
    b.begin(output === 'drawing-buffer' ? afterFrameTarget.target : output, { label: 'screen after frame' });
    const { x, y, width, height } = camera.viewport;
    graphics.setViewport(x, y, width, height);
    graphics.setScissor(x, y, width, height);
    renderer.clearDepth();
    // a pick or an image since the last whole frame set another
    renderer.setPixelRatio(helper.screen.pixelRatio);
    const occlusionTest = renderer.occlusionTest;
    renderer.setOcclusionTest(null);
    renderer.withDisplayColors(() => {
      helper.screen.forEachAfterFrame(camera, (scene, screenCamera) => {
        renderer.update(screenCamera, scene, frame);
        renderer.renderBlended(scene, screenCamera);
      });
    });
    renderer.setOcclusionTest(occlusionTest);
  }

  /**
   * The host's layer over the output after marking (`afterFrame`), per eye, then the screen layer's scenes after the
   * frame over it; again after each marking redraw
   */
  function drawAfterFrame(camera: Camera | StereoCamera) {
    const { graphics, helper, output } = parts;
    const host = helper.layers.has('afterFrame');
    const screen = helper.screen.isAfterFrameEnabled;
    if (!host && !screen) return;
    if (host && camera instanceof StereoCamera) {
      helper.layers.draw(drawing, graphics, 'afterFrame', output, camera.left, 'none', false, lastProducts);
      helper.layers.draw(drawing, graphics, 'afterFrame', output, camera.right, 'none', false, lastProducts);
    } else if (host) {
      helper.layers.draw(drawing, graphics, 'afterFrame', output, camera as Camera, 'none', false, lastProducts);
    }
    if (screen) drawScreenAfterFrame(parts.camera);
    graphics.flush();
  }

  /**
   * This view's marking finished: every sample it has left, at once, over its last image (`Passes.claim`: before
   * another view draws with the passes' targets, while they hold this view's marking)
   */
  function finishMarking() {
    const { passes, multiSampleHelper, props: p } = parts;
    if (!passes.draw.marking.needsMoreSamples) return;
    const { illumination, multiSample } = passes;
    const illuminationEnabled = !!illumination?.supported && p.illumination.enabled;
    const multiSampleEnabled = !!multiSample && !!multiSampleHelper && p.multiSample.mode !== 'off';
    const markingOffsets = (illuminationEnabled ? p.multiSample.mode === 'on' : multiSampleEnabled)
      ? getJitterOffsets(p.multiSample.sampleLevel)
      : SingleSample;
    redrawMarking(illuminationEnabled, markingOffsets, false, markingOffsets.length);
  }

  /**
   * The output-phase effects drawn again over the kept image of the view's accumulation (`presentOutput` of
   * illumination or multi-sampling), then the host's layer after the frame; false where it keeps none
   */
  function presentOutput(illuminationEnabled: boolean) {
    const { graphics, renderer, passes, scene, helper, camera, frame, history, effects, props: p } = parts;
    passes.draw.useEffects(effects, p.postprocessing.priority);
    passes.claim(history, finishMarking);
    // once the pass draws: a start where it keeps nothing would have no `drawn` (the caller draws a whole frame)
    const started = () =>
      host.events.started('output', frameId, host.time(), camera, helper.screen.pixelRatio, parts.output);
    const ctx = {
      renderer,
      camera,
      scene,
      helper,
      frame,
      output: parts.output,
      frameId,
      history,
      effects,
      view: viewOf(true, camera),
    };
    if (isTimingMode) graphics.timer.group('Canvas3D.render', { captureStats: true });
    const drawn = illuminationEnabled
      ? passes.illumination!.presentOutput(ctx, p, started)
      : passes.multiSample!.presentOutput(ctx, p, started);
    if (isTimingMode) graphics.timer.groupEnd('Canvas3D.render');
    if (!drawn) return false;
    drawAfterFrame(camera);
    host.events.drawn(lastProducts);
    return true;
  }

  /** Marking drawn again over the last image (`restart`: from its first sample), as the last full render culled */
  function redrawMarking(
    illuminationEnabled: boolean,
    markingOffsets: ReturnType<typeof getJitterOffsets>,
    restart: boolean,
    samples: number,
  ) {
    const { graphics, renderer, passes, hiZ, scene, helper, camera, frame, props } = parts;
    if (!passes.draw.marking.canRedraw) return false;
    // this view's effects (the mask's antialiasing): the shared draw pass may have planned another view's since
    // (its prepare, its targets' release: planning, not drawing)
    passes.draw.useEffects(parts.effects, props.postprocessing.priority);
    passes.claim(parts.history, finishMarking);
    host.events.started('marking', frameId, host.time(), camera, helper.screen.pixelRatio, parts.output);
    // other passes (e.g. pick) reset this, it has to match the last full render
    renderer.setOcclusionTest(illuminationEnabled ? null : hiZ.occlusionTest);
    renderer.setOcclusionPyramid(illuminationEnabled ? null : getMonoPyramid);
    if (isTimingMode) graphics.timer.group('Canvas3D.render', { captureStats: true });
    const redrawn = passes.draw.marking.redraw(
      { renderer, camera, scene, helper, frame, effects: parts.effects },
      props,
      markingOffsets,
      restart,
      samples,
    );
    if (isTimingMode) graphics.timer.groupEnd('Canvas3D.render');
    if (redrawn) drawAfterFrame(camera);
    host.events.drawn(lastProducts);
    return redrawn;
  }

  return function renderFrame(
    renderAsked: boolean,
    cameraChanged: boolean,
    xrChanged: boolean,
    xrFrame: XRFrame | undefined,
    markingUpdated: boolean,
    /** the host's frame in place of the default one (`Canvas3D.renderView`), drawn whole */
    plan?: ViewPlan,
    /**
     * only the output-phase effects asked for the frame (`EffectView.requestOutputFrame`), nothing else changed: drawn
     * over the kept image where there is one, the accumulation going on; else a whole frame
     */
    outputOnly = false,
  ): boolean {
    const { graphics, renderer, passes, hiZ, multiSampleHelper, pickHelper, scene, helper, camera, history, effects } =
      parts;
    // the light above 1 kept to the output where the drawing buffer shows it now and frames go there: not into a host's
    // target (`setOutput`, 8-bit), nor a canvas whose first configure did not confirm the extended range
    passes.draw.setExtended(parts.output === 'drawing-buffer' && graphics.getDisplayRange?.() === 'extended');
    // the context's passes, which views shown at other scales draw with too
    passes.draw.postprocessing.screenScale = helper.screen.pixelScale;
    // the accumulating passes where the context's set has them (`PassRegistry`)
    const { illumination, multiSample } = passes;
    // the context's targets as this view's last frame left them: not where another view drew since (`Passes.lastView`),
    // nor where its last frame was a host's, drawn into them (an accumulation or marking over it would keep its image)
    const ownsTargets = passes.lastView === history && !lastFramePlanned;
    // what this view's frame leaves to finish before another view draws (`Passes.claim`): its marking's samples, where
    // marking is redrawn at all (not a host's frame, XR or stereo)
    const finish = !plan && !xrFrame && parts.props.camera.stereo.name !== 'on' ? finishMarking : undefined;
    const { stereoCamera, props: p } = parts;
    let didRender = false;
    /** the scene drawn again: asked for, or an output-only frame that keeps no image to draw over */
    let shouldRender = renderAsked;

    const illuminationEnabled = !!illumination?.supported && p.illumination.enabled && !xrFrame && !plan;
    const multiSampleEnabled =
      !!multiSample && !!multiSampleHelper && p.multiSample.mode !== 'off' && !xrFrame && !plan;

    const markingOffsets = (illuminationEnabled ? p.multiSample.mode === 'on' : multiSampleEnabled)
      ? getJitterOffsets(p.multiSample.sampleLevel)
      : SingleSample;

    /** an illumination iteration draws at this tick, unless restarted: iterations left, not paused by interaction */
    const illuminationIterates = () =>
      illumination!.shouldRender(p.illumination, history) &&
      ((!host.isActivelyInteracting() && scene.count > 0) ||
        illumination!.getIteration(history) === 0 ||
        p.userInteractionReleaseMs === 0);

    // marking-only changes are redrawn over the image of the last render, avoiding a full
    // re-render; the per-object color marker is part of that image, so it needs a re-render
    const markingRedrawable =
      !plan &&
      ownsTargets &&
      !host.isMarkingHelperUpdated() &&
      !isMaterialColorMarker(renderer.props, p.marking) &&
      !xrFrame &&
      p.camera.stereo.name !== 'on' &&
      (!illuminationEnabled || illumination.getIteration(history) > 0);
    /** marking's samples added over the settled image, as many per frame as temporal multi-sampling adds */
    const addMarkingSamples = () =>
      redrawMarking(illuminationEnabled, markingOffsets, false, getTemporalSamplesPerFrame(p.multiSample.sampleLevel));

    // the output-phase effects again over the kept image (a live background): while multi-sampling or illumination
    // accumulate, their next frame draws them with the rest; once done or paused, over their average. Not a host's
    // frame, XR or stereo, and a single sample keeps no image before its effects: a whole frame, but never in place of
    // an accumulation's next frame (it would restart it)
    if (outputOnly && !shouldRender && !markingUpdated) {
      const kept = !plan && ownsTargets && !xrFrame && p.camera.stereo.name !== 'on';
      const accumulating = illuminationEnabled
        ? illuminationIterates()
        : multiSampleEnabled && p.multiSample.mode === 'temporal' && multiSampleHelper.nextSample !== -2;
      if (kept && (illuminationEnabled || multiSampleEnabled) && !accumulating) {
        if (presentOutput(illuminationEnabled)) {
          // the marking's samples left go on (a live background's frames would else keep it at the samples it had)
          if (markingRedrawable && passes.draw.marking.needsMoreSamples) addMarkingSamples();
          return true;
        }
        shouldRender = true;
      } else if (!accumulating) {
        shouldRender = true;
      }
    }

    const canRedrawMarking = markingRedrawable && !shouldRender;

    if (canRedrawMarking && markingUpdated) {
      // illumination multi-samples are expensive (full depth pass each), so add them over frames
      const progressive = illuminationEnabled || p.multiSample.mode === 'temporal';
      if (redrawMarking(illuminationEnabled, markingOffsets, true, progressive ? 1 : markingOffsets.length)) {
        // the output effects' request not met by the marking alone: asked again for the next tick
        if (outputOnly) host.requestOutputFrame();
        return true;
      }
    }

    if (illuminationEnabled) {
      if (shouldRender || markingUpdated) illumination.restart(false, history);

      if (illuminationIterates()) {
        // the inputs (tracing, back depth) culled by occlusion only on the GPU with its second phase: the image
        // accumulates them, what an earlier frame's pyramid hides and the view reveals would stay missing; so no CPU
        // test, which lags behind (WebGL: none). Set per frame, other passes (e.g. pick) reset them
        const gpuOcclusion = hiZ.props.gpu && hiZ.props.twoPhase;
        renderer.setOcclusionTest(null);
        renderer.setOcclusionPyramid(gpuOcclusion ? getMonoPyramid : null);
        const occlusion = gpuOcclusion ? planOcclusion : undefined;
        if (isTimingMode) graphics.timer.group('Canvas3D.render', { captureStats: true });
        frameId += 1;
        const viewVersion = beginScene(camera, shouldRender, false);
        const ctx = {
          renderer,
          camera,
          scene,
          helper,
          frame: parts.frame,
          occlusion,
          output: parts.output,
          frameId,
          history,
          effects,
          view: viewOf(true, camera),
        };
        // the first iteration draws the inputs: the tracing input's depth is the opaque depth the levels are built from
        const inputDrawn = illumination.getIteration(history) === 0;
        const skippedDraws = graphics.stats.skippedDraws;
        if (!ownsTargets) illumination.invalidateInput(history);
        passes.claim(history, finish);
        const products = illumination.render(ctx, p);
        if (inputDrawn && gpuOcclusion && renderer.gpuCulledCount > 0) {
          // for the next frame's first phase, not read back (no CPU test)
          hiZ.setGpuCulling(true);
          hiZ.render(camera, graphics.stats.skippedDraws === skippedDraws, false);
        }
        if (isTimingMode) graphics.timer.groupEnd('Canvas3D.render');

        // if only marking has updated, do not set the flag to dirty
        pickHelper.dirty = pickHelper.dirty || shouldRender;
        didRender = true;
        lastProducts = products;
        lastFramePlanned = !!plan;
        history.setDrawn(camera, viewVersion, host.time());
        host.didDrawFrame(products);
        drawAfterFrame(camera);
        host.events.drawn(products);
      } else {
        illumination.pause(history);
      }
    } else {
      // a host's frame draws no samples: the helper left as it was, or it would restart on every one and never be done
      const multiSampleChanged =
        !plan && !!multiSampleHelper?.update(markingUpdated || shouldRender, p.multiSample) && !xrFrame;

      if (shouldRender || multiSampleChanged || markingUpdated) {
        // none hidden by what was drawn before in the last of the frames that only follow others: whole, though a host
        // changes that in each
        const isTested = !host.requests.isLastFollowUp;
        renderer.setOcclusionTest(isTested ? hiZ.occlusionTest : null);
        renderer.setOcclusionPyramid(isTested ? getMonoPyramid : null);

        let cam: Camera | StereoCamera = camera;
        if (p.camera.stereo.name === 'on' || xrChanged) {
          if (!xrChanged) stereoCamera.update();
          cam = stereoCamera;
          // the CPU test reads the main camera's levels, not an eye's; the GPU's tests both eyes' (`hiZ.render`): an
          // instance occluded only where occluded in both, against the last frame's (no second phase: what comes into
          // view shows a frame late)
          renderer.setOcclusionTest(null);
          renderer.setOcclusionPyramid(isTested ? getStereoPyramid : null);
        }

        if (isTimingMode) graphics.timer.group('Canvas3D.render', { captureStats: true });
        // GPU culling catching up within the frame (`hiZ.twoPhase`), else by the next one (below)
        const occlusion = cam === camera && !xrFrame && hiZ.props.gpu && hiZ.props.twoPhase ? planOcclusion : undefined;
        frameId += 1;
        const viewVersion = beginScene(cam, shouldRender, !!xrFrame);
        const ctx = {
          renderer,
          camera: cam,
          scene,
          helper,
          frame: parts.frame,
          occlusion,
          output: parts.output,
          frameId,
          history,
          effects,
          view: viewOf(cam === camera && !xrFrame, camera),
        };
        if (!occlusion && isTested) {
          // the next frame asked for where this one's levels are of something else than it shows, which may miss what
          // came into view: after a host changed that (`frameStarted`)
          const pyramid = cam === stereoCamera ? getStereoPyramid() : getMonoPyramid();
          if (pyramid && scene.hasOpaque && pyramid.of !== pyramid.now) host.requests.requestFollowUp();
        }
        // the levels need the frame's depth complete, not every pending work done (a pick's readback would skip them)
        const skippedDraws = graphics.stats.skippedDraws;
        let products: FrameProducts;
        if (!ownsTargets) multiSample?.invalidateInput(history);
        passes.claim(history, finish);
        if (plan) {
          products = passes.draw.planWith(ctx, p, plan);
        } else if (multiSampleEnabled) {
          const forceOn =
            p.multiSample.reduceFlicker &&
            isMaterialColorMarker(renderer.props, p.marking) &&
            !cameraChanged &&
            markingUpdated &&
            !host.isControlsAnimating();
          multiSampleHelper.render(ctx, p, forceOn);
          products = multiSample.products;
        } else {
          products = passes.draw.render(ctx, p);
        }
        // culled by the CPU test against levels of another view: drawn again once these levels are read back
        if (cam === camera && !xrFrame && isTested) hiZ.noteCulled();
        // the GPU's occlusion test of the objects culled there needs the levels (also with Hi-Z off)
        hiZ.setGpuCulling(renderer.gpuCulledCount > 0);
        // stereo's eyes: the levels of both (side by side; XR's views where laid out so); none of a frame drawn straight
        // to the drawing buffer: the texture the levels read holds an earlier frame's (no depth product)
        const depthDrawn = products.has('depth');
        if (cam === camera && !xrFrame && depthDrawn) {
          hiZ.render(camera, graphics.stats.skippedDraws === skippedDraws);
        } else if (cam === stereoCamera && depthDrawn) {
          hiZ.render(stereoCamera, graphics.stats.skippedDraws === skippedDraws, false);
        } else hiZ.clear();
        if (isTimingMode) graphics.timer.groupEnd('Canvas3D.render');

        // if only marking has updated, do not set the flag to dirty
        pickHelper.dirty = pickHelper.dirty || shouldRender;
        didRender = true;
        lastProducts = products;
        lastFramePlanned = !!plan;
        history.setDrawn(camera, viewVersion, host.time());
        host.didDrawFrame(products);
        drawAfterFrame(cam);
        host.events.drawn(products);
      }
    }

    // keep accumulating marking samples after the scene has settled
    if (!didRender && !markingUpdated && canRedrawMarking && passes.draw.marking.needsMoreSamples) {
      didRender = addMarkingSamples();
    }
    return didRender;
  };
}
