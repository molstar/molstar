/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Subject } from 'rxjs';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Camera, ICamera } from './camera.js';
import { StereoCamera } from './camera/stereo.js';
import { Viewport } from './camera/util.js';
import type { FrameProducts } from './passes/products.js';

/** A view of a frame: the camera, per eye in stereo and XR */
export interface Canvas3DFrameView {
  readonly eye: 'mono' | 'left' | 'right';
  /**
   * the eye's rectangle of the output, in drawing buffer pixels: the camera's `viewport` as the renderer sets it, its
   * origin the backend's viewport origin (WebGL: bottom-left; WebGPU: top-left). `Camera.project`'s window is top-left
   * within its rectangle
   */
  readonly viewport: Viewport;
  /** without the samples' jitter */
  readonly view: Mat4;
  readonly projection: Mat4;
  readonly projectionView: Mat4;
  /** the planes as fitted to the scene (`Camera.setFixedClip`: as fixed), in the world's units scaled by `Camera.scale` */
  readonly near: number;
  readonly far: number;
  readonly orthographic: boolean;
}

/**
 * A frame of a canvas (`Canvas3D.frameStarted`, `frameDrawn`): one object per canvas filled per frame, valid in the
 * callback only (copy what is kept)
 * - `kind`: `'scene'` the scene drawn, `'marking'` marking drawn again over the last scene frame (hover, more samples),
 *   `'output'` the output-phase effects drawn again over it (`EffectView.requestOutputFrame`: a live background)
 */
export interface Canvas3DFrame {
  readonly kind: 'scene' | 'marking' | 'output';
  /** the scene frame (`RenderContext.frameId`, `FrameProducts.frameId`): a marking redraw's is the frame it is over */
  readonly frameId: number;
  /** the canvas's time of the tick (`Canvas3D.tick`) */
  readonly time: number;
  /**
   * one view, or the eyes' two (left, right); in `frameDrawn` those drawn, also where a host moved and updated the
   * camera in `frameStarted`
   */
  readonly views: readonly Canvas3DFrameView[];
  /** drawing buffer pixels per CSS pixel of the view as laid out (the scale it is shown at in it: `Canvas3D.shownScale`) */
  readonly pixelRatio: number;
  readonly output: 'drawing-buffer' | RenderTarget;
  /** what the scene frame drew (`Canvas3D.products`): in `frameDrawn` only, undefined in `frameStarted` */
  readonly products: FrameProducts | undefined;
}

type MutableView = { -readonly [K in keyof Canvas3DFrameView]: Canvas3DFrameView[K] };
type MutableFrame = { -readonly [K in keyof Canvas3DFrame]: Canvas3DFrame[K] };

function createView(eye: Canvas3DFrameView['eye']): MutableView {
  return {
    eye,
    viewport: Viewport(),
    view: Mat4(),
    projection: Mat4(),
    projectionView: Mat4(),
    near: 0,
    far: 0,
    orthographic: false,
  };
}

function setView(out: MutableView, camera: ICamera, orthographic: boolean) {
  Viewport.copy(out.viewport, camera.viewport);
  Mat4.copy(out.view, camera.view);
  Mat4.copy(out.projection, camera.projection);
  Mat4.copy(out.projectionView, camera.projectionView);
  out.near = camera.near;
  out.far = camera.far;
  out.orthographic = orthographic;
}

/**
 * The frame events of a canvas: `frameStarted` before a frame records its passes, `frameDrawn` after (both in the
 * tick that draws it, `renderView`); the payload filled only while one of them is observed
 */
export function createCanvas3DFrameEvents() {
  const frameStarted = new Subject<Canvas3DFrame>();
  const frameDrawn = new Subject<Canvas3DFrame>();
  const mono = [createView('mono')];
  const stereo = [createView('left'), createView('right')];
  const frame: MutableFrame = {
    kind: 'scene',
    frameId: 0,
    time: 0,
    views: mono,
    pixelRatio: 1,
    output: 'drawing-buffer',
    products: undefined,
  };

  function setViews(camera: Camera | StereoCamera) {
    const orthographic = (StereoCamera.is(camera) ? camera.left : camera).state.mode === 'orthographic';
    if (StereoCamera.is(camera)) {
      setView(stereo[0], camera.left, orthographic);
      setView(stereo[1], camera.right, orthographic);
      frame.views = stereo;
    } else {
      setView(mono[0], camera, orthographic);
      frame.views = mono;
    }
  }
  function fill(
    kind: Canvas3DFrame['kind'],
    frameId: number,
    time: number,
    camera: Camera | StereoCamera,
    pixelRatio: number,
    output: Canvas3DFrame['output'],
  ) {
    frame.kind = kind;
    frame.frameId = frameId;
    frame.time = time;
    frame.pixelRatio = pixelRatio;
    frame.output = output;
    frame.products = undefined;
    setViews(camera);
  }

  /** `started` filled the frame for `drawn` (a subscriber added between them gets no half-filled frame) */
  let filled = false;
  /** a scene frame drawn anew (`started`'s `fresh`): its `frameStarted` being emitted */
  let startingFreshScene = false;

  return {
    frameStarted,
    frameDrawn,
    get observed() {
      return frameStarted.observed || frameDrawn.observed;
    },
    /**
     * before the frame's passes: `camera` as the frame draws with (jitter aside); `fresh`: a scene frame drawn anew (its
     * accumulation restarted, its picks marked stale), not a further sample or iteration over the last
     */
    started(
      kind: Canvas3DFrame['kind'],
      frameId: number,
      time: number,
      camera: Camera | StereoCamera,
      pixelRatio: number,
      output: Canvas3DFrame['output'],
      fresh = false,
    ) {
      filled = frameStarted.observed || frameDrawn.observed;
      if (!filled) return;
      fill(kind, frameId, time, camera, pixelRatio, output);
      if (!frameStarted.observed) return;
      startingFreshScene = kind === 'scene' && fresh;
      try {
        frameStarted.next(frame);
      } finally {
        startingFreshScene = false;
      }
    },
    /**
     * while a fresh scene frame's `frameStarted` is emitted: what is written then, its passes draw, its accumulation
     * and picks start from (canvas.md §1)
     */
    get startingFreshScene() {
      return startingFreshScene;
    },
    /** a host moved the camera in `frameStarted`, and the frame is of that view: so is what `frameDrawn` tells */
    moved(camera: Camera | StereoCamera) {
      if (filled) setViews(camera);
    },
    /** after the frame's passes (recorded, not completed on the GPU): what the scene frame drew */
    drawn(products: FrameProducts | undefined) {
      const wasFilled = filled;
      filled = false;
      if (!wasFilled || !frameDrawn.observed) return;
      frame.products = products;
      frameDrawn.next(frame);
    },
    dispose() {
      frameStarted.complete();
      frameDrawn.complete();
    },
  };
}

export type Canvas3DFrameEvents = ReturnType<typeof createCanvas3DFrameEvents>;
