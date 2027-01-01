/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Renderer } from '@molstar/graphics/gl/renderer';
import type { Frame } from '@molstar/graphics/gl/renderable';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { Camera, type ICamera } from './camera.js';
import type { StereoCamera } from './camera/stereo.js';
import { Viewport } from './camera/util.js';
import type { Helper } from './helper/helper.js';
import type { FrameOccluder } from './passes/frame-occluder.js';
import type { PassBuilder } from './passes/pass-builder.js';
import type { OcclusionPyramid } from '@molstar/graphics/gl/compute/cell-cull';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { EffectPhase, EffectView } from './effects/effect.js';
import type { ViewHistory } from './view-history.js';
import type { EffectList } from './effects/effect-list.js';
import type { Canvas3DProps } from './canvas3d-params.js';

export type RenderContext<C extends ICamera | StereoCamera = Camera | StereoCamera> = {
  renderer: Renderer;
  camera: C;
  scene: Scene;
  helper: Helper;
  frame: Frame;
  /**
   * Where the finished image goes: the drawing buffer, a target (e.g. over an outside texture), or none: it stays in
   * the passes' own targets, for the caller to take (an image's, a multi-sample's samples). Only the drawing buffer is
   * drawn into directly (its depth is the scene's); a target gets the finished image copied, as the drawing buffer
   * does under marking
   */
  output?: 'drawing-buffer' | RenderTarget;
  /**
   * The output chain's effects of this phase only (`ScreenEffect.phase`): `'sample'` where the image drawn is a sample
   * of an accumulation (multi-sampling's), whose caller draws the `'output'` ones on the accumulated image; all where
   * undefined
   */
  phase?: EffectPhase;
  /** The frame's number in its view (`Canvas3D`: a counter of the frames drawn), what its products carry; 0 where none */
  frameId?: number;
  /**
   * What the view keeps across frames (`ViewHistory`: the accumulating passes' state of it); where undefined, the
   * passes keep their own (one view: an image's)
   */
  history?: ViewHistory;
  /** The effects the view draws (`Canvas3D.effects`); none where undefined */
  effects?: EffectList;
  /** What the effects read of the view's frames (`EffectIO.view`); undefined where the image has no view */
  view?: EffectView;
  /** The time of an image without a view (`ImagePass.time`), in ms, for the effects running with the time (`EffectIO.time`) */
  time?: number;
  /**
   * Builds the depth pyramid of the opaque depth drawn so far with the frame's camera, within the draw pass's builder:
   * the second phase of GPU culling tests against it (`Renderer.prepareCullSecond`), none culls in one phase.
   * `complete`: no draw of the depth skipped (else none is built)
   */
  occlusion?: (b: PassBuilder, camera: ICamera, complete: boolean) => OcclusionPyramid | undefined;
  /** As `occlusion`, of the farthest back faces: illumination's thickness is culled against them */
  backOcclusion?: BackOcclusion;
  /**
   * What the visible objects hide by their content (WebGPU, `HiZParams.occluderGrid`): illumination dims by its density
   * the rays that run hidden, in place of drawing how far back everything reaches
   */
  occluder?: FrameOccluder;
  /** Whether frames of the scene may have an `occluder`, one now or not (`sceneMayHaveOccluder`): planned and drawn by it */
  mayHaveOccluder?: () => boolean;
};

/** The levels of the farthest back faces (`OcclusionPyramid.isBack`, `HiZPass.planBacks`) */
export interface BackOcclusion {
  /** those last built: the first phase's */
  readonly pyramid: OcclusionPyramid | undefined;
  /** builds those of the backs drawn so far into `packedDepth`: the second phase's, and the next frame's first's */
  plan: (b: PassBuilder, camera: ICamera, packedDepth: Texture, complete: boolean) => OcclusionPyramid | undefined;
}

/**
 * Set canvas size taking `devicePixelRatio` into account; the drawing buffer is at least 1×1 (e.g. while the container
 * is hidden or not laid out): Firefox's WebGPU rejects zero-sized canvases when it reconfigures them on resize
 */
export function setCanvasSize(canvas: HTMLCanvasElement, width: number, height: number, scale = 1) {
  canvas.width = Math.max(1, Math.round(window.devicePixelRatio * scale * width));
  canvas.height = Math.max(1, Math.round(window.devicePixelRatio * scale * height));
  Object.assign(canvas.style, { width: `${width}px`, height: `${height}px` });
}

/** Resize canvas to container element taking `devicePixelRatio` into account */
export function resizeCanvas(canvas: HTMLCanvasElement, container: HTMLElement, scale = 1) {
  let width = window.innerWidth;
  let height = window.innerHeight;
  if (container !== document.body) {
    // fixes issue #molstar/molstar#147, offsetWidth/offsetHeight is correct size when css transform:scale is used
    width = container.offsetWidth;
    height = container.offsetHeight;
  }
  setCanvasSize(canvas, width, height, scale);
}

function _canvasToBlob(canvas: HTMLCanvasElement, callback: BlobCallback, type?: string, quality?: any) {
  const bin = atob(canvas.toDataURL(type, quality).split(',')[1]);
  const len = bin.length;
  const len32 = len >> 2;
  const a8 = new Uint8Array(len);
  const a32 = new Uint32Array(a8.buffer, 0, len32);

  let j = 0;
  for (let i = 0; i < len32; ++i) {
    a32[i] =
      bin.charCodeAt(j++) | (bin.charCodeAt(j++) << 8) | (bin.charCodeAt(j++) << 16) | (bin.charCodeAt(j++) << 24);
  }

  let tailLength = len & 3;
  while (tailLength--) a8[j] = bin.charCodeAt(j++);

  callback(new Blob([a8], { type: type || 'image/png' }));
}

export async function canvasToBlob(canvas: HTMLCanvasElement, type?: string, quality?: any): Promise<Blob> {
  return new Promise((resolve, reject) => {
    const callback = (blob: Blob | null) => {
      if (blob) resolve(blob);
      else reject('no blob returned');
    };

    if (!HTMLCanvasElement.prototype.toBlob) {
      _canvasToBlob(canvas, callback, type, quality);
    } else {
      canvas.toBlob(callback, type, quality);
    }
  });
}

/** Canvas3D's `viewport` prop: the whole drawing buffer, a frame in CSS px, or a frame in shares of the buffer */
export type ViewFrameProp =
  | { readonly name: 'canvas' }
  | { readonly name: 'static-frame'; readonly params: Readonly<Viewport> }
  | { readonly name: 'relative-frame'; readonly params: Readonly<Viewport> };

/**
 * The frame the view draws in drawing buffer pixels, from the `viewport` prop: whole pixels, a frame in CSS px times the
 * pixel ratio rounded as one in shares is (`canvas.md` §1)
 */
export function setViewFrame(
  out: Viewport,
  prop: ViewFrameProp,
  drawingBuffer: { readonly width: number; readonly height: number },
  pixelRatio: number,
) {
  const { width, height } = drawingBuffer;
  if (prop.name === 'static-frame') {
    const { x, y, width: w, height: h } = prop.params;
    const r = pixelRatio;
    return Viewport.set(out, Math.round(x * r), Math.round(y * r), Math.round(w * r), Math.round(h * r));
  }
  if (prop.name === 'relative-frame') {
    const { x, y, width: w, height: h } = prop.params;
    return Viewport.set(
      out,
      Math.round(x * width),
      Math.round(y * height),
      Math.round(w * width),
      Math.round(h * height),
    );
  }
  return Viewport.set(out, 0, 0, width, height);
}

/**
 * What is drawn of the view's `frame` and where, into `out` and `crop`: its part inside the drawing buffer, the camera
 * projecting that part of the frame's frustum (`Camera.Crop`): implementations may reject a viewport outside the target
 * (Safari's WebGPU). Not in stereo (the eyes' projections are of `camera.viewport`) or where nothing is inside: the
 * frame as given
 */
export function setDrawnViewport(
  out: Viewport,
  crop: Camera.Crop,
  frame: Readonly<Viewport>,
  drawingBuffer: { readonly width: number; readonly height: number },
  stereo: boolean,
) {
  const x = Math.max(frame.x, 0);
  const y = Math.max(frame.y, 0);
  const width = Math.min(frame.x + frame.width, drawingBuffer.width) - x;
  const height = Math.min(frame.y + frame.height, drawingBuffer.height) - y;
  Viewport.set(out, x, y, width, height);
  if (width > 0 && height > 0 && !stereo && !Viewport.equals(out, frame)) {
    Camera.setCrop(crop, frame.width, frame.height, x - frame.x, y - frame.y);
  } else {
    Viewport.copy(out, frame);
    crop.enabled = false;
  }
  return out;
}

/** What `poll` gives once no longer `'pending'`, asked a frame apart */
export function untilPolled<T>(poll: () => T | 'pending'): Promise<T> {
  return new Promise((resolve) => {
    const check = () => {
      const result = poll();
      if (result !== 'pending') return resolve(result as T);
      requestAnimationFrame(check);
    };
    check();
  });
}

/** The window's frames; without one (Node) a turn of the event loop each */
export const requestAnimationFrame =
  typeof window !== 'undefined'
    ? window.requestAnimationFrame
    : (f: (time: number) => void) => setImmediate(() => f(Date.now())) as unknown as number;
export const cancelAnimationFrame =
  typeof window !== 'undefined'
    ? window.cancelAnimationFrame
    : (handle: number) => clearImmediate(handle as unknown as NodeJS.Immediate);

/** The page's background behind a transparent canvas: a checkerboard where the props ask for one */
export function syncCanvasBackground(canvas: HTMLCanvasElement | undefined, canvasProps: Canvas3DProps) {
  // A HeadlessPluginContext has no HTML canvas to style.
  if (!canvas) return;
  if (canvasProps.transparentBackground && canvasProps.checkeredTransparentBackground) {
    Object.assign(canvas.style, {
      'background-image':
        'linear-gradient(45deg, lightgrey 25%, transparent 25%, transparent 75%, lightgrey 75%, lightgrey), linear-gradient(45deg, lightgrey 25%, transparent 25%, transparent 75%, lightgrey 75%, lightgrey)',
      'background-size': '60px 60px',
      'background-position': '0 0, 30px 30px',
    });
  } else {
    Object.assign(canvas.style, {
      'background-image': '',
      'background-size': '',
      'background-position': '',
    });
  }
}

/** `promise`, rejecting with the reason of `signal` where that aborts before */
export function untilAborted<T>(promise: Promise<T>, signal?: AbortSignal): Promise<T> {
  if (!signal) return promise;
  return new Promise<T>((resolve, reject) => {
    const abort = () => reject(signal.reason);
    if (signal.aborted) return abort();
    signal.addEventListener('abort', abort, { once: true });
    promise.then(resolve, reject).finally(() => signal.removeEventListener('abort', abort));
  });
}
