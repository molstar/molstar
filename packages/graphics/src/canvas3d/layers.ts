/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Subject } from 'rxjs';
import type { GraphicsContext, HostDrawDepth, HostDrawTarget, RenderPassTarget } from '@molstar/graphics/gl/context';
import type { ICamera } from './camera.js';
import type { PassBuilder } from './passes/pass-builder.js';
import type { FrameProducts } from './passes/products.js';

/**
 * The points of a frame where a host's own code draws (`Canvas3DLayers`):
 * - `afterOpaque`: into the scene's colour and opaque depth (written), after the opaque pass and before the
 *   transparent ones in every transparency mode: Mol*'s transparency over it, then SSAO, outlines, fog and the chain.
 *   Per sample under multi-sampling. Under illumination into its transparent layer with the traced scene's depth
 *   read-only, composited over the trace (no shadows or global illumination on it; Mol*'s transparency over it also
 *   where it is in front), drawn with the input (once per restart). Not where depth is packed into colour
 * - `afterScene`: into the scene's image after the image stage (DOF), with the helpers' overlay, depth read-only:
 *   never blurred, antialiased as the overlay (the image effects per sample while it is drawn)
 * - `afterChain`: into the finished image before marking stores it, depth read-only: kept across marking's redraws,
 *   highlights drawn over it; once per frame (on the average under multi-sampling)
 * - `afterFrame`: over the output after marking, no depth: drawn again after every marking redraw
 */
export type LayerPoint = 'afterOpaque' | 'afterScene' | 'afterChain' | 'afterFrame';
export const LayerPoints: readonly LayerPoint[] = ['afterOpaque', 'afterScene', 'afterChain', 'afterFrame'];

/** What a layer's callback draws with (`Canvas3DLayers.set`) */
export interface LayerDraw {
  readonly point: LayerPoint;
  /** the platform's handles of the target, in the documented state (`HostDrawTarget`) */
  readonly target: HostDrawTarget;
  /** the camera drawn with: a sample's (jittered) under multi-sampling, an eye's in stereo */
  readonly camera: ICamera;
  /** drawn under illumination (`afterOpaque` into its transparent layer) */
  readonly illumination: boolean;
  /**
   * the target holds linear light (`afterOpaque` in the linear colour space: before the output step's encode): the
   * host's sRGB colours decoded, or they show too bright; display values at the other points
   */
  readonly linear: boolean;
  /** what the frame drew so far, at `afterChain` and `afterFrame` the frame's; undefined at `afterOpaque` */
  readonly products: FrameProducts | undefined;
}

export type LayerCallback = (draw: LayerDraw) => void;

type MutableDraw = { -readonly [K in keyof LayerDraw]: LayerDraw[K] };

/** The host's callbacks at the points of a frame (`LayerPoint`), one per point */
export class Canvas3DLayers {
  private readonly callbacks = new Map<LayerPoint, LayerCallback>();
  /** filled per call: no allocation per draw */
  private readonly call: MutableDraw = {
    point: 'afterFrame',
    target: undefined as unknown as HostDrawTarget,
    camera: undefined as unknown as ICamera,
    illumination: false,
    linear: false,
    products: undefined,
  };
  private callback: LayerCallback | undefined;
  private readonly handOver = (target: HostDrawTarget) => {
    this.call.target = target;
    this.callback!(this.call);
  };

  /**
   * Emits when a point gets or loses its callback (not when one replaces another): the frame's plan may change, e.g.
   * the image drawn offscreen for `afterChain`, with pipelines the frames wait for
   */
  readonly changed = new Subject<void>();

  /** `callback` drawn at `point` from the next frame, none where undefined */
  set(point: LayerPoint, callback: LayerCallback | undefined) {
    const had = this.callbacks.has(point);
    if (callback) this.callbacks.set(point, callback);
    else this.callbacks.delete(point);
    if (had !== !!callback) this.changed.next();
  }

  has(point: LayerPoint) {
    return this.callbacks.size > 0 && this.callbacks.has(point);
  }

  get isEmpty() {
    return this.callbacks.size === 0;
  }

  /**
   * `point`'s callback drawing into `target` in `camera`'s viewport (when drawing: nothing is prepared for it); the
   * plan's next draws begin a pass again (`GraphicsContext.hostDraw`)
   */
  draw(
    b: Pick<PassBuilder, 'drawing'>,
    graphics: GraphicsContext,
    point: LayerPoint,
    target: RenderPassTarget,
    camera: ICamera,
    depth: HostDrawDepth,
    illumination = false,
    products?: FrameProducts,
    linear = false,
  ) {
    if (!b.drawing || this.callbacks.size === 0) return;
    const callback = this.callbacks.get(point);
    if (!callback || camera.disabled) return;
    const { call } = this;
    call.point = point;
    call.camera = camera;
    call.illumination = illumination;
    call.linear = linear;
    call.products = products;
    this.callback = callback;
    try {
      graphics.hostDraw(target, { viewport: camera.viewport, depth }, this.handOver);
    } finally {
      this.callback = undefined;
      call.camera = undefined as unknown as ICamera;
      call.products = undefined;
    }
  }
}
