/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { PixelData } from '@molstar/core/util/image';
import type { HostDrawTarget, OutsideTarget } from '@molstar/graphics/gl/context';
import { ReversedZeroToOne } from '@molstar/graphics/gl/depth-range';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Canvas3D } from './canvas3d.js';
import type { LayerDraw, LayerPoint } from './layers.js';
import {
  FrameProductKeys,
  type FrameProductEncoding,
  type FrameProductKey,
  type FrameProductKind,
} from './passes/products.js';

export type { HostDrawTarget, LayerPoint };

/**
 * A camera as a host draws with it: column-major matrices (as WebGL and WebGPU take them), the projections in the
 * context's clip depth (reversed: near at depth 1, far at 0; `[0, 1]` on WebGPU and on WebGL with `EXT_clip_control`,
 * else `[-1, 1]`, `clipDepth`), so that the host's depth compares with Mol*'s as written; the clip planes, the viewport
 * (pixels of the target, top-left origin)
 */
export interface CompositionCamera {
  readonly view: Float32Array;
  readonly projection: Float32Array;
  readonly projectionView: Float32Array;
  readonly near: number;
  readonly far: number;
  readonly viewport: { readonly x: number; readonly y: number; readonly width: number; readonly height: number };
  readonly orthographic: boolean;
  readonly clipDepth: 'zero-to-one' | 'minus-one-to-one';
}

/**
 * A product of a frame (`FrameProducts`) as the platform's texture: on the context (WebGL) or device (WebGPU) shared,
 * valid for the frame it belongs to (`frameId`), its storage while `generation` holds (`Canvas3D.productsChanged`)
 */
export interface CompositionProduct {
  readonly key: FrameProductKey;
  readonly texture: WebGLTexture | GPUTexture;
  readonly kind: FrameProductKind;
  readonly encoding: FrameProductEncoding;
  readonly frameId: number;
  readonly generation: number;
}

/** What a layer's callback draws with (`Canvas3DComposition.setLayer`), valid in the callback only */
export interface CompositionLayerDraw {
  readonly point: LayerPoint;
  /** the platform's handles of the target in the documented state (`WebGLHostDrawTarget`, `WebGPUHostDrawTarget`) */
  readonly target: HostDrawTarget;
  /** the camera drawn with: a sample's (jittered) under multi-sampling, an eye's in stereo */
  readonly camera: CompositionCamera;
  /** drawn under illumination (`afterOpaque` into its transparent layer, depth read-only) */
  readonly illumination: boolean;
  /** the target holds linear light (`LayerDraw.linear`): sRGB colours decoded before they are drawn */
  readonly linear: boolean;
  /** the frame's products drawn so far (`LayerDraw.products`) */
  product(key: FrameProductKey): CompositionProduct | undefined;
}

export type CompositionLayerCallback = (draw: CompositionLayerDraw) => void;

/**
 * Composition both ways with a host that knows WebGL or WebGPU and nothing of Mol*: every type here is the
 * platform's. Mol* on the host's context or device (`createContext(gl)`, `createWebGPUContext(device)`) or the host on
 * Mol*'s (`raw`)
 */
export interface Canvas3DComposition {
  /** the context or the device the frames draw with */
  readonly raw:
    | { readonly backend: 'webgl'; readonly gl: WebGLRenderingContext | WebGL2RenderingContext }
    | { readonly backend: 'webgpu'; readonly device: GPUDevice };
  /**
   * `callback` drawing at `point` of every frame (`LayerPoint`), none where undefined; a frame drawn with it next.
   * Called synchronously while the frame records: on WebGPU inside its frame scope, the host's commands on the given
   * encoder; on WebGL with the documented state, Mol*'s cache forgotten after
   */
  setLayer(point: LayerPoint, callback: CompositionLayerCallback | undefined): void;
  /**
   * Frames drawn into a texture or framebuffer of the host's (`GraphicsContext.wrapTarget`: on WebGL its size given),
   * the drawing buffer again where undefined. The target is Mol*'s until set again
   */
  setOutput(output: OutsideTarget | undefined): void;
  /** The last frame's products (`Canvas3D.products`) as the platform's textures, undefined before a frame */
  product(key: FrameProductKey): CompositionProduct | undefined;
  /**
   * After the host's calls on the shared context between frames: Mol*'s cached state forgotten (WebGL; nothing on
   * WebGPU). Not needed around layer callbacks
   */
  invalidateState(): void;
  /**
   * The last frame's image as an `ImageBitmap`, for a host on another context or device: of the drawing buffer a copy
   * taken now (call it in the task the frame drew in: `Canvas3D.frameDrawn`), of an output target read back (its
   * premultiplied colour made straight, as an image's). No depth
   * (`Canvas3D.queryDepth` answers points)
   */
  transfer(): Promise<ImageBitmap>;
  /** The layers removed, the output back to the drawing buffer */
  dispose(): void;
}

function toFloat32(out: Float32Array, m: ArrayLike<number>) {
  for (let i = 0; i < 16; ++i) out[i] = m[i];
  return out;
}

/** The composition interface of `canvas` (`Canvas3DComposition`); a module of its own, bundled only where composed */
export function createCanvas3DComposition(canvas: Canvas3D): Canvas3DComposition {
  const points = new Set<LayerPoint>();
  let wrapped: RenderTarget | undefined;

  // filled per call: no allocation per draw
  const camera = {
    view: new Float32Array(16),
    projection: new Float32Array(16),
    projectionView: new Float32Array(16),
    near: 0,
    far: 0,
    viewport: { x: 0, y: 0, width: 0, height: 0 },
    orthographic: false,
    clipDepth: 'zero-to-one' as CompositionCamera['clipDepth'],
  };
  const tmp = Mat4();
  let products: LayerDraw['products'];
  const toProduct = (key: FrameProductKey, from: LayerDraw['products']): CompositionProduct | undefined => {
    const p = from?.get(key);
    if (!p) return undefined;
    const texture = canvas.graphics.rawTexture(p.texture);
    if (!texture) return undefined;
    return { key, texture, kind: p.kind, encoding: p.encoding, frameId: p.frameId, generation: p.generation };
  };
  const call = {
    point: 'afterFrame' as LayerPoint,
    target: undefined as unknown as HostDrawTarget,
    camera,
    illumination: false,
    linear: false,
    product: (key: FrameProductKey) => toProduct(key, products),
  };

  const wrap = (callback: CompositionLayerCallback) => (draw: LayerDraw) => {
    const c = draw.camera;
    toFloat32(camera.view, c.view);
    const { depthRangeConversion } = canvas.graphics;
    toFloat32(camera.projection, depthRangeConversion.projection(tmp, c.projection));
    toFloat32(camera.projectionView, depthRangeConversion.projection(tmp, c.projectionView));
    camera.clipDepth = depthRangeConversion === ReversedZeroToOne ? 'zero-to-one' : 'minus-one-to-one';
    camera.near = c.near;
    camera.far = c.far;
    const v = c.viewport;
    camera.viewport.x = v.x;
    camera.viewport.y = v.y;
    camera.viewport.width = v.width;
    camera.viewport.height = v.height;
    camera.orthographic = c.state.mode === 'orthographic';
    call.point = draw.point;
    call.target = draw.target;
    call.illumination = draw.illumination;
    call.linear = draw.linear;
    products = draw.products;
    try {
      callback(call);
    } finally {
      products = undefined;
      call.target = undefined as unknown as HostDrawTarget;
    }
  };

  const setOutput = (output: OutsideTarget | undefined) => {
    // a wrapper of the previous context (the canvas back to the drawing buffer on a change): gone with it
    const previous = canvas.output === wrapped ? wrapped : undefined;
    wrapped = output ? canvas.graphics.wrapTarget(output) : undefined;
    canvas.setOutput(wrapped ?? 'drawing-buffer');
    // the wrapper only: the textures are the host's
    previous?.destroy();
  };

  return {
    get raw() {
      const g = canvas.graphics as { readonly gl?: WebGLRenderingContext; readonly device?: GPUDevice };
      return g.device
        ? { backend: 'webgpu' as const, device: g.device }
        : { backend: 'webgl' as const, gl: g.gl as WebGLRenderingContext | WebGL2RenderingContext };
    },
    setLayer: (point, callback) => {
      canvas.layers.set(point, callback ? wrap(callback) : undefined);
      if (callback) points.add(point);
      else points.delete(point);
      canvas.requestDraw();
    },
    setOutput,
    product: (key) => toProduct(key, canvas.products),
    invalidateState: () => canvas.graphics.invalidateState(),
    transfer: async () => {
      const { graphics } = canvas;
      const output = canvas.output;
      if (output === 'drawing-buffer') {
        const source = graphics.getCanvas();
        if (!source) throw new Error('transfer: the drawing buffer has no canvas (a headless context)');
        // the frame's commands submitted before the copy
        graphics.flush();
        return createImageBitmap(source);
      }
      const width = output.getWidth();
      const height = output.getHeight();
      const pixels = await graphics.readRenderTarget(output, 0, 0, width, height);
      // the renderer's colour is premultiplied, `ImageData`'s straight (a copy: the read may be the context's buffer)
      const straight = new Uint8Array(pixels);
      PixelData.divideByAlpha(PixelData.create(straight, width, height));
      return createImageBitmap(new ImageData(new Uint8ClampedArray(straight.buffer), width, height));
    },
    dispose: () => {
      for (const point of points) canvas.layers.set(point, undefined);
      points.clear();
      if (wrapped) setOutput(undefined);
      canvas.requestDraw();
    },
  };
}

export { FrameProductKeys };
export { LayerPoints } from './layers.js';
