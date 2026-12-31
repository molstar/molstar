/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { Viewport } from '@molstar/core/util/viewport';
import type { RenderCamera } from '@molstar/graphics/gl/camera';

/**
 * The size of a target at `scale` (a power of two, `ImageTiles.reducedScale`) of one of `size` pixels: `ceil(size ·
 * scale)` texels, each exactly `1 / scale` pixels, the last in part, so that a tile's texels are the whole frame's
 */
export function reducedSize(size: number, scale: number) {
  return Math.max(1, Math.ceil(size * scale));
}

/**
 * A camera's view drawn at `scale` of its resolution into a target of `reducedSize` texels a side, by a rasterizing
 * pass (the direct volumes', the clip ghost's): the texels from the target's first (its bottom-left on WebGL, its
 * top-left on WebGPU) the frame's. The viewport is rounded out to whole texels, never past the target
 * (`targetViewport`), and the projection maps the camera's viewport onto `scale` of it exactly: a scale and a shift in
 * clip space (a viewport's size is whole texels on WebGL). Everything else is the camera's
 */
export class ReducedCamera implements RenderCamera {
  private camera!: RenderCamera;
  readonly projection = Mat4();
  readonly projectionView = Mat4();
  /** the viewport in the target's texels, from its top-left (as `Renderer.setViewport` takes it) */
  readonly targetViewport = Viewport();
  /** the scale the renderer's frame rect counts in (`RenderCamera.targetScale`) */
  targetScale = 1;
  private readonly clip = Mat4.identity();

  get viewport() {
    return this.camera.viewport;
  }
  get view() {
    return this.camera.view;
  }
  get near() {
    return this.camera.near;
  }
  get far() {
    return this.camera.far;
  }
  get fogNear() {
    return this.camera.fogNear;
  }
  get fogFar() {
    return this.camera.fogFar;
  }
  get headRotation() {
    return this.camera.headRotation;
  }
  get viewEye() {
    return this.camera.viewEye;
  }
  get scale() {
    return this.camera.scale;
  }
  get state() {
    return this.camera.state;
  }
  get viewOffset() {
    return this.camera.viewOffset;
  }
  get cullView() {
    return this.camera.cullView;
  }
  get fullProjection() {
    return this.camera.projection;
  }
  get layerScale() {
    return this.camera.layerScale;
  }
  get crop() {
    return this.camera.crop;
  }

  /**
   * `camera` at `scale`, drawn into a target of `targetWidth` × `targetHeight` texels reduced from one of `height`
   * pixels; `fromBottom`: the targets' texels from their bottom-left (WebGL)
   */
  set(
    camera: RenderCamera,
    scale: number,
    height: number,
    targetWidth: number,
    targetHeight: number,
    fromBottom: boolean,
  ) {
    this.camera = camera;
    this.targetScale = scale;
    const { x, y, width: w, height: h } = camera.viewport;
    // the viewport's rows in the target's order (from its bottom on WebGL)
    const yr = fromBottom ? height - y - h : y;
    const x0 = Math.min(Math.floor(x * scale), targetWidth - 1);
    const y0 = Math.min(Math.floor(yr * scale), targetHeight - 1);
    const x1 = Math.max(x0 + 1, Math.min(Math.ceil((x + w) * scale), targetWidth));
    const y1 = Math.max(y0 + 1, Math.min(Math.ceil((yr + h) * scale), targetHeight));
    Viewport.set(this.targetViewport, x0, fromBottom ? targetHeight - y1 : y0, x1 - x0, y1 - y0);

    // a clip-space x (y) of the camera's viewport [-1, 1] is texels [x·s, (x + w)·s], the target's viewport's
    // [x0, x1]; y up is the target's rows down on WebGPU
    const sx = x1 - x0;
    const sy = y1 - y0;
    const m = this.clip;
    m[0] = (w * scale) / sx;
    m[5] = (h * scale) / sy;
    m[12] = (2 * x * scale + w * scale - x0 - x1) / sx;
    m[13] = ((fromBottom ? 1 : -1) * (2 * yr * scale + h * scale - y0 - y1)) / sy;
    Mat4.mul(this.projection, m, camera.projection);
    Mat4.mul(this.projectionView, m, camera.projectionView);
    return this;
  }
}
