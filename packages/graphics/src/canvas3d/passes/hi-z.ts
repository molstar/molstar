/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { BackLevels } from './back-levels.js';
import { FrameOccluder } from './frame-occluder.js';
import { getViewportRect, HiZLevels } from './hi-z-levels.js';
import { createRenderBuilder, type PassBuilder } from './pass-builder.js';
import {
  type HiZOccluderRenderable,
  createHiZOccluderRenderable,
  setHiZOccluderView,
} from '@molstar/graphics/gl/compute/hi-z';
import { type OccluderGrid, usesOccluderGrid } from '@molstar/graphics/gl/occluder-grid';
import type { ClipStorageValues } from '@molstar/graphics/gl/clip-storage';
import { projectSphere } from '@molstar/graphics/gl/project-sphere';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Texture } from '@molstar/graphics/gl/texture';
import { fasterLog2 as _fasterLog2 } from '@molstar/core/math/approx';
import type { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4, Vec4 } from '@molstar/core/math/linear-algebra';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { isDebugMode, isTimingMode } from '@molstar/core/util/debug';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { Camera, ICamera } from '../camera.js';
import { StereoCamera } from '../camera/stereo.js';
import { Viewport } from '../camera/util.js';
import type { DrawPass } from './draw.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { TextureReader } from '@molstar/graphics/gl/texture-reader';
import type { OcclusionPyramid } from '@molstar/graphics/gl/compute/cell-cull';

/**
 * Where a stereo camera's right eye begins, in [0, 1] of `viewport`'s width: both eyes enabled, side by side, each of
 * the whole height, together the viewport; undefined otherwise (XR's views laid out another way)
 */
export function getStereoSplit(camera: StereoCamera, viewport: Viewport) {
  const { left, right } = camera;
  if (left.disabled || right.disabled) return undefined;
  const l = left.viewport;
  const r = right.viewport;
  if (l.x !== viewport.x || r.x !== l.x + l.width || r.x + r.width !== viewport.x + viewport.width) return undefined;
  if (l.y !== viewport.y || r.y !== viewport.y || l.height !== viewport.height || r.height !== viewport.height) {
    return undefined;
  }
  return l.width / viewport.width;
}

// avoiding namespace lookup improved performance in Chrome (Aug 2020)
const v3transformMat4 = Vec3.transformMat4;
const fasterLog2 = _fasterLog2;

// depth is reversed: the near plane at depth 1, the far plane at 0
function perspectiveDepthToViewZ(depth: number, near: number, far: number) {
  return -(near * far) / (near + (far - near) * depth);
}

function orthographicDepthToViewZ(depth: number, near: number, far: number) {
  return depth * (far - near) - far;
}

function depthToViewZ(depth: number, near: number, far: number, projection: Mat4) {
  return projection[11] === -1 ? perspectiveDepthToViewZ(depth, near, far) : orthographicDepthToViewZ(depth, near, far);
}

export const HiZParams = {
  enabled: PD.Boolean(false, {
    description: 'Hierarchical Z-buffer occlusion culling. Needs asynchronous texture reads (WebGL2 or WebGPU).',
  }),
  maxFrameLag: PD.Numeric(
    10,
    { min: 1, max: 30, step: 1 },
    { description: 'Maximum number of frames to wait for Z-buffer data.' },
  ),
  minLevel: PD.Numeric(3, { min: 1, max: 10, step: 1 }),
  gpu: PD.Boolean(true, {
    description:
      "Occlusion culling on the GPU of the objects culled there (gpuCulling), against the previous frame's depth without reading it back; also with Hi-Z off.",
  }),
  twoPhase: PD.Boolean(true, {
    description:
      "GPU occlusion culling catching up within the frame: what the previous frame's depth left out is tested against the frame's depth so far and drawn where visible. Exact while the camera moves; off, what comes into view shows a frame late.",
  }),
  occluderGrid: PD.Boolean(true, {
    description:
      "Content with an occluder grid (particles' densities) hides what is behind it also through the gaps between its molecules, by an estimate, and illumination takes from it how crowded hidden space is. Off, only what is drawn hides: exact, and slower for crowded content. WebGPU.",
  }),
  occluderOpticalDepth: PD.Numeric(
    5,
    { min: 1, max: 20, step: 1 },
    {
      label: 'Occluder Optical Depth',
      description:
        "Where content with an occluder grid (particles' densities) hides what is behind it, by the light passing: 37% at 1, 5% at 3, 0.1% at 7. Lower culls more behind thin content (faster, sometimes a gap), higher only behind dense. WebGPU.",
    },
  ),
};
export type HiZProps = PD.Values<typeof HiZParams>;

export class HiZPass {
  private readonly viewport = Viewport();

  private near = 0;
  private far = 0;
  private readonly view = Mat4();
  private readonly projection = Mat4();

  private nextNear = 0;
  private nextFar = 0;
  private readonly nextView = Mat4();
  private readonly nextProjection = Mat4();

  /** the camera of the levels being built and of those last built (`gpuPyramid`) */
  private buildNear = 0;
  private buildFar = 0;
  private readonly buildView = Mat4();
  private readonly buildProjection = Mat4();
  /** the second view of the levels being built (`OcclusionPyramid.second`): its split 1 without one */
  private buildSplit = 1;
  private readonly buildSecondView = Mat4();
  private readonly buildSecondProjection = Mat4();
  private pyramid?: OcclusionPyramid;
  /** the builds of `pyramid` so far (`OcclusionPyramid.version`) */
  private pyramidVersion = 0;
  /** what is shown now (`setShown`), as the levels being read back were built, and those the CPU test reads */
  private shown = 0;
  private nextShown = 0;
  private testedShown = 0;

  private readonly aabb = Vec4();
  private readonly vp = Vec3();

  private readonly levels: HiZLevels;
  /** those of the farthest back faces (`planBacks`), made with the first */
  private backs?: BackLevels;
  private readonly reader: TextureReader<Float32Array>;
  private readonly renderBuilder: PassBuilder;
  private readonly supported: boolean;

  /** whether a read of `tex` was started and is pending */
  private reading = false;
  /** whether objects are culled on the GPU (`setGpuCulling`): the levels built for them also with Hi-Z off */
  private gpuCulling = false;
  private buffer = new Float32Array(0);
  private frameLag = 0;
  private ready = false;
  /** the last frame was culled by the CPU test against levels of something else than it shows (`noteCulled`) */
  private isCulledByOthers = false;
  private catchUp = false;

  readonly props: HiZProps;

  getByteCount() {
    if (!this.supported) return 0;
    return this.levels.getByteCount() + this.reader.getByteCount() + (this.backs?.getByteCount() ?? 0);
  }

  clear() {
    if (!this.supported) return;

    this.reader.reset();
    this.reading = false;
    this.frameLag = 0;
    this.ready = false;
    this.pyramid = undefined;
    if (this.backs) this.backs.pyramid = undefined;

    if (this.debug) {
      this.debug.rect.style.display = 'none';
      this.debug.container.style.display = 'none';
    }
  }

  /**
   * `complete`: no draw of the frame's depth skipped (e.g. a pipeline compiling): built also while other work is pending
   * (a readback: a pick, the CPU test's own), else only once nothing is; `read`: for the CPU test as well (`enabled`).
   * A stereo camera's eyes side by side over the viewport: one pyramid of both (`OcclusionPyramid.second`), for the
   * tests on the GPU only (not read); other layouts of its eyes build none
   */
  render(camera: Camera | StereoCamera, complete = false, read = true) {
    // unsupported (e.g. WebGL1: no float targets or asynchronous reads): no reader, nothing to build
    if (!this.supported) return;
    if (!read) {
      // the CPU test's levels (read back) of an earlier frame no more: frames of levels not read (stereo's eyes,
      // illumination) test nothing on the CPU, and the next frame that does (stereo or illumination off) none until
      // its own are read
      this.reader.reset();
      this.reading = false;
      this.frameLag = 0;
      this.ready = false;
    }
    this.plan(this.renderBuilder, camera, this.props, this.gpuCulling, complete, read);
  }

  /**
   * The levels of the opaque depth drawn so far with `camera`, planned within the draw pass (`b`), for the second phase
   * of GPU culling (`RenderContext.occlusion`); undefined where not built (a draw of the depth skipped, `gpu` off). The
   * pass builds them again after the frame, of its whole depth: the next frame's and the CPU test's
   */
  planFrame(b: PassBuilder, camera: ICamera, complete: boolean): OcclusionPyramid | undefined {
    if (!complete || !this.props.gpu) return undefined;
    const last = this.pyramid;
    this.plan(b, camera, this.props, true, true, false);
    return this.pyramid === last ? undefined : this.pyramid;
  }

  /**
   * The levels of the farthest back faces drawn so far with `camera` into `packedDepth` (illumination's thickness,
   * `RenderContext.backOcclusion`), as `planFrame`'s: what lies wholly before them is hidden from behind. The
   * next frame's first phase tests against them too (`backPyramid`): of the first phase's backs alone, those the second
   * finds pass it by themselves. Only where objects are culled on the GPU
   */
  planBacks(b: PassBuilder, camera: ICamera, packedDepth: Texture, complete: boolean): OcclusionPyramid | undefined {
    if (!complete || !this.supported || !this.props.gpu || !this.graphics.compute) return undefined;
    if (this.levels.all.length <= this.props.minLevel) return undefined;
    this.backs ??= new BackLevels(this.graphics, packedDepth);
    return this.backs.plan(b, camera, this.viewport, this.props.minLevel, packedDepth);
  }

  /** The levels `planBacks` last built */
  get backPyramid(): OcclusionPyramid | undefined {
    return this.props.gpu ? this.backs?.pyramid : undefined;
  }

  /**
   * What is shown now, by its number (`OcclusionPyramid.now`), of the levels built from here on. Levels built before
   * stay, those of something else: what is tested against them is tested again (`createCulledAgainst`), not in the
   * meantime drawn with nothing hidden (`clear`), as each frame of a drag or a trajectory would be
   */
  setShown(shown: number) {
    if (shown === this.shown) return;
    this.shown = shown;
    if (this.pyramid) this.pyramid = { ...this.pyramid, now: shown, isSettled: false };
  }

  private occluder?: FrameOccluder;
  private occluderRenderable?: HiZOccluderRenderable;

  /**
   * What the frame's content hides (`OccluderGrid`, a visible object's): the first level primed from it, a texel's
   * depth the nearer of the drawn depth's and where its ray through the grid reaches the occlusion's threshold
   * (`HiZProps.occluderOpticalDepth`), so the levels hold through the gaps between molecules. `clip`: the clip values of
   * the grid's object (a drag's moved cut too, its uniforms the same frame). `range`: the distances from the camera
   * plane its content is drawn at (`getOccluderRange`), all by default. WebGPU, and not with `HiZProps.occluderGrid`
   * off; none: as drawn
   */
  setOccluder(
    grid: OccluderGrid | undefined,
    clip?: ClipStorageValues,
    range: readonly [near: number, far: number] = [0, Infinity],
  ) {
    // WebGPU's program primes the level (WebGL's builds it plain: no grid uploaded there)
    const isUsed = !!grid && this.supported && this.props.occluderGrid && usesOccluderGrid(this.graphics);
    if (isUsed) this.occluder ??= new FrameOccluder(this.graphics);
    this.occluder?.set(isUsed ? { grid, clip, range } : undefined);
  }

  /** What `setOccluder` set, none where none is used: illumination reads the same grid (`RenderContext.occluder`) */
  get frameOccluder(): FrameOccluder | undefined {
    return this.occluder?.current && this.occluder;
  }

  /** the renderable of the first level primed by `occluder`, its grid uploaded */
  private getOccluderRenderable(occluder: FrameOccluder) {
    const grid = occluder.load();
    this.occluderRenderable ??= createHiZOccluderRenderable(this.graphics, this.drawPass.depthTextureOpaque, grid);
    ValueCell.updateIfChanged(this.occluderRenderable.values.uOpticalDepth, this.props.occluderOpticalDepth);
    return this.occluderRenderable;
  }

  /** Whether objects are culled on the GPU this frame (`Renderer.gpuCulledCount`), see `gpu` */
  setGpuCulling(value: boolean) {
    this.gpuCulling = value;
  }

  /** Built: for the CPU test (`enabled`), or for the GPU's alone (`gpu` with objects culled there) */
  private get active() {
    return this.isActive(this.props, this.gpuCulling);
  }

  private isActive(props: HiZProps, gpuCulling: boolean) {
    return this.supported && (props.enabled || (props.gpu && gpuCulling));
  }

  /**
   * What `render` draws, see `PassBuilder`; preparing covers the first level (from the scene depth) and one of the
   * following ones (each from the level before), and keeps the reading state. `props` and `gpuCulling` other than
   * the pass's for preparing what a canvas is not drawing yet (`Canvas3D.prepare`, `precompile`: objects culled on
   * the GPU before any is drawn)
   */
  plan(
    b: PassBuilder,
    camera: ICamera | StereoCamera,
    props: HiZProps = this.props,
    gpuCulling = this.gpuCulling,
    complete = false,
    /** the CPU test's read of these levels: not of a frame's depth so far (`planFrame`) */
    read = true,
  ) {
    if (!this.isActive(props, gpuCulling)) return;
    // no viewport yet (`setViewport`): no levels to build or read
    if (this.levels.all.length <= this.props.minLevel) return;
    const { pending } = this.graphics.resources;
    if (b.drawing) {
      // draws are skipped while work is pending (e.g. a pipeline compiling), levels missing them would occlude
      // everything; a depth known complete is built also while other work is (a readback)
      if (!complete && !pending.isReady()) return;
      const stereo = camera instanceof StereoCamera;
      const split = stereo ? getStereoSplit(camera, this.viewport) : 1;
      if (split === undefined) {
        this.clear();
        return;
      }
      // built every frame for the tests on the GPU (`gpuPyramid`), also while the last read for the CPU test is pending
      const first = stereo ? camera.left : camera;
      this.buildNear = first.near;
      this.buildFar = first.far;
      Mat4.copy(this.buildView, first.view);
      Mat4.copy(this.buildProjection, first.projection);
      this.buildSplit = split;
      if (stereo) {
        Mat4.copy(this.buildSecondView, camera.right.view);
        Mat4.copy(this.buildSecondProjection, camera.right.projection);
        // the CPU test reads one view's levels
        read = false;
      }
    }

    const { graphics } = this;
    const timing = isTimingMode && b.drawing;
    if (timing) graphics.timer.group('hi-Z');

    const trackedCount = pending.trackedCount;

    // the first level primed from the occluder grid where there is one (one view: not a stereo pair's)
    const { frameOccluder } = this;
    const occluder = frameOccluder && this.buildSplit >= 1 ? this.getOccluderRenderable(frameOccluder) : undefined;
    if (occluder) {
      const o = occluder.values;
      setHiZOccluderView(o, this.buildView, this.buildProjection);
      const rect = getViewportRect(o.uViewportRect.ref.value, this.viewport, graphics.getDrawingBufferSize());
      ValueCell.update(o.uViewportRect, rect);
    }
    this.levels.draw(b, this.viewport, this.drawPass.depthTextureOpaque, occluder);

    //

    if (b.drawing && pending.trackedCount === trackedCount) {
      const { width, height } = this.viewport;
      const last = this.pyramid?.second;
      const second =
        this.buildSplit < 1
          ? {
              view: Mat4.copy(last?.view ?? Mat4(), this.buildSecondView),
              projection: Mat4.copy(last?.projection ?? Mat4(), this.buildSecondProjection),
              split: this.buildSplit,
            }
          : undefined;
      this.pyramid = {
        texture: this.levels.texture,
        levelCount: this.levels.all.length,
        minLevel: this.props.minLevel,
        width,
        height,
        view: Mat4.copy(this.pyramid?.view ?? Mat4(), this.buildView),
        projection: Mat4.copy(this.pyramid?.projection ?? Mat4(), this.buildProjection),
        near: this.buildNear,
        far: this.buildFar,
        second,
        version: ++this.pyramidVersion,
        now: this.shown,
        of: this.shown,
        isSettled: this.pyramid?.of === this.shown,
      };
      if (read && this.props.enabled && !this.reading) {
        // the CPU test reads these levels with this camera once read back (`tick`)
        this.nextNear = this.buildNear;
        this.nextFar = this.buildFar;
        Mat4.copy(this.nextView, this.buildView);
        Mat4.copy(this.nextProjection, this.buildProjection);
        this.nextShown = this.shown;
        const { texture } = this.levels;
        this.reader.start([texture], 0, 0, texture.getWidth(), texture.getHeight());
        this.reading = true;
        this.frameLag = 0;
      }
    }

    if (timing) graphics.timer.groupEnd('hi-Z');
  }

  /**
   * The occlusion test for the renderer (`Renderer.setOcclusionTest`), null while Hi-Z is off or unsupported: no test
   * then, so that what culling read stays unchanged (e.g. draw lists replay without planning)
   */
  get occlusionTest() {
    return this.supported && this.props.enabled ? this.isOccluded : null;
  }

  /** The levels last built, for tests on the GPU (`OcclusionPyramid`): undefined while not built (see `active`) */
  get gpuPyramid(): OcclusionPyramid | undefined {
    return this.active ? this.pyramid : undefined;
  }

  /** A readback under way: `tick` polls it. */
  get isPending() {
    return this.supported && this.props.enabled && this.reading;
  }

  tick() {
    if (!this.supported || !this.props.enabled || !this.reading) return;

    const status = this.reader.check([this.buffer]);
    if (status === 'failed' || (status === 'pending' && this.frameLag >= this.props.maxFrameLag)) {
      // console.log(`failed to get buffer data after ${this.frameLag + 1} frames`);
      this.reader.reset();
      this.reading = false;
      this.frameLag = 0;
      this.ready = false;
    } else if (status === 'pending') {
      this.frameLag += 1;
      // console.log(`waiting for buffer data for ${this.frameLag} frames`);
    } else {
      // console.log(`got buffer data after ${this.frameLag + 1} frames`);
      this.reading = false;
      this.frameLag = 0;
      this.ready = true;

      // if (isDebugMode) {
      //     const p = PixelData.flipY(PixelData.create(this.buffer.slice(), this.levels.texture.getWidth(), this.levels.texture.getHeight()));
      //     printTextureImage(p, { scale: MinLevel, id: 'hiz', useCanvas: true, pixelated: true });
      // }

      this.near = this.nextNear;
      this.far = this.nextFar;
      Mat4.copy(this.view, this.nextView);
      Mat4.copy(this.projection, this.nextProjection);
      this.testedShown = this.nextShown;
    }
    if (this.reading) return;
    // the last frame culled by the levels of others: drawn again with these, by none where they failed to arrive
    this.catchUp ||= this.isCulledByOthers;
    this.isCulledByOthers = false;
  }

  /**
   * After a frame culled by the CPU test (`occlusionTest`): whether its levels were of something else than it shows
   * (`setShown`). They lag behind (read back a frame or more later, no second phase), so what came into view is missing
   * in it; with the camera stopped no other frame draws that, so the next levels to arrive draw one (`takeCatchUp`):
   * that frame's own, or first those of one before it, their read under way as it was drawn
   */
  noteCulled() {
    this.isCulledByOthers = !!this.occlusionTest && this.ready && this.testedShown !== this.shown;
  }

  /** whether a frame is to be drawn again with the levels that arrived (`noteCulled`); taken once */
  takeCatchUp() {
    const value = this.catchUp;
    this.catchUp = false;
    return value;
  }

  private transform(s: Sphere3D) {
    const { view, vp } = this;
    v3transformMat4(vp, s.center, view);
    const r = s.radius * 1.2 + 1.52;
    return { vp, r };
  }

  private project(vp: Vec3, r: number) {
    const { projection, aabb, viewport } = this;
    projectSphere(aabb, vp, r, projection);
    const w = aabb[2] - aabb[0];
    const h = aabb[3] - aabb[1];
    const pr = Math.max(w * viewport.width, h * viewport.height);
    const lod = Math.ceil(fasterLog2(pr / 2));
    return { aabb, w, h, pr, lod };
  }

  isOccluded = (s: Sphere3D) => {
    if (!this.supported || !this.props.enabled || !this.ready) return false;

    const { vp, r } = this.transform(s);
    const { near, far, projection } = this;

    const z = vp[2] + r;
    if (-z < near) return false;

    const projected = this.project(vp, r);
    const { aabb } = projected;
    // below the lowest level kept, tested there (its texels larger: as conservative)
    let lod = Math.max(projected.lod, this.props.minLevel);

    // the texels the rectangle covers (rows top to bottom, as the rectangle's y): at most two per axis, a level up
    // where it straddles three (its size up to two texels at the level of its size); the 2x2 texels around its
    // center miss a side where it is off the texel's center
    let ts = 0;
    let x0 = 0;
    let x1 = 0;
    let y0 = 0;
    let y1 = 0;
    for (; ; ++lod) {
      if (lod >= this.levels.all.length) return false;
      ts = this.levels.all[lod].size[0];
      x0 = Math.floor(aabb[0] * ts);
      x1 = Math.floor(aabb[2] * ts);
      y0 = Math.floor(aabb[1] * ts);
      y1 = Math.floor(aabb[3] * ts);
      if (x1 - x0 <= 1 && y1 - y0 <= 1) break;
    }
    if (x0 < 0 || y0 < 0 || x1 >= ts || y1 >= ts) return false;
    const { offset } = this.levels.all[lod];

    // the levels side by side at the top of the texture
    const dw = this.levels.texture.getWidth();
    const { buffer } = this;
    for (const y of [y0, y1]) {
      for (const x of [x0, x1]) {
        if (z > depthToViewZ(buffer[y * dw + x + offset], near, far, projection)) return false;
      }
    }
    return true;
  };

  setViewport(x: number, y: number, width: number, height: number) {
    if (!this.supported) return;

    // Avoid setting dimensions to 0x0 because it causes "empty textures are not allowed" error.
    width = Math.max(width, 2);
    height = Math.max(height, 2);

    Viewport.set(this.viewport, x, y, width, height);
    if (!this.levels.define(width, height, this.props.minLevel)) return;

    const { texture } = this.levels;
    this.buffer = new Float32Array(texture.getWidth() * texture.getHeight());
    this.clear();
  }

  setProps(props: Partial<HiZProps>) {
    if (!this.supported) return;

    if (this.props.minLevel !== props.minLevel) {
      Object.assign(this.props, props);
      const { x, y, width, height } = this.viewport;
      this.setViewport(x, y, width, height);
    } else {
      Object.assign(this.props, props);
      if (!this.props.enabled) this.clear();
    }
  }

  //

  private debug?: {
    container: HTMLDivElement;
    canvas: HTMLCanvasElement;
    ctx: CanvasRenderingContext2D;
    rect: HTMLDivElement;
  };

  private initDebug(element: HTMLElement) {
    if (!element.parentElement) return;

    const container = document.createElement('div');
    Object.assign(container.style, {
      display: 'block',
      position: 'absolute',
      pointerEvents: 'none',
    });
    element.parentElement.appendChild(container);

    const canvas = document.createElement('canvas');
    const ctx = canvas.getContext('2d');
    if (!ctx) throw new Error('Could not create canvas 2d context');
    Object.assign(canvas.style, {
      width: '100%',
      height: '100%',
      imageRendering: 'pixelated',
      position: 'relative',
      pointerEvents: 'none',
    });
    container.appendChild(canvas);

    const rect = document.createElement('div');
    Object.assign(rect.style, {
      display: 'none',
      position: 'absolute',
      pointerEvents: 'none',
    });
    element.parentElement.appendChild(rect);

    this.debug = { container, canvas, ctx, rect };
  }

  private canDebug(debug: HiZPass['debug']): debug is NonNullable<HiZPass['debug']> {
    return this.supported && this.props.enabled && this.ready && !!this.debug;
  }

  private showRect(p: Vec4, occluded: boolean) {
    if (!this.canDebug(this.debug)) return;

    const { pixelRatio } = this.graphics;
    const {
      viewport: { x, y, width, height },
    } = this;
    const minx = (p[0] * width + x) / pixelRatio;
    const miny = (p[1] * height + y) / pixelRatio;
    const maxx = (p[2] * width + x) / pixelRatio;
    const maxy = (p[3] * height + y) / pixelRatio;

    Object.assign(this.debug.rect.style, {
      border: occluded ? 'solid red' : 'solid green',
      display: 'block',
      left: `${minx}px`,
      top: `${miny}px`,
      width: `${maxx - minx}px`,
      height: `${maxy - miny}px`,
    });
  }

  private showBuffer(lod: number) {
    if (!this.canDebug(this.debug)) return;
    if (lod >= this.levels.all.length || lod < this.props.minLevel) {
      this.debug.container.style.display = 'none';
      return;
    }

    const {
      offset,
      size: [tw, th],
    } = this.levels.all[lod];
    const dw = this.levels.texture.getWidth();

    const data = new Uint8ClampedArray(tw * th * 4);
    data.fill(255);
    for (let y = 0; y < th; ++y) {
      for (let x = 0; x < tw; ++x) {
        const i = y * tw + x;
        const v = this.buffer[y * dw + x + offset] * 255;
        data[i * 4 + 0] = v;
        data[i * 4 + 3] = 255 - v;
      }
    }
    const imageData = new ImageData(data, tw, th);

    this.debug.canvas.width = imageData.width;
    this.debug.canvas.height = imageData.height;
    this.debug.ctx.putImageData(imageData, 0, 0);

    const {
      viewport: { x, y, width, height },
      graphics: { pixelRatio },
    } = this;
    Object.assign(this.debug.container.style, {
      display: 'block',
      top: `${y / pixelRatio}px`,
      left: `${x / pixelRatio}px`,
      width: `${width / pixelRatio}px`,
      height: `${height / pixelRatio}px`,
    });
  }

  debugOcclusion(s: Sphere3D | undefined) {
    if (!this.canDebug(this.debug)) return;

    if (!s) {
      this.debug.rect.style.display = 'none';
      this.debug.container.style.display = 'none';
      return;
    }

    const occluded = this.isOccluded(s);
    const { vp, r } = this.transform(s);
    const { aabb, lod } = this.project(vp, r);

    this.showRect(aabb, occluded);
    this.showBuffer(lod);
  }

  //

  dispose() {
    if (!this.supported) return;

    this.clear();

    this.reader.dispose();
    this.levels.destroy();
    this.backs?.destroy();
    this.occluderRenderable?.dispose();
    this.occluder?.dispose();
  }

  constructor(
    private graphics: GraphicsContext,
    private drawPass: DrawPass,
    canvas: HTMLCanvasElement | undefined,
    props: Partial<HiZProps>,
  ) {
    this.renderBuilder = createRenderBuilder(graphics);
    this.props = { ...PD.getDefaultValues(HiZParams), ...props };

    if (!graphics.capabilities.floatRenderTarget) {
      if (isDebugMode) console.log('Missing float render targets required for "Hi-Z"');
      this.supported = false;
      return;
    }
    const reader = graphics.createTextureReader({ format: 'r32f' });
    if (!reader.asynchronous) {
      if (isDebugMode) console.log('Missing asynchronous texture reads (WebGL2) required for "Hi-Z"');
      reader.dispose();
      this.supported = false;
      return;
    }

    this.supported = true;
    this.reader = reader;
    this.levels = new HiZLevels(graphics, this.drawPass.depthTextureOpaque);

    if (isDebugMode && canvas) {
      this.initDebug(canvas);
    }
  }
}
