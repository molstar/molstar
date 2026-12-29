/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { prepareOverlayCull } from '../passes/overlay.js';
import { createRenderBuilder, type PassBuilder } from '../passes/pass-builder.js';
import type { Renderer } from '@molstar/graphics/gl/renderer';
import { type Frame, createFrame } from '@molstar/graphics/gl/renderable';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import { spiral2d } from '@molstar/core/math/misc';
import { isTimingMode } from '@molstar/core/util/debug';
import type { Camera, ICamera } from '../camera.js';
import { StereoCamera } from '../camera/stereo.js';
import { cameraUnproject, Viewport } from '../camera/util.js';
import type { Helper } from './helper.js';
import {
  type AsyncPickData,
  AsyncPickStatus,
  checkAsyncPickingSupport,
  createAsyncPickData,
  createPickBuffers,
  type PickData,
  type PickResult,
  type PickOptions,
  type PickPass,
} from '../passes/pick.js';

/** What the pick pass drew at a point (`PickHelper.query`) */
export interface PickQueryHit {
  readonly id: PickingId;
  /** in the world (the camera's `scale` applied) */
  readonly position: Vec3;
  /** the view depth: the distance along the view direction of the point's camera (an eye's in stereo) */
  readonly depth: number;
}

/** The hits at a query's points, undefined where nothing; `'pending'` while read; undefined as a whole: no pick */
export type PickQueryResult = readonly (PickQueryHit | undefined)[] | 'pending' | undefined;

const tmpViewPosition = Vec3();

export class PickHelper {
  dirty = true;

  /**
   * The last render skipped draws (pipelines compiling, e.g. right after a restore or load): its read is not reported
   * (`'pending'`), the pick is rendered again when tracked work has settled since
   */
  private incomplete = false;
  private settledCount = 0;
  private renderSettledCount = 0;
  private readonly settledSub = this.graphics.resources.pending.settled.subscribe(() => {
    this.settledCount += 1;
  });

  private pickPadding: number;
  private buffers = createPickBuffers(this.graphics, this.pickPass);
  private viewport = Viewport();

  private pickRatio: number;
  private pickX: number;
  private pickY: number;
  private pickWidth: number;
  private pickHeight: number;
  private halfPickWidth: number;

  private spiral: [number, number][];

  setViewport(x: number, y: number, width: number, height: number) {
    Viewport.set(this.viewport, x, y, width, height);
    this.update();
  }

  setPickPadding(pickPadding: number) {
    if (this.pickPadding !== pickPadding) {
      this.pickPadding = pickPadding;
      this.update();
    }
  }

  private update() {
    const { x, y, width, height } = this.viewport;

    this.pickRatio = this.pickPass.pickRatio;
    this.pickX = Math.ceil(x * this.pickRatio);
    this.pickY = Math.ceil(y * this.pickRatio);

    const pickWidth = Math.floor(width * this.pickRatio);
    const pickHeight = Math.floor(height * this.pickRatio);

    if (pickWidth !== this.pickWidth || pickHeight !== this.pickHeight) {
      this.pickWidth = pickWidth;
      this.pickHeight = pickHeight;
      this.halfPickWidth = Math.floor(this.pickWidth / 2);

      this.buffers.setViewport(this.pickX, this.pickY, this.pickWidth, this.pickHeight);
    }

    this.spiral = spiral2d(Math.ceil(this.pickRatio * this.pickPadding));
    this.dirty = true;
  }

  private render(camera: Camera | StereoCamera, frame?: Frame) {
    this.plan(this.renderBuilder, camera, frame);
    // a page store's picks resolved before they are read (their slots' identity: `PickPass.resolvePaged`); its kernel
    // compiling, the pick incomplete (drawn again once work settled)
    if (!this.pickPass.resolvePaged(this.scene)) this.incomplete = true;
  }

  /** What `identify` draws before reading, see `PassBuilder` */
  plan(b: PassBuilder, camera: Camera | StereoCamera, frame?: Frame) {
    const timing = isTimingMode && b.drawing;
    if (timing) this.graphics.timer.group('PickHelper.render', { captureStats: true });
    const { stats } = this.graphics;
    const skippedDraws = stats.skippedDraws;
    const { pickX, pickY, pickWidth, pickHeight, halfPickWidth } = this;
    const { renderer, scene, helper } = this;

    // share one frame across both eyes (and with the caller's frame, e.g. Canvas3D's, when given, else its frame now:
    // a pick drawn again later) so a resting camera can reuse the main draw's cull instead of always recomputing
    const f = frame ?? this.getFrame?.() ?? createFrame();

    renderer.setTransparentBackground(false);
    if (b.drawing) {
      renderer.setDrawingBufferSize(pickWidth, pickHeight);
      // lines and points as wide as drawn (`ScreenHelper.pixelScale`: the scale the view is shown at)
      renderer.setPixelRatio(this.pickRatio * helper.screen.pixelScale, helper.screen.pixelRatio);
    }

    // the overlay picked but not drawn: no frame culled its objects for the camera (`OverlayPass.render` does where it
    // draws them), so they are before the eye's pick pass opens
    const { overlay } = helper;
    const cullsOverlay = b.drawing && overlay.isPicked && !overlay.isEnabled;

    if (StereoCamera.is(camera)) {
      if (b.drawing) renderer.setViewport(pickX, pickY, halfPickWidth, pickHeight);
      if (cullsOverlay) prepareOverlayCull(renderer, camera.left, helper, f);
      this.pickPass.render(b, renderer, camera.left, scene, helper, f);

      // preparing: the right eye draws as the left one
      if (b.drawing) {
        renderer.setViewport(pickX + halfPickWidth, pickY, pickWidth - halfPickWidth, pickHeight);
        if (cullsOverlay) prepareOverlayCull(renderer, camera.right, helper, f);
        this.pickPass.render(b, renderer, camera.right, scene, helper, f);
      }
    } else {
      if (b.drawing) renderer.setViewport(pickX, pickY, pickWidth, pickHeight);
      if (cullsOverlay) prepareOverlayCull(renderer, camera, helper, f);
      this.pickPass.render(b, renderer, camera, scene, helper, f);
    }

    if (b.drawing) {
      this.pickPass.lastOwner = this;
      this.dirty = false;
      this.incomplete = stats.skippedDraws !== skippedDraws;
      this.renderSettledCount = this.settledCount;
    }
    if (timing) this.graphics.timer.groupEnd('PickHelper.render');
  }

  /** Whether `identify` can read pick buffers */
  get supported() {
    return this.buffers.supported;
  }

  private identifyInternal(x: number, y: number, camera: Camera | StereoCamera): PickData | undefined {
    if (this.graphics.isContextLost) return;

    const { graphics, pickRatio } = this;
    if (graphics.isContextLost) return;

    // window pixels, top-left origin as the pointer coordinates
    x *= graphics.pixelRatio;
    y *= graphics.pixelRatio;

    const { viewport } = this;

    // check if within viewport
    if (x < viewport.x || y < viewport.y || x > viewport.x + viewport.width || y > viewport.y + viewport.height) return;

    const xv = x - viewport.x;
    const yv = y - viewport.y;

    const xp = Math.floor(xv * pickRatio);
    const yp = Math.floor(yv * pickRatio);

    const pickingId = this.buffers.getPickingId(xp, yp);
    if (pickingId === undefined) return;

    const z = this.buffers.getDepth(xp, yp);
    const position = Vec3.create(x, y, z);
    // the overlay's depth is of its own near and far planes (`OverlayCamera`)
    const { overlay, screen } = this.helper;
    const inOverlay = overlay.hasObject(pickingId.objectId);
    const unprojectWith = (c: ICamera) =>
      (inOverlay ? overlay.getCamera(c, screen.pixelRatio) : c).inverseProjectionView;
    if (StereoCamera.is(camera)) {
      const halfWidth = Math.floor(viewport.width / 2);
      if (x > viewport.x + halfWidth) {
        position[0] = viewport.x + (xv - halfWidth) * 2;
        cameraUnproject(position, position, viewport, unprojectWith(camera.right));
      } else {
        position[0] = viewport.x + xv * 2;
        cameraUnproject(position, position, viewport, unprojectWith(camera.left));
      }
    } else {
      cameraUnproject(position, position, viewport, unprojectWith(camera));
    }

    return { id: pickingId, position };
  }

  /** the hit at (x, y) exactly (window pixels, as `identify`), its view depth by the camera of its eye */
  private queryAt(x: number, y: number, camera: Camera | StereoCamera): PickQueryHit | undefined {
    const data = this.identifyInternal(x, y, camera);
    if (!data) return;
    let eye: ICamera = camera as Camera;
    if (StereoCamera.is(camera)) {
      const { viewport } = this;
      const right = x * this.graphics.pixelRatio > viewport.x + Math.floor(viewport.width / 2);
      eye = right ? camera.right : camera.left;
    }
    Vec3.transformMat4(tmpViewPosition, data.position, eye.view);
    return { id: data.id, position: data.position, depth: -tmpViewPosition[2] };
  }

  private queryPoints(points: readonly Vec2[], camera: Camera | StereoCamera) {
    return points.map((p) => this.queryAt(p[0], p[1], camera));
  }

  /**
   * The pick data at each of `points` (as `identify`'s, exactly there: no padding), with the view depth; one pick drawn
   * and read for all (`Canvas3D.queryIds`, `queryDepth`). Returns the result's poll: `'pending'` until read
   */
  query(points: readonly Vec2[], camera: Camera | StereoCamera, frame?: Frame): () => PickQueryResult {
    if (!this.buffers.supported) return () => undefined;
    this.prepare();
    const synchronous = this.buffers.synchronous;
    if (this.needsRender) {
      if (synchronous) {
        this.render(camera, frame);
        this.buffers.read();
      } else this.asyncRender(camera, frame);
    }
    return () => {
      if (this.disposed) return undefined;
      if (synchronous) {
        // drawn again where frames drew since (another camera): what the points show now
        if (this.needsRender) {
          this.render(camera);
          this.buffers.read();
        }
        return this.incomplete ? 'pending' : this.queryPoints(points, camera);
      }
      if (this.incomplete && this.settledCount !== this.renderSettledCount) this.asyncRender(camera);
      const status = this.buffers.check();
      if (status === AsyncPickStatus.Resolved) return this.incomplete ? 'pending' : this.queryPoints(points, camera);
      if (status === AsyncPickStatus.Failed) this.asyncRender(camera);
      return 'pending';
    };
  }

  private prepare() {
    if (this.pickRatio !== this.pickPass.pickRatio) {
      this.update();
    }
  }

  /** Whether the pick is drawn again: changed since its render, or that render was incomplete and work settled since */
  private get needsRender() {
    return (
      this.dirty ||
      // another view on the context drew the pick since
      this.pickPass.lastOwner !== this ||
      (this.incomplete && this.settledCount !== this.renderSettledCount)
    );
  }

  private getPickData(x: number, y: number, camera: Camera | StereoCamera): PickData | undefined {
    for (const d of this.spiral) {
      const pickData = this.identifyInternal(x + d[0], y + d[1], camera);
      if (pickData) return pickData;
    }
  }

  /**
   * The pick data at (x, y); without synchronous reads `'pending'` until the read started for the current scene and
   * camera has returned (see `asyncIdentify`)
   */
  identify(x: number, y: number, camera: Camera | StereoCamera, frame?: Frame): PickResult {
    if (!this.buffers.supported) return;
    this.prepare();

    if (this.needsRender) {
      if (isTimingMode) this.graphics.timer.group('PickHelper.identify');
      this.graphics.resources.finalizePrograms(['pick'], true);
      this.render(camera, frame);
      this.buffers.read();
      if (isTimingMode) this.graphics.timer.groupEnd('PickHelper.identify');
    }

    if (!this.buffers.synchronous) {
      const status = this.buffers.check();
      if (status === AsyncPickStatus.Pending) return 'pending';
      if (status === AsyncPickStatus.Failed) {
        // read again on the next call
        this.dirty = true;
        return 'pending';
      }
    }
    if (this.incomplete) return 'pending';
    return this.getPickData(x, y, camera);
  }

  asyncIdentify(x: number, y: number, camera: Camera | StereoCamera, frame?: Frame): AsyncPickData | undefined {
    if (!this.buffers.supported) return;
    this.prepare();

    if (this.needsRender) this.asyncRender(camera, frame);

    return createAsyncPickData(() => {
      // nothing once disposed (e.g. the graphics context changed), the scene may hold another context's renderables
      if (this.disposed) return undefined;
      // not when only `dirty` (frames drawn since the call): the read of the call is reported
      if (this.incomplete && this.settledCount !== this.renderSettledCount) this.asyncRender(camera);
      const status = this.buffers.check();
      if (status === AsyncPickStatus.Resolved) {
        return this.incomplete ? 'pending' : this.getPickData(x, y, camera);
      } else if (status === AsyncPickStatus.Failed) {
        // read again (slow under GPU load, e.g. illumination accumulating): a click must not resolve to nothing
        this.asyncRender(camera);
      }
      return 'pending';
    });
  }

  private asyncRender(camera: Camera | StereoCamera, frame?: Frame) {
    if (isTimingMode) this.graphics.timer.group('PickHelper.asyncIdentify');
    this.render(camera, frame);
    this.buffers.asyncRead();
    if (isTimingMode) this.graphics.timer.groupEnd('PickHelper.asyncIdentify');
  }

  /** Whether `identify` reads the pick data synchronously */
  get synchronous() {
    return this.buffers.synchronous;
  }

  private disposed = false;
  /** the canvas' frame now (`PickOptions.getFrame`) */
  private readonly getFrame: (() => Frame) | undefined;

  dispose() {
    this.disposed = true;
    this.settledSub.unsubscribe();
    this.buffers.dispose();
  }

  private readonly renderBuilder: PassBuilder;

  constructor(
    private graphics: GraphicsContext,
    private renderer: Renderer,
    private scene: Scene,
    private helper: Helper,
    private pickPass: PickPass,
    viewport: Viewport,
    options: PickOptions,
  ) {
    this.renderBuilder = createRenderBuilder(graphics);
    // before the viewport: it sets the spiral of pixels searched around the pick
    this.pickPadding = options.pickPadding;
    this.getFrame = options.getFrame;
    this.setViewport(viewport.x, viewport.y, viewport.width, viewport.height);

    if (!checkAsyncPickingSupport(this.buffers)) {
      this.asyncIdentify = (x, y, camera, frame) =>
        createAsyncPickData(() => (this.disposed ? undefined : this.identify(x, y, camera, frame)));
    }
  }
}
