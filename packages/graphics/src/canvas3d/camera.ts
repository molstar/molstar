/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { Viewport, cameraProject, cameraUnproject } from './camera/util.js';
import { getClipRange } from './camera/clip-range.js';
import { CameraTransitionManager, type CameraTransitionOptions } from './camera/transition.js';
import { BehaviorSubject, Subject } from 'rxjs';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { CullView } from '../gl/camera.js';
import { assertUnreachable } from '@molstar/core/util/type-helpers';
import type { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import type { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { EPSILON } from '@molstar/core/math/linear-algebra/3d/common';
import { Euler } from '@molstar/core/math/linear-algebra/3d/euler';

export type { ICamera };

interface ICamera {
  readonly viewport: Viewport;
  readonly view: Mat4;
  readonly projection: Mat4;
  readonly projectionView: Mat4;
  readonly inverseProjectionView: Mat4;
  readonly state: Readonly<Camera.Snapshot>;
  readonly viewOffset: Camera.ViewOffset;
  /** where the viewport is a cropped part of a larger frame (`Camera.Crop`); none is the viewport as the frame */
  readonly crop?: Camera.Crop;
  readonly far: number;
  readonly near: number;
  readonly fogFar: number;
  readonly fogNear: number;
  readonly headRotation: Mat4;
  readonly viewEye: Mat4;
  readonly isAsymmetricProjection: boolean;

  readonly forceFull: boolean;
  readonly scale: number;
  readonly minTargetDistance: number;
  /** `RenderCamera.layerScale` */
  readonly layerScale?: number;
  /** `RenderCamera.levelPlane` */
  readonly levelPlane?: Plane3D;
  /** `RenderCamera.cullView` */
  readonly cullView?: CullView;

  readonly disabled: boolean;
}

const tmpClip = Vec4();
const tmpForward = Vec3();
const tmpRight = Vec3();
const tmpUp = Vec3();
const tmpBack = Vec3();
const tmpDelta = Vec3();
const tmpRotMat = Mat4.identity();

export class Camera implements ICamera {
  readonly view: Mat4 = Mat4.identity();
  readonly projection: Mat4 = Mat4.identity();
  readonly projectionView: Mat4 = Mat4.identity();
  readonly inverseProjectionView: Mat4 = Mat4.identity();
  readonly headRotation: Mat4 = Mat4.zero();
  readonly viewEye: Mat4 = Mat4.zero();
  readonly isAsymmetricProjection = false;

  readonly viewport: Viewport;
  readonly state: Readonly<Camera.Snapshot> = Camera.createDefaultSnapshot();
  readonly viewOffset = Camera.ViewOffset();
  readonly crop = Camera.Crop();
  /** the views drawn together culled as one (`RenderCamera.cullView`): a frame's jittered samples (`setJitter`) */
  cullView: CullView | undefined = undefined;

  readonly disabled = false as const;

  near = 1;
  far = 10000;
  fogNear = 5000;
  fogFar = 10000;
  zoom = 1;

  forceFull = false;
  scale = 1;
  minTargetDistance = 0;
  /** the canvas's for an image's camera or a ray's (`RenderCamera.layerScale`), none: its own */
  layerScale: number | undefined = undefined;
  /** the canvas's for a ray's camera (`RenderCamera.levelPlane`), none: its own */
  levelPlane: Plane3D | undefined = undefined;

  private _fixedClip: { near: number; far: number } | undefined = undefined;
  /** The near and far planes as set (`setFixedClip`), undefined where fitted to the scene */
  get fixedClip(): Readonly<{ near: number; far: number }> | undefined {
    return this._fixedClip;
  }
  /**
   * Fixes the near and far planes (world units) instead of fitting them to the scene each update (`updateClip`): the
   * depths of frames then compare raw across frames and with a host's drawn with the same planes; undefined fits them
   * again. Takes effect at the next update (a frame); `far` above `near`
   */
  setFixedClip(clip: { near: number; far: number } | undefined) {
    if (clip && !(clip.near > 0 && clip.far > clip.near)) {
      throw new Error(`fixed clip planes need 0 < near < far, got ${clip.near} and ${clip.far}`);
    }
    const c = this._fixedClip;
    if (c === clip || (c && clip && c.near === clip.near && c.far === clip.far)) return;
    this._fixedClip = clip ? { near: clip.near, far: clip.far } : undefined;
    // wakes an idle canvas; no snapshot field changed
    this.stateChanged.next({});
  }

  readonly transition: CameraTransitionManager = new CameraTransitionManager(this);
  readonly stateChanged = new BehaviorSubject<Partial<Camera.Snapshot>>(this.state);
  /** Fires whenever update() produces a changed view/projection (covers all mutations, including direct ones from controls), not a sample's jitter (`updateOffset`). */
  readonly changed = new Subject<void>();

  /**
   * How often the camera was put somewhere on purpose (`controls.md §1`): a view set (`setState`), a person's input
   * (`placed`); never the frames of what runs on, a spin or a rock (`CameraTransitionOptions.runsOn`)
   */
  get placements() {
    return this._placements;
  }
  private _placements = 0;
  /** A person's input moved it: the controls write the position in place, from where a move under way has come to */
  placed() {
    this.transition.stop();
    this._placements++;
  }

  get position() {
    return this.state.position;
  }
  set position(v: Vec3) {
    Vec3.copy(this.state.position, v);
  }

  get up() {
    return this.state.up;
  }
  set up(v: Vec3) {
    Vec3.copy(this.state.up, v);
  }

  get target() {
    return this.state.target;
  }
  set target(v: Vec3) {
    Vec3.copy(this.state.target, v);
  }

  private prevProjection = Mat4.identity();
  private prevView = Mat4.identity();
  private deltaDirection = Vec3();
  private newPosition = Vec3();

  /** How often `update` found another view: of the same number the same matrices, but for a sample's jitter */
  get viewVersion() {
    return this._viewVersion;
  }
  private _viewVersion = 0;
  /** whether the projection last taken (`prevProjection`) is by a view offset */
  private isPrevOffset = false;

  /** the lens as last updated, whatever was done to the state since */
  readonly lens: Readonly<Pick<Camera.Snapshot, 'mode' | 'fov'>> = { mode: this.state.mode, fov: this.state.fov };

  /** The matrices from the state: whether they changed, which `changed` tells */
  update() {
    const snapshot = this.state as Camera.Snapshot;
    if (snapshot.radiusMax === 0) {
      return false;
    }

    const { near, far, fogNear, fogFar, zoom } = this;
    const lens = this.lens as Pick<Camera.Snapshot, 'mode' | 'fov'>;
    const { mode, fov } = lens;

    const distance = Vec3.distance(snapshot.position, snapshot.target);
    const minTargetDistance = this.minTargetDistance / this.scale;
    if (distance < minTargetDistance) {
      Vec3.sub(this.deltaDirection, snapshot.target, snapshot.position);
      Vec3.setMagnitude(this.deltaDirection, this.deltaDirection, minTargetDistance);
      Vec3.sub(snapshot.position, snapshot.target, this.deltaDirection);
    }

    const height = 2 * Math.tan(snapshot.fov / 2) * Vec3.distance(snapshot.position, snapshot.target) * this.scale;
    this.zoom = Camera.getFrame(tmpFrame, this).height / height;

    updateClip(this);
    lens.mode = snapshot.mode;
    lens.fov = snapshot.fov;
    updateProjection(this);
    updateView(this);

    const changed =
      !Mat4.areEqual(this.projection, this.prevProjection, EPSILON) ||
      !Mat4.areEqual(this.view, this.prevView, EPSILON);

    if (changed) {
      Mat4.mul(this.projectionView, this.projection, this.view);
      if (!Mat4.tryInvert(this.inverseProjectionView, this.projectionView)) {
        // no view of that state: the one before stays, with all that its samples are made of (`updateOffset`)
        Object.assign(this, { near, far, fogNear, fogFar, zoom });
        lens.mode = mode;
        lens.fov = fov;
        this.restoreView();
        return false;
      }

      Mat4.copy(this.prevView, this.view);
      Mat4.copy(this.prevProjection, this.projection);
      this.isPrevOffset = this.viewOffset.enabled;
      this._viewVersion += 1;
      this.changed.next();
    } else {
      // too small a move to be one: none of it in the matrices, all of them of the view last taken
      Mat4.copy(this.view, this.prevView);
      Mat4.copy(this.projection, this.prevProjection);
    }

    return changed;
  }

  /**
   * The projection again, by the view offset as now set, of the view and lens last updated: a sample's jitter
   * (`setJitter`), no move of the camera. A move made since is not in it but the next `update`'s to find: all of a
   * frame is of the view it began with. Without an offset, or of no view (a viewport without a size), that view to the
   * bit
   */
  updateOffset() {
    if (this.state.radiusMax === 0) return;
    this.restoreView();
    if (!this.viewOffset.enabled && !this.isPrevOffset) return;
    updateProjection(this);
    Mat4.mul(this.projectionView, this.projection, this.view);
    if (!Mat4.tryInvert(this.inverseProjectionView, this.projectionView)) this.restoreView();
  }

  /** the matrices as `update` last took them */
  private restoreView() {
    Mat4.copy(this.view, this.prevView);
    Mat4.copy(this.projection, this.prevProjection);
    Mat4.mul(this.projectionView, this.projection, this.view);
    Mat4.tryInvert(this.inverseProjectionView, this.projectionView);
  }

  setState(snapshot: Partial<Camera.Snapshot>, durationMs?: number, options?: CameraTransitionOptions) {
    if (!options?.runsOn && (snapshot.position || snapshot.target || snapshot.up)) this._placements++;
    this.transition.apply(snapshot, durationMs, undefined, options);
    this.stateChanged.next(snapshot);
  }

  getSnapshot() {
    return Camera.copySnapshot(Camera.createDefaultSnapshot(), this.state);
  }

  /** The view the camera comes to: the target of a transition under way, else where it is (what a saved state keeps). */
  getSettledSnapshot() {
    return this.transition.inTransition
      ? Camera.copySnapshot(Camera.createDefaultSnapshot(), this.transition.target)
      : this.getSnapshot();
  }

  getTargetDistance(radius: number) {
    const { width, height } = Camera.getFrame(tmpFrame, this);
    return Math.max(
      this.minTargetDistance / this.scale,
      Camera.targetDistance(radius, this.state.mode, this.state.fov, width, height),
    );
  }

  getFocus(
    target: Vec3,
    radius: number,
    up?: Vec3,
    dir?: Vec3,
    snapshot?: Partial<Camera.Snapshot>,
  ): Partial<Camera.Snapshot> {
    const r = Math.max(radius, 0.01);
    const targetDistance = this.getTargetDistance(r);

    Vec3.sub(this.deltaDirection, snapshot?.target ?? this.target, snapshot?.position ?? this.position);
    if (dir) Vec3.matchDirection(this.deltaDirection, dir, this.deltaDirection);
    Vec3.setMagnitude(this.deltaDirection, this.deltaDirection, targetDistance);
    Vec3.sub(this.newPosition, target, this.deltaDirection);

    const state = Camera.copySnapshot(Camera.createDefaultSnapshot(), this.state);
    state.target = Vec3.clone(target);
    state.radius = r;
    state.position = Vec3.clone(this.newPosition);
    if (up) Vec3.matchDirection(state.up, up, state.up);

    return state;
  }

  getCenter(target: Vec3, radius?: number): Partial<Camera.Snapshot> {
    Vec3.sub(this.deltaDirection, this.target, this.position);
    Vec3.sub(this.newPosition, target, this.deltaDirection);

    const state = Camera.copySnapshot(Camera.createDefaultSnapshot(), this.state);
    state.target = Vec3.clone(target);
    state.position = Vec3.clone(this.newPosition);
    if (radius) state.radius = Math.max(radius, 0.01);

    return state;
  }

  getInvariantFocus(target: Vec3, radius: number, up: Vec3, dir: Vec3): Partial<Camera.Snapshot> {
    const r = Math.max(radius, 0.01);
    const targetDistance = this.getTargetDistance(r);

    Vec3.copy(this.deltaDirection, dir);
    Vec3.setMagnitude(this.deltaDirection, this.deltaDirection, targetDistance);
    Vec3.sub(this.newPosition, target, this.deltaDirection);

    const state = Camera.copySnapshot(Camera.createDefaultSnapshot(), this.state);
    state.target = Vec3.clone(target);
    state.radius = r;
    state.position = Vec3.clone(this.newPosition);
    Vec3.copy(state.up, up);

    return state;
  }

  focus(target: Vec3, radius: number, durationMs?: number, up?: Vec3, dir?: Vec3) {
    if (radius > 0) {
      this.setState(this.getFocus(target, radius, up, dir), durationMs);
    }
  }

  center(target: Vec3, durationMs?: number) {
    this.setState(this.getCenter(target), durationMs);
  }

  /** Transform point into 2D window coordinates (top-left origin, y down). */
  project(out: Vec4, point: Vec3) {
    return cameraProject(out, point, this.viewport, this.projectionView);
  }

  /**
   * Transform point from screen space to 3D coordinates.
   * The point must have `x` and `y` set to 2D window coordinates (top-left origin, y down)
   * and `z` between 0 (near) and 1 (far); the optional `w` is not used.
   */
  unproject(out: Vec3, point: Vec3 | Vec4) {
    return cameraUnproject(out, point, this.viewport, this.inverseProjectionView);
  }

  /** World space pixel size at given `point` */
  getPixelSize(point: Vec3) {
    this.project(tmpClip, point);
    const w = tmpClip[3];
    const rx = this.viewport.width;
    const P00 = this.projection[0];
    return 2 / w / (rx * Math.abs(P00));
  }

  /** The ray through window coordinates `x`, `y` (top-left origin, y down) */
  getRay(out: Ray3D, x: number, y: number) {
    if (this.state.mode === 'orthographic') {
      Vec3.set(out.origin, x, y, 0);
      this.unproject(out.origin, out.origin);
      Vec3.normalize(out.direction, Vec3.sub(out.direction, this.target, this.position));
      Vec3.scaleAndAdd(out.origin, out.origin, out.direction, -this.near);
    } else {
      Vec3.copy(out.origin, this.state.position);
      Vec3.scale(out.origin, out.origin, this.scale);
      Vec3.set(out.direction, x, y, 0.5);
      this.unproject(out.direction, out.direction);
      Vec3.normalize(out.direction, Vec3.sub(out.direction, out.direction, out.origin));
    }
    return out;
  }

  /** How much the camera is rotated around its target. Uses 'ZYX' order. */
  getRotation(out: Euler) {
    const { position, target, up } = this.state;
    Vec3.normalize(tmpForward, Vec3.sub(tmpForward, target, position));
    Vec3.normalize(tmpRight, Vec3.cross(tmpRight, tmpForward, up));
    Vec3.cross(tmpUp, tmpRight, tmpForward);

    Mat4.setIdentity(tmpRotMat);
    tmpRotMat[0] = tmpRight[0];
    tmpRotMat[1] = tmpRight[1];
    tmpRotMat[2] = tmpRight[2];
    tmpRotMat[4] = tmpUp[0];
    tmpRotMat[5] = tmpUp[1];
    tmpRotMat[6] = tmpUp[2];
    tmpRotMat[8] = -tmpForward[0];
    tmpRotMat[9] = -tmpForward[1];
    tmpRotMat[10] = -tmpForward[2];

    return Euler.fromMat4(out, tmpRotMat, 'ZYX');
  }

  /** Set the camera rotation around its target. Expects 'ZYX' order. */
  setRotation(rotation: Euler, durationMs?: number) {
    const snapshot = this.state as Camera.Snapshot;
    const distance = Vec3.distance(snapshot.position, snapshot.target);

    Mat4.fromEuler(tmpRotMat, rotation, 'ZYX');

    // back = R * (0,0,1) → column 2 of R
    Vec3.set(tmpBack, tmpRotMat[8], tmpRotMat[9], tmpRotMat[10]);
    // up = R * (0,1,0) → column 1 of R
    Vec3.set(tmpUp, tmpRotMat[4], tmpRotMat[5], tmpRotMat[6]);

    const state = Camera.copySnapshot(Camera.createDefaultSnapshot(), snapshot);
    Vec3.scaleAndAdd(state.position, snapshot.target, tmpBack, distance);
    Vec3.copy(state.up, tmpUp);

    this.setState(state, durationMs);
  }

  /** Translation of the camera target relative to world origin (0, 0, 0) */
  getTranslation(out: Vec3) {
    return Vec3.copy(out, this.state.target);
  }

  /** Set the camera target to the given translation, moving position by the same delta so orientation/distance are preserved */
  setTranslation(translation: Vec3, durationMs?: number) {
    const snapshot = this.state as Camera.Snapshot;
    Vec3.sub(tmpDelta, translation, snapshot.target);

    const state = Camera.copySnapshot(Camera.createDefaultSnapshot(), snapshot);
    Vec3.add(state.position, snapshot.position, tmpDelta);
    Vec3.copy(state.target, translation);

    this.setState(state, durationMs);
  }

  constructor(state?: Partial<Camera.Snapshot>, viewport = Viewport.create(0, 0, 128, 128)) {
    this.viewport = viewport;
    Camera.copySnapshot(this.state, state);
  }
}

export namespace Camera {
  export type Mode = 'perspective' | 'orthographic';

  export type SnapshotProvider = Partial<Snapshot> | ((scene: Scene, camera: Camera) => Partial<Snapshot>);

  /**
   * Sets an offseted view in a larger frustum. This is useful for
   * - multi-window or multi-monitor/multi-machine setups
   * - jittering the camera position for sampling
   */
  export interface ViewOffset {
    enabled: boolean;
    fullWidth: number;
    fullHeight: number;
    offsetX: number;
    offsetY: number;
    width: number;
    height: number;
  }

  export function ViewOffset(): ViewOffset {
    return {
      enabled: false,
      fullWidth: 1,
      fullHeight: 1,
      offsetX: 0,
      offsetY: 0,
      width: 1,
      height: 1,
    };
  }

  export function setViewOffset(
    out: ViewOffset,
    fullWidth: number,
    fullHeight: number,
    offsetX: number,
    offsetY: number,
    width: number,
    height: number,
  ) {
    out.fullWidth = fullWidth;
    out.fullHeight = fullHeight;
    out.offsetX = offsetX;
    out.offsetY = offsetY;
    out.width = width;
    out.height = height;
  }

  export function copyViewOffset(out: ViewOffset, view: ViewOffset) {
    out.enabled = view.enabled;
    out.fullWidth = view.fullWidth;
    out.fullHeight = view.fullHeight;
    out.offsetX = view.offsetX;
    out.offsetY = view.offsetY;
    out.width = view.width;
    out.height = view.height;
  }

  /**
   * The part of a larger frame the viewport is, where the frame extends past the drawing buffer and is cropped to it
   * (Canvas3D's `viewport` prop): the projection is of the frame's frustum narrowed to the viewport, so that the
   * viewport draws what the whole frame would draw there; the jitter's `ViewOffset` applies within the viewport
   */
  export interface Crop {
    enabled: boolean;
    fullWidth: number;
    fullHeight: number;
    /** where the viewport starts in the frame (window coordinates: top-left origin, y down) */
    offsetX: number;
    offsetY: number;
    /**
     * The frame's pixels rendered past its edges, a side (an image's guard band, `ImageParams.guardBand`): what reads
     * past the frame reads there; none where absent
     */
    band?: number;
  }

  export function Crop(): Crop {
    return { enabled: false, fullWidth: 1, fullHeight: 1, offsetX: 0, offsetY: 0, band: 0 };
  }

  export function setCrop(
    out: Crop,
    fullWidth: number,
    fullHeight: number,
    offsetX: number,
    offsetY: number,
    band = 0,
  ) {
    out.enabled = true;
    out.fullWidth = fullWidth;
    out.fullHeight = fullHeight;
    out.offsetX = offsetX;
    out.offsetY = offsetY;
    out.band = band;
  }

  export function copyCrop(out: Crop, crop: Crop) {
    out.enabled = crop.enabled;
    out.fullWidth = crop.fullWidth;
    out.fullHeight = crop.fullHeight;
    out.offsetX = crop.offsetX;
    out.offsetY = crop.offsetY;
    out.band = crop.band ?? 0;
  }

  /**
   * The frame the field of view spans: the viewport, or where it is cropped (`Crop`) the whole frame. What measures the
   * view (control speeds, sizes in pixels, aspects) reads it; what draws reads the viewport
   */
  export function getFrame(out: Viewport, camera: Pick<ICamera, 'viewport' | 'crop'>) {
    const { viewport, crop } = camera;
    if (!crop?.enabled) return Viewport.copy(out, viewport);
    return Viewport.set(out, viewport.x - crop.offsetX, viewport.y - crop.offsetY, crop.fullWidth, crop.fullHeight);
  }

  /**
   * The Å a CSS pixel covers per Å from the camera plane, of the frame of `camera`'s field of view, orthographic views
   * as the perspective one (`RenderCamera.layerScale`, for another camera to draw what this one shows); none without a
   * height
   */
  export function getLayerScale(camera: Pick<ICamera, 'viewport' | 'crop' | 'state'>, pixelRatio: number) {
    const { height } = getFrame(layerFrame, camera);
    return height > 0 ? (2 * Math.tan(camera.state.fov / 2) * pixelRatio) / height : undefined;
  }
  const layerFrame = Viewport();

  export function targetDistance(radius: number, mode: Mode, fov: number, width: number, height: number) {
    const r = Math.max(radius, 0.01);
    const aspect = width / height;
    const aspectFactor = height < width ? 1 : aspect;
    if (mode === 'orthographic') {
      return Math.abs(r / aspectFactor / Math.tan(fov / 2));
    } else {
      return Math.abs(r / aspectFactor / Math.sin(fov / 2));
    }
  }

  /**
   * The distances of the near and far planes a camera in `state` draws between (its own's: the scene's radius
   * clipped, `minNear`, `clipNear`, `clipFar`), in the world's units: what draws nothing nearer or farther
   */
  export function getClipDistances(
    state: Pick<
      Snapshot,
      'position' | 'target' | 'radius' | 'radiusMax' | 'clipNear' | 'clipFar' | 'minNear' | 'minFar'
    >,
  ): { readonly near: number; readonly far: number } {
    const { near, far } = getClipRange(state, 1, false);
    return { near, far };
  }

  export function createDefaultSnapshot(): Snapshot {
    return {
      mode: 'perspective',
      fov: Math.PI / 4,

      position: Vec3.create(0, 0, 100),
      up: Vec3.create(0, 1, 0),
      target: Vec3.create(0, 0, 0),

      radius: 0,
      radiusMax: 10,
      fog: 50,
      clipNear: true,
      clipFar: true,
      minNear: 5,
      minFar: 0,
    };
  }

  export interface Snapshot {
    mode: Mode;
    fov: number;

    position: Vec3;
    up: Vec3;
    target: Vec3;

    radius: number;
    radiusMax: number;
    fog: number;
    /** whether `radius` clips the scene in front of the target (the near plane, as `clipFar` the far one): off, the near plane is at the scene's `radiusMax` */
    clipNear: boolean;
    clipFar: boolean;
    minNear: number;
    minFar: number;
  }

  export function copySnapshot(out: Snapshot, source?: Partial<Snapshot>) {
    if (!source) return out;

    if (typeof source.mode !== 'undefined') out.mode = source.mode;
    if (typeof source.fov !== 'undefined') out.fov = source.fov;

    if (typeof source.position !== 'undefined') Vec3.copy(out.position, source.position);
    if (typeof source.up !== 'undefined') Vec3.copy(out.up, source.up);
    if (typeof source.target !== 'undefined') Vec3.copy(out.target, source.target);

    if (typeof source.radius !== 'undefined') out.radius = source.radius;
    if (typeof source.radiusMax !== 'undefined') out.radiusMax = source.radiusMax;
    if (typeof source.fog !== 'undefined') out.fog = source.fog;
    if (typeof source.clipNear !== 'undefined') out.clipNear = source.clipNear;
    if (typeof source.clipFar !== 'undefined') out.clipFar = source.clipFar;
    if (typeof source.minNear !== 'undefined') out.minNear = source.minNear;
    if (typeof source.minFar !== 'undefined') out.minFar = source.minFar;

    return out;
  }

  export function areSnapshotsEqual(a: Snapshot, b: Snapshot) {
    return (
      a.mode === b.mode &&
      a.fov === b.fov &&
      a.radius === b.radius &&
      a.radiusMax === b.radiusMax &&
      a.fog === b.fog &&
      a.clipNear === b.clipNear &&
      a.clipFar === b.clipFar &&
      a.minNear === b.minNear &&
      a.minFar === b.minFar &&
      Vec3.exactEquals(a.position, b.position) &&
      Vec3.exactEquals(a.up, b.up) &&
      Vec3.exactEquals(a.target, b.target)
    );
  }
}

const tmpPosition = Vec3();
const tmpTarget = Vec3();
const tmpFrame = Viewport.zero();

function updateView(camera: Camera) {
  if (camera.scale === 1) {
    Mat4.lookAt(camera.view, camera.state.position, camera.state.target, camera.state.up);
  } else {
    Vec3.scale(tmpPosition, camera.state.position, camera.scale);
    Vec3.scale(tmpTarget, camera.state.target, camera.scale);
    Mat4.lookAt(camera.view, tmpPosition, tmpTarget, camera.state.up);
  }
}

/** by the lens last updated (`Camera.lens`), the planes and the zoom with it, and the offset as set */
function updateProjection(camera: Camera) {
  switch (camera.lens.mode) {
    case 'orthographic':
      updateOrtho(camera);
      break;
    case 'perspective':
      updatePers(camera);
      break;
    default:
      assertUnreachable(camera.lens.mode);
  }
}

function updateOrtho(camera: Camera) {
  const { viewport, zoom, near, far, viewOffset, crop } = camera;

  const fullLeft = -viewport.width / 2;
  const fullRight = viewport.width / 2;
  const fullTop = viewport.height / 2;
  const fullBottom = -viewport.height / 2;

  const dx = (fullRight - fullLeft) / (2 * zoom);
  const dy = (fullTop - fullBottom) / (2 * zoom);
  let cx = (fullRight + fullLeft) / 2;
  let cy = (fullTop + fullBottom) / 2;
  if (crop.enabled) {
    // the viewport's center from the frame's (window y down, view y up)
    cx += (crop.offsetX + viewport.width / 2 - crop.fullWidth / 2) / zoom;
    cy -= (crop.offsetY + viewport.height / 2 - crop.fullHeight / 2) / zoom;
  }

  let left = cx - dx;
  let right = cx + dx;
  let top = cy + dy;
  let bottom = cy - dy;

  if (viewOffset.enabled) {
    const zoomW = zoom / (viewOffset.width / viewOffset.fullWidth);
    const zoomH = zoom / (viewOffset.height / viewOffset.fullHeight);
    const scaleW = (fullRight - fullLeft) / viewOffset.width;
    const scaleH = (fullTop - fullBottom) / viewOffset.height;
    left += scaleW * (viewOffset.offsetX / zoomW);
    right = left + scaleW * (viewOffset.width / zoomW);
    top -= scaleH * (viewOffset.offsetY / zoomH);
    bottom = top - scaleH * (viewOffset.height / zoomH);
  }

  Mat4.ortho(camera.projection, left, right, top, bottom, near, far);
}

function updatePers(camera: Camera) {
  const { viewport, near, far, viewOffset, crop } = camera;
  const frame = Camera.getFrame(tmpFrame, camera);
  const aspect = frame.width / frame.height;

  let top = near * Math.tan(0.5 * camera.lens.fov);
  let height = 2 * top;
  let width = aspect * height;
  let left = -0.5 * width;

  if (crop.enabled) {
    left += (crop.offsetX * width) / crop.fullWidth;
    top -= (crop.offsetY * height) / crop.fullHeight;
    width *= viewport.width / crop.fullWidth;
    height *= viewport.height / crop.fullHeight;
  }

  if (viewOffset.enabled) {
    left += (viewOffset.offsetX * width) / viewOffset.fullWidth;
    top -= (viewOffset.offsetY * height) / viewOffset.fullHeight;
    width *= viewOffset.width / viewOffset.fullWidth;
    height *= viewOffset.height / viewOffset.fullHeight;
  }

  Mat4.perspective(camera.projection, left, left + width, top, top - height, near, far);
}

function updateClip(camera: Camera) {
  const { forceFull, scale } = camera;
  const { near, far, cameraDistance, normalizedFar } = getClipRange(camera.state, scale, forceFull);

  const fogNearFactor = -(50 - camera.state.fog) / 50;
  const fogNear = cameraDistance - normalizedFar * fogNearFactor;
  const fogFar = far;

  // fixed by the caller (`setFixedClip`): the fog stays relative to the scene
  const fixed = camera.fixedClip;
  camera.near = fixed ? fixed.near * scale : near;
  camera.far = fixed ? fixed.far * scale : far;

  camera.fogNear = fogNear;
  camera.fogFar = fogFar;
}
