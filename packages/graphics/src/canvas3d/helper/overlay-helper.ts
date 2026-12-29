/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GraphicsRenderable } from '@molstar/graphics/gl/renderable';
import { Scene } from '@molstar/graphics/gl/scene';
import { DrawFact, DrawRow, DrawState, type DrawTable } from '@molstar/graphics/gl/draw-table';
import { isColorDrawn } from '@molstar/graphics/gl/renderer/pass-draws';
import { getDrawnBoundingSphere } from '@molstar/graphics/gl/renderable/util';
import { SegmentTexels } from '@molstar/graphics/gl/renderable/schema';
import { SegmentedArray } from '@molstar/graphics/gl/segmented-array';
import type { Texture } from '@molstar/graphics/gl/texture';
import { Camera, type ICamera } from '../camera.js';
import { Viewport } from '../camera/util.js';

/** The nearest the near plane of a perspective comes, as a fraction of the far plane (depth precision) */
const MinNearFraction = 1e-3;

const tmpCenter = Vec3();
const tmpOrigin = Vec3();
const tmpTransform = Mat4();
const tmpInvariantCenter = Vec3();
const tmpFar = Vec3();
const tmpToward = Vec3();

/** What the overlay camera's planes fit: the visible objects' bounds, screen-sized ones (`uScreenSize`) at its scale */
export type OverlayObject = Pick<GraphicsRenderable, 'state' | 'values'>;

/**
 * The world size of one unit of a screen-sized mesh (`uScreenSize`, CSS pixels per unit) with its instance's origin at
 * `origin`, in the view of `camera`: as the mesh vertex stage scales it (`assign_position`)
 */
export function getScreenSizeScale(camera: ICamera, origin: Vec3, screenSize: number, pixelRatio: number) {
  // the view is in scaled units (`Camera.scale`), as the renderer's model matrix
  Vec3.scale(tmpCenter, origin, camera.scale);
  Vec3.transformMat4(tmpCenter, tmpCenter, camera.view);
  const depth = Math.max(-tmpCenter[2], 0);
  // CSS pixels of the camera's viewport, as the renderer's `uCssHeight`
  const cssHeight = camera.viewport.height / pixelRatio;
  const pixelSize = (camera.state.mode === 'orthographic' ? 2 : 2 * depth) / (camera.projection[5] * cssHeight);
  return (screenSize * pixelSize) / camera.scale;
}

/**
 * A camera's view and projection with near and far planes that fit the overlay's objects, without fog: what the
 * overlay is drawn with, so that it is not cut by the scene's planes
 */
export class OverlayCamera implements ICamera {
  readonly viewport = Viewport.create(0, 0, 0, 0);
  readonly view = Mat4();
  readonly projection = Mat4();
  readonly projectionView = Mat4();
  readonly inverseProjectionView = Mat4();
  readonly headRotation = Mat4();
  readonly viewEye = Mat4();
  isAsymmetricProjection = false;

  readonly state = Camera.createDefaultSnapshot();
  readonly viewOffset = Camera.ViewOffset();
  readonly crop = Camera.Crop();
  near = 1;
  far = 10000;
  fogNear = 5000;
  fogFar = 10000;

  forceFull = false;
  scale = 1;
  minTargetDistance = 0;
  /** its source's, as the levels' plane: an image's and a ray's overlay shows the layers the canvas's does */
  layerScale: number | undefined = undefined;
  levelPlane: Plane3D | undefined = undefined;
  disabled = false;

  update(source: ICamera, objects: ArrayLike<OverlayObject>, pixelRatio: number) {
    Viewport.copy(this.viewport, source.viewport);
    Mat4.copy(this.view, source.view);
    Mat4.copy(this.projection, source.projection);
    Mat4.copy(this.headRotation, source.headRotation);
    Mat4.copy(this.viewEye, source.viewEye);
    this.isAsymmetricProjection = source.isAsymmetricProjection;
    Camera.copySnapshot(this.state, source.state);
    this.state.fog = 0;
    Camera.copyViewOffset(this.viewOffset, source.viewOffset);
    if (source.crop) Camera.copyCrop(this.crop, source.crop);
    else this.crop.enabled = false;
    this.forceFull = source.forceFull;
    this.scale = source.scale;
    this.minTargetDistance = source.minTargetDistance;
    this.layerScale = source.layerScale;
    this.levelPlane = source.levelPlane;
    this.disabled = source.disabled;

    const [near, far] = getPlanes(source, objects, pixelRatio);
    this.near = near;
    this.far = far;
    this.fogNear = far;
    this.fogFar = far;
    setProjectionPlanes(this.projection, near, far);

    Mat4.mul(this.projectionView, this.projection, this.view);
    Mat4.invert(this.inverseProjectionView, this.projectionView);
    return this;
  }
}

/** The view depths the spheres added (`addSphere`) take */
const depthRange = { min: Infinity, max: -Infinity };

/** Adds a sphere (world units) in the view of `camera` to `depthRange` */
function addSphere(camera: ICamera, center: Vec3, radius: number) {
  Vec3.scale(tmpCenter, center, camera.scale);
  Vec3.transformMat4(tmpCenter, tmpCenter, camera.view);
  const depth = -tmpCenter[2];
  // a little room so that what touches the sphere is not cut
  const r = radius * camera.scale * 1.01;
  depthRange.min = Math.min(depthRange.min, depth - r);
  depthRange.max = Math.max(depthRange.max, depth + r);
}

/**
 * Near and far planes that hold the visible `objects` in the view of `camera`: their bounding spheres, a screen-sized
 * mesh's per instance at the size the camera gives it (its bounds are of world units), screen-sized text's grown by its
 * depth offset at that size; the camera's own when empty
 */
function getPlanes(
  camera: ICamera,
  objects: ArrayLike<OverlayObject>,
  pixelRatio: number,
): [near: number, far: number] {
  depthRange.min = Infinity;
  depthRange.max = -Infinity;
  for (let i = 0, il = objects.length; i < il; ++i) {
    const { state, values } = objects[i];
    if (!state.visible) continue;
    const v = values as {
      uScreenSize?: { ref: { value: number } };
      uOffsetZ?: { ref: { value: number } };
      dGeometryType?: { ref: { value: string } };
    };
    const screenSize = v.uScreenSize?.ref.value ?? 0;
    if (screenSize > 0 && v.dGeometryType?.ref.value === 'text') {
      // screen-sized text: its quads face the camera at their labels' depths (its bounds of world units), its depth
      // offset (`uOffsetZ`) on screen: at the size a unit has at the bounds' far side, where it is largest (text.md §2)
      const sphere = getDrawnBoundingSphere(values);
      const toward = Vec3.sub(tmpToward, camera.state.target, camera.state.position);
      Vec3.scaleAndAdd(tmpFar, sphere.center, Vec3.normalize(toward, toward), sphere.radius);
      const s = getScreenSizeScale(camera, tmpFar, screenSize, pixelRatio);
      addSphere(camera, sphere.center, sphere.radius + Math.abs(v.uOffsetZ?.ref.value ?? 0) * s);
    } else if (screenSize > 0) {
      const invariant = values.invariantBoundingSphere.ref.value;
      const transforms = values.aTransform.ref.value;
      const objectTransform = values.uObjectTransform?.ref.value;
      // merged (`dSegmented`): an instance's transform of the segmented array, its sphere its segment's (`tSegment`)
      const segmented = !!(values as { dSegmented?: { ref: { value: boolean } } }).dSegmented?.ref.value;
      const segmentOf = segmented
        ? (values as unknown as { aSegment: { ref: { value: Int32Array } } }).aSegment.ref.value
        : undefined;
      const segmentData = segmented
        ? (values as unknown as { tSegment: { ref: { value: { array: Float32Array } } } }).tSegment.ref.value.array
        : undefined;
      for (let j = 0, jl = values.instanceCount.ref.value; j < jl; ++j) {
        if (SegmentedArray.is(transforms))
          Mat4.fromArray(tmpTransform, SegmentedArray.read(transforms, j * 16, j * 16 + 16), 0);
        else Mat4.fromArray(tmpTransform, transforms, j * 16);
        // as drawn: the transient transform after the instance's
        if (objectTransform) Mat4.mul(tmpTransform, objectTransform, tmpTransform);
        Mat4.getTranslation(tmpOrigin, tmpTransform);
        const s = getScreenSizeScale(camera, tmpOrigin, screenSize, pixelRatio);
        const scale = s * Mat4.getMaxScaleOnAxis(tmpTransform);
        let radius = invariant.radius;
        if (segmentOf && segmentData) {
          const o = segmentOf[j * 4 + 3] * SegmentTexels * 4;
          Vec3.set(tmpInvariantCenter, segmentData[o], segmentData[o + 1], segmentData[o + 2]);
          radius = segmentData[o + 3];
        } else {
          Vec3.copy(tmpInvariantCenter, invariant.center);
        }
        const center = Vec3.transformMat4(tmpOrigin, Vec3.scale(tmpOrigin, tmpInvariantCenter, s), tmpTransform);
        addSphere(camera, center, radius * scale);
      }
    } else {
      const sphere = getDrawnBoundingSphere(values);
      if (sphere.radius > 0) addSphere(camera, sphere.center, sphere.radius);
    }
  }
  if (depthRange.min > depthRange.max) return [camera.near, camera.far];
  const far = depthRange.max;
  if (camera.state.mode === 'orthographic') return [depthRange.min, far];
  // all behind the camera: nothing to draw
  if (far <= 0) return [camera.near, camera.far];
  return [Math.max(depthRange.min, far * MinNearFraction), far];
}

/**
 * Sets the near and far planes of a GL projection (perspective or orthographic), keeping the rest of it (its frustum
 * at the near plane, offsets, a sample's jitter)
 */
export function setProjectionPlanes(projection: Mat4, near: number, far: number) {
  if (projection[11] === -1) {
    // perspective
    projection[10] = -(far + near) / (far - near);
    projection[14] = (-2 * far * near) / (far - near);
  } else {
    // orthographic
    projection[10] = -2 / (far - near);
    projection[14] = -(far + near) / (far - near);
  }
  return projection;
}

/**
 * The overlay layer (`Representation.Layer`): the representations drawn above the scene, anchored in the world. They
 * have a scene of their own, out of the canvas scene's bounds, drawn after the scene with a depth of their own
 * (cleared) and near and far planes fitting their bounds (`getCamera`), and picked after the scene's.
 */
export class OverlayHelper {
  readonly scene: Scene;
  private cameras = new WeakMap<ICamera, OverlayCamera>();
  /**
   * the scene's opaque depth the last frame drew the overlay over (`OverlayPass`), which its picking tests against; none
   * where that frame drew no overlay (`clearOccluder`)
   */
  occluderDepth: Texture | undefined = undefined;
  /** the scene's front transparent depth of that draw, where it wrote one */
  occluderDepthAlpha: Texture | undefined = undefined;

  constructor(graphics: GraphicsContext) {
    this.scene = Scene.create(graphics, 'blended');
  }

  /** whether it holds objects, drawn or not: what its frames need is made ready, a state alone shows one (`canvas.md §2`) */
  get hasObjects() {
    return this.scene.count > 0;
  }

  /**
   * Whether a frame draws it (`OverlayPass`): an object of it is drawn by a colour pass, or picked through the scene's
   * depth, which its picking has of the last draw (`occluderDepth`)
   */
  get isEnabled() {
    return this.readRows().drawn;
  }

  /** Whether an object of it can be picked: also one not drawn (pick-only, alpha 0) */
  get isPicked() {
    return this.readRows().picked;
  }

  private rows: { table: DrawTable; version: number; drawn: boolean; picked: boolean } | undefined = undefined;

  /**
   * What the rows of the scene's draw table say of its objects now: the rows follow a change of a state or a value at
   * once, with no update or `syncVisibility` of the scene before
   */
  private readRows() {
    const { table } = this.scene;
    table.refresh();
    if (this.rows?.table === table && this.rows.version === table.version) return this.rows;
    const { order, count, bits, objects } = table;
    let drawn = false;
    let picked = false;
    for (let i = 0; i < count; ++i) {
      const slot = order[i];
      const facts = bits[slot * DrawRow.Stride + DrawRow.Facts];
      const state = bits[slot * DrawRow.Stride + DrawRow.State];
      if ((state & (DrawState.Visible | DrawState.Disposed)) !== DrawState.Visible) continue;
      // nothing to draw yet, unless it is made as a view asks for it, which only a frame drawing it does
      if ((facts & DrawFact.DrawCount) === 0 && !objects[slot]?.tellView) continue;
      const pickable = (state & DrawState.Pickable) !== 0;
      picked ||= pickable;
      drawn ||= isColorDrawn(facts, state) || (pickable && (facts & DrawFact.Occludable) !== 0);
    }
    return (this.rows = { table, version: table.version, drawn, picked });
  }

  /**
   * The overlay camera of `source` (one for each, e.g. a stereo eye, an image pass's own), updated to it; `pixelRatio`:
   * of who draws (`ScreenHelper.pixelRatio`), not kept, as images draw this overlay at a ratio of their own
   */
  getCamera(source: ICamera, pixelRatio: number): OverlayCamera {
    let camera = this.cameras.get(source);
    if (!camera) {
      camera = new OverlayCamera();
      this.cameras.set(source, camera);
    }
    return camera.update(source, this.scene.renderables, pixelRatio);
  }

  clearOccluder() {
    this.occluderDepth = undefined;
    this.occluderDepthAlpha = undefined;
  }

  /** Whether the render object of `objectId` (a `PickingId`'s) is in the overlay */
  hasObject(objectId: number) {
    let has = false;
    this.scene.forEach((_, o) => {
      if (o.id === objectId) has = true;
    });
    return has;
  }

  /** This overlay, drawn only while `enabled` also says so (e.g. an image pass's own toggle) */
  withEnabled(enabled: () => boolean): OverlayHelper {
    const overlay = this;
    return Object.create(this, {
      hasObjects: { get: () => enabled() && overlay.hasObjects },
      isEnabled: { get: () => enabled() && overlay.isEnabled },
      isPicked: { get: () => enabled() && overlay.isPicked },
    });
  }

  setContext(graphics: GraphicsContext) {
    this.clearOccluder();
    return this.scene.setContext(graphics);
  }
}
