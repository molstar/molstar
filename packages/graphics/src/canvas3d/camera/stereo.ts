/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 *
 * Adapted from three.js, The MIT License, Copyright © 2010-2020 three.js authors
 */

import type { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { CullView } from '../../gl/camera.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera, type ICamera } from '../camera.js';
import { cameraUnproject, Viewport } from './util.js';
import type { GraphicsXR } from '../../gl/context.js';

export const StereoCameraParams = {
  eyeSeparation: PD.Numeric(
    0.062,
    { min: 0.02, max: 0.1, step: 0.001 },
    { description: 'Distance between left and right camera.' },
  ),
  focus: PD.Numeric(10, { min: 1, max: 20, step: 0.1 }, { description: 'Apparent object distance.' }),
};
export const DefaultStereoCameraProps = PD.getDefaultValues(StereoCameraParams);
export type StereoCameraProps = PD.Values<typeof StereoCameraParams>;

export { StereoCamera };

class StereoCamera {
  readonly left = new EyeCamera();
  readonly right = new EyeCamera();
  /** the eyes' culling, shared (`RenderCamera.cullView`) */
  private readonly cullView: CullView = { frustum: Frustum3D(), cameraPlane: Plane3D(), projection: Mat4() };

  get viewport() {
    return this.parent.viewport;
  }

  get viewOffset() {
    return this.parent.viewOffset;
  }

  private props: StereoCameraProps;

  constructor(
    private parent: Camera,
    props: Partial<StereoCameraProps> = {},
  ) {
    this.props = { ...DefaultStereoCameraProps, ...props };
    this.left.cullView = this.cullView;
    this.right.cullView = this.cullView;
  }

  setProps(props: Partial<StereoCameraProps>) {
    Object.assign(this.props, props);
  }

  /** the eyes from the stereo props, or from the views of an XR pose (rendered by `graphics`) */
  update(xr?: { pose: XRViewerPose; graphics: GraphicsXR }) {
    this.parent.update();
    if (xr) {
      xrUpdate(this.parent, this.left, this.right, xr);
    } else {
      update(this.parent, this.props, this.left, this.right);
    }
    updateCullView(this.cullView, this.left, this.right);
  }

  /** As `Camera.updateOffset`: a frame's jittered samples, culled as its eyes (`setJitterCullView`) */
  updateOffset() {
    this.parent.updateOffset();
    update(this.parent, this.props, this.left, this.right);
  }
}

namespace StereoCamera {
  export function is(camera: Camera | StereoCamera): camera is StereoCamera {
    return 'left' in camera && 'right' in camera;
  }
}

class EyeCamera implements ICamera {
  viewport = Viewport.create(0, 0, 0, 0);
  view = Mat4();
  projection = Mat4();
  projectionView = Mat4();
  inverseProjectionView = Mat4();
  headRotation = Mat4();
  viewEye = Mat4();
  isAsymmetricProjection = true;

  state: Readonly<Camera.Snapshot> = Camera.createDefaultSnapshot();
  viewOffset: Readonly<Camera.ViewOffset> = Camera.ViewOffset();
  far: number = 0;
  near: number = 0;
  fogFar: number = 0;
  fogNear: number = 0;

  forceFull: boolean = false;
  scale: number = 0;
  minTargetDistance: number = 0;

  /** its parent's (`RenderCamera.layerScale`) */
  layerScale: number | undefined = undefined;
  disabled = false;
  /** the eyes' culling, shared (`RenderCamera.cullView`) */
  cullView?: CullView;

  getRay(out: Ray3D, x: number, y: number) {
    Mat4.getTranslation(out.origin, Mat4.invert(Mat4(), this.view));
    Vec3.set(out.direction, x, y, 0.5);
    cameraUnproject(out.direction, out.direction, this.viewport, this.inverseProjectionView);
    Vec3.normalize(out.direction, Vec3.sub(out.direction, out.direction, out.origin));
    return out;
  }
}

const tmpEyeLeft = Mat4.identity();
const tmpEyeRight = Mat4.identity();

function copyStates(parent: Camera, eye: EyeCamera) {
  Viewport.copy(eye.viewport, parent.viewport);
  Mat4.copy(eye.view, parent.view);
  Mat4.copy(eye.projection, parent.projection);
  Mat4.copy(eye.headRotation, parent.headRotation);
  Camera.copySnapshot(eye.state, parent.state);
  Camera.copyViewOffset(eye.viewOffset, parent.viewOffset);
  eye.far = parent.far;
  eye.near = parent.near;
  eye.fogFar = parent.fogFar;
  eye.fogNear = parent.fogNear;

  eye.forceFull = parent.forceFull;
  eye.scale = parent.scale;
  eye.layerScale = parent.layerScale;
  eye.minTargetDistance = parent.minTargetDistance;
}

/** the corners of a GL clip volume */
const ClipCorners = [-1, 1].flatMap((x) => [-1, 1].flatMap((y) => [-1, 1].map((z) => Vec3.create(x, y, z))));
const tmpCorner = Vec3();
const tmpPosition = Vec3();
const tmpMid = Vec3();
const tmpInverse = Mat4();

/**
 * The culling of the enabled eyes as one view: the first eye's frustum, each plane moved out over every eye's corners
 * (conservative: a little more drawn at the sides), so that both draw the same culling's lists (the GPU's one a frame);
 * the camera plane the first eye's near plane through the eyes' midpoint, both eyes' levels by
 * it and the first's projection
 */
function updateCullView(out: CullView, left: EyeCamera, right: EyeCamera) {
  const eyes = left.disabled ? [right] : right.disabled ? [left] : [left, right];
  const { frustum, cameraPlane } = out;
  Mat4.copy(out.projection, eyes[0].projection);
  Frustum3D.fromProjectionMatrix(frustum, eyes[0].projectionView);
  Vec3.set(tmpMid, 0, 0, 0);
  for (const eye of eyes) {
    Vec3.add(tmpMid, tmpMid, Mat4.getTranslation(tmpPosition, Mat4.invert(tmpInverse, eye.view)));
    for (const c of ClipCorners) {
      Vec3.transformMat4(tmpCorner, c, eye.inverseProjectionView);
      for (let i = 0; i < 6; ++i) {
        const plane = frustum[i as Frustum3D.PlaneIndex];
        const d = Plane3D.distanceToPoint(plane, tmpCorner);
        if (d < 0) plane.constant -= d;
      }
    }
  }
  Vec3.scale(tmpMid, tmpMid, 1 / eyes.length);
  Plane3D.copy(cameraPlane, frustum[Frustum3D.PlaneIndex.Near]);
  cameraPlane.constant -= Plane3D.distanceToPoint(cameraPlane, tmpMid);
}

//

function update(camera: Camera, props: StereoCameraProps, left: EyeCamera, right: EyeCamera) {
  // Copy the states

  copyStates(camera, left);
  copyStates(camera, right);

  // update the view offsets

  const w = Math.floor(camera.viewport.width / 2);
  const aspect = w / camera.viewport.height;

  left.viewport.width = w;
  right.viewport.x += w;
  right.viewport.width -= w;

  // update the projection and view matrices

  const eyeSepHalf = props.eyeSeparation / 2;
  const eyeSepOnProjection = (eyeSepHalf * camera.near) / props.focus;
  const ymax = camera.near * Math.tan(camera.lens.fov * 0.5);
  let xmin, xmax;

  // translate xOffset

  tmpEyeLeft[12] = -eyeSepHalf;
  tmpEyeRight[12] = eyeSepHalf;

  // for left eye

  xmin = -ymax * aspect + eyeSepOnProjection;
  xmax = ymax * aspect + eyeSepOnProjection;

  left.projection[0] = (2 * camera.near) / (xmax - xmin);
  left.projection[8] = (xmax + xmin) / (xmax - xmin);

  Mat4.mul(left.view, left.view, tmpEyeLeft);
  Mat4.mul(left.projectionView, left.projection, left.view);
  Mat4.invert(left.inverseProjectionView, left.projectionView);

  // for right eye

  xmin = -ymax * aspect - eyeSepOnProjection;
  xmax = ymax * aspect - eyeSepOnProjection;

  right.projection[0] = (2 * camera.near) / (xmax - xmin);
  right.projection[8] = (xmax + xmin) / (xmax - xmin);

  Mat4.mul(right.view, right.view, tmpEyeRight);
  Mat4.mul(right.projectionView, right.projection, right.view);
  Mat4.invert(right.inverseProjectionView, right.projectionView);

  // ensure enabled

  left.disabled = false;
  right.disabled = false;
}

//

function xrUpdate(camera: Camera, left: EyeCamera, right: EyeCamera, xr: { pose: XRViewerPose; graphics: GraphicsXR }) {
  _xrUpdate(camera, left, xr.pose.views[0], xr.graphics);
  if (xr.pose.views.length === 1) {
    right.disabled = true;
  } else {
    _xrUpdate(camera, right, xr.pose.views[1], xr.graphics);
  }
}

function _xrUpdate(camera: Camera, eye: EyeCamera, view: XRView, graphics: GraphicsXR) {
  copyStates(camera, eye);
  // viewport (top-left origin) and projection (GL clip depth) of the view
  if (!graphics.getView(view, eye)) {
    eye.disabled = true;
    return;
  }
  Mat4.fromArray(eye.view, view.transform.inverse.matrix, 0);
  Mat4.mul(eye.projectionView, eye.projection, eye.view);
  Mat4.invert(eye.inverseProjectionView, eye.projectionView);
  eye.disabled = false;
}
