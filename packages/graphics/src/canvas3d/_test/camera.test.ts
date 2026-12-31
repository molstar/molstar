/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Camera } from '../camera.js';
import { StereoCamera } from '../camera/stereo.js';
import { Viewport, cameraProject, cameraUnproject, getTargetProjection } from '../camera/util.js';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { clearJitter, setJitter } from '../passes/jitter.js';
import { ViewHistory } from '../view-history.js';

describe('camera', () => {
  it('project/unproject', () => {
    const proj = Mat4.perspective(Mat4(), -1, 1, 1, -1, 1, 100);
    const invProj = Mat4.invert(Mat4(), proj);

    const c = Vec4();
    const po = Vec3();

    const vp = Viewport.create(0, 0, 100, 100);
    const pi = Vec3.create(0, 0, 1);
    cameraProject(c, pi, vp, proj);
    expect(Vec4.equals(c, Vec4.create(50, 50, 2.020202, -1))).toBe(true);
    cameraUnproject(po, c, vp, invProj);
    expect(Vec3.equals(po, pi)).toBe(true);

    Vec3.set(pi, 0.5, 0.5, 1);
    cameraProject(c, pi, vp, proj);
    cameraUnproject(po, c, vp, invProj);
    expect(Vec3.equals(po, pi)).toBe(true);

    Viewport.set(vp, 50, 50, 100, 100);
    Vec3.set(pi, 0.5, 0.5, 1);
    cameraProject(c, pi, vp, proj);
    cameraUnproject(po, c, vp, invProj);
    expect(Vec3.equals(po, pi)).toBe(true);
  });

  it('window coordinates have a top-left origin', () => {
    const proj = Mat4.ortho(Mat4(), -1, 1, 1, -1, 1, 100);
    const vp = Viewport.create(10, 20, 100, 100);
    const c = Vec4();
    // up in view space is up on screen, i.e. a smaller window y
    cameraProject(c, Vec3.create(0, 0.5, -10), vp, proj);
    expect(c[0]).toBeCloseTo(60);
    expect(c[1]).toBeCloseTo(45);
  });

  describe('crop', () => {
    // a 400 × 200 frame, of which the 150 × 120 part at (100, 30) is the viewport, placed at (20, 10) on the canvas
    const frame = Viewport.create(20 - 100, 10 - 30, 400, 200);
    const part = Viewport.create(20, 10, 150, 120);
    const points = [Vec3.create(0, 0, 0), Vec3.create(3, -2, 1), Vec3.create(-4, 1.5, -2), Vec3.create(1, 2.5, 3)];

    function cameras(mode: Camera.Mode, jitter?: number[]) {
      const state = { mode, position: Vec3.create(2, 3, 20), target: Vec3.create(0, 0, 0), radiusMax: 20 };
      const full = new Camera(state, Viewport.clone(frame));
      const cropped = new Camera(state, Viewport.clone(part));
      Camera.setCrop(cropped.crop, frame.width, frame.height, part.x - frame.x, part.y - frame.y);
      for (const c of [full, cropped]) {
        c.update();
        if (jitter) setJitter(c, jitter);
      }
      return { full, cropped };
    }

    for (const mode of ['perspective', 'orthographic'] as const) {
      for (const jitter of [undefined, [0.25, -0.375]]) {
        it(`projects a point of the frame onto the same pixel (${mode}${jitter ? ', jittered' : ''})`, () => {
          const { full, cropped } = cameras(mode, jitter);
          const a = Vec4();
          const b = Vec4();
          for (const p of points) {
            full.project(a, p);
            cropped.project(b, p);
            expect(b[0]).toBeCloseTo(a[0], 6);
            expect(b[1]).toBeCloseTo(a[1], 6);
            expect(b[2]).toBeCloseTo(a[2], 6);
          }
        });
      }

      it(`measures the view by the frame (${mode})`, () => {
        const { full, cropped } = cameras(mode);
        expect(Camera.getFrame(Viewport.zero(), cropped)).toEqual(frame);
        expect(cropped.zoom).toBeCloseTo(full.zoom, 9);
        expect(cropped.getTargetDistance(5)).toBeCloseTo(full.getTargetDistance(5), 9);
        expect(cropped.getPixelSize(points[1])).toBeCloseTo(full.getPixelSize(points[1]), 9);
      });
    }
  });

  describe('the projection onto the whole target', () => {
    const whole = Viewport.create(0, 0, 400, 300);
    // off its middle both ways
    const part = Viewport.create(250, 40, 120, 90);

    for (const mode of ['perspective', 'orthographic'] as const) {
      const camera = (viewport: Viewport) => {
        const state = { mode, position: Vec3.create(2, 3, 20), target: Vec3.create(0, 0, 0), radiusMax: 20 };
        const c = new Camera(state, viewport);
        c.update();
        return c;
      };

      it(`projects a point onto the pixel the view does (${mode})`, () => {
        const c = camera(part);
        const projection = getTargetProjection(Mat4(), c.projection, part, whole.width, whole.height);
        const projectionView = Mat4.mul(Mat4(), projection, c.view);
        const a = Vec4();
        const b = Vec4();
        for (const p of [Vec3.create(0, 0, 0), Vec3.create(3, -2, 1), Vec3.create(-4, 1.5, -2)]) {
          c.project(a, p);
          cameraProject(b, p, whole, projectionView);
          for (let i = 0; i < 4; ++i) expect(b[i]).toBeCloseTo(a[i], 6);
        }
      });

      it(`is the view's own where the view is the whole target (${mode})`, () => {
        const { projection } = camera(whole);
        const { width, height } = whole;
        expect(Mat4.areEqual(getTargetProjection(Mat4(), projection, whole, width, height), projection, 0)).toBe(true);
      });
    }
  });

  describe('clipping', () => {
    // the camera 100 from its target, the scene's radius 40 (its front at 60, its back at 140), clipped to 10 around the target
    function planes(clip: Partial<Camera.Snapshot>) {
      const camera = new Camera(
        {
          position: Vec3.create(0, 0, 100),
          target: Vec3.create(0, 0, 0),
          radius: 10,
          radiusMax: 40,
          minNear: 1,
          ...clip,
        },
        Viewport.create(0, 0, 100, 100),
      );
      camera.update();
      return [camera.near, camera.far];
    }

    it('clips both sides by the radius', () => {
      expect(planes({})).toEqual([90, 110]);
    });

    it('keeps the front with near off', () => {
      expect(planes({ clipNear: false })).toEqual([60, 110]);
    });

    it('keeps the back with far off', () => {
      expect(planes({ clipFar: false })).toEqual([90, 140]);
    });

    it('keeps both sides with near and far off', () => {
      expect(planes({ clipNear: false, clipFar: false })).toEqual([60, 140]);
    });

    it('copies and compares clipNear', () => {
      const a = Camera.createDefaultSnapshot();
      const b = Camera.copySnapshot(Camera.createDefaultSnapshot(), { clipNear: false });
      expect(b.clipNear).toBe(false);
      expect(Camera.areSnapshotsEqual(a, b)).toBe(false);
      expect(Camera.areSnapshotsEqual(a, Camera.copySnapshot(Camera.createDefaultSnapshot(), a))).toBe(true);
    });
  });

  it("tells no change for a sample's jitter, the projection jittered and restored; a move told", () => {
    const camera = new Camera(
      { position: Vec3.create(2, 3, 20), target: Vec3.create(0, 0, 0), radiusMax: 20 },
      Viewport.create(0, 0, 300, 200),
    );
    camera.update();
    const unjittered = Mat4.copy(Mat4(), camera.projection);
    let changes = 0;
    const sub = camera.changed.subscribe(() => ++changes);
    setJitter(camera, [0.25, -0.375]);
    expect(Mat4.areEqual(camera.projection, unjittered, 0)).toBe(false);
    clearJitter(camera);
    expect(Array.from(camera.projection)).toEqual(Array.from(unjittered));
    // the frame's update after the samples: nothing changed since the last told
    expect(camera.update()).toBe(false);
    expect(changes).toBe(0);
    camera.position = Vec3.create(2, 3, 25);
    expect(camera.update()).toBe(true);
    expect(changes).toBe(1);
    sub.unsubscribe();
  });

  it('culls jittered samples as the camera unjittered, to the bit, until the jitter is cleared', () => {
    const camera = new Camera(
      { position: Vec3.create(2, 3, 20), target: Vec3.create(0, 0, 0), radiusMax: 20 },
      Viewport.create(0, 0, 300, 200),
    );
    camera.update();
    // as the renderer makes them (`Renderer.update`)
    const frustum = Frustum3D.fromProjectionMatrix(Frustum3D(), camera.projectionView);
    const cameraPlane = Plane3D.copy(Plane3D(), frustum[Frustum3D.PlaneIndex.Near]);
    cameraPlane.constant -= Plane3D.distanceToPoint(
      cameraPlane,
      Mat4.getTranslation(Vec3(), Mat4.invert(Mat4(), camera.view)),
    );
    const unjittered = Mat4.copy(Mat4(), camera.projectionView);
    expect(camera.cullView).toBeUndefined();
    for (const offset of [
      [0, 0],
      [0.25, -0.375],
      [-0.5, 0.125],
    ]) {
      setJitter(camera, offset);
      const view = camera.cullView!;
      expect(view).toBeDefined();
      for (let i = 0; i < 6; ++i) {
        expect(Array.from(view.frustum[i as Frustum3D.PlaneIndex].normal)).toEqual(
          Array.from(frustum[i as Frustum3D.PlaneIndex].normal),
        );
        expect(view.frustum[i as Frustum3D.PlaneIndex].constant).toBe(frustum[i as Frustum3D.PlaneIndex].constant);
      }
      expect(Array.from(view.cameraPlane.normal)).toEqual(Array.from(cameraPlane.normal));
      expect(view.cameraPlane.constant).toBe(cameraPlane.constant);
    }
    // the samples drawn jittered all the same
    expect(Mat4.areEqual(camera.projectionView, unjittered, 1e-9)).toBe(false);
    clearJitter(camera);
    expect(camera.cullView).toBeUndefined();
  });

  it.each(['perspective', 'orthographic'] as const)('jitters the view it last was updated to: %s', (mode) => {
    const viewport = Viewport.create(0, 0, 300, 200);
    const start = { mode, position: Vec3.create(2, 3, 20), target: Vec3.create(0, 0, 0), radiusMax: 20 };
    const camera = new Camera(start, viewport);
    const stereo = new StereoCamera(camera);
    stereo.update();
    const offset = [0.25, -0.375];
    // what an update with the offset on gives, to the bit
    const other = new Camera(start, viewport);
    Camera.setViewOffset(other.viewOffset, 300, 200, offset[0], offset[1], 300, 200);
    other.viewOffset.enabled = true;
    other.update();

    let told = 0;
    camera.changed.subscribe(() => void (told += 1));
    const unjittered = Mat4.clone(camera.projectionView);
    const eyes = [Mat4.clone(stereo.left.projectionView), Mat4.clone(stereo.right.projectionView)];
    // moved meanwhile, as by a host as a frame starts
    camera.setState({ position: Vec3.create(20, 3, 5), fov: 1, mode: 'perspective' }, 0);
    setJitter(camera, offset);
    expect(camera.projectionView).toEqual(other.projectionView);
    expect(camera.inverseProjectionView).toEqual(other.inverseProjectionView);
    clearJitter(camera);
    expect(camera.projectionView).toEqual(unjittered);
    setJitter(stereo, offset);
    clearJitter(stereo);
    expect([stereo.left.projectionView, stereo.right.projectionView]).toEqual(eyes);
    expect(told).toBe(0);
    // the move the next update's
    expect(camera.update()).toBe(true);
    expect(told).toBe(1);
    expect(camera.projectionView).not.toEqual(unjittered);
  });

  it('is of the view a frame drew until an update finds another, whatever its state and samples do', () => {
    const camera = new Camera(
      { position: Vec3.create(2, 3, 20), target: Vec3.create(0, 0, 0), radiusMax: 20 },
      Viewport.create(0, 0, 300, 200),
    );
    const history = new ViewHistory();
    camera.update();
    expect(history.hasMoved(camera)).toBe(false);
    history.setDrawn(camera, camera.viewVersion, 0);
    // less than what an update takes for a move (the last steps of a damped one): none of it in the matrices
    const [view, projection] = [Mat4.clone(camera.view), Mat4.clone(camera.projection)];
    camera.state.position[0] += 1e-9;
    expect(camera.update()).toBe(false);
    expect([camera.view, camera.projection]).toEqual([view, projection]);
    setJitter(camera, [0.25, -0.375]);
    clearJitter(camera);
    expect([camera.view, camera.projection]).toEqual([view, projection]);
    expect(history.hasMoved(camera)).toBe(false);
    // a move, whoever updated the camera to it
    camera.state.position[0] += 1;
    expect(history.hasMoved(camera)).toBe(false);
    camera.update();
    expect(camera.update()).toBe(false);
    expect(history.hasMoved(camera)).toBe(true);
    history.setDrawn(camera, camera.viewVersion, 0);
    expect(history.hasMoved(camera)).toBe(false);
    // moved in a further sample, that over ones of the view before
    const before = camera.viewVersion;
    camera.state.position[0] += 1;
    camera.update();
    history.setDrawn(camera, before, 0);
    expect(history.hasMoved(camera)).toBe(true);
  });

  it.each(['perspective', 'orthographic'] as const)('keeps its view where its state or size has none: %s', (mode) => {
    const camera = new Camera(
      { mode, position: Vec3.create(2, 3, 20), target: Vec3.create(0, 0, 0), radiusMax: 20 },
      Viewport.create(0, 0, 300, 200),
    );
    camera.update();
    const view = Mat4.clone(camera.projectionView);
    const inverse = Mat4.clone(camera.inverseProjectionView);
    const planes = () => [camera.near, camera.far, camera.zoom];
    const before = planes();
    const getSample = () => {
      setJitter(camera, [0.25, -0.375]);
      const sample = Mat4.clone(camera.projectionView);
      clearJitter(camera);
      return sample;
    };
    const expectKept = () => {
      expect(camera.projectionView).toEqual(view);
      expect(camera.inverseProjectionView).toEqual(inverse);
    };
    const sample = getSample();
    expectKept();

    // along its up, from further away: samples of the view before
    const { position } = camera.getSnapshot();
    camera.setState({ position: Vec3.create(0, 90, 0), fov: 1 }, 0);
    expect(camera.update()).toBe(false);
    expect(planes()).toEqual(before);
    expect(getSample()).toEqual(sample);
    expectKept();
    camera.setState({ position, fov: Camera.createDefaultSnapshot().fov }, 0);
    expect(camera.update()).toBe(false);

    // no size (a hidden container), and shown again
    Viewport.set(camera.viewport, 0, 0, 300, 0);
    camera.update();
    getSample();
    Viewport.set(camera.viewport, 0, 0, 300, 200);
    camera.update();
    expectKept();
  });

  it("culls a stereo view's jittered samples as its unjittered eyes, a moved one anew", () => {
    const camera = new Camera(
      { position: Vec3.create(2, 3, 20), target: Vec3.create(0, 0, 0), radiusMax: 20 },
      Viewport.create(0, 0, 300, 200),
    );
    const stereo = new StereoCamera(camera);
    stereo.update();
    const getView = () => {
      const { frustum, cameraPlane } = stereo.left.cullView!;
      const planes = [0, 1, 2, 3, 4, 5].map((i) => frustum[i as Frustum3D.PlaneIndex]);
      return [...planes, cameraPlane].flatMap((p) => [...p.normal, p.constant]);
    };
    const unjittered = getView();
    const eye = Mat4.clone(stereo.right.projectionView);
    setJitter(stereo, [0.25, -0.375]);
    expect(Mat4.areEqual(stereo.right.projectionView, eye, 1e-9)).toBe(false);
    expect(getView()).toEqual(unjittered);
    expect(stereo.right.cullView).toBe(stereo.left.cullView);
    clearJitter(stereo);
    expect(getView()).toEqual(unjittered);
    camera.position = Vec3.create(2, 3, 25);
    stereo.update();
    const moved = getView();
    expect(moved).not.toEqual(unjittered);
    // a host's own offset is no sample's: the camera followed with it on too
    Camera.setViewOffset(camera.viewOffset, 600, 400, 0, 0, 300, 200);
    camera.viewOffset.enabled = true;
    camera.position = Vec3.create(20, 3, 5);
    stereo.update();
    expect(getView()).not.toEqual(moved);
  });
});
