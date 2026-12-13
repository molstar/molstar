/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ButtonsType, InputObserver, ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { describe, expect, it } from 'vitest';
import type { Scene } from '../../scene/scene.js';
import { Camera } from '../camera.js';
import { TrackballControls, type TrackballControlsProps } from '../controls/trackball.js';

const Width = 800;
const Height = 600;

function setup(mode: Camera.Mode, props: Partial<TrackballControlsProps>) {
  const camera = new Camera({ mode, position: Vec3.create(0, 0, 50), target: Vec3(), up: Vec3.unitY });
  camera.setState({ radius: 10, radiusMax: 100 }, 0);
  camera.viewport = { x: 0, y: 0, width: Width, height: Height };
  camera.update();
  const input = InputObserver.create();
  Object.defineProperties(input, { width: { value: Width }, height: { value: Height }, pixelRatio: { value: 1 } });
  const controls = TrackballControls.create(input, camera, { boundingSphereVisible: { radius: 10 } } as Scene, props);
  Camera.getFrame(controls.viewport, camera);
  return { camera, input, controls };
}

/** the world point under window pixel `x`, `y` on the plane through the target facing the camera */
function pointUnder(camera: Camera, x: number, y: number) {
  const ray = camera.getRay(Ray3D(), x, y);
  const n = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), camera.position, camera.target));
  const t = Vec3.dot(Vec3.sub(Vec3(), camera.target, ray.origin), n) / Vec3.dot(ray.direction, n);
  return Vec3.scaleAndAdd(Vec3(), ray.origin, ray.direction, t);
}

const base = {
  pageX: 0,
  pageY: 0,
  dx: 0,
  dy: 0,
  buttons: ButtonsType.Flag.Auxilary,
  button: ButtonsType.Flag.Auxilary,
};

function wheel(input: InputObserver, x: number, y: number, spinY: number) {
  input.wheel.next({
    ...base,
    x,
    y,
    pageX: x,
    pageY: y,
    dz: spinY * 100,
    spinX: 0,
    spinY,
    modifiers: ModifiersKeys.None,
  });
}

/** a pinch whose first touch landed at (40, 50), its centre at `centerX`, `centerY` (page offset by 1000) */
function pinch(input: InputObserver, centerX: number, centerY: number, fractionDelta: number, isStart: boolean) {
  input.pinch.next({
    isStart,
    distance: 100,
    delta: 0,
    fraction: 1,
    fractionDelta,
    startX: 40,
    startY: 50,
    centerPageX: centerX + 1000,
    centerPageY: centerY + 1000,
    centerX,
    centerY,
    // zoom alone: a pinch matching `dragPan` would pan too
    buttons: ButtonsType.Flag.Auxilary,
    button: ButtonsType.Flag.Auxilary,
    modifiers: ModifiersKeys.None,
  });
}

function expectUnder(camera: Camera, point: Vec3, x: number, y: number) {
  const projected = camera.project(Vec4(), point);
  expect(Math.abs(projected[0] - x)).toBeLessThan(0.5);
  expect(Math.abs(projected[1] - y)).toBeLessThan(0.5);
}

describe('the trackball zooms about the pointer', () => {
  for (const mode of ['perspective', 'orthographic'] as const) {
    it(`keeps the point under the pointer across wheel ticks in and out (${mode})`, () => {
      const { camera, input, controls } = setup(mode, { zoomAbout: 'pointer' });
      const [x, y] = [620, 140];
      const point = pointUnder(camera, x, y);
      const distance0 = Vec3.distance(camera.position, camera.target);
      let t = 16;
      for (const spin of [-1, -1, 1]) {
        wheel(input, x, y, spin);
        controls.update(t);
        camera.update();
        t += 16;
        expectUnder(camera, point, x, y);
      }
      // the zoom as about the target: the eye's distance scaled by the same factors
      const f = (d: number) => 1 + d * controls.props.zoomSpeed;
      const max = controls.props.maxWheelDelta;
      expect(Vec3.distance(camera.position, camera.target)).toBeCloseTo(distance0 * f(-max) * f(-max) * f(max), 6);
      controls.dispose();
      input.dispose();
    });
  }

  it('keeps the point under the pinch about its centre', () => {
    const { camera, input, controls } = setup('perspective', { zoomAbout: 'pointer' });
    const [x, y] = [150, 420];
    const point = pointUnder(camera, x, y);
    pinch(input, x, y, 0, true);
    let t = 16;
    for (const fd of [-0.05, -0.05, 0.02]) {
      pinch(input, x, y, fd, false);
      controls.update(t);
      camera.update();
      t += 16;
      expectUnder(camera, point, x, y);
    }
    controls.dispose();
    input.dispose();
  });

  it('keeps the point under the pointer where the distance is clamped', () => {
    const { camera, input, controls } = setup('perspective', { zoomAbout: 'pointer', minDistance: 49.5 });
    const [x, y] = [620, 140];
    const point = pointUnder(camera, x, y);
    wheel(input, x, y, -1);
    controls.update(16);
    camera.update();
    expect(Vec3.distance(camera.position, camera.target)).toBeCloseTo(49.5, 6);
    expectUnder(camera, point, x, y);
    controls.dispose();
    input.dispose();
  });

  it("zooms about the target by default ('target')", () => {
    const { camera, input, controls } = setup('perspective', {});
    expect(controls.props.zoomAbout).toBe('target');
    wheel(input, 620, 140, -1);
    controls.update(16);
    camera.update();
    expect(Array.from(camera.target)).toEqual([0, 0, 0]);
    const direction = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), camera.position, camera.target));
    expect(direction[2]).toBeCloseTo(1, 12);
    const max = controls.props.maxWheelDelta;
    expect(Vec3.distance(camera.position, camera.target)).toBeCloseTo(50 * (1 - max * controls.props.zoomSpeed), 6);
    controls.dispose();
    input.dispose();
  });
});
