/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ButtonsType, InputObserver, ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { describe, expect, it } from 'vitest';
import type { Scene } from '../../scene/scene.js';
import { Camera } from '../camera.js';
import { TrackballControls } from '../controls/trackball.js';

// A drag's points are read in one unit, the element's CSS px times the input's pixel ratio against the frame in drawing
// buffer px, so a ratio changed under a held drag (the frame resized) turns the next move as far as without the change;
// and the element's place on the page does not enter (controls.md §1).

const Width = 800;
const Height = 600;

function setup(pixelRatio: number) {
  const state = { pixelRatio };
  const camera = new Camera({ position: Vec3.create(0, 0, 50), target: Vec3(), up: Vec3.unitY });
  camera.setState({ radius: 10, radiusMax: 100 }, 0);
  const input = InputObserver.create();
  Object.defineProperties(input, {
    width: { value: Width },
    height: { value: Height },
    pixelRatio: { get: () => state.pixelRatio },
  });
  const controls = TrackballControls.create(input, camera, { boundingSphereVisible: { radius: 10 } } as Scene, {});
  /** the canvas's resize: the frame in drawing buffer px at the ratio */
  const resize = (ratio: number) => {
    state.pixelRatio = ratio;
    camera.viewport = { x: 0, y: 0, width: Width * ratio, height: Height * ratio };
    camera.update();
    Camera.getFrame(controls.viewport, camera);
  };
  resize(pixelRatio);
  return { camera, input, controls, resize };
}

function drag(
  input: InputObserver,
  x: number,
  y: number,
  isStart: boolean,
  pageOffset = 0,
  buttons: ButtonsType = ButtonsType.Flag.Primary,
) {
  input.drag.next({
    x,
    y,
    pageX: x + pageOffset,
    pageY: y + pageOffset,
    dx: 0,
    dy: 0,
    isStart,
    buttons,
    button: buttons,
    modifiers: ModifiersKeys.None,
  });
}

/** the angle in degrees the camera's eye turned through */
function turned(camera: Camera, eye: Vec3) {
  const now = Vec3.sub(Vec3(), camera.position, camera.target);
  return (Vec3.angle(eye, now) * 180) / Math.PI;
}

/** a drag of 10 px from the centre, the ratio changed to `then` between its start and its move */
function dragAcross(ratio: number, then: number, pageOffset = 0) {
  const { camera, input, controls, resize } = setup(ratio);
  const eye = Vec3.sub(Vec3(), camera.position, camera.target);
  drag(input, Width / 2, Height / 2, true, pageOffset);
  controls.update(16);
  resize(then);
  drag(input, Width / 2 + 10, Height / 2, false, pageOffset);
  controls.update(32);
  const angle = turned(camera, eye);
  controls.dispose();
  return angle;
}

/** the distance the target moved for a pan of 10 px from the centre, the ratio changed to `then` between */
function panAcross(ratio: number, then: number) {
  const { camera, input, controls, resize } = setup(ratio);
  const target = Vec3.clone(camera.target);
  drag(input, Width / 2, Height / 2, true, 0, ButtonsType.Flag.Secondary);
  controls.update(16);
  resize(then);
  drag(input, Width / 2 + 10, Height / 2, false, 0, ButtonsType.Flag.Secondary);
  controls.update(32);
  const moved = Vec3.distance(target, camera.target);
  controls.dispose();
  return moved;
}

describe("the trackball's drag points", () => {
  it('turn a move as far after a pixel ratio changed under a held drag as without', () => {
    const steady = dragAcross(2, 2);
    expect(steady).toBeGreaterThan(0.5);
    expect(dragAcross(2, 1.7)).toBeCloseTo(steady, 0);
    expect(dragAcross(1, 2)).toBeCloseTo(steady, 0);
  });

  it('turn a move as far at any pixel ratio, wherever the element is on the page', () => {
    const steady = dragAcross(1, 1);
    expect(dragAcross(2, 2)).toBeCloseTo(steady, 1);
    expect(dragAcross(1, 1, 300)).toBeCloseTo(steady, 1);
  });

  it('pan a move as far at any pixel ratio and across a change', () => {
    const steady = panAcross(1, 1);
    expect(steady).toBeGreaterThan(0.01);
    expect(panAcross(2, 2)).toBeCloseTo(steady, 3);
    expect(panAcross(2, 1.7)).toBeCloseTo(steady, 3);
  });
});
