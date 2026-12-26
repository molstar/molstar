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
import { TrackballControls, type TrackballControlsProps } from '../controls/trackball.js';

// A pinch follows the fingers (controls.md §2): the distance times where they began over where they are, whatever the
// frame rate, the damping its glide only. The wheel's damped zoom is as it was.

const Width = 800;
const Height = 600;
const Frames = [8, 16, 40] as const;

function setup(props: Partial<TrackballControlsProps> = {}) {
  const camera = new Camera({ position: Vec3.create(0, 0, 50), target: Vec3(), up: Vec3.unitY });
  camera.setState({ radius: 10, radiusMax: 100 }, 0);
  camera.viewport = { x: 0, y: 0, width: Width, height: Height };
  camera.update();
  const input = InputObserver.create();
  Object.defineProperties(input, { width: { value: Width }, height: { value: Height }, pixelRatio: { value: 1 } });
  const controls = TrackballControls.create(input, camera, { boundingSphereVisible: { radius: 10 } } as Scene, {
    staticMoving: false,
    ...props,
  });
  Camera.getFrame(controls.viewport, camera);
  let now = 1;
  controls.update(now);
  return {
    camera,
    input,
    /** `n` frames of `ms`, and the distance after them */
    frames(ms: number, n: number) {
      for (let i = 0; i < n; i++) controls.update((now += ms));
      return Vec3.distance(camera.position, camera.target);
    },
  };
}

const at = { x: 400, y: 300, pageX: 400, pageY: 300, button: ButtonsType.Flag.Auxilary, modifiers: ModifiersKeys.None };
const wheel = (input: InputObserver, spinY: number) =>
  input.wheel.next({ ...at, spinX: 0, spinY, dz: spinY * 100, buttons: ButtonsType.Flag.Auxilary });

/** two fingers apart by each of `distances`, a frame of `ms` after each; as the input observer tells them */
function pinch(s: ReturnType<typeof setup>, distances: readonly number[], ms: number, centers?: readonly number[]) {
  let last = 1;
  distances.forEach((distance, i) => {
    const fraction = distances[0] / distance;
    const x = centers?.[i] ?? 400;
    s.input.pinch.next({
      ...{ isStart: i === 0, distance, delta: distances[0] - distance, fraction, fractionDelta: fraction - last },
      ...{ startX: 400, startY: 300, centerX: x, centerY: 300, centerPageX: x, centerPageY: 300 },
      buttons: ButtonsType.Flag.Secondary | ButtonsType.Flag.Auxilary,
      button: ButtonsType.Flag.Secondary,
      modifiers: ModifiersKeys.None,
    });
    last = fraction;
    s.frames(ms, 1);
  });
}

describe('the zoom of the trackball, damped', () => {
  it('a wheel tick is as it was: the remaining change scales the distance on each frame', () => {
    for (const ms of Frames) {
      const s = setup();
      wheel(s.input, 1);
      let [d, rest] = [50, 0.02]; // `maxWheelDelta`
      for (let i = 0; i < 12; i++) {
        d *= 1 + rest * 7;
        rest *= 0.8 ** (ms / (1000 / 60));
        expect(s.frames(ms, 1)).toBeCloseTo(d, 6);
      }
    }
  });

  for (const props of [{ staticMoving: false }, { staticMoving: true }, { zoomAbout: 'pointer' as const }])
    it(`a pinch follows the fingers at any frame rate (${JSON.stringify(props)})`, () => {
      for (const [distances, factor] of [
        [[60, 64, 68, 72, 76], 60 / 76],
        [[200, 220, 250, 270, 300], 200 / 300],
        [[300, 250, 180, 150], 2],
        [[100, 180, 100], 1],
      ] as const)
        for (const ms of Frames) {
          const s = setup(props);
          pinch(s, distances, ms);
          expect(s.frames(ms, 200)).toBeCloseTo(50 * factor, 3);
        }
    });

  it('it glides there, never past it', () => {
    const s = setup();
    pinch(s, [200, 300], 16);
    let last = 50;
    for (let i = 0; i < 40; i++) {
      const d = s.frames(16, 1);
      expect(d).toBeLessThanOrEqual(last);
      expect(d).toBeGreaterThan(50 * (2 / 3) - 1e-6);
      last = d;
    }
    expect(last).toBeCloseTo(50 * (2 / 3), 1);
  });

  it('two fingers moved together pan and zoom nothing', () => {
    const s = setup();
    pinch(s, [200, 200, 200], 16, [400, 440, 480]);
    expect(s.frames(16, 200)).toBeCloseTo(50, 6);
    expect(s.camera.target[0]).toBeLessThan(-1);
  });
});

describe('an eased move under way', () => {
  const eased = () => {
    const s = setup();
    s.camera.setState({ position: Vec3.create(0, 0, 20), target: Vec3() }, 250);
    let now = 100;
    /** the canvas's tick: the controls first, then the move */
    const tick = (n: number) => {
      for (let i = 0; i < n; i++) {
        s.frames(16, 1);
        s.camera.transition.tick((now += 16));
      }
    };
    tick(4);
    const from = Vec3.distance(s.camera.position, s.camera.target);
    expect(from).toBeLessThan(50);
    expect(from).toBeGreaterThan(20);
    return { ...s, tick, from };
  };
  const drag = (input: InputObserver, x: number, isStart: boolean) =>
    input.drag.next({
      ...{ x, y: 300, dx: 0, dy: 0, pageX: x, pageY: 300, isStart, useDelta: false },
      ...{ buttons: ButtonsType.Flag.Primary, button: ButtonsType.Flag.Primary, modifiers: ModifiersKeys.None },
    } as never);

  it('a drag stops it where it is and turns from there', () => {
    const s = eased();
    drag(s.input, 400, true);
    // held still is no turn: the move goes on
    expect(s.camera.transition.inTransition).toBe(true);
    drag(s.input, 460, false);
    expect(s.camera.transition.inTransition).toBe(false);
    s.tick(30);
    expect(Vec3.distance(s.camera.position, s.camera.target)).toBeCloseTo(s.from, 4);
    expect(Math.abs(s.camera.position[0])).toBeGreaterThan(1);
  });

  it('a wheel and a pinch zoom from where it is', () => {
    const w = eased();
    wheel(w.input, 1);
    w.tick(30);
    expect(Vec3.distance(w.camera.position, w.camera.target)).toBeGreaterThan(w.from);
    const s = eased();
    pinch(s, [100, 200], 16);
    s.tick(60);
    expect(Vec3.distance(s.camera.position, s.camera.target) / s.from).toBeCloseTo(0.5, 1);
  });

  it('what is no view of a person’s but the scene’s (how far it reaches) is where the move went', () => {
    const s = setup();
    s.camera.setState({ position: Vec3.create(0, 0, 20), target: Vec3(), radiusMax: 300 }, 250);
    s.camera.placed();
    expect(s.camera.state.radiusMax).toBe(300);
  });
});
