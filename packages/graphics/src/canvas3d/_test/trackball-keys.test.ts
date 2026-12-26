/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Binding } from '@molstar/core/util/binding';
import { InputObserver, type ModifiersKeys, ModifiersKeys as M } from '@molstar/core/util/input/input-observer';
import { describe, expect, it, vi } from 'vitest';
import type { Scene } from '../../scene/scene.js';
import { Camera } from '../camera.js';
import { DefaultTrackballBindings, TrackballControls } from '../controls/trackball.js';

// The camera's keys (controls.md §1): a key bound with modifiers stops when let go whatever is held by then, and a page
// key the camera takes does not scroll the page as well.

function setup() {
  const camera = new Camera({ position: Vec3.create(0, 0, 50), target: Vec3(), up: Vec3.unitY });
  camera.setState({ radius: 10, radiusMax: 100 }, 0);
  camera.viewport = { x: 0, y: 0, width: 800, height: 600 };
  camera.update();
  const input = InputObserver.create();
  Object.defineProperties(input, { width: { value: 800 }, height: { value: 600 }, pixelRatio: { value: 1 } });
  const controls = TrackballControls.create(input, camera, { boundingSphereVisible: { radius: 10 } } as Scene, {});
  Camera.getFrame(controls.viewport, camera);
  controls.setAttribs({
    bindings: {
      ...DefaultTrackballBindings,
      keyMoveUp: Binding([Binding.TriggerKey('PageUp', M.create())], 'Move up'),
    },
  });
  controls.start(1);
  let t = 1;
  /** how far the camera goes in a frame */
  const step = () => {
    const y = camera.position[1];
    controls.update((t += 16));
    return camera.position[1] - y;
  };
  const key = (code: string, modifiers: ModifiersKeys = M.create()) => {
    const preventDefault = vi.fn();
    return { code, key: code, modifiers, x: 100, y: 100, pageX: 100, pageY: 100, preventDefault };
  };
  return { input, step, key, controls, camera };
}

describe('the camera’s keys', () => {
  it('Page Up moves it while held, and the page stays', () => {
    const { input, step, key } = setup();
    step();
    const down = key('PageUp');
    input.keyDown.next(down as never);
    expect(down.preventDefault).toHaveBeenCalled();
    expect(step()).not.toBe(0);
    // let go with Shift down since: it stops
    input.keyUp.next(key('PageUp', M.create({ shift: true })) as never);
    expect(step()).toBe(0);
  });

  it('what a person moves is counted, a spin never', () => {
    const { input, step, key, controls, camera } = setup();
    controls.setProps({ animate: { name: 'spin', params: { speed: 1, axis: Vec3.unitY } } } as never);
    const at0 = camera.placements;
    for (let i = 0; i < 5; i++) step();
    expect(camera.placements - at0).toBe(0);
    input.keyDown.next(key('KeyZ') as never);
    expect(camera.placements - at0).toBe(0);
    input.keyDown.next(key('PageUp') as never);
    expect(camera.placements - at0).toBe(1);
    const at = { x: 100, y: 100, buttons: 1, modifiers: M.create(), dx: 0, dy: 0 };
    input.drag.next({ ...at, isStart: true } as never);
    expect(camera.placements - at0).toBe(1);
    input.drag.next({ ...at, x: 120, dx: 20, isStart: false } as never);
    expect(camera.placements - at0).toBe(2);
    // a view set counts, its frame of what runs on not, nor a camera's other settings
    camera.setState({ position: Vec3.create(0, 0, 40) });
    camera.setState({ position: Vec3.create(0, 0, 41) }, 0, { runsOn: true });
    camera.setState({ fov: 1 });
    expect(camera.placements - at0).toBe(3);
  });

  it('a page key that is not the camera’s, or with a modifier it has not, stays the page’s', () => {
    const { input, step, key } = setup();
    step();
    for (const down of [key('PageDown'), key('PageUp', M.create({ control: true }))]) {
      input.keyDown.next(down as never);
      expect(down.preventDefault).not.toHaveBeenCalled();
      expect(step()).toBe(0);
    }
  });
});
