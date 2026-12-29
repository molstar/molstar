/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Camera } from '../camera.js';
import { StereoCamera } from '../camera/stereo.js';
import { Viewport } from '../camera/util.js';
import { getStereoSplit } from '../passes/hi-z.js';

function stereo(viewport = Viewport.create(0, 0, 400, 200)) {
  const camera = new Camera(
    { position: Vec3.create(0, 0, 100), target: Vec3.create(0, 0, 0), radius: 30, radiusMax: 50 },
    viewport,
  );
  camera.update();
  const s = new StereoCamera(camera, { eyeSeparation: 0.062, focus: 10 });
  s.update();
  return { camera, s };
}

describe('stereo occlusion levels', () => {
  it("place the right eye's levels at the middle of the viewport, side by side", () => {
    const { camera, s } = stereo(Viewport.create(10, 20, 400, 200));
    expect(getStereoSplit(s, camera.viewport)).toBe(0.5);
  });

  it('build none where an eye is disabled or the eyes do not tile the viewport', () => {
    const { camera, s } = stereo();
    s.right.disabled = true;
    expect(getStereoSplit(s, camera.viewport)).toBeUndefined();
    s.right.disabled = false;
    expect(getStereoSplit(s, Viewport.create(0, 0, 400, 100))).toBeUndefined();
  });
});
