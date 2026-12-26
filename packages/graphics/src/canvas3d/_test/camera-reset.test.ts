/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { CameraResetMargin, type Canvas3DCameraResetHost, createCanvas3DCameraReset } from '../camera-reset.js';

type Renderable = {
  state: { visible: boolean; partial?: boolean; addition?: boolean };
  values: { boundingSphere: { ref: { value: Sphere3D } } };
};

function renderable(center: [number, number, number], radius: number, partial?: boolean): Renderable {
  return {
    state: { visible: true, partial },
    values: { boundingSphere: { ref: { value: Sphere3D.create(Vec3.create(...center), radius) } } },
  };
}

/** a scene of `renderables` (their union its visible bounds before a commit), a camera focused at `target` */
function setup(before: Renderable[], target: [number, number, number], radius: number) {
  const scene = {
    renderables: [...before],
    boundingSphereVisible: Sphere3D.create(Vec3.create(0, 0, 0), 4200),
  };
  const camera = {
    state: { radiusMax: 4200, target: Vec3.create(...target), radius },
    transition: { inTransition: false },
    getSettledSnapshot: () => camera.state,
  };
  const host = {
    parts: { camera, scene, props: { camera: { manualReset: false } }, attribs: {} },
    controls: { props: { autoAdjustMinMaxDistance: { name: 'off', params: {} } } },
    isXRPresenting: () => false,
    resetXRScale: () => {},
    getSceneRadius: () => 4200,
    getContent: () => [],
  } as unknown as Canvas3DCameraResetHost;
  return { reset: createCanvas3DCameraReset(host), scene };
}

describe('camera reset', () => {
  // a cell's whole, and a view zoomed into part of it, off its center
  const whole = () => renderable([0, 0, 0], 4170);
  const target: [number, number, number] = [-870, 1390, 20];

  it('follows an object added out of the old bounds', () => {
    const { reset, scene } = setup([whole()], target, 690);
    reset.beforeCommit();
    scene.renderables.push(renderable([-1500, 1900, 0], 2500));
    reset.afterCommit(false);
    expect(reset.requested).toBe(true);
  });

  it('does not follow the same content drawn a little larger (cartoon for spacefill, a list on a page store)', () => {
    const { reset, scene } = setup([whole()], target, 690);
    reset.beforeCommit();
    scene.renderables.length = 0;
    // a tenth larger, its center moved a little: within the margin
    scene.renderables.push(renderable([60, -40, 0], 4170 * 1.1));
    reset.afterCommit(false);
    expect(reset.requested).toBe(false);
  });

  it('follows a small object added off the old bounds, within a part of theirs', () => {
    const { reset, scene } = setup([whole()], target, 690);
    reset.beforeCommit();
    // a protein 330 Å past a cell's bounds: within 15% of the cell's radius, not of its own
    scene.renderables.push(renderable([-4500, 0, 0], 30));
    reset.afterCommit(false);
    expect(reset.requested).toBe(true);
  });

  it('follows the same content drawn much larger', () => {
    const { reset, scene } = setup([whole()], target, 690);
    reset.beforeCommit();
    scene.renderables.length = 0;
    scene.renderables.push(renderable([0, 0, 0], 4200 * (1 + CameraResetMargin) + 10));
    reset.afterCommit(false);
    expect(reset.requested).toBe(true);
  });

  it('does not follow a partial object (a finer level of copies near the view) out of the old bounds', () => {
    const { reset, scene } = setup([whole()], target, 690);
    reset.beforeCommit();
    scene.renderables.push(renderable([-1500, 1900, 0], 2500, true));
    reset.afterCommit(false);
    expect(reset.requested).toBe(false);
  });

  it('does not follow an addition (a density, a cell, a membrane, axes), however large, nor its going', () => {
    const { reset, scene } = setup([whole()], target, 690);
    reset.beforeCommit();
    const cell = renderable([5000, 5000, 5000], 9000);
    cell.state.addition = true;
    scene.renderables.push(cell);
    reset.afterCommit(false);
    expect(reset.requested).toBe(false);
    scene.renderables.pop();
    reset.beforeCommit();
    reset.afterCommit(false);
    expect(reset.requested).toBe(false);
  });
});
