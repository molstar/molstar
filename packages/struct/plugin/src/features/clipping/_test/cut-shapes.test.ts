/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shape chosen once (plugin › Tools › Clipping, `clipping.add`): around keeps the inside of any closed shape, a
// plane refused; a cut drawn on the view (`draw.ts`: the press's depth, the camera's frame there) made each shape's
// params; a measurement named once among what can be cut.

import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { fakeFont } from '../../../selection/_test/font.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { Measurement } from '../../measurement/index.js';
import { Selection } from '../../selection/index.js';
import { Tools } from '../../tools/index.js';
import { ClippingConfigDefaults } from '../config.js';
import { rotated } from '../cuts.js';
import { type DrawFrame, drawnCut, onPlane } from '../draw.js';
import type { ClippableInfo, CutInfo } from '../index.js';
import { Clipping } from '../index.js';

const placement = ClippingConfigDefaults().clipping.placement;

/** A camera looking down -Z: right +X, up +Y, toward the viewer +Z; 0.5 Å a pixel; the press at (100, 100). */
const frame: DrawFrame = {
  anchor: Vec3.create(10, 20, 30),
  press: [100, 100],
  right: Vec3.create(1, 0, 0),
  up: Vec3.create(0, 1, 0),
  toward: Vec3.create(0, 0, 1),
  perPixel: 0.5,
  picked: true,
};
const drawn = Sphere3D.create(Vec3.create(0, 0, 0), 20);
const close = (v: readonly number[] | undefined, to: readonly number[]) =>
  to.forEach((x, i) => expect(v![i]).toBeCloseTo(x, 5));

describe('a cut drawn on the view (plugin › Tools › Clipping, Draw)', () => {
  it('the screen on the plane through the press: right is +X, down is -Y', () => {
    close(onPlane(frame, [120, 80]), [20, 30, 30]);
  });

  it('a sphere: the press its centre, the drag its radius', () => {
    const p = drawnCut('sphere', frame, [120, 100], drawn, placement);
    close(p.position, [10, 20, 30]);
    close(p.scale, [20, 20, 20]);
  });

  it('a box: the rectangle extruded along the view, the slab’s depth; its axes the screen’s', () => {
    const p = drawnCut('cube', frame, [140, 120], drawn, placement);
    close(p.position, [20, 15, 30]);
    close(p.scale, [20, placement.slab, 10]);
    const r = { axis: Vec3.create(...(p.rotation!.axis as [number, number, number])), angle: p.rotation!.angle };
    // its depth (local up) toward the viewer, its width (local +X) along the screen's right
    close(rotated(r, Vec3.create(0, 1, 0)), [0, 0, 1]);
    close(rotated(r, Vec3.create(1, 0, 0)), [1, 0, 0]);
  });

  it('a plane: the dragged line with the view direction; a cylinder a shaft along the view; a cone toward you', () => {
    const plane = drawnCut('plane', frame, [140, 100], drawn, placement);
    close(plane.position, [20, 20, 30]);
    // a horizontal line: the plane is horizontal, its normal along the screen's up or down
    expect(Math.abs(plane.normal![1])).toBeCloseTo(1, 5);
    const shaft = drawnCut('cylinder', frame, [110, 100], drawn, placement);
    close(shaft.normal, [0, 0, 1]);
    expect(shaft.scale![0]).toBeCloseTo(10, 5);
    expect(shaft.scale![1]).toBeGreaterThan(2 * drawn.radius);
    const cone = drawnCut('infiniteCone', frame, [110, 100], drawn, placement);
    close(cone.normal, [0, 0, 1]);
    expect(cone.angle).toBeGreaterThan(1);
    expect(cone.angle).toBeLessThan(89);
  });
});

describe('the shape chosen once (plugin › Tools › Clipping, add)', () => {
  let p: SceneTestPlugin;
  beforeAll(async () => {
    fakeFont();
    p = await sceneTestPlugin({
      features: [...sceneFeatures(), QueryLanguages, Selection, Tools, Measurement, Clipping],
    });
  });
  afterAll(async () => {
    await p.dispose();
    setCanvasModule(undefined);
    clearFontAtlasCache();
  });
  beforeEach(async () => {
    await load1cbs(p.engine);
    await p.settle();
  });
  afterEach(async () => {
    await p.run('clipping.clear');
    await clearScene(p.engine);
  });
  const cuts = async () => (await p.run<readonly CutInfo[]>('clipping.list')).data!;

  it('around keeps the inside of any closed shape; a plane has none', async () => {
    for (const shape of ['cube', 'cylinder'] as const) {
      const r = await p.run<{ ref: string }>('clipping.add', { target: 'ligand', place: 'around', params: { shape } });
      const cut = (await cuts()).find((c) => c.ref === r.data!.ref)!;
      expect(cut).toMatchObject({ shape, invert: true });
      expect(cut.scale[0]).toBeGreaterThan(12);
      expect(cut.scale[0]).toBeLessThan(40);
    }
    await expect(
      p.run('clipping.add', { target: 'ligand', place: 'around', params: { shape: 'plane' } }),
    ).rejects.toMatchObject({ code: 'struct.clipping.bad-params' });
  });

  it('a drawn cut needs a view: refused without one', async () => {
    await expect(
      p.run('clipping.add', { everything: true, params: { shape: 'sphere' }, drawn: { from: [0, 0], to: [10, 0] } }),
    ).rejects.toMatchObject({ code: 'struct.view.none' });
  });

  it('a measurement is named once among what can be cut: "Distance 3.80 Å", never "Distance of Distance"', async () => {
    await p.run('measurement.add', { kind: 'distance', targets: ['A:1.CA', 'A:2.CA'] });
    await p.settle();
    const all = (await p.run<readonly ClippableInfo[]>('clipping.representations')).data!;
    const distance = all.find((r) => r.label.startsWith('Distance'))!;
    expect(distance.label).toMatch(/^Distance \d+\.\d+\s?\S+$/u);
    expect(distance.label).not.toContain(' of ');
    expect(all.every((r) => !/(\w+) of \1$/.test(r.label))).toBe(true);
  });
});
