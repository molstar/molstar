/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '../../canvas3d/camera.js';
import { Viewport } from '../../canvas3d/camera/util.js';
import { setShownLevels } from '../../canvas3d/helper/ray-helper.js';
import { BaseGeometry } from '../../geo/geometry/base.js';
import { getLodDistances, isScreenLod } from '../lod-range.js';
import { LodView } from '../renderable.js';

const Height = 600;

function getCamera(mode: 'perspective' | 'orthographic', scale = 1) {
  const camera = new Camera(
    { position: Vec3.create(0, 0, 250), radius: 50, radiusMax: 50 },
    Viewport.create(0, 0, 800, Height),
  );
  camera.state.mode = mode;
  camera.scale = scale;
  camera.update();
  return camera;
}

describe("an object's own range", () => {
  const props = PD.getDefaultValues(BaseGeometry.Params);
  const counts = { drawCount: 3, vertexCount: 3, groupCount: 1, instanceCount: 1 };
  const valuesOf = (lod: Vec3, lodUnit?: 'distance' | 'screen') =>
    BaseGeometry.createValues({ ...props, lod, ...(lodUnit ? { lodUnit } : {}) }, counts);

  it('is distances as they are, whatever the scale, by size on screen those of the view', () => {
    const distance = valuesOf(Vec3.create(100, 200, 10)).uLod.ref.value;
    expect(isScreenLod(distance)).toBe(false);
    expect(getLodDistances(distance, 0.5, [0, 0])).toEqual([100, 200]);
    // a hard hand-over (no overlap) too is known for one by size on screen
    for (const share of [0, 0.4]) {
      const v = valuesOf(Vec3.create(0.25, 2, share), 'screen');
      expect(isScreenLod(v.uLod.ref.value)).toBe(true);
      expect(getLodDistances(v.uLod.ref.value, 0.5, [0, 0])).toEqual([0.5, 4]);
      expect(getLodDistances(v.uLod.ref.value, 0, [0, 0])).toEqual([0, 0]);
      expect(Array.from(v.uLodRange.ref.value).map((x) => +x.toFixed(6))).toEqual([0.25, 2, share, 1]);
    }
    // none: every distance, by either
    const none = valuesOf(Vec3.create(0, 0, 0), 'screen').uLod.ref.value;
    expect(getLodDistances(none, 0.5, [0, 0])).toEqual([0, 0]);
  });

  it('is distances of an overlap below 0, a share within 0 and 1', () => {
    const below = valuesOf(Vec3.create(100, 200, -1)).uLod.ref.value;
    expect(isScreenLod(below)).toBe(false);
    expect(getLodDistances(below, 0.5, [0, 0])).toEqual([100, 200]);
    // an overlap in Å left where the unit was changed
    for (const [overlap, share] of [
      [50, 1],
      [-3, 0],
    ]) {
      const v = valuesOf(Vec3.create(100, 200, overlap), 'screen');
      expect(isScreenLod(v.uLod.ref.value)).toBe(true);
      expect(v.uLodRange.ref.value[2]).toBe(share);
    }
  });

  it('is taken up by an update of the unit alone', () => {
    const lod = Vec3.create(0.25, 2, 0.4);
    const v = { ...valuesOf(lod), instanceCount: ValueCell.create(1) };
    BaseGeometry.updateValues(v, { ...props, lod, lodUnit: 'screen' } as never);
    expect(isScreenLod(v.uLod.ref.value)).toBe(true);
    expect(v.uLodRange.ref.value[3]).toBe(1);
    BaseGeometry.updateValues(v, { ...props, lod } as never);
    expect(isScreenLod(v.uLod.ref.value)).toBe(false);
    expect(v.uLodRange.ref.value[3]).toBe(0);
  });
});

describe("a view's layer scale", () => {
  it('is one for a perspective view, the orthographic one of its camera and an image of it', () => {
    const expected = (2 * Math.tan(getCamera('perspective').state.fov / 2)) / Height;
    for (const scale of [1, 0.01]) {
      for (const mode of ['perspective', 'orthographic'] as const) {
        const camera = getCamera(mode, scale);
        const { position, target } = camera.state;
        const distance = mode === 'orthographic' ? Vec3.distance(position, target) * scale : 0;
        const own = LodView.getLayerScale(camera.projection, Height, distance);
        expect(own / expected).toBeCloseTo(1, 5);
        expect(Camera.getLayerScale(camera, 1)! / expected).toBeCloseTo(1, 5);
      }
    }
    // a canvas of two device pixels a CSS pixel is half as high
    expect(Camera.getLayerScale(getCamera('perspective'), 2)! / expected).toBeCloseTo(2, 5);
    // an orthographic view's levels by size on screen are at its target what the scale gives
    const ortho = getCamera('orthographic');
    const view = LodView.set(LodView(), ortho.projection, Height, true);
    expect(view.pixelSize / (expected * Vec3.distance(ortho.state.position, ortho.state.target))).toBeCloseTo(1, 5);
  });

  it("is an XR eye's for a ray, by its plane: it follows the head, the canvas's camera does not", () => {
    // the canvas's camera orthographic, the projections of a device are perspective
    const canvas = getCamera('orthographic', 0.01);
    const eye = getCamera('perspective');
    eye.setState({ position: Vec3.create(100, 0, 0), target: Vec3.create(0, 0, 0), fov: Math.PI / 2 }, 0);
    eye.update();
    const near = Frustum3D.fromProjectionMatrix(Frustum3D(), eye.projectionView)[Frustum3D.PlaneIndex.Near];
    const cameraPlane = Plane3D.clone(near);
    cameraPlane.constant -= Plane3D.distanceToPoint(cameraPlane, eye.state.position);
    eye.cullView = { frustum: Frustum3D(), cameraPlane, projection: eye.projection };

    const ray = new Camera();
    const at = Vec3.create(30, 7, -20);
    setShownLevels(ray, canvas, 1, eye);
    expect(Plane3D.distanceToPoint(ray.levelPlane!, at)).toBeCloseTo(70, 3);
    expect(ray.layerScale! / (2 / Height)).toBeCloseTo(1, 5);
    // an eye of a canvas in an orthographic view is no less a perspective one
    expect(LodView.getLayerScale(eye.projection, Height, 100) / (2 / Height)).toBeCloseTo(1, 5);
    // without one the canvas's, of its scaled world
    setShownLevels(ray, canvas, 1);
    expect(Plane3D.distanceToPoint(ray.levelPlane!, Vec3.create(1, 2, 0.5))).toBeCloseTo(2, 5);
    expect(ray.layerScale).toBe(Camera.getLayerScale(canvas, 1));
  });
});
