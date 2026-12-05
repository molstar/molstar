/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { getDisplayLight, type Renderer, RendererParams } from '@molstar/graphics/gl/renderer';
import type { ICamera } from '../../camera.js';
import type { EffectLight } from '../../effects/effect.js';
import { DrawPass } from '../draw.js';

/** `DrawPass.lightOf` on a stand-in for its pass: it reads and caches in two fields only, no device needed */
const lightOf = DrawPass.prototype['lightOf'] as (this: object, renderer: Renderer, camera: ICamera) => EffectLight;

const props = PD.getDefaultValues(RendererParams);
const renderer = { props } as unknown as Renderer;
const cameraWith = (headRotation: Mat4) => ({ headRotation }) as unknown as ICamera;

/** the light's directions, as Vec3s */
const directions = (light: EffectLight) =>
  Array.from({ length: light.count }, (_, i) => Vec3.fromArray(Vec3(), light.direction, i * 3));

describe("the effects' light (EffectIO.light)", () => {
  const display = getDisplayLight(props.light, props.ambientColor, props.ambientIntensity);

  it("is the renderer's display light without a head rotation", () => {
    const pass = {};
    const light = lightOf.call(pass, renderer, cameraWith(Mat4.zero()));
    expect(light.count).toBe(display.count);
    expect(Array.from(light.direction)).toEqual(Array.from(display.direction));
    expect(Array.from(light.color)).toEqual(Array.from(display.color));
    expect(Array.from(light.ambient)).toEqual(Array.from(display.ambient));
    // the same object while the props stay
    expect(lightOf.call(pass, renderer, cameraWith(Mat4.zero()))).toBe(light);
  });

  it('is turned by the inverse of a head rotation, as the renderer shades (XR)', () => {
    const pass = {};
    const head = Mat4.fromRotation(Mat4(), Math.PI / 2, Vec3.create(0, 1, 0));
    const light = lightOf.call(pass, renderer, cameraWith(head));
    expect(light.count).toBe(display.count);
    const inverse = Mat4.invert(Mat4(), head);
    const turned = directions(display).map((d) => Vec3.transformDirection(Vec3(), d, inverse));
    const got = directions(light);
    for (let i = 0; i < light.count; ++i) {
      for (let k = 0; k < 3; ++k) expect(got[i][k]).toBeCloseTo(turned[i][k], 6);
    }
    // turned: not the unrotated directions
    expect(directions(display).some((d, i) => Vec3.distance(d, got[i]) > 0.1)).toBe(true);
    // the colours and ambient as they are
    expect(Array.from(light.color)).toEqual(Array.from(display.color));
    expect(Array.from(light.ambient)).toEqual(Array.from(display.ambient));
  });

  it('is kept for the same rotation, made again for another, and back unturned without one', () => {
    const pass = {};
    const head = Mat4.fromRotation(Mat4(), Math.PI / 3, Vec3.create(1, 0, 0));
    const first = lightOf.call(pass, renderer, cameraWith(head));
    // an equal rotation in another matrix: the light kept
    expect(lightOf.call(pass, renderer, cameraWith(Mat4.copy(Mat4(), head)))).toBe(first);
    // the caller's matrix changed in place: not the cached rotation
    Mat4.fromRotation(head, -Math.PI / 3, Vec3.create(1, 0, 0));
    const second = lightOf.call(pass, renderer, cameraWith(head));
    expect(second).not.toBe(first);
    expect(directions(second).some((d, i) => Vec3.distance(d, directions(first)[i]) > 0.1)).toBe(true);
    const plain = lightOf.call(pass, renderer, cameraWith(Mat4.zero()));
    expect(Array.from(plain.direction)).toEqual(Array.from(display.direction));
  });
});
