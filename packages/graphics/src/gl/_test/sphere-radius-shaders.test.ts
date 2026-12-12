/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { spheres_vert } from '../webgl/shader/spheres.vert.js';
import { spheres_wgsl } from '../webgpu/shader/spheres.wgsl.js';

// A sphere impostor's radius scaled by the instance's transform and the object's (`uObjectTransform`: a scaling preview,
// a page store's placement) on both backends: its center is moved by both, so a scaled object's spheres keep their
// proportions while it is shown scaled, and do not jump when the scale is baked into the instances on release.

type Radius = (size: number, instanceScale: number, objectScale: number, modelScale: number) => number;

/** a column whose `.xyz` is `[s, 0, 0]` (a uniform scale's first) */
const column = (s: number) => ({ xyz: [s, 0, 0] });
const length = (v: number[]) => Math.hypot(...v);

/** The radius expression of a vertex stage as a function: evaluated as the shader would, its inputs mocked */
function evaluate(source: string, signature: RegExp): Radius {
  const m = source.match(signature);
  if (!m) throw new Error('no radius');
  // biome-ignore lint/nursery/noImpliedEval: the shader's own expression, run as the shader would
  const f = new Function(
    'length',
    'size',
    'aTransform',
    'uObjectTransform',
    'uObject',
    'uModelScale',
    'modelScale',
    `return ${m[1]};`,
  );
  return (size, instanceScale, objectScale, modelScale) => {
    const object = [column(objectScale)];
    return f(length, size, [column(instanceScale)], object, { uObjectTransform: object }, modelScale, modelScale);
  };
}

const Backends: [string, Radius][] = [
  ['GLSL', evaluate(spheres_vert, /vSphere\.w = ([^;]+);/)],
  ['WGSL', evaluate(spheres_wgsl, /var radius = ([^;]+);/)],
];

describe("a sphere impostor's radius in the shaders", () => {
  for (const [backend, radius] of Backends) {
    it(`is scaled by the instance's and the object's transforms (${backend})`, () => {
      expect(radius(1.5, 1, 1, 1)).toBeCloseTo(1.5, 6);
      expect(radius(1.5, 2, 1, 1)).toBeCloseTo(3, 6);
      expect(radius(1.5, 2, 10, 1)).toBeCloseTo(30, 6);
      expect(radius(1.5, 2, 10, 0.5)).toBeCloseTo(15, 6);
    });
  }
});
