/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Camera } from '../../canvas3d/camera.js';
import { cameraProject } from '../../canvas3d/camera/util.js';
import { common } from '../webgl/shader/chunks/common.glsl.js';
import { assign_position } from '../webgl/shader/chunks/assign-position.glsl.js';
import { text_vert } from '../webgl/shader/text.vert.js';
import { common_wgsl } from '../webgpu/shader/chunks/common.wgsl.js';
import { mesh_wgsl } from '../webgpu/shader/mesh.wgsl.js';
import { text_wgsl } from '../webgpu/shader/text.wgsl.js';

type PixelSize = (depth: number, ortho: boolean, projectionYY: number, cssHeight: number) => number;

/** The `cssPixelSize` of a shader source as a function: its return expression evaluated (`max`, `select` as theirs) */
function evaluate(source: string, signature: RegExp): PixelSize {
  const m = source.match(signature);
  if (!m) throw new Error('no cssPixelSize');
  // biome-ignore lint/nursery/noImpliedEval: the shader's own expression, run as the shader would
  const f = new Function('max', 'select', 'depth', 'ortho', 'projectionYY', 'cssHeight', `return ${m[1]};`);
  const select = (a: number, b: number, c: boolean) => (c ? b : a);
  return (depth, ortho, projectionYY, cssHeight) => f(Math.max, select, depth, ortho, projectionYY, cssHeight);
}

const Backends: [string, PixelSize][] = [
  ['GLSL', evaluate(common, /float cssPixelSize\([^)]*\)\s*\{\s*return ([^;]+);/)],
  ['WGSL', evaluate(common_wgsl, /fn cssPixelSize\([^)]*\)\s*->\s*f32\s*\{\s*return ([^;]+);/)],
];

/** Whether `source` computes a screen size inline (the projection's [1][1] times the CSS height) */
const inline = (source: string) => /\[1\]\[1\]\s*\*\s*(uGlobal\.)?uCssHeight/.test(source);

describe('screen size in the shaders', () => {
  it('is one formula for meshes and text on both backends', () => {
    for (const source of [assign_position, text_vert, mesh_wgsl, text_wgsl]) {
      // their own code: the common chunks define it
      const own = source.replace(common, '').replace(common_wgsl, '');
      expect(own).toMatch(/uScreenSize \* cssPixelSize\(|cssPixelSize\(originDepth/);
      expect(inline(own)).toBe(false);
    }
  });

  for (const [backend, cssPixelSize] of Backends) {
    for (const mode of ['perspective', 'orthographic'] as const) {
      it(`is one CSS pixel on screen at two distances (${backend}, ${mode})`, () => {
        const sizes: number[] = [];
        for (const distance of [40, 80]) {
          for (const pixelRatio of [1, 2]) {
            const camera = new Camera(
              { position: Vec3.create(0, 0, distance), mode, radius: 5, radiusMax: 5, clipFar: true, minNear: 1 },
              { x: 0, y: 0, width: 200 * pixelRatio, height: 100 * pixelRatio },
            );
            camera.update();
            const p = Vec3.create(3, -2, 0);
            // the view depth of `p` (the camera looks down -z at the origin)
            const s = cssPixelSize(distance, mode === 'orthographic', camera.projection[5], 100);
            const a = cameraProject(Vec4(), p, camera.viewport, camera.projectionView);
            const b = cameraProject(Vec4(), Vec3.create(p[0], p[1] + s, p[2]), camera.viewport, camera.projectionView);
            // window y may run down: the distance
            expect(Math.abs(b[1] - a[1]) / pixelRatio).toBeCloseTo(1, 4);
            if (pixelRatio === 1) sizes.push(s);
          }
        }
        // in the world: twice as large at twice the distance (orthographic by its projection: its extent follows the
        // camera's distance)
        expect(sizes[1] / sizes[0]).toBeCloseTo(2, 6);
      });
    }
  }

  it('is none behind a perspective camera', () => {
    for (const [, cssPixelSize] of Backends) expect(cssPixelSize(-10, false, 2, 100)).toBe(0);
  });
});
