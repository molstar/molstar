/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect } from 'vitest';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { TracingParams, type TracingProps } from '@molstar/graphics/canvas3d/passes/params';
import { createRenderBuilder } from '@molstar/graphics/canvas3d/passes/pass-builder';
import { PassTargets } from '@molstar/graphics/canvas3d/passes/pass-targets';
import { TraceRanges, type TraceSurfaces } from '@molstar/graphics/canvas3d/passes/trace-ranges';
import type { GraphicsContext } from '@molstar/graphics/gl/context';

// Where a ray of illumination may hit something (`TraceRanges`), of made up surfaces: the shader is written twice (GLSL,
// WGSL), each backend's tests hold the same of theirs (`webgl-illumination`, `webgpu-illumination`).

/** The front and the back of a surface, by view z */
type Range = readonly [front: number, back: number];

const Nothing: Range = [-1e10, 1e10];

/**
 * Targets of `width` × `height` texels, `levels` until one of cells as large (at most the ten there are), with a view of
 * a part of it: one of them as wide as the device allows
 */
const getTargets = (maxSize: number) => [
  { width: 61, height: 45, levels: 6, view: { x: 7, y: 3, width: 45, height: 37 } },
  { width: 32, height: 1100, levels: 10, view: { x: 0, y: 0, width: 32, height: 1100 } },
  { width: maxSize, height: 3, levels: 10, view: { x: 0, y: 0, width: maxSize, height: 3 } },
];

/**
 * Every level's cells hold the nearest front and the farthest back of their texels, the first the farthest surface.
 * `frontThickness`: how far back what is of density 1 reaches, where a grid tells of hidden space (WebGPU)
 */
export async function expectRanges(graphics: GraphicsContext, mode: Camera.Mode, frontThickness = 0) {
  const props: TracingProps = { ...PD.getDefaultValues(TracingParams), minThickness: 1.5, thicknessFactor: 2 };
  const targets = new PassTargets(graphics);
  // (one for all: it is made for another size as a canvas is resized)
  let ranges: TraceRanges | undefined;
  try {
    for (const { width, height, levels, view } of getTargets(graphics.resources.limits.maxTextureSize)) {
      const camera = new Camera({ mode }, { ...view });
      camera.setFixedClip({ near: 20, far: 120 });
      camera.update();
      const { near, far } = camera;
      const toDepth = (z: number) =>
        mode === 'perspective' ? ((near * far) / -z - near) / (far - near) : (z + far) / (far - near);
      const random = (x: number, y: number, i: number) =>
        ((Math.imul(x * 73856093 + i, y * 19349663 + 7 * i + 1) >>> 11) & 1023) / 1023;

      const [depths, backs, colors] = [0, 1, 2].map(() => new Float32Array(width * height * 4));
      const surfaces: Range[] = [];
      // the rows from the target's first: the top one on WebGPU, the bottom one on WebGL
      const fromTop = graphics.capabilities.backend === 'webgpu';
      const y0 = fromTop ? view.y : height - view.y - view.height;
      for (let y = 0; y < height; ++y) {
        for (let x = 0; x < width; ++x) {
          const inView = x >= view.x && y >= y0 && x < view.x + view.width && y < y0 + view.height;
          // some of the view shows nothing; beside it another's surfaces, nearer than any of its own
          const seen = !inView || random(x >> 3, y >> 2, 1) > 0.4;
          surfaces.push(Nothing);
          if (!seen) continue;
          const i = y * width + x;
          const front = -(near + (inView ? 0.2 + 0.6 * random(x, y, 2) : 0.1) * (far - near));
          const thickness = 4 * random(x, y, 3);
          const density = random(x, y, 4) < 0.5 ? 0.5 : 1;
          depths[i * 4] = toDepth(front);
          // packed as RGBA the most of a depth is in the last
          backs[i * 4 + 3] = (toDepth(front - thickness) * 256) / 255;
          colors[i * 4 + 3] = density;
          if (inView) surfaces[i] = [front, front - Math.max(1.5, (frontThickness || thickness * 2) * density)];
        }
      }
      const [depth, thickness, color] = [depths, backs, colors].map((array) => {
        const texture = graphics.resources.texture('image-float32', 'rgba', 'float', 'nearest');
        texture.load({ array, width, height });
        return texture;
      });
      const seen: TraceSurfaces = { depth, packedDepth: false, thickness, color };
      ranges ??= new TraceRanges(graphics, targets, seen);
      ranges.setSize(width, height);
      const bounds = Vec4.create(
        view.x / width,
        view.y / height,
        (view.x + view.width) / width,
        (view.y + view.height) / height,
      );
      const plan = () => ranges!.plan(createRenderBuilder(graphics), seen, camera, bounds, props, frontThickness);
      // drawn again once its program is compiled
      plan();
      await graphics.resources.pending.whenReady();
      plan();
      const { array, width: columns } = await graphics.readTextureData(ranges.texture);
      for (const t of [depth, thickness, color]) t.destroy();

      let off = 0;
      for (let level = 1; level <= levels; ++level) {
        const size = 2 ** level;
        const origin = TraceRanges.getOrigin(width, height, level);
        for (let y = 0; y < height / size; ++y) {
          for (let x = 0; x < width / size; ++x) {
            let [front, back] = Nothing;
            let farthest: Range = [Infinity, 0];
            for (let v = y * size; v < Math.min(height, (y + 1) * size); ++v) {
              for (let u = x * size; u < Math.min(width, (x + 1) * size); ++u) {
                const s = surfaces[v * width + u];
                front = Math.max(front, s[0]);
                back = Math.min(back, s[1]);
                if (s !== Nothing && s[0] < farthest[0]) farthest = s;
              }
            }
            if (front === Nothing[0]) farthest = Nothing;
            const expected = level === 1 ? [front, back, ...farthest] : [front, back];
            const i = ((origin[1] + y) * columns + origin[0] + x) * 4;
            expected.forEach((z, c) => (off = Math.max(off, Math.abs(array[i + c] - z))));
          }
        }
      }
      // 0.0000; 40 and more where cells past the last of an odd number are read, or surfaces beside the view
      expect(off).toBeLessThan(0.01);
    }
  } finally {
    ranges?.destroy();
    targets.destroyAll();
  }
}
