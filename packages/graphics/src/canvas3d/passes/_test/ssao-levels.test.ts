/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import {
  getCssPixels,
  getLevelCount,
  getLevelsInReach,
  getLevelWindow,
  getMultiScaleProps,
  getMultiScaleReach,
  SsaoLevelTexels,
  SsaoParams,
} from '../ssao.js';

const Defaults = SsaoParams.multiScale.map('on').defaultValue;

describe('getMultiScaleProps', () => {
  it('keeps props within bounds', () => {
    expect(getMultiScaleProps({ baseDistance: 8, spacing: 2, reach: 1 })).toEqual({
      baseDistance: 8,
      spacing: 2,
      reach: 1,
    });
  });

  it('takes the defaults for a state from before the lattice', () => {
    const old = { levels: [{ radius: 2, bias: 1 }], nearThreshold: 10, farThreshold: 1500 } as any;
    expect(getMultiScaleProps(old)).toEqual(Defaults);
    expect(getMultiScaleProps(undefined)).toEqual(Defaults);
  });

  it('takes the default for each missing or not finite prop', () => {
    expect(getMultiScaleProps({ spacing: 2 })).toEqual({ ...Defaults, spacing: 2 });
    expect(getMultiScaleProps({ reach: Number.NaN, spacing: Number.POSITIVE_INFINITY })).toEqual(Defaults);
  });

  it('clamps to the params bounds', () => {
    const p = getMultiScaleProps({ baseDistance: 2 ** 30, spacing: 0.5, reach: 10 });
    expect(p.baseDistance).toBe(2 ** 20);
    expect(p.spacing).toBe(1);
    expect(p.reach).toBe(3);
  });
});

/** as the shader (`ssao.frag.ts`): the weights of the levels a pixel of `pixelSize` (view space per CSS pixel) runs */
function levelWeights(pixelSize: number, base: number, spacing: number, near: number, far: number, count: number) {
  const smoothstep = (e0: number, e1: number, x: number) => {
    const t = Math.min(1, Math.max(0, (x - e0) / (e1 - e0)));
    return t * t * (3 - 2 * t);
  };
  const first = Math.ceil(Math.log2((near * pixelSize) / base) / spacing);
  const weight = (l: number) => {
    const levelPixels = (base * Math.pow(2, (first + l) * spacing)) / pixelSize;
    return smoothstep(near, 2 * near, levelPixels) * (1 - smoothstep(0.5 * far, far, levelPixels));
  };
  return { run: Array.from({ length: count }, (_, l) => weight(l)), next: weight(count) };
}

describe('multi-scale level window', () => {
  const spacings = [1, 1.5, 2, 3, 5, 8];
  const reaches = [0.25, 1, 3];
  const texelsPerCssPixel = [0.05, 0.5, 1, 2];
  const heights = [60, 400, 1080, 4000, 8192];

  it('has a level at full weight at any pixel size, and none beyond the levels run', () => {
    for (const spacing of spacings) {
      for (const reach of reaches) {
        const count = getLevelCount(reach, spacing);
        for (const t of texelsPerCssPixel) {
          for (const height of heights) {
            const { near, far } = getLevelWindow(reach, spacing, t, height);
            // a period of the lattice in fine steps
            for (let i = 0; i < 64; ++i) {
              const pixelSize = Math.pow(2, (i / 64) * spacing);
              const { run, next } = levelWeights(pixelSize, 4, spacing, near, far, count);
              expect(Math.max(...run), `spacing ${spacing}, reach ${reach}, t ${t}, height ${height}`).toBe(1);
              expect(next).toBe(0);
            }
          }
        }
      }
    }
  });

  it('runs 4 levels with the defaults', () => {
    const { spacing, reach } = SsaoParams.multiScale.map('on').defaultValue;
    expect(getLevelCount(reach, spacing)).toBe(4);
  });

  it('reaches `reach` frame heights, the near end by CSS pixels and texels', () => {
    expect(getLevelWindow(3, 3, 0.5, 1080)).toEqual({ near: 16, far: 3240 });
    expect(getLevelWindow(3, 3, 0.1, 1080).near).toBe(80);
    // a frame taller than allowed for has the far end of the tallest allowed
    expect(getLevelWindow(3, 3, 0.5, 8192).far).toBe(12000);
    // a small frame: at least `spacing + 2` octaves
    expect(getLevelWindow(3, 3, 0.5, 90).far).toBe(16 * 32);
  });
});

describe('getCssPixels', () => {
  const window = (texHeight: number, height: number, pixelRatio: number, screenScale: number) => {
    const { texelsPerCssPixel, frameCssHeight } = getCssPixels(texHeight, height, height, pixelRatio, screenScale);
    return getLevelWindow(Defaults.reach, Defaults.spacing, texelsPerCssPixel, frameCssHeight);
  };

  it('counts the canvas as its CSS pixels', () => {
    expect(getCssPixels(300, 600, 600, 1, 1)).toEqual({ texelsPerCssPixel: 0.5, frameCssHeight: 600 });
    expect(getCssPixels(600, 1200, 1200, 2, 1)).toEqual({ texelsPerCssPixel: 1, frameCssHeight: 600 });
  });

  it('gives an image at the screen scale the canvas level window, whatever its size and the pixel ratio', () => {
    // a canvas 600 CSS pixels tall at pixel ratio 1, its SSAO at half resolution
    const canvas = window(300, 600, 1, 1);
    // an image twice and four times its height, rendered at pixel ratio 1 and 2
    expect(window(600, 1200, 1, 2)).toEqual(canvas);
    expect(window(1200, 2400, 1, 4)).toEqual(canvas);
    expect(window(600, 1200, 2, 1)).toEqual(canvas);
    expect(window(1200, 2400, 2, 2)).toEqual(canvas);
    // more SSAO texels per CSS pixel of the canvas: the same levels, finer
    expect(getCssPixels(600, 1200, 1200, 1, 2).texelsPerCssPixel).toBe(1);
  });

  it('counts the whole frame of a crop, not the tile', () => {
    // a tile 1000 pixels tall of a frame of 6000, the canvas 600 tall: the canvas's 600 CSS pixels
    expect(getCssPixels(500, 1000, 6000, 1, 10).frameCssHeight).toBe(600);
  });

  it('takes 1 for a screen scale that is not positive', () => {
    expect(getCssPixels(300, 600, 600, 1, 0)).toEqual(getCssPixels(300, 600, 600, 1, 1));
  });
});

describe('getMultiScaleReach', () => {
  it('is the window’s far end in frame pixels, orthographic', () => {
    // the window's least (2^(spacing + 2) times the near end: 512 CSS px) past `reach` frame heights (128)
    expect(getMultiScaleReach({ reach: 0.25, spacing: 3 }, 1, 512, 512, 1)).toBe(512);
    // two frame pixels a CSS pixel: the same CSS pixels, twice the frame's
    expect(getMultiScaleReach({ reach: 0.25, spacing: 3 }, 1, 512, 512, 2)).toBe(1024);
    // `reach` frame heights past the least (128 CSS px at a spacing of 1)
    expect(getMultiScaleReach({ reach: 0.25, spacing: 1 }, 1, 2048, 2048, 1)).toBe(512);
  });

  it('counts a sample nearer the camera under a perspective, the whole frame where it can pass the camera', () => {
    // a radius half the depth (512 px of a 2048 px frame at 90°), off the axis up to 45°
    expect(getMultiScaleReach({ reach: 0.25, spacing: 1 }, 1, 2048, 2048, 1, Math.PI / 2)).toBeCloseTo(
      (512 * Math.SQRT2) / 0.5,
      6,
    );
    expect(getMultiScaleReach({ reach: 0.25, spacing: 3 }, 1, 512, 512, 1, Math.PI / 2)).toBe(Number.POSITIVE_INFINITY);
  });

  it('bounds where a level’s samples land on screen', () => {
    // pixels within its window's radius at their depth, offsets within it: their projections' distance per axis
    const [w, h, fov] = [1600, 900, Math.PI / 3];
    const bound = getMultiScaleReach({ reach: 0.25, spacing: 1 }, 1, w, h, 1, fov);
    const t = Math.tan(fov / 2);
    const far = getLevelWindow(0.25, 1, 1, h).far;
    let seed = 1;
    const rand = () => ((seed = (seed * 16807) % 2147483647) - 1) / 2147483646;
    let most = 0;
    for (let i = 0; i < 20000; ++i) {
      const z = 1 + rand() * 9;
      const [x, y] = [(rand() * 2 - 1) * t * (w / h) * z, (rand() * 2 - 1) * t * z];
      const r = (far * z * 2 * t) / h;
      // an offset within the radius, towards the camera at most by it
      const d = [rand() * 2 - 1, rand() * 2 - 1, rand() * 2 - 1];
      const n = Math.hypot(...d) || 1;
      const k = (rand() < 0.5 ? 1 : rand()) * r;
      const [ox, oy, oz] = d.map((v) => (v / n) * k);
      const toPx = h / (2 * t);
      const dx = ((x + ox) / (z - oz) - x / z) * toPx;
      const dy = ((y + oy) / (z - oz) - y / z) * toPx;
      most = Math.max(most, Math.abs(dx), Math.abs(dy));
    }
    expect(most).toBeLessThanOrEqual(bound);
    // and the bound within a few times of it (its worst offset and its worst place on screen at once)
    expect(most).toBeGreaterThan(bound * 0.4);
  });
});

describe('getLevelsInReach', () => {
  // a projection of a field of view (its y scale `focal`, the x one by the aspect), of a crop off the axis by `shift`
  const perspective = (focal: number, aspect: number, shift = 0) => {
    const p = new Array<number>(16).fill(0);
    p[0] = focal / aspect;
    p[5] = focal;
    p[8] = shift;
    p[9] = -shift;
    p[11] = -1;
    return p;
  };
  // the level a sample `texels` from its pixel reads (the shaders' `getSampleLevel`)
  const levelOf = (texels: number) =>
    texels <= 2 * SsaoLevelTexels ? 0 : Math.floor(Math.log2(texels / SsaoLevelTexels));

  it('covers every sample of a surface at the near plane or behind it', () => {
    let seed = 7;
    const random = () => {
      seed = (seed * 16807) % 2147483647;
      return seed / 2147483647;
    };
    const [width, height] = [900, 600];
    for (const [focal, shift] of [
      [1.2, 0],
      [3.7, 0],
      [2.4, 0.6],
    ]) {
      const projection = perspective(focal, width / height, shift);
      const project = (x: number, y: number, z: number) => [
        ((((projection[0] * x) / z - projection[8]) * 0.5 + 0.5) * width) as number,
        ((((projection[5] * y) / z - projection[9]) * 0.5 + 0.5) * height) as number,
      ];
      for (const [near, radius] of [
        [10, 2],
        [40, 8],
        [300, 32],
        [5, 4.9],
      ]) {
        const reach = getLevelsInReach(projection, near, radius, width, height, 10);
        let most = 0;
        for (let i = 0; i < 4000; ++i) {
          // a pixel of the frame at a depth from the near plane on, a sample within the radius of it
          const z = near * (1 + 3 * random() * random());
          const ndc = [2 * random() - 1, 2 * random() - 1];
          const x = ((ndc[0] + projection[8]) * z) / projection[0];
          const y = ((ndc[1] + projection[9]) * z) / projection[5];
          const d = [2 * random() - 1, 2 * random() - 1, 2 * random() - 1];
          const l = Math.hypot(d[0], d[1], d[2]);
          if (l > 1) continue;
          const a = project(x, y, z);
          const b = project(x + radius * d[0], y + radius * d[1], z + radius * d[2]);
          most = Math.max(most, levelOf(Math.hypot(a[0] - b[0], a[1] - b[1])));
        }
        // the worst one: a pixel in the frame's corner at the near plane, its sample a radius off, in any direction
        const corner = [1 + projection[8], 1 + projection[9]].map((v, k) => (v * near) / projection[k === 0 ? 0 : 5]);
        for (let i = 0; i < 2000; ++i) {
          const polar = Math.acos(1 - (2 * (i + 0.5)) / 2000);
          const azimuth = i * 2.399963;
          const d = [Math.sin(polar) * Math.cos(azimuth), Math.sin(polar) * Math.sin(azimuth), Math.cos(polar)];
          const sz = near + radius * d[2];
          if (sz <= 0) continue;
          const a = project(corner[0], corner[1], near);
          const b = project(corner[0] + radius * d[0], corner[1] + radius * d[1], sz);
          most = Math.max(most, levelOf(Math.hypot(a[0] - b[0], a[1] - b[1])));
        }
        // (of the 10 there are: the kernel at the camera needs more)
        expect(Math.min(most, 10)).toBeLessThanOrEqual(reach);
        // and the bound no more than a level past the worst one, where not all of them
        if (reach < 10) expect(most).toBeGreaterThanOrEqual(reach - 1);
      }
    }
  });

  it('is none zoomed out, all where the kernel reaches the camera', () => {
    const projection = perspective(2.4, 1);
    expect(getLevelsInReach(projection, 1000, 8, 512, 512, 10)).toBe(0);
    expect(getLevelsInReach(projection, 8, 8, 512, 512, 10)).toBe(10);
    // orthographic: by the radius on screen alone
    const orthographic = new Array<number>(16).fill(0);
    orthographic[0] = orthographic[5] = 1 / 100;
    orthographic[15] = 1;
    expect(getLevelsInReach(orthographic, 0.1, 8, 512, 512, 10)).toBe(0);
    expect(getLevelsInReach(orthographic, 0.1, 80, 512, 512, 10)).toBe(3);
  });
});
