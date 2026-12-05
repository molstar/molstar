/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getCssPixels, getLevelCount, getLevelWindow, getMultiScaleProps, SsaoParams } from '../ssao.js';

const Defaults = SsaoParams.multiScale.map('on').defaultValue;

describe('getMultiScaleProps', () => {
  it('keeps props within bounds', () => {
    expect(getMultiScaleProps({ baseRadius: 3, spacing: 2, reach: 1 })).toEqual({
      baseRadius: 3,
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
    const p = getMultiScaleProps({ baseRadius: 100, spacing: 0.5, reach: 10 });
    expect(p.baseRadius).toBe(20);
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
