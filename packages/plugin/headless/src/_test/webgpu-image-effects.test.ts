/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { effectProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/plugin-headless/context';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import {
  ColorGradingEffect,
  ColorGradingParams,
  ColorVisionEffect,
  ColorVisionParams,
  DepthTintEffect,
  DepthTintParams,
  DitherEffect,
  DitherParams,
  PixelateEffect,
  PixelateParams,
  VignetteEffect,
  VignetteParams,
} from '@molstar/screen-effects-extension';
import { ToneMappingOperators, ToneMappingParams } from '@molstar/graphics/canvas3d/effects/params';
import { ToneMappingEffect } from '@molstar/graphics/canvas3d/effects/tone-mapping';
import { WebGPU } from './webgpu-module.js';

/** a block of 3 × 3 × 3 carbons in the middle of the view */
const Pdb = `${Array.from({ length: 27 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const [x, y, z] = [(i % 3) - 1, (Math.floor(i / 3) % 3) - 1, Math.floor(i / 9) - 1].map((v) => v * 1.5);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  return `ATOM  ${serial}  C   ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;

/** A plugin drawing the block blue with `effect` listed; `image(value)` the frame drawn with the effect's value */
async function setup<V>(effect: ScreenEffect<V>) {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: Size, height: Size },
    { backend: 'webgpu' },
  );
  // Node has no `ImageData` (`readDrawingBuffer` returns one); the setup restores stubbed globals after the file
  if (typeof ImageData === 'undefined') {
    vi.stubGlobal(
      'ImageData',
      class {
        constructor(
          readonly data: Uint8ClampedArray,
          readonly width: number,
          readonly height: number,
        ) {}
      },
    );
  }
  await plugin.init();
  plugin.canvas3dEffects.add(effect);
  const data = await plugin.builders.data.rawData({ data: Pdb, label: 'block' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  await plugin.builders.structure.representation.addRepresentation(structure, {
    type: 'spacefill',
    color: 'uniform',
    colorParams: { value: 0x3366cc },
  });
  const canvas = plugin.canvas3d!;
  const graphics = canvas.graphics as WebGPUContext;
  canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: 'off' } }));
  canvas.requestCameraReset({ durationMs: 0 });
  const image = async (value: V) => {
    canvas.setProps(effectProps(effect, value));
    for (let i = 0; i < 4; ++i) {
      canvas.requestDraw();
      canvas.tick(now(), { isSynchronous: true });
      await graphics.resources.pending.whenReady();
    }
    return new Uint8Array((await graphics.readDrawingBuffer()).data);
  };
  const dispose = () => {
    plugin.canvas3dEffects.remove(effect);
    plugin.dispose();
  };
  return { graphics, image, dispose };
}

/** the rgba at (x, y), rows top to bottom */
const pixel = (image: Uint8Array, x: number, y: number) =>
  Array.from(image.subarray((y * Size + x) * 4, (y * Size + x) * 4 + 4));
const sum = (rgba: number[]) => rgba[0] + rgba[1] + rgba[2];
const Center = Size >> 1;

describe.skipIf(!WebGPU.module)('image effects of the screen-effects extension on WebGPU', () => {
  it('colour grading: the image as it was at its defaults, grey at saturation 0, brighter by a stop of exposure', {
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup(ColorGradingEffect);
    const on = (p: Partial<PD.Values<typeof ColorGradingParams>>) => ({
      name: 'on' as const,
      params: { ...PD.getDefaultValues(ColorGradingParams), ...p },
    });
    try {
      const plain = await image({ name: 'off', params: {} });
      const [r, g, b] = pixel(plain, Center, Center);
      // the center: the block, blue
      expect(b).toBeGreaterThan(r + 20);
      expect(await image(on({}))).toEqual(plain);
      const grey = pixel(await image(on({ saturation: 0 })), Center, Center).slice(0, 3);
      expect(Math.max(...grey) - Math.min(...grey)).toBeLessThanOrEqual(1);
      const bright = pixel(await image(on({ exposure: 1 })), Center, Center);
      expect(sum(bright)).toBeGreaterThan(r + g + b + 30);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('depth tint: the scene toward its color past the start, the background as it was', {
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup(DepthTintEffect);
    const on = (p: Partial<PD.Values<typeof DepthTintParams>>) => ({
      name: 'on' as const,
      params: { ...PD.getDefaultValues(DepthTintParams), strength: 1, desaturation: 0, color: Color(0xff0000), ...p },
    });
    try {
      const plain = await image({ name: 'off', params: {} });
      // the block's front, in the nearer part of the scene's depth: red from the start of it, as it was past it
      const near = await image(on({ start: 0, end: 0.4 }));
      const [r, , b] = pixel(plain, Center, Center);
      const tinted = pixel(near, Center, Center);
      expect(tinted[0]).toBeGreaterThan(r + 60);
      expect(tinted[2]).toBeLessThan(b - 60);
      expect(pixel(await image(on({ start: 0.9, end: 1 })), Center, Center)).toEqual(pixel(plain, Center, Center));
      // the background (a corner): untouched
      expect(pixel(near, 0, 0)).toEqual(pixel(plain, 0, 0));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('tone mapping: the white background as it was; the block about as bright at exposure 0, brighter above', {
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup(ToneMappingEffect);
    try {
      const plain = await image({ name: 'off', params: {} });
      const plainSum = sum(pixel(plain, Center, Center));
      for (const operator of ToneMappingOperators) {
        const on = (exposure: number, white = 1) => ({
          name: 'on' as const,
          params: { ...PD.getDefaultValues(ToneMappingParams), operator, exposure, white },
        });
        // exposure 0 keeps middle grey: the block about as bright (each operator its own contrast), at a higher white
        // too (the mid-tones kept, only the light above white rolled off differently)
        const at0 = sum(pixel(await image(on(0)), Center, Center));
        expect(Math.abs(at0 - plainSum), operator).toBeLessThan(60);
        const at0White8 = sum(pixel(await image(on(0, 8)), Center, Center));
        expect(Math.abs(at0White8 - plainSum), `${operator} white 8`).toBeLessThan(60);
        const mapped = await image(on(1));
        // the background (a corner, white): kept white
        const corner = pixel(mapped, 0, 0);
        for (let i = 0; i < 4; ++i)
          expect(Math.abs(corner[i] - pixel(plain, 0, 0)[i]), operator).toBeLessThanOrEqual(1);
        // the block: brighter by the exposure, still blue
        const [r, g, b] = pixel(mapped, Center, Center);
        expect(r + g + b, operator).toBeGreaterThan(plainSum + 30);
        expect(b, operator).toBeGreaterThan(r);
      }
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('dither and grain: the background exact, the block within two levels; grain noise on its mid-tones', {
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup(DitherEffect);
    const on = (grain: number) => ({
      name: 'on' as const,
      params: { ...PD.getDefaultValues(DitherParams), grain },
    });
    // the spread of each channel over a 6x6 patch at the block's center
    const spread = (img: Uint8Array) => {
      let max = 0;
      for (let c = 0; c < 3; ++c) {
        let lo = 255;
        let hi = 0;
        for (let y = Center - 3; y < Center + 3; ++y) {
          for (let x = Center - 3; x < Center + 3; ++x) {
            const v = pixel(img, x, y)[c];
            lo = Math.min(lo, v);
            hi = Math.max(hi, v);
          }
        }
        max = Math.max(max, hi - lo);
      }
      return max;
    };
    try {
      const plain = await image({ name: 'off', params: {} });
      const dithered = await image(on(0));
      // the background (a corner, white): exact (no dither at white)
      expect(pixel(dithered, 0, 0)).toEqual(pixel(plain, 0, 0));
      const a = pixel(plain, Center, Center);
      const b = pixel(dithered, Center, Center);
      for (let i = 0; i < 3; ++i) expect(Math.abs(a[i] - b[i])).toBeLessThanOrEqual(2);
      expect(b[3]).toBe(a[3]);
      // grain: the patch's spread well above the dither's
      expect(spread(await image(on(0.2)))).toBeGreaterThan(spread(dithered) + 6);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('pixelate: a block of one colour, the alpha kept', { timeout: 60_000 }, async () => {
    const { graphics, image, dispose } = await setup(PixelateEffect);
    try {
      const plain = await image({ name: 'off', params: {} });
      const blocks = await image({ name: 'on', params: { ...PD.getDefaultValues(PixelateParams), size: 8 } });
      // the blocks laid from the center (32 of 64): the block right below and right of it, 8x8 pixels of one colour
      const first = pixel(blocks, Center, Center);
      for (let y = Center; y < Center + 8; ++y) {
        for (let x = Center; x < Center + 8; ++x) expect(pixel(blocks, x, y)).toEqual(first);
      }
      // the image changed (the plain one shaded within the block)
      expect(blocks).not.toEqual(plain);
      expect(first[3]).toBe(pixel(plain, Center, Center)[3]);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('vignette: the corners toward its color, the center as it was, the alpha kept', { timeout: 60_000 }, async () => {
    const { graphics, image, dispose } = await setup(VignetteEffect);
    try {
      const plain = await image({ name: 'off', params: {} });
      const params = { ...PD.getDefaultValues(VignetteParams), strength: 1, radius: 0.5, softness: 0.5 };
      const vignetted = await image({ name: 'on', params });
      expect(pixel(vignetted, Center, Center)).toEqual(pixel(plain, Center, Center));
      for (const [x, y] of [
        [0, 0],
        [Size - 1, 0],
        [0, Size - 1],
        [Size - 1, Size - 1],
      ]) {
        const before = pixel(plain, x, y);
        const after = pixel(vignetted, x, y);
        expect(sum(after), `corner ${x}, ${y}`).toBeLessThan(sum(before) - 100);
        expect(after[3]).toBe(before[3]);
      }
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('colour vision: achromatopsia grey, deuteranopia changing the blue block, the background white as it was', {
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup(ColorVisionEffect);
    const on = (deficiency: 'deutan' | 'achromatopsia') => ({
      name: 'on' as const,
      params: { ...PD.getDefaultValues(ColorVisionParams), deficiency, severity: 1 },
    });
    try {
      const plain = await image({ name: 'off', params: {} });
      const grey = pixel(await image(on('achromatopsia')), Center, Center).slice(0, 3);
      expect(Math.max(...grey) - Math.min(...grey)).toBeLessThanOrEqual(2);
      const deut = await image(on('deutan'));
      expect(pixel(deut, Center, Center)).not.toEqual(pixel(plain, Center, Center));
      // white stays white (the matrices' rows sum to 1)
      const corner = pixel(plain, 0, 0);
      if (sum(corner) === 3 * 255) {
        for (const v of pixel(deut, 0, 0).slice(0, 3)) expect(v).toBeGreaterThanOrEqual(253);
      }
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });
});
