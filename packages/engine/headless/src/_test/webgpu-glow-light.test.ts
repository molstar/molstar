/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { GlowLightParams, type GlowLightProps } from '@molstar/graphics/canvas3d/passes/glow-light';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

const atom = (x: number) =>
  `ATOM      1  C   ALA A   1    ${x.toFixed(3).padStart(8)}   0.000   0.000  1.00  0.00           C\nEND\n`;
const Size = 128;

type GlowLightValue = { name: 'off'; params: {} } | { name: 'on'; params: GlowLightProps };

/**
 * A red emitter left of a grey atom, touching, on black (`alpha` each's opacity); `image(value)` the frame drawn with
 * the glow light's value
 */
async function setup(alpha: { emitter: number; receiver: number }) {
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
  const add = async (x: number, color: number, emissive: number, alpha: number) => {
    const data = await plugin.builders.data.rawData({ data: atom(x), label: `atom ${x}` });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'spacefill',
      typeParams: { emissive, alpha },
      color: 'uniform',
      colorParams: { value: color },
    });
  };
  await add(-1.7, 0xff0000, 1, alpha.emitter);
  await add(1.7, 0x808080, 0, alpha.receiver);
  const canvas = plugin.canvas3d!;
  const graphics = canvas.graphics as WebGPUContext;
  canvas.setProps((p) => ({
    multiSample: { ...p.multiSample, mode: 'off' },
    renderer: { ...p.renderer, backgroundColor: Color(0x000000) },
    postprocessing: { ...p.postprocessing, bloom: { name: 'off', params: {} } },
  }));
  canvas.requestCameraReset({ durationMs: 0 });
  const image = async (glowLight: GlowLightValue) => {
    canvas.setProps({ postprocessing: { glowLight } });
    for (let i = 0; i < 4; ++i) {
      canvas.requestDraw();
      canvas.tick(now(), { isSynchronous: true });
      await graphics.resources.pending.whenReady();
    }
    return new Uint8Array((await graphics.readDrawingBuffer()).data);
  };
  return { graphics, image, dispose: () => plugin.dispose() };
}

/** the rgb at column `x` of the middle row */
const pixel = (img: Uint8Array, x: number) =>
  Array.from(img.subarray(((Size >> 1) * Size + x) * 4, ((Size >> 1) * Size + x) * 4 + 3));
/** the grey atom's side toward the emitter (right of the center) */
const Receiver = (Size >> 1) + 8;
/** the transparent grey atom where only it is seen (nearer the center the emitter shows through it) */
const TransparentReceiver = (Size >> 1) + 16;
const on = (params: Partial<GlowLightProps> = {}): GlowLightValue => ({
  name: 'on',
  params: { ...PD.getDefaultValues(GlowLightParams), intensity: 2, ...params },
});

describe.skipIf(!WebGPU.module)('glow light on WebGPU', () => {
  it('lights a grey atom beside an emissive one, in its colour, not the background', { timeout: 60_000 }, async () => {
    const { graphics, image, dispose } = await setup({ emitter: 1, receiver: 1 });
    try {
      const off = await image({ name: 'off', params: {} });
      const lit = await image(on());
      const [r0, g0, b0] = pixel(off, Receiver);
      const [r1, g1, b1] = pixel(lit, Receiver);
      expect(g0, 'grey there').toBeGreaterThan(20);
      expect(r1 - r0, 'reddened').toBeGreaterThan(10);
      expect(Math.abs(g1 - g0) + Math.abs(b1 - b0), 'only red added').toBeLessThanOrEqual(4);
      expect(pixel(lit, 0)).toEqual(pixel(off, 0));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('a transparent emitter lights the grey atom with transparency on, not off', { timeout: 60_000 }, async () => {
    const { graphics, image, dispose } = await setup({ emitter: 0.5, receiver: 1 });
    try {
      const [r0] = pixel(await image({ name: 'off', params: {} }), Receiver);
      const [rOff] = pixel(await image(on({ intensity: 5, transparency: false })), Receiver);
      const [rOn] = pixel(await image(on({ intensity: 5, transparency: true })), Receiver);
      expect(Math.abs(rOff - r0), 'opaque emitters only: nothing').toBeLessThanOrEqual(1);
      expect(rOn - r0, 'reddened').toBeGreaterThan(5);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('an opaque emitter lights a transparent grey atom with transparency on, not off', {
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup({ emitter: 1, receiver: 0.5 });
    try {
      const off = await image({ name: 'off', params: {} });
      const [r0, g0] = pixel(off, TransparentReceiver);
      const [rOff] = pixel(await image(on({ intensity: 5, transparency: false })), TransparentReceiver);
      const lit = await image(on({ intensity: 5, transparency: true }));
      const [rOn, gOn] = pixel(lit, TransparentReceiver);
      expect(g0, 'grey there').toBeGreaterThan(10);
      expect(Math.abs(rOff - r0), 'the opaque scene only (the background behind): nothing').toBeLessThanOrEqual(1);
      expect(rOn - r0, 'reddened').toBeGreaterThan(5);
      expect(Math.abs(gOn - g0), 'only red added').toBeLessThanOrEqual(2);
      expect(pixel(lit, 0)).toEqual(pixel(off, 0));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });
});
