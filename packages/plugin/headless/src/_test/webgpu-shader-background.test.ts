/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { effectProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/plugin-headless/context';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import {
  getShaderBackgroundState,
  ShaderBackgroundEffect,
  type ShaderBackgroundProps,
  type ShaderBackgroundValues,
} from '@molstar/shader-backgrounds-extension';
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
const Center = Size >> 1;
const Defaults = PD.getDefaultValues(
  (ShaderBackgroundEffect.param as PD.Mapped<any>).map('on').params as PD.Params,
) as ShaderBackgroundValues;
const on = (p: Partial<ShaderBackgroundValues>): ShaderBackgroundProps => ({
  name: 'on',
  params: { ...Defaults, ...p },
});
const custom = (glsl: string, wgsl: string): Partial<ShaderBackgroundValues> => ({
  source: { name: 'custom', params: { glsl, wgsl } },
});

/** the rgba at (x, y), rows top to bottom */
const pixel = (image: Uint8Array, x: number, y: number) =>
  Array.from(image.subarray((y * Size + x) * 4, (y * Size + x) * 4 + 4));

async function setup() {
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
  plugin.canvas3dEffects.add(ShaderBackgroundEffect);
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
  const image = async (value: ShaderBackgroundProps) => {
    canvas.setProps(effectProps(ShaderBackgroundEffect, value));
    // the program compiles in the background: frames until it settled
    for (let i = 0; i < 6; ++i) {
      canvas.requestDraw();
      canvas.tick(now(), { isSynchronous: true });
      await graphics.resources.pending.whenReady();
    }
    return new Uint8Array((await graphics.readDrawingBuffer()).data);
  };
  const dispose = () => {
    plugin.canvas3dEffects.remove(ShaderBackgroundEffect);
    plugin.dispose();
  };
  return { graphics, image, dispose };
}

describe.skipIf(!WebGPU.module)('the shader background on WebGPU', () => {
  it('draws beneath the scene: the sky preset around the block, the block as it was', { timeout: 60_000 }, async () => {
    const { graphics, image, dispose } = await setup();
    try {
      const plain = await image({ name: 'off', params: {} });
      const sky = await image(on({}));
      expect(getShaderBackgroundState(graphics)).toEqual({
        state: 'ready',
        language: 'wgsl',
        reads: { time: false, pointer: false },
      });
      // a corner: the sky's blue-white, not the plain background; opaque
      const corner = pixel(sky, 0, 0);
      expect(corner).not.toEqual(pixel(plain, 0, 0));
      expect(corner[2]).toBeGreaterThan(corner[0]);
      expect(corner[3]).toBe(255);
      // the block over it, as it was
      expect(pixel(sky, Center, Center)).toEqual(pixel(plain, Center, Center));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('shows the time given where not animated: another time, another image', { timeout: 60_000 }, async () => {
    const { graphics, image, dispose } = await setup();
    const waves = { name: 'preset' as const, params: { id: 'waves' } };
    try {
      const at0 = await image(on({ source: waves, animate: false, time: 0 }));
      const at0Again = await image(on({ source: waves, animate: false, time: 0 }));
      const at5 = await image(on({ source: waves, animate: false, time: 5 }));
      expect(pixel(at0Again, 0, 0)).toEqual(pixel(at0, 0, 0));
      expect(pixel(at5, 0, 0)).not.toEqual(pixel(at0, 0, 0));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it("fails in the lines of the user's code, drawing nothing; skips code of the other language", {
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup();
    try {
      const plain = await image({ name: 'off', params: {} });
      const failed = await image(
        on(custom('', 'fn background(i: BackgroundInput) -> vec4<f32> {\n    return vec4<f32>(missing);\n}')),
      );
      const state = getShaderBackgroundState(graphics);
      expect(state.state).toBe('error');
      if (state.state === 'error')
        expect(state.errors.some((e) => e.line === 2 && /missing/.test(e.message))).toBe(true);
      expect(pixel(failed, 0, 0)).toEqual(pixel(plain, 0, 0));
      expect(pixel(failed, Center, Center)).toEqual(pixel(plain, Center, Center));

      const glslOnly = await image(
        on(custom('vec4 background(BackgroundInput i) { return vec4(1.0, 0.0, 0.0, 1.0); }', '')),
      );
      expect(getShaderBackgroundState(graphics)).toEqual({ state: 'unsupported', language: 'wgsl' });
      expect(pixel(glslOnly, 0, 0)).toEqual(pixel(plain, 0, 0));
    } finally {
      dispose();
    }
  });
});
