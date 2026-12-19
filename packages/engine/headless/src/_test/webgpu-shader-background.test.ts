/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MarkerAction } from '@molstar/core/util/marker-action';
import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { effectProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import {
  createShaderBackgroundEffect,
  DefaultShaderBackgroundPresets,
  getShaderBackgroundState,
  type ShaderBackgroundPreset,
  ShaderBackgroundEffect,
  type ShaderBackgroundProps,
  type ShaderBackgroundValues,
} from '@molstar/shader-backgrounds-extension';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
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
/** the value of the effect on: `preset` by its id, its params' values `presetParams` (their defaults where not given) */
type OnValues = Omit<Partial<ShaderBackgroundValues>, 'preset'> & {
  preset?: string;
  presetParams?: Record<string, unknown>;
};
const on = ({ preset, presetParams, ...p }: OnValues): ShaderBackgroundProps => ({
  name: 'on',
  params: {
    ...Defaults,
    ...p,
    ...(preset === undefined ? {} : { preset: { name: preset, params: presetParams ?? {} } }),
  },
});
/** An app's own effect, its list with a preset whose WGSL fails on its second line (its GLSL fine) */
const Broken: ShaderBackgroundPreset = {
  id: 'broken',
  label: 'Broken',
  glsl: 'vec4 background(BackgroundInput i) {\n    return vec4(1.0);\n}',
  wgsl: 'fn background(i: BackgroundInput) -> vec4<f32> {\n    return vec4<f32>(missing);\n}',
};
const AppEffect = createShaderBackgroundEffect([...DefaultShaderBackgroundPresets, Broken]);

/** The relative luminance (WCAG) of an sRGB pixel */
const pixelLuminance = (rgba: number[]) => {
  const c = (v: number) => {
    const x = v / 255;
    return x <= 0.04045 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4;
  };
  return 0.2126 * c(rgba[0]) + 0.7152 * c(rgba[1]) + 0.0722 * c(rgba[2]);
};

/** where light and dark chrome have the same contrast (`themeForLuminance` of the Prism UI) */
const ThemeThreshold = 0.179;

/** the rgba at (x, y), rows top to bottom */
const pixel = (image: Uint8Array, x: number, y: number) =>
  Array.from(image.subarray((y * Size + x) * 4, (y * Size + x) * 4 + 4));

async function setup(
  multiSample: 'off' | 'temporal' | 'on' = 'off',
  effect: ScreenEffect<ShaderBackgroundProps> = ShaderBackgroundEffect,
) {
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
  canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: multiSample } }));
  canvas.requestCameraReset({ durationMs: 0 });
  const image = async (value: ShaderBackgroundProps) => {
    canvas.setProps(effectProps(effect, value));
    // the program compiles in the background: frames until it settled
    for (let i = 0; i < 6; ++i) {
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
  /**
   * The kinds of the frames drawn over `ticks` ticks of 10 ms of the canvas's clock, the effect's timer run as far
   * (fake: `setTimeout` only, Dawn's work real), and the image at the end
   */
  let time = now();
  const run = async (ticks: number) => {
    const kinds: string[] = [];
    const sub = canvas.frameDrawn.subscribe((f) => kinds.push(f.kind));
    for (let i = 0; i < ticks; ++i) {
      vi.advanceTimersByTime(10);
      time += 10;
      canvas.tick(time, { isSynchronous: true });
      await graphics.resources.pending.whenReady();
    }
    sub.unsubscribe();
    return { kinds, image: new Uint8Array((await graphics.readDrawingBuffer()).data) };
  };
  return { plugin, canvas, graphics, image, run, dispose };
}

describe.skipIf(!WebGPU.module)('the shader background on WebGPU', () => {
  it('moves with the time without drawing the scene again once temporal multi-sampling is done', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { graphics, image, run, dispose } = await setup('temporal');
    try {
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      await image(on({ preset: 'waves', frameRate: 100, speed: 50 }));
      // the samples accumulate, then the output alone again and again
      const settling = await run(40);
      expect(settling.kinds).toContain('scene');
      const before = settling.image;
      const live = await run(10);
      expect(live.kinds).toEqual(Array(10).fill('output'));
      // the background moved (its top row: one pixel may come back to its value), the block over it as it was
      expect(Array.from(live.image.subarray(0, Size * 4))).not.toEqual(Array.from(before.subarray(0, Size * 4)));
      expect(pixel(live.image, Center, Center)).toEqual(pixel(before, Center, Center));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      vi.useRealTimers();
      dispose();
    }
  });

  it('goes on moving after a hover drawn alone over the image, in the tick of its frame', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { canvas, graphics, image, run, dispose } = await setup('temporal');
    try {
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      // a frame asked for at every tick (100 a second, ticks of 10 ms): the highlight lands in the tick of one
      await image(on({ preset: 'waves', frameRate: 100, speed: 50 }));
      await run(40);
      canvas.mark({ loci: { kind: 'every-loci' } }, MarkerAction.Highlight);
      const hovered = await run(10);
      expect(hovered.kinds).toContain('marking');
      // the background's frames go on after it
      expect(hovered.kinds.slice(-5)).toEqual(Array(5).fill('output'));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      vi.useRealTimers();
      dispose();
    }
  });

  it('moves with the time over the converged image of illumination, not tracing it again', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { canvas, graphics, image, run, dispose } = await setup('off');
    try {
      canvas.setProps((p) => ({ illumination: { ...p.illumination, enabled: true, maxIterations: 2 } }));
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      await image(on({ preset: 'waves', frameRate: 100, speed: 50 }));
      // its iterations, then the output alone
      const settling = await run(40);
      expect(settling.kinds).toContain('scene');
      const live = await run(10);
      expect(live.kinds).toEqual(Array(10).fill('output'));
      expect(Array.from(live.image.subarray(0, Size * 4))).not.toEqual(
        Array.from(settling.image.subarray(0, Size * 4)),
      );
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      vi.useRealTimers();
      dispose();
    }
  });

  it("moves with the time over the average of 'on' multi-sampling, its samples not drawn again", {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { graphics, image, run, dispose } = await setup('on');
    try {
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      await image(on({ preset: 'waves', frameRate: 100, speed: 50 }));
      const settling = await run(5);
      const live = await run(10);
      expect(live.kinds).toEqual(Array(10).fill('output'));
      expect(Array.from(live.image.subarray(0, Size * 4))).not.toEqual(
        Array.from(settling.image.subarray(0, Size * 4)),
      );
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      vi.useRealTimers();
      dispose();
    }
  });

  it('has the background and the scene in the first frame it draws: its pipelines prepared with the props', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { canvas, graphics, image, dispose } = await setup('off');
    try {
      const plain = await image({ name: 'off', params: {} });
      const props = on({ preset: 'sky' });
      canvas.setProps(effectProps(ShaderBackgroundEffect, props));
      for (let i = 0; i < 50 && getShaderBackgroundState(graphics, props).state !== 'ready'; ++i) {
        canvas.requestDraw();
        canvas.tick(now(), { isSynchronous: true });
        await graphics.resources.pending.whenReady();
      }
      expect(getShaderBackgroundState(graphics, props).state).toBe('ready');
      // the frame of the tick it became ready in
      const first = new Uint8Array((await graphics.readDrawingBuffer()).data);
      expect(pixel(first, 0, 0)).not.toEqual(pixel(plain, 0, 0));
      expect(pixel(first, 0, 0)[3]).toBe(255);
      expect(pixel(first, Center, Center)).toEqual(pixel(plain, Center, Center));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it("draws an image at its own time (a video's frame): later, the background moves on; the same, the same image", {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { plugin, graphics, image, dispose } = await setup('off');
    try {
      await image(on({ preset: 'waves', speed: 50 }));
      const pass = plugin.renderer.imagePass;
      // the image with the canvas's post-processing (`getImageRaw` sets the pass's to it), at `time`
      const shot = async (time: number) => {
        pass.time = time;
        return Array.from((await plugin.renderer.getImageRaw(SyncRuntimeContext, { width: Size, height: Size })).data);
      };
      const at0 = await shot(0);
      const at2 = await shot(2000);
      const at0Again = await shot(0);
      expect(at2).not.toEqual(at0);
      expect(at0Again).toEqual(at0);
      pass.time = undefined;
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('draws whole frames where a single sample keeps no image', { tags: ['medium'], timeout: 60_000 }, async () => {
    const { graphics, image, run, dispose } = await setup('off');
    try {
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      await image(on({ preset: 'waves', frameRate: 100 }));
      const live = await run(5);
      expect(live.kinds).toEqual(Array(5).fill('scene'));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      vi.useRealTimers();
      dispose();
    }
  });

  it('draws every preset: compiled, around the block, as light or dark as its hint says', {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const { graphics, image, dispose } = await setup();
    try {
      const plain = await image({ name: 'off', params: {} });
      for (const preset of DefaultShaderBackgroundPresets) {
        const props = on({ preset: preset.id, animate: false, time: 3 });
        const drawn = await image(props);
        expect(getShaderBackgroundState(graphics, props).state, preset.id).toBe('ready');
        expect(pixel(drawn, Center, Center), preset.id).toEqual(pixel(plain, Center, Center));
        // the background's rows above and below the block: drawn, and on the side of the theme its hint is
        let sum = 0;
        let n = 0;
        for (const y of [0, 1, 2, 3, Size - 4, Size - 3, Size - 2, Size - 1]) {
          for (let x = 0; x < Size; ++x) {
            sum += pixelLuminance(pixel(drawn, x, y));
            n += 1;
          }
        }
        const measured = sum / n;
        const hint = ShaderBackgroundEffect.luminance!(props)!;
        expect(measured < ThemeThreshold, `${preset.id}: ${measured.toFixed(3)} vs ${hint}`).toBe(
          hint < ThemeThreshold,
        );
        expect(Array.from(drawn.subarray(0, Size * 4)), preset.id).not.toEqual(Array.from(plain.subarray(0, Size * 4)));
      }
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('draws beneath the scene: the sky preset around the block, the block as it was', { timeout: 60_000 }, async () => {
    const { graphics, image, dispose } = await setup();
    try {
      const plain = await image({ name: 'off', params: {} });
      const sky = await image(on({}));
      expect(getShaderBackgroundState(graphics, on({}))).toEqual({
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

  it("draws a preset's params: a colour changed, the same program, no compile", {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup();
    try {
      const sky = await image(on({ preset: 'sky' }));
      const { pending } = graphics.resources;
      const tracked = pending.trackedCount;
      const red = 0xcc2222;
      const props = on({ preset: 'sky', presetParams: { zenith: red, horizon: red, ground: red } });
      const reddened = await image(props);
      // uniforms of the program drawn: no pipeline or module compiled for the change
      expect(pending.trackedCount).toBe(tracked);
      expect(getShaderBackgroundState(graphics, props).state).toBe('ready');
      const corner = pixel(reddened, 0, 0);
      expect(corner).not.toEqual(pixel(sky, 0, 0));
      expect(corner[0]).toBeGreaterThan(corner[2]);
      // the block over it, as it was
      expect(pixel(reddened, Center, Center)).toEqual(pixel(sky, Center, Center));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('draws at a fraction of the view, scaled up: the smooth sky about as at full size, the block as it was', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup();
    try {
      const plain = await image({ name: 'off', params: {} });
      const full = await image(on({}));
      const half = await image(on({ resolution: 0.5 }));
      expect(getShaderBackgroundState(graphics, on({ resolution: 0.5 })).state).toBe('ready');
      for (const [x, y] of [
        [0, 0],
        [Size - 1, 0],
        [0, Size - 1],
        [Size - 1, Size - 1],
      ]) {
        const a = pixel(full, x, y);
        const b = pixel(half, x, y);
        for (let i = 0; i < 4; ++i) expect(Math.abs(a[i] - b[i]), `${x} ${y} ${i}`).toBeLessThanOrEqual(3);
      }
      // drawn smaller indeed: scaled up, not every pixel as at full size
      expect(Array.from(half)).not.toEqual(Array.from(full));
      expect(pixel(half, Center, Center)).toEqual(pixel(plain, Center, Center));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('shows the time given where not animated: another time, another image', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup();
    try {
      const at0 = await image(on({ preset: 'waves', animate: false, time: 0 }));
      const at0Again = await image(on({ preset: 'waves', animate: false, time: 0 }));
      const at5 = await image(on({ preset: 'waves', animate: false, time: 5 }));
      expect(pixel(at0Again, 0, 0)).toEqual(pixel(at0, 0, 0));
      expect(pixel(at5, 0, 0)).not.toEqual(pixel(at0, 0, 0));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it("fails in the lines of an app's preset, drawing nothing; a preset not listed said so", {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { graphics, image, dispose } = await setup('off', AppEffect);
    try {
      const plain = await image({ name: 'off', params: {} });
      const failed = await image(on({ preset: 'broken' }));
      const state = getShaderBackgroundState(graphics, on({ preset: 'broken' }));
      expect(state.state).toBe('error');
      if (state.state === 'error') {
        expect(state.errors.some((e) => e.line === 2 && /missing/.test(e.message))).toBe(true);
      }
      expect(pixel(failed, 0, 0)).toEqual(pixel(plain, 0, 0));
      expect(pixel(failed, Center, Center)).toEqual(pixel(plain, Center, Center));

      // a session's preset of an app not here
      const gone = await image(on({ preset: 'gone' }));
      expect(getShaderBackgroundState(graphics, on({ preset: 'gone' }))).toEqual({
        state: 'error',
        errors: [{ message: "no preset 'gone'" }],
      });
      expect(pixel(gone, 0, 0)).toEqual(pixel(plain, 0, 0));
    } finally {
      dispose();
    }
  });
});
