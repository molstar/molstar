/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { ToneMappingParams } from '@molstar/graphics/canvas3d/effects/params';
import { BloomParams } from '@molstar/graphics/canvas3d/passes/bloom';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Texture } from '@molstar/graphics/gl/texture';
import { ColorGradingEffect, ColorVisionEffect } from '@molstar/screen-effects-extension';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// the range of the HDR colour chain on WebGPU: while bloom or the glow light draws, the scene's colour targets are
// half-float and the compose keeps light above 1 (an emitter's colour plus its emission); 8-bit otherwise, the image
// on screen clamped either way

const Size = 64;
const atom = `ATOM      1  C   ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n`;
const Off = { name: 'off' as const, params: {} };
const bloomOn = { name: 'on' as const, params: PD.getDefaultValues(BloomParams) };

/**
 * An atom filling the middle of the frame (a red one, fully emissive, by default), on black; no antialiasing or SSAO
 */
async function setup(atomProps: { color?: number; emissive?: number; ignoreLight?: boolean } = {}) {
  const { color = 0xff0000, emissive = 1, ignoreLight = false } = atomProps;
  // the worker's context: its pipelines compiled once, not again by every test
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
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
  const data = await plugin.builders.data.rawData({ data: atom, label: 'atom' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  await plugin.builders.structure.representation.addRepresentation(structure, {
    type: 'spacefill',
    typeParams: { emissive, ignoreLight },
    color: 'uniform',
    colorParams: { value: color },
  });
  const canvas = plugin.canvas3d!;
  const graphics = canvas.graphics as WebGPUContext;
  const { passes } = plugin.renderer.canvas3dContext!;
  canvas.setProps((p) => ({
    multiSample: { ...p.multiSample, mode: 'off' },
    renderer: { ...p.renderer, backgroundColor: Color(0x000000) },
    postprocessing: { ...p.postprocessing, occlusion: Off, antialiasing: Off, outline: Off, dof: Off },
  }));
  canvas.requestCameraReset({ durationMs: 0 });
  let time = now();
  const frame = async (props: (p: Canvas3DProps) => Partial<Canvas3DProps>) => {
    canvas.setProps(props(canvas.props));
    for (let i = 0; i < 4; ++i) {
      await graphics.resources.pending.whenReady();
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    }
    return canvas.products!;
  };
  const screen = async () => new Uint8Array((await graphics.readDrawingBuffer()).data);
  // the shared context's drawing buffer left standard for the worker's next plugin, also after a failed test
  const dispose = () => {
    graphics.setDisplayRange?.('standard');
    plugin.dispose();
  };
  return { plugin, graphics, passes, frame, screen, dispose };
}

/** the rgba at the middle of an 8-bit image */
const middle = (img: Uint8Array) => Array.from(img.subarray(((Size >> 1) * Size + (Size >> 1)) * 4).subarray(0, 4));

describe.skipIf(!WebGPU.module)('the HDR colour chain on WebGPU', () => {
  it('keeps light above 1 in half-float while bloom draws, 8-bit without', { timeout: 60_000 }, async () => {
    const { graphics, passes, frame, screen, dispose } = await setup();
    try {
      const { draw } = passes;
      // bloom off: nothing makes light above 1 that is kept, 8-bit
      const products = await frame((p) => ({ postprocessing: { ...p.postprocessing, bloom: Off } }));
      expect(draw.colorType).toBe('uint8');
      expect(products.get('color')!.encoding).toBe('premultiplied-rgba8');
      const plain = middle(await screen());
      expect(plain[0], 'red, clamped').toBe(255);

      // bloom on (the default, emissive mode) over an emissive scene: half-float, the emitter's red above 1
      await frame((p) => ({
        postprocessing: { ...p.postprocessing, bloom: { name: 'on', params: PD.getDefaultValues(BloomParams) } },
      }));
      expect(draw.colorType).toBe('fp16');
      // the compose target (the image before the chain: its output step, a clamp, draws into the drawing buffer)
      const compose = draw.postprocessing.target;
      expect(compose.getType()).toBe('fp16');
      const { array, width } = await graphics.readTextureData(compose.texture);
      const at = ((Size >> 1) * width + (Size >> 1)) * 4;
      expect(array[at], 'red above 1').toBeGreaterThan(1.5);
      expect(Number.isFinite(array[at + 1]) && Number.isFinite(array[at + 2])).toBe(true);
      // on screen clamped as before: the chain's 8-bit store
      const bloomed = middle(await screen());
      expect(bloomed[0]).toBe(255);
      expect(bloomed[3]).toBe(255);

      // and back once bloom is off
      await frame((p) => ({ postprocessing: { ...p.postprocessing, bloom: Off } }));
      expect(draw.colorType).toBe('uint8');
      expect(middle(await screen())).toEqual(plain);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('dithers where the output step writes 8 bits: within a level of the light, black kept black, the same every time', {
    timeout: 60_000,
  }, async () => {
    const { graphics, passes, frame, screen, dispose } = await setup();
    try {
      const wide = { name: 'on' as const, params: { ...PD.getDefaultValues(BloomParams), reach: 0.25 } };
      await frame((p) => ({ postprocessing: { ...p.postprocessing, bloom: wide } }));
      const img = await screen();
      // the light before the output step (half-float, display values, opaque): rounded to 8 bits without a dither, the
      // halo's red within a level of what is shown, and in many of its pixels not the same (dithered)
      const { array, width } = await graphics.readTextureData(passes.draw.postprocessing.target.texture);
      const compare = (flip: boolean) => {
        let halo = 0;
        let differ = 0;
        let worst = 0;
        for (let y = 0; y < Size; ++y) {
          for (let x = 0; x < Size; ++x) {
            const v = Math.min(1, Math.max(0, array[((flip ? Size - 1 - y : y) * width + x) * 4]));
            const shown = img[(y * Size + x) * 4];
            if (v * 255 < 2 || v * 255 > 253) continue;
            halo++;
            const d = Math.abs(shown - Math.round(v * 255));
            worst = Math.max(worst, d);
            if (d > 0) differ++;
          }
        }
        return { halo, differ, worst };
      };
      const plain = compare(false);
      const r = plain.worst <= 1 ? plain : compare(true);
      expect(r.worst, 'within a level').toBeLessThanOrEqual(1);
      expect(r.halo, 'a halo to dither').toBeGreaterThan(100);
      expect(r.differ / r.halo, 'dithered').toBeGreaterThan(0.1);
      // a channel at black not dithered: in the corners, the red emitter's faint glow without green or blue
      for (const [x, y] of [
        [0, 0],
        [Size - 1, 0],
        [0, Size - 1],
        [Size - 1, Size - 1],
      ]) {
        const i = (y * Size + x) * 4;
        expect([img[i + 1], img[i + 2], img[i + 3]], `${x}, ${y}`).toEqual([0, 0, 255]);
      }
      // fixed in screen space: the image the same again
      await frame((p) => ({ postprocessing: { ...p.postprocessing, bloom: wide } }));
      expect(Array.from(await screen())).toEqual(Array.from(img));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('maps the light above 1 by tone mapping: rolled off toward white, its hue kept', {
    timeout: 60_000,
  }, async () => {
    const { graphics, passes, frame, screen, dispose } = await setup();
    try {
      const toneMapping = (white: number) => ({
        name: 'on' as const,
        params: { ...PD.getDefaultValues(ToneMappingParams), operator: 'agx' as const, white },
      });
      // tone mapping on, bloom off: the chain half-float for the curve alone, the emitter's red above 1 kept to it
      await frame((p) => ({ postprocessing: { ...p.postprocessing, bloom: Off, toneMapping: toneMapping(1) } }));
      expect(passes.draw.colorType).toBe('fp16');
      // nothing composed (no bloom, no SSAO): the image in the draw pass's colour target
      const { array, width } = await graphics.readTextureData(passes.draw.colorTarget.texture);
      expect(array[((Size >> 1) * width + (Size >> 1)) * 4], 'red above 1').toBeGreaterThan(1.5);
      // the curve: the bright red toward white, still red (not flat red, not white), at any white (the mid-tones kept:
      // the emitter within the curve's range either way)
      for (const white of [1, 16]) {
        await frame((p) => ({ postprocessing: { ...p.postprocessing, toneMapping: toneMapping(white) } }));
        const [r, g, b] = middle(await screen());
        expect(r, `white ${white}`).toBe(255);
        expect(g, `white ${white}: toward white`).toBeGreaterThan(100);
        expect(g, `white ${white}: still red`).toBeLessThan(220);
        expect(b, `white ${white}: warm`).toBeLessThanOrEqual(g);
      }
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('keeps the traced light above 1 under illumination: rolled off by tone mapping, not clipped', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { graphics, passes, frame, screen, dispose } = await setup();
    try {
      const toneMapping = (white: number) => ({
        name: 'on' as const,
        params: { ...PD.getDefaultValues(ToneMappingParams), operator: 'agx' as const, white },
      });
      const illumination = (p: Canvas3DProps) => ({ ...p.illumination, enabled: true, targetFps: 0 });
      await frame((p) => ({
        illumination: illumination(p),
        postprocessing: { ...p.postprocessing, bloom: Off, toneMapping: toneMapping(1) },
      }));
      // the traced image composed, before the chain (its `colorTarget` is the chain's result, after the output step):
      // the emitter's light above 1, not clipped by its store
      const traced = (passes.illumination as unknown as { tracing: { composeTarget: RenderTarget } }).tracing
        .composeTarget;
      expect(traced.getType()).toBe('fp16');
      const { array } = await graphics.readTextureData(traced.texture);
      let maxRed = 0;
      for (let i = 0; i < array.length; i += 4) maxRed = Math.max(maxRed, array[i]);
      expect(maxRed, 'red above 1').toBeGreaterThan(1.5);
      // the curve: the traced red toward white, still red
      const [r, g, b] = middle(await screen());
      expect(r).toBe(255);
      expect(g, 'toward white').toBeGreaterThan(100);
      expect(g, 'still red').toBeLessThan(220);
      expect(b, 'warm').toBeLessThanOrEqual(g);
      // tone mapping and bloom off: nothing makes or maps light above 1, 8-bit
      await frame((p) => ({ postprocessing: { ...p.postprocessing, toneMapping: Off } }));
      expect(traced.getType()).toBe('uint8');
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('shades in linear light: an unlit colour round trips to the same display value, a lit one differs', {
    timeout: 60_000,
  }, async () => {
    // a mid-grey, not emissive, bloom off: nothing makes light above 1
    const unlit = await setup({ color: 0x808080, emissive: 0, ignoreLight: true });
    try {
      const { frame, screen, passes, graphics } = unlit;
      const off = (p: Canvas3DProps) => ({ ...p.postprocessing, bloom: Off });
      await frame((p) => ({ renderer: { ...p.renderer, colorSpace: 'display' }, postprocessing: off(p) }));
      expect(passes.draw.colorType).toBe('uint8');
      const display = middle(await screen());
      // linear: half-float, the colour decoded where read, the output step encoding it again
      await frame((p) => ({ renderer: { ...p.renderer, colorSpace: 'linear' }, postprocessing: off(p) }));
      expect(passes.draw.colorType).toBe('fp16');
      // the image before the output step in linear light: the grey about 0.216
      const { array, width } = await graphics.readTextureData(passes.draw.colorTarget.texture);
      expect(array[((Size >> 1) * width + (Size >> 1)) * 4]).toBeCloseTo(0.216, 2);
      const linear = middle(await screen());
      for (let i = 0; i < 3; ++i) expect(Math.abs(linear[i] - display[i]), `channel ${i}`).toBeLessThanOrEqual(1);
      expect(display[0]).toBe(128);
      // the effects off (post-processing disabled, as in XR): the output step still encodes
      await frame((p) => ({
        renderer: { ...p.renderer, colorSpace: 'linear' },
        postprocessing: { ...off(p), enabled: false },
      }));
      expect(Math.abs(middle(await screen())[0] - 128), 'post-processing off').toBeLessThanOrEqual(1);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      unlit.dispose();
    }

    // illumination turned on with the linear space, no frame of the draw pass in linear light before: the chain told
    // the space by illumination's frame, the grey encoded once
    const traced = await setup({ color: 0x808080, emissive: 0, ignoreLight: true });
    try {
      const { frame, screen, graphics, passes } = traced;
      // the tracer's input (lit colour, material colour): half-float in linear light, 8-bit in display
      const inputType = () => {
        const { tracing } = passes.illumination as unknown as { tracing: { shadedTextureOpaque: Texture } };
        return tracing.shadedTextureOpaque.getSource?.().type;
      };
      const off = (p: Canvas3DProps) => ({ ...p.postprocessing, bloom: Off });
      const illumination = (p: Canvas3DProps, enabled: boolean) => ({ ...p.illumination, enabled, targetFps: 0 });
      await frame((p) => ({
        renderer: { ...p.renderer, colorSpace: 'display' },
        postprocessing: off(p),
        illumination: illumination(p, true),
      }));
      const display = middle(await screen());
      expect(inputType()).toBe('ubyte');
      await frame((p) => ({
        renderer: { ...p.renderer, colorSpace: 'linear' },
        postprocessing: off(p),
        illumination: illumination(p, true),
      }));
      const linear = middle(await screen());
      expect(inputType()).toBe('fp16');
      expect(display[0]).toBe(128);
      for (let i = 0; i < 3; ++i) expect(Math.abs(linear[i] - display[i]), `channel ${i}`).toBeLessThanOrEqual(1);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      traced.dispose();
    }

    // lit: the shading in linear light differs from the display one (lighting and fog sum light, not sRGB values)
    const lit = await setup({ color: 0x808080, emissive: 0 });
    try {
      const { frame, screen, graphics } = lit;
      const off = (p: Canvas3DProps) => ({ ...p.postprocessing, bloom: Off });
      await frame((p) => ({ renderer: { ...p.renderer, colorSpace: 'display' }, postprocessing: off(p) }));
      const display = middle(await screen());
      await frame((p) => ({ renderer: { ...p.renderer, colorSpace: 'linear' }, postprocessing: off(p) }));
      const linear = middle(await screen());
      expect(Math.abs(linear[0] - display[0]), 'shaded otherwise').toBeGreaterThan(3);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      lit.dispose();
    }

    // no light at all: the shading's lower bound, as dark in linear light as in display (the bound decoded, 0.01
    // in linear light would encode to about 0.1)
    const black = await setup({ color: 0x808080, emissive: 0 });
    try {
      const { frame, screen, graphics } = black;
      const dark = (p: Canvas3DProps, colorSpace: 'display' | 'linear') => ({
        renderer: {
          ...p.renderer,
          colorSpace,
          ambientIntensity: 0,
          light: p.renderer.light.map((l) => ({ ...l, intensity: 0 })),
        },
        postprocessing: { ...p.postprocessing, bloom: Off },
      });
      await frame((p) => dark(p, 'display'));
      const display = middle(await screen());
      await frame((p) => dark(p, 'linear'));
      const linear = middle(await screen());
      expect(display[0]).toBeLessThanOrEqual(3);
      expect(Math.abs(linear[0] - display[0]), 'the blacks').toBeLessThanOrEqual(1);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      black.dispose();
    }
  });

  it('shows the light above 1 in the extended range, to the drawing buffer; exports and reads standard', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { plugin, graphics, passes, frame, screen, dispose } = await setup();
    try {
      const context = plugin.canvas3dContext!;
      // the extension's effects after the output step that clamped to white
      const effects = [ColorVisionEffect, ColorGradingEffect];
      for (const effect of effects) plugin.canvas3dEffects.add(effect);
      const off = (p: Canvas3DProps) => ({ ...p.postprocessing, bloom: Off });
      /** the brightest channel at the middle of the drawing buffer, as stored (above 1 in the extended range) */
      const middleRed = async () => {
        const { array, width } = await graphics.readDrawingBufferData();
        const at = ((Size >> 1) * width + (Size >> 1)) * 4;
        return Math.max(array[at], array[at + 1], array[at + 2]);
      };
      await frame((p) => ({ postprocessing: off(p) }));
      expect(await middleRed(), 'standard: clamped').toBeLessThanOrEqual(1);
      const exported = await plugin.getImageRaw({ width: Size, height: Size });

      context.setProps({ displayRange: 'extended' });
      expect(context.displayRange).toBe('extended');
      const cases: [string, (p: Canvas3DProps) => Partial<Canvas3DProps>][] = [
        ['plain', (p) => ({ postprocessing: off(p) })],
        ['multi-sampled', (p) => ({ multiSample: { ...p.multiSample, mode: 'on' }, postprocessing: off(p) })],
        ['in linear light', (p) => ({ renderer: { ...p.renderer, colorSpace: 'linear' }, postprocessing: off(p) })],
        [
          'multi-sampled in linear light',
          (p) => ({
            multiSample: { ...p.multiSample, mode: 'on' },
            renderer: { ...p.renderer, colorSpace: 'linear' },
            postprocessing: off(p),
          }),
        ],
        [
          // the curve for a standard screen: not drawn
          'tone mapped',
          (p) => ({
            multiSample: { ...p.multiSample, mode: 'off' },
            renderer: { ...p.renderer, colorSpace: 'display' },
            postprocessing: {
              ...off(p),
              toneMapping: { name: 'on', params: PD.getDefaultValues(ToneMappingParams) },
            },
          }),
        ],
        // bloom adds its glow over the emitter, kept above 1 too
        ['bloomed', (p) => ({ postprocessing: { ...p.postprocessing, toneMapping: Off, bloom: bloomOn } })],
        // the effects after the output step: not clamped to white
        [
          'graded',
          (p) => ({
            postprocessing: {
              ...off(p),
              colorGrading: { name: 'on', params: { exposure: 0, contrast: 1.1, saturation: 1.2, gamma: 1 } },
            },
          }),
        ],
        [
          'colour vision simulated',
          (p) => ({
            postprocessing: {
              ...off(p),
              colorGrading: Off,
              colorVision: { name: 'on', params: { deficiency: 'deutan', severity: 1 } },
            },
          }),
        ],
        [
          'temporally multi-sampled',
          (p) => ({ multiSample: { ...p.multiSample, mode: 'temporal' }, postprocessing: off(p) }),
        ],
        [
          'traced',
          (p) => ({
            multiSample: { ...p.multiSample, mode: 'off' },
            illumination: { ...p.illumination, enabled: true, targetFps: 0 },
            postprocessing: off(p),
          }),
        ],
      ];
      for (const [name, props] of cases) {
        await frame(props);
        // stored encoded: twice white's light about 1.33 in linear light (sRGB past 1), about 2 in display values
        expect(await middleRed(), name).toBeGreaterThan(1.2);
        // read as 8-bit: clamped, as a standard screen shows it
        expect(Math.max(...middle(await screen()).slice(0, 3)), name).toBe(255);
      }
      // an export as on a standard screen, whatever the canvas shows
      await frame((p) => ({
        illumination: { ...p.illumination, enabled: false },
        postprocessing: { ...off(p), colorVision: Off },
      }));
      const extendedExport = await plugin.getImageRaw({ width: Size, height: Size });
      expect(Array.from(extendedExport.data)).toEqual(Array.from(exported.data));

      // frames into a host's own target (8-bit): not of the extended range, which only the drawing buffer shows
      const canvas = plugin.canvas3d!;
      const texture = graphics.device.createTexture({
        size: [Size, Size],
        format: 'rgba8unorm',
        usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC,
      });
      try {
        canvas.setOutput(graphics.wrapTarget({ color: texture }));
        await frame((p) => ({ postprocessing: off(p) }));
        expect(passes.draw.extended, 'a host target').toBe(false);
        canvas.setOutput('drawing-buffer');
        await frame((p) => ({ postprocessing: off(p) }));
        expect(passes.draw.extended, 'the drawing buffer again').toBe(true);
        expect(await middleRed(), 'the drawing buffer again').toBeGreaterThan(1.2);
      } finally {
        canvas.setOutput('drawing-buffer');
        texture.destroy();
      }

      context.setProps({ displayRange: 'standard' });
      expect(context.displayRange).toBe('standard');
      await frame((p) => ({ postprocessing: off(p) }));
      expect(await middleRed(), 'standard again').toBeLessThanOrEqual(1);
      expect(graphics.takeErrors()).toEqual([]);
      for (const effect of effects) plugin.canvas3dEffects.remove(effect);
    } finally {
      dispose();
    }
  });

  it('prepares for other props without switching the live targets: their type and storage kept', {
    timeout: 60_000,
  }, async () => {
    const t = await setup({ color: 0x808080, emissive: 0 });
    try {
      const { frame, passes, plugin, graphics } = t;
      const off = (p: Canvas3DProps) => ({ ...p.postprocessing, bloom: Off });
      await frame((p) => ({ renderer: { ...p.renderer, colorSpace: 'display' }, postprocessing: off(p) }));
      const { colorTarget, targets } = passes.draw;
      const generation = targets.generationOf(colorTarget.texture);
      const canvas = plugin.canvas3d!;
      // a prepare for tone mapping (half-float targets), with the interaction
      const toneMapping = { name: 'on' as const, params: PD.getDefaultValues(ToneMappingParams) };
      await canvas.prepare({ props: { postprocessing: { ...canvas.props.postprocessing, toneMapping } } });
      await canvas.prepare({
        props: { postprocessing: { ...canvas.props.postprocessing, toneMapping } },
        interaction: true,
      });
      expect(passes.draw.colorType).toBe('uint8');
      expect(targets.generationOf(colorTarget.texture)).toBe(generation);
      // and the frame after them as before
      await frame((p) => ({ renderer: { ...p.renderer, colorSpace: 'display' }, postprocessing: off(p) }));
      expect(passes.draw.colorType).toBe('uint8');
      expect(targets.generationOf(colorTarget.texture)).toBe(generation);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      t.dispose();
    }
  });

  it('the display range: automatic standard without a screen, forced extended; the light modes', {
    timeout: 60_000,
  }, async () => {
    const { plugin, graphics, frame, dispose } = await setup();
    try {
      const context = plugin.canvas3dContext!;
      context.setProps({ displayRange: 'auto' });
      await frame(() => ({}));
      // no page here: no HDR screen, standard
      expect(context.displayRange).toBe('standard');
      expect(context.hdrScreen).toBe(false);
      context.setProps({ displayRange: 'extended' });
      await frame(() => ({}));
      expect(context.displayRange).toBe('extended');
      // the HDR mode: linear, neutral, automatic, read back as it
      plugin.setLightMode('hdr');
      await frame(() => ({}));
      expect(plugin.lightMode).toBe('hdr');
      expect(plugin.canvas3d!.props.renderer.colorSpace).toBe('linear');
      expect(context.props.displayRange).toBe('auto');
      expect(context.displayRange).toBe('standard');
      plugin.setLightMode('classic');
      await frame(() => ({}));
      expect(plugin.lightMode).toBe('classic');
      expect(context.props.displayRange).toBe('standard');
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('reads an image in the extended range beside the standard one: the HDR rendition of an export', {
    timeout: 60_000,
  }, async () => {
    const { plugin, graphics, frame, dispose } = await setup();
    try {
      await frame((p) => ({ postprocessing: { ...p.postprocessing, bloom: Off } }));
      const canvas = plugin.canvas3d!;
      const pass = canvas.getImagePass({
        // no axes or scale line: their labels need a canvas's text (none in Node)
        cameraHelper: { axes: Off, scale: Off },
        multiSample: { ...canvas.props.multiSample, mode: 'off' },
        postprocessing: canvas.props.postprocessing,
      });
      const runtime = SyncRuntimeContext;
      const at = ((Size >> 1) * Size + (Size >> 1)) * 4;
      const standard = await pass.getImagePixels(runtime, Size, Size);
      const hdr = (await pass.getHdrImagePixels(runtime, Size, Size))!;
      expect(hdr.array.length).toBe(Size * Size * 4);
      expect(standard.array[at], 'standard: white').toBe(255);
      expect(hdr.array[at], 'HDR: the emitter above white').toBeGreaterThan(1.2);
      expect(hdr.array[at + 3], 'opaque').toBeCloseTo(1, 3);
      // the black background the same in both, the rows in the same order (a corner)
      expect(hdr.array[0]).toBeCloseTo(standard.array[0] / 255, 2);
      // a crop: the rectangle of the frame
      const crop = (await pass.getHdrImagePixels(runtime, Size, Size, { x: 16, y: 16, width: 32, height: 32 }))!;
      expect(crop.array[(16 * 32 + 16) * 4]).toBeCloseTo(hdr.array[at], 3);
      // the image pass standard again after
      const again = await pass.getImagePixels(runtime, Size, Size);
      expect(Array.from(again.array.subarray(at, at + 4))).toEqual(Array.from(standard.array.subarray(at, at + 4)));
      // the canvas untouched: standard
      expect(plugin.canvas3dContext!.displayRange).toBe('standard');

      // a transparent background: straight alpha, the emitter's light above white kept where divided by its alpha
      pass.setProps({ transparentBackground: true });
      const clear = (await pass.getHdrImagePixels(runtime, Size, Size))!;
      expect(clear.array[3], 'the background transparent').toBe(0);
      expect(clear.array[at], 'HDR: the emitter above white').toBeGreaterThan(1.2);
      expect((await pass.getImagePixels(runtime, Size, Size)).array[at], 'standard: white').toBe(255);
      pass.setProps({ transparentBackground: false });

      // below white the two the same: the standard image is the HDR one clamped, with bloom. Per sample only: with
      // multi-sampling the standard image averages samples clamped at white, the HDR one their light, so an emitter's
      // edge is brighter in it (as the extended canvas shows it)
      pass.setProps({ postprocessing: { ...canvas.props.postprocessing, bloom: bloomOn } });
      const s = await pass.getImagePixels(runtime, Size, Size);
      const h = (await pass.getHdrImagePixels(runtime, Size, Size))!;
      let worst = { diff: 0, at: -1 };
      for (let i = 0; i < s.array.length; ++i) {
        if (i % 4 === 3) continue;
        const diff = Math.abs(s.array[i] - Math.round(Math.min(1, h.array[i]) * 255));
        if (diff > worst.diff) worst = { diff, at: i };
      }
      const p = worst.at >> 2;
      const where = `x ${p % Size}, y ${Math.floor(p / Size)}, channel ${worst.at % 4}`;
      const values = `standard ${s.array[worst.at]}, HDR ${h.array[worst.at]?.toFixed(3)}`;
      expect(worst.diff, `${where}: ${values}`).toBeLessThanOrEqual(2);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('blooms in linear light as in display: the halo blurred in display values', { timeout: 60_000 }, async () => {
    const { graphics, frame, screen, dispose } = await setup();
    try {
      const bloom = (p: Canvas3DProps) => ({
        ...p.postprocessing,
        // the widest reach: a halo of the small image to compare
        bloom: { name: 'on' as const, params: { ...PD.getDefaultValues(BloomParams), reach: 0.25 } },
      });
      /** the middle row's rgba, left to right */
      const row = async () => {
        const img = await screen();
        const start = (Size >> 1) * Size * 4;
        return Array.from({ length: Size }, (_, x) => Array.from(img.subarray(start + x * 4, start + x * 4 + 4)));
      };
      const draw = async (colorSpace: 'display' | 'linear', background: number, transparentBackground = false) => {
        await frame((p) => ({
          transparentBackground,
          renderer: { ...p.renderer, colorSpace, backgroundColor: Color(background) },
          postprocessing: bloom(p),
        }));
        return row();
      };
      // on black: the halo the same, and the black around it (the emitter itself shaded in linear light: its specular
      // differs, not compared)
      const display = await draw('display', 0x000000);
      const linear = await draw('linear', 0x000000);
      const halo = display.filter(([r]) => r > 8 && r < 250).length;
      expect(halo, 'a halo to compare').toBeGreaterThan(8);
      for (let x = 0; x < Size; ++x) {
        if (display[x][0] === 255) continue;
        for (let i = 0; i < 3; ++i) {
          expect(Math.abs(linear[x][i] - display[x][i]), `x ${x}, channel ${i}`).toBeLessThanOrEqual(2);
        }
      }
      // over a transparent background: the glow's colour and cover the same (a premultiplied glow, not its value
      // decoded: a dimmer fringe over the page)
      const displayTransparent = await draw('display', 0x000000, true);
      const linearTransparent = await draw('linear', 0x000000, true);
      const fringe = displayTransparent.filter(([, , , a]) => a > 8 && a < 250).length;
      expect(fringe, 'a fringe to compare').toBeGreaterThan(8);
      for (let x = 0; x < Size; ++x) {
        if (displayTransparent[x][3] > 250) continue;
        for (let i = 0; i < 4; ++i) {
          const d = Math.abs(linearTransparent[x][i] - displayTransparent[x][i]);
          expect(d, `transparent: x ${x}, channel ${i}`).toBeLessThanOrEqual(2);
        }
      }
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });
});
