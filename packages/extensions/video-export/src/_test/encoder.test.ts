/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { RuntimeContext } from '@molstar/core/task';
import { encodeVideoAnimation, renderingMessage } from '../encoder.js';
import { resolveVideoParams, type VideoRendererBackend } from '../backend.js';
import { H264WasmBackend } from '../backends/h264-wasm.js';

function fixture() {
  const frames: { timestamp: number; duration: number }[] = [];
  const dispose = vi.fn();
  const backend: VideoRendererBackend = {
    name: 'Test',
    dimensionAlignment: 1,
    getParams: async () => ({}),
    validate: async () => undefined,
    create: async () => ({
      addFrame: (_data, timestamp, duration) => {
        frames.push({ timestamp, duration });
      },
      finalize: () => ({ data: new Uint8Array([1]), mimeType: 'video/test', extension: 'test' }),
      dispose,
    }),
  };
  const plugin = {
    animationLoop: {
      isAnimating: true,
      stop: vi.fn(),
      start: vi.fn(),
      resetTime: vi.fn(),
      tick: vi.fn(async () => {}),
    },
    managers: { animation: { play: vi.fn(async () => {}), stop: vi.fn(async () => {}) } },
    canvas3d: { props: { renderer: { backgroundColor: 0 }, transparentBackground: true }, setProps: vi.fn() },
  };
  const params = {
    animation: { definition: {} as any, params: {}, customDurationMs: 1250 },
    width: 16,
    height: 16,
    viewport: { x: 0, y: 0, width: 16, height: 16 },
    fps: 2,
    pass: {
      updateBackground: async () => {},
      getImageData: async () => ({ data: new Uint8Array(16 * 16 * 4) }),
    } as any,
    backend,
  };
  return { plugin, params, frames, dispose };
}

it('timestamps frames at the requested FPS and bounds the final sample duration', async () => {
  const f = fixture();
  const result = await encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, f.params);
  expect(result.extension).toBe('test');
  expect(f.frames).toEqual([
    { timestamp: 0, duration: 0.5 },
    { timestamp: 0.5, duration: 0.5 },
    { timestamp: 1, duration: 0.25 },
  ]);
  expect(f.plugin.animationLoop.tick.mock.calls).toHaveLength(3);
  expect(f.dispose).toHaveBeenCalledTimes(1);
  expect(f.plugin.animationLoop.start).toHaveBeenCalledTimes(1);
});

it('renders a whole number of frames as such: none of no or negative duration where the product rounds up', async () => {
  const f = fixture();
  // 0.28 s at 25 fps: 280 / 1000 * 25 is 7.000000000000001
  const params = { ...f.params, fps: 25, animation: { ...f.params.animation, customDurationMs: 280 } };
  await encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, params);
  expect(f.frames).toHaveLength(7);
  expect(f.frames.every((x) => x.duration > 0)).toBe(true);
});

it('adds frames on the GPU where the pass gives them and the session takes them, else reads them back', async () => {
  const f = fixture();
  const gpu: { timestamp: number; duration: number; init: unknown }[] = [];
  let read = 0;
  let given = 0;
  f.params.pass.getImageData = async () => {
    read += 1;
    return { data: new Uint8Array(16 * 16 * 4) };
  };
  // the first two frames from the canvas, then none: the rest read back
  f.params.pass.getVideoFrame = async (_ctx: unknown, _w: number, _h: number, _v: unknown, init: unknown) =>
    given++ < 2 ? ({ init, displayWidth: 16, displayHeight: 16 } as unknown as VideoFrame) : undefined;
  const create = f.params.backend.create;
  f.params.backend = {
    ...f.params.backend,
    create: async (...args) => ({
      ...(await create(...args)),
      addVideoFrame: (frame: VideoFrame, timestamp: number, duration: number) => {
        gpu.push({ timestamp, duration, init: (frame as unknown as { init: unknown }).init });
      },
    }),
  };
  await encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, f.params);
  expect(gpu).toEqual([
    { timestamp: 0, duration: 0.5, init: { timestamp: 0, duration: 500_000 } },
    { timestamp: 0.5, duration: 0.5, init: { timestamp: 500_000, duration: 500_000 } },
  ]);
  // the third frame read back, the pass not asked again after it gave none
  expect(f.frames).toEqual([{ timestamp: 1, duration: 0.25 }]);
  expect(read).toBe(1);
  expect(given).toBe(3);
});

it('reads every frame back where the session takes no frames on the GPU', async () => {
  const f = fixture();
  const getVideoFrame = vi.fn();
  f.params.pass.getVideoFrame = getVideoFrame;
  await encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, f.params);
  expect(getVideoFrame).not.toHaveBeenCalled();
  expect(f.frames).toHaveLength(3);
});

it('releases the backend and restores playback and background on failure/abort', async () => {
  const f = fixture();
  const error = new Error('Aborted');
  f.params.pass.getImageData = async () => {
    throw error;
  };
  await expect(
    encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, { ...f.params, customBackground: 1 as any }),
  ).rejects.toBe(error);
  expect(f.dispose).toHaveBeenCalledTimes(1);
  expect(f.plugin.managers.animation.stop).toHaveBeenCalledTimes(1);
  expect(f.plugin.canvas3d.setProps).toHaveBeenLastCalledWith({
    renderer: { backgroundColor: 0 },
    transparentBackground: true,
  });
  expect(f.plugin.animationLoop.start).toHaveBeenCalledTimes(1);
});

it("refuses a frame that is not the video's size, the backend released and playback restored", async () => {
  const f = fixture();
  f.params.pass.getImageData = async () => ({ data: new Uint8Array(8 * 16 * 4) });
  await expect(encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, f.params)).rejects.toThrow(
    'A frame is 512 bytes, not 16 × 16 RGBA',
  );
  expect(f.frames).toHaveLength(0);
  expect(f.dispose).toHaveBeenCalledTimes(1);
  expect(f.plugin.animationLoop.start).toHaveBeenCalledTimes(1);
});

it("sets the pass's sample level for the export and restores it, also on failure", async () => {
  const f = fixture();
  const multiSample = { mode: 'on', sampleLevel: 4, reduceFlicker: true, reuseOcclusion: false };
  const levels: [string, number][] = [];
  const pass = {
    ...f.params.pass,
    props: { multiSample },
    setProps: vi.fn((p: { multiSample: typeof multiSample }) => {
      pass.props = p;
    }),
    getImageData: async () => {
      levels.push([pass.props.multiSample.mode, pass.props.multiSample.sampleLevel]);
      return { data: new Uint8Array(16 * 16 * 4) };
    },
  };
  await encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, { ...f.params, pass, sampleLevel: 2 });
  expect(levels).toEqual([
    ['on', 2],
    ['on', 2],
    ['on', 2],
  ]);
  expect(pass.props.multiSample).toBe(multiSample);

  // none at 0, restored after a failure
  levels.length = 0;
  pass.getImageData = async () => {
    levels.push([pass.props.multiSample.mode, pass.props.multiSample.sampleLevel]);
    throw new Error('Aborted');
  };
  await expect(
    encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, { ...f.params, pass, sampleLevel: 0 }),
  ).rejects.toThrow('Aborted');
  expect(levels).toEqual([['off', 0]]);
  expect(pass.props.multiSample).toBe(multiSample);
});

it("sets the pass's illumination iterations for the export and restores them", async () => {
  const f = fixture();
  const illumination = { enabled: true, maxIterations: 5 };
  const multiSample = { mode: 'off', sampleLevel: 0, reduceFlicker: true, reuseOcclusion: false };
  const iterations: number[] = [];
  const pass = {
    ...f.params.pass,
    props: { multiSample, illumination },
    setProps: vi.fn((p: { illumination?: typeof illumination }) => {
      pass.props = { ...pass.props, ...p };
    }),
    getImageData: async () => {
      iterations.push(pass.props.illumination.maxIterations);
      return { data: new Uint8Array(16 * 16 * 4) };
    },
  };
  await encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, {
    ...f.params,
    pass: pass as any,
    illuminationIterations: 2,
  });
  expect(iterations).toEqual([2, 2, 2]);
  expect(pass.props.illumination).toBe(illumination);
  // none given: the pass's
  iterations.length = 0;
  await encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, { ...f.params, pass: pass as any });
  expect(iterations).toEqual([5, 5, 5]);
});

it('tells the time left at the pace so far, once there is a pace (5 frames, half a second)', () => {
  expect(renderingMessage(4, 100, 2000)).toBe('Rendering...');
  expect(renderingMessage(10, 100, 400)).toBe('Rendering...');
  // 10 frames in 1 s: 90 left at 0.1 s
  expect(renderingMessage(10, 100, 1000)).toBe('Rendering... about 9 s left');
  // 10 frames in 10 s: 290 left, 290 s
  expect(renderingMessage(10, 300, 10000)).toBe('Rendering... about 4 min 50 s left');
  expect(renderingMessage(100, 100, 5000)).toBe('Rendering...');
});

it('rejects invalid FPS before creating a backend', async () => {
  const f = fixture();
  f.params.backend.create = vi.fn(f.params.backend.create);
  await expect(
    encodeVideoAnimation(f.plugin as any, RuntimeContext.Synchronous, { ...f.params, fps: 0 }),
  ).rejects.toThrow('Frame rate');
  expect(f.params.backend.create).not.toHaveBeenCalled();
});

it('does not substitute an explicitly requested unavailable codec', async () => {
  const f = fixture();
  f.params.backend.getParams = async () => ({ codec: PD.MappedStatic('avc', { avc: PD.Group({}) }) });
  await expect(
    resolveVideoParams(
      f.params.backend,
      { width: 16, height: 16, fps: 30 },
      {
        codec: { name: 'av1', params: {} },
      },
    ),
  ).rejects.toThrow('Unsupported video codec');
});

it('validates WASM quantization and dimension requirements', async () => {
  expect(await H264WasmBackend.validate({ width: 16, height: 16, fps: 30 }, { quantization: 18 })).toBeUndefined();
  expect(await H264WasmBackend.validate({ width: 15, height: 16, fps: 30 }, { quantization: 18 })).toMatch(/even/);
  expect(await H264WasmBackend.validate({ width: 16, height: 16, fps: 30 }, { quantization: 52 })).toMatch(
    /Quantization/,
  );
});

it('provides WASM presets through PD with defaults matching Balanced', async () => {
  const params = { fps: PD.Numeric(30), ...(await H264WasmBackend.getParams({ width: 16, height: 16, fps: 30 })) };
  const presets = H264WasmBackend.getPresets!(params);
  const group = PD.Group(params, { presets });
  expect(group.presets![0][0]).toEqual(group.defaultValue);
  for (const [value] of presets) {
    expect(await H264WasmBackend.validate({ width: 16, height: 16, fps: value.fps }, value)).toBeUndefined();
  }
});
