/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect, it, vi } from 'vitest';
import { BehaviorSubject, Subject } from 'rxjs';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { splitVideoValues, VideoControls } from '../controls.js';
import { resolveVideoParams, type VideoRendererBackend } from '../backend.js';

function deferred<T>() {
  let resolve!: (value: T) => void;
  const promise = new Promise<T>((r) => {
    resolve = r;
  });
  return { promise, resolve };
}
const flush = async () => {
  await Promise.resolve();
  await Promise.resolve();
  await Promise.resolve();
};

function fixture(
  getParams: VideoRendererBackend['getParams'],
  overrides: Partial<VideoRendererBackend> = {},
  options: { canvasLater?: Subject<boolean> } = {},
) {
  const backend: VideoRendererBackend = {
    name: 'Test',
    dimensionAlignment: 1,
    getParams,
    validate: async () => undefined,
    create: async () => {
      throw new Error('Not used');
    },
    ...overrides,
  };
  const resized = new Subject<void>();
  const canvas3d = { resized, props: { illumination: { enabled: false, maxIterations: 5 } } };
  const viewportScreenshot = {
    viewport: { width: 16, height: 16 },
    getSizeAndViewport() {
      return { viewport: this.viewport };
    },
    values: { illumination: { extraIterations: 1 } },
    events: { previewed: new Subject<void>() },
  };
  const later = deferred<void>();
  const plugin: Record<string, any> = {
    canvas3d: options.canvasLater ? undefined : canvas3d,
    canvas3dInitialized: options.canvasLater ? later.promise : Promise.resolve(),
    events: { canvas3d: { settingsUpdated: new Subject<void>() } },
    // as the plugin's: the screenshot helper made after the canvas is told as initialized
    helpers: { viewportScreenshot: options.canvasLater ? undefined : viewportScreenshot },
    managers: {
      animation: { animations: [], events: { updated: new Subject<void>() } },
      snapshot: { events: { changed: new Subject<void>() } },
    },
    behaviors: {
      state: { isBusy: new BehaviorSubject(false) },
      canvas3d: { initialized: options.canvasLater ?? new Subject<boolean>() },
    },
  };
  options.canvasLater?.subscribe(() => {
    plugin.canvas3d = canvas3d;
  });
  const controls = new VideoControls(plugin as any, backend);
  // after those told the canvas is initialized, as the plugin makes it
  options.canvasLater?.subscribe(() => {
    plugin.helpers.viewportScreenshot = viewportScreenshot;
    later.resolve();
  });
  return controls;
}

it('sets up once the canvas is there when made before it (the panel mounting first)', async () => {
  const getParams = vi.fn(async () => ({ quality: PD.Numeric(1) }));
  const later = new Subject<boolean>();
  const controls = fixture(getParams, {}, { canvasLater: later });
  await flush();
  expect(controls.behaviors.info.value).toEqual({ width: 0, height: 0 });
  expect(getParams).not.toHaveBeenCalled();
  later.next(true);
  await flush();
  expect(controls.behaviors.info.value).toEqual({ width: 16, height: 16 });
  expect(getParams).toHaveBeenCalledTimes(1);
  expect(controls.behaviors.encoder.value.canApply).toBe(true);
  // the screenshot's size followed, its helper made after the canvas
  const helper = (controls as any).plugin.helpers.viewportScreenshot;
  helper.viewport = { width: 32, height: 24 };
  helper.events.previewed.next();
  await flush();
  expect(controls.behaviors.info.value).toEqual({ width: 32, height: 24 });
  controls.dispose();
});

it('ignores stale asynchronous schema results', async () => {
  const old = deferred<PD.Params>();
  const current = deferred<PD.Params>();
  const getParams = vi.fn().mockReturnValueOnce(old.promise).mockReturnValueOnce(current.promise);
  const controls = fixture(getParams);
  controls.setParams({ fps: 60, bitrate: 12 });
  expect(controls.behaviors.encoder.value.canApply).toBe(false);
  current.resolve({ bitrate: PD.Numeric(8) });
  await flush();
  // the sample level the screenshot's: 2 without float targets (none here)
  expect(controls.behaviors.params.value).toEqual({ fps: 60, sampleLevel: 2, bitrate: 12 });
  expect(controls.behaviors.encoder.value.canApply).toBe(true);
  old.resolve({ quantization: PD.Numeric(18) });
  await flush();
  expect(controls.behaviors.paramsSchema.value.quantization).toBeUndefined();
  expect(controls.behaviors.params.value).toEqual({ fps: 60, sampleLevel: 2, bitrate: 12 });
  controls.dispose();
});

it('preserves valid values and replaces unavailable codec settings with new defaults', async () => {
  let codec = 'avc';
  const controls = fixture(async () => ({
    codec: PD.MappedStatic(codec, {
      [codec]: PD.Group(codec === 'avc' ? { quantization: PD.Numeric(18) } : { bitrate: PD.Numeric(8) }),
    }),
  }));
  await flush();
  controls.setParams({ fps: 60, codec: { name: 'avc', params: { quantization: 20 } } });
  await flush();
  expect(controls.behaviors.params.value.codec.params.quantization).toBe(20);
  codec = 'vp9';
  controls.setParams({ ...controls.behaviors.params.value, fps: 30 });
  await flush();
  expect(controls.behaviors.params.value).toEqual({
    fps: 30,
    sampleLevel: 2,
    codec: { name: 'vp9', params: { bitrate: 8 } },
  });
  controls.dispose();
});

it('does not publish pending results after disposal', async () => {
  const pending = deferred<PD.Params>();
  const controls = fixture(() => pending.promise);
  const next = vi.spyOn(controls.behaviors.paramsSchema, 'next');
  controls.dispose();
  pending.resolve({ bitrate: PD.Numeric(8) });
  await flush();
  expect(next).not.toHaveBeenCalled();
});

it('validates ordinary edits without rediscovery, but regenerates for FPS, format and resolution', async () => {
  const getParams = vi.fn(async () => ({
    container: PD.Select('mp4', [
      ['mp4', 'MP4'],
      ['webm', 'WebM'],
    ]),
    quality: PD.Select('high', [
      ['high', 'High'],
      ['low', 'Low'],
    ]),
  }));
  const validate = vi.fn(async () => undefined);
  const controls = fixture(getParams, { validate });
  await flush();
  controls.setParams({ ...controls.behaviors.params.value, quality: 'low' });
  await flush();
  expect(getParams).toHaveBeenCalledTimes(1);
  expect(validate).toHaveBeenCalledTimes(2);
  controls.setParams({ ...controls.behaviors.params.value, fps: 60 });
  await flush();
  controls.setParams({ ...controls.behaviors.params.value, container: 'webm' });
  await flush();
  expect(getParams).toHaveBeenCalledTimes(3);
  const plugin = (controls as any).plugin;
  plugin.helpers.viewportScreenshot.getSizeAndViewport = () => ({ viewport: { width: 32, height: 32 } });
  plugin.canvas3d.resized.next();
  await flush();
  expect(getParams).toHaveBeenCalledTimes(4);
  expect(controls.behaviors.params.value.quality).toBe('low');
  controls.dispose();
});

it('ignores stale validation results when the schema is reused', async () => {
  const old = deferred<string | undefined>();
  const current = deferred<string | undefined>();
  const validate = vi
    .fn()
    .mockResolvedValueOnce(undefined)
    .mockReturnValueOnce(old.promise)
    .mockReturnValueOnce(current.promise);
  const getParams = vi.fn(async () => ({ bitrate: PD.Numeric(8) }));
  const controls = fixture(getParams, { validate });
  await flush();
  controls.setParams({ fps: 30, bitrate: 9 });
  controls.setParams({ fps: 30, bitrate: 10 });
  current.resolve(undefined);
  await flush();
  old.resolve('Unsupported old settings');
  await flush();
  expect(getParams).toHaveBeenCalledTimes(1);
  expect(controls.behaviors.encoder.value.canApply).toBe(true);
  expect(controls.behaviors.params.value.bitrate).toBe(10);
  controls.dispose();
});

it('exposes PD presets for a backend without codec/quantization parameter names', async () => {
  const presets = [[{ fps: 15, custom: 2 }, 'Preview']] as [Record<string, any>, string][];
  const getPresets = vi.fn(() => presets);
  const controls = fixture(async () => ({ custom: PD.Numeric(1) }), { getPresets });
  await flush();
  expect(controls.videoParams.presets).toBe(presets);
  expect(getPresets).toHaveBeenCalledWith(controls.behaviors.paramsSchema.value, controls.behaviors.params.value);
  controls.setParams(presets[0][0]);
  await flush();
  expect(controls.behaviors.params.value).toEqual({ fps: 15, sampleLevel: 2, custom: 2 });
  controls.dispose();
});

it("shows the frames' illumination iterations where the canvas draws with illumination, the screenshot's by default", async () => {
  const controls = fixture(async () => ({}));
  await flush();
  expect(controls.behaviors.paramsSchema.value.illuminationIterations).toBeUndefined();
  const plugin = (controls as any).plugin;
  plugin.canvas3d.props.illumination = { enabled: true, maxIterations: 6, rendersPerFrame: [1, 4] };
  plugin.events.canvas3d.settingsUpdated.next();
  await flush();
  expect(controls.behaviors.paramsSchema.value.illuminationIterations).toBeDefined();
  // the canvas's 6, the screenshot's extra 1, its 4 renders per frame: 2^6 * 2 * 4
  expect(controls.behaviors.params.value.illuminationIterations).toBe(9);
  plugin.canvas3d.props.illumination = { enabled: false, maxIterations: 6 };
  plugin.events.canvas3d.settingsUpdated.next();
  await flush();
  expect(controls.behaviors.paramsSchema.value.illuminationIterations).toBeUndefined();
  expect(controls.behaviors.params.value.illuminationIterations).toBeUndefined();
  controls.dispose();
});

it("passes the backend only its own values: the frames' sample level and iterations kept apart", async () => {
  const backend: VideoRendererBackend = {
    name: 'Test',
    dimensionAlignment: 1,
    getParams: async () => ({ bitrate: PD.Numeric(8) }),
    validate: async () => undefined,
    create: async () => {
      throw new Error('Not used');
    },
  };
  const split = splitVideoValues({ fps: 30, sampleLevel: 2, illuminationIterations: 9, bitrate: 12 });
  expect(split).toEqual({
    fps: 30,
    sampleLevel: 2,
    illuminationIterations: 9,
    backendParams: { fps: 30, bitrate: 12 },
  });
  const config = { width: 16, height: 16, fps: 30 };
  expect(await resolveVideoParams(backend, config, split.backendParams)).toEqual({ bitrate: 12 });
  await expect(resolveVideoParams(backend, config, { sampleLevel: 2 })).rejects.toThrow(/Unknown video parameter/);
});
