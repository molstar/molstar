/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { manualClock, testStructPlugin } from '@molstar/struct-plugin/testing';
import { fakeImagePass, standInCanvasHost, withImagePass } from '@molstar/struct-plugin/testing-canvas';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { VideoRendererBackend, VideoRendererConfig } from '../backend.js';
import { H264WasmBackend, h264WasmSizeReason } from '../backends/h264-wasm.js';
import { type VideoExportOptions, type VideoPlan, type VideoResult, videoExport } from '../struct-plugin.js';
import { outputLine } from '../struct/animation-model.js';
import { composedEncoders } from '../struct/encoders.js';

// The codec of a format with none chosen (the package's `_spec`, Encoders): MP4 is H.264, the sides rounded to even
// before H.264 is asked; a backend that cannot encode H.264 at the size is a refusal, never VP8 in an MP4; past the
// browser's H.264 (or without WebCodecs) the MP4 fallback, the H.264 WASM encoder, up to its own bound. A fake
// WebCodecs-shaped backend (formats and codecs), its H.264 refused at odd sides and past a size, as a browser's is.

const Examples = new URL('../../../../../data/examples/', import.meta.url);
const bytes = (name: string) => new Uint8Array(readFileSync(new URL(name, Examples)));

/**
 * A WebCodecs-shaped backend: MP4 (H.264, VP8, VP9), WebM (VP8, VP9); `avc` says where H.264 encodes, `others` where
 * the rest do (everywhere by default). As Mediabunny's, it refuses a bitrate ≤ 0 and a profile it does not know (only
 * `avc1.42001f`), whatever the size.
 */
function containerBackend(
  avc: (c: VideoRendererConfig) => boolean,
  others: (c: VideoRendererConfig) => boolean = () => true,
): VideoRendererBackend & {
  created: string[];
} {
  const created: string[] = [];
  const codecs = { mp4: ['avc', 'vp8', 'vp9'], webm: ['vp8', 'vp9'] } as Record<string, string[]>;
  const encodes = (c: VideoRendererConfig, codec: string) => (codec === 'avc' ? avc(c) : others(c));
  const group = () =>
    PD.Group(
      {
        rate: PD.Value<object>({ name: 'high', params: {} }),
        hardwareAcceleration: PD.Value('no-preference'),
        fullCodecString: PD.Value(''),
        keyFrameInterval: PD.Value(2),
        alpha: PD.Value('discard'),
      },
      { isFlat: true },
    );
  return {
    name: 'Fake WebCodecs',
    dimensionAlignment: 1,
    created,
    async getParams(config, values = {}) {
      const container = (values.container as string | undefined) ?? 'mp4';
      const offered = codecs[container].filter((c) => encodes(config, c));
      // a requested codec kept in the schema where it cannot encode (Mediabunny's): `validate` says why
      const asked = values.codec?.name as string | undefined;
      if (asked && codecs[container].includes(asked) && !offered.includes(asked)) offered.push(asked);
      return {
        container: PD.Select(container, [
          ['mp4', 'MP4'],
          ['webm', 'WEBM'],
        ]),
        codec: PD.MappedStatic(offered[0], Object.fromEntries(offered.map((c) => [c, group()])), {
          options: offered.map((c) => [c, c]),
        }),
      };
    },
    async validate(config, values) {
      const p = values.codec.params;
      if (p.rate?.name === 'bitrate' && !(p.rate.params.bitrate > 0)) return 'Bitrate must be positive.';
      if (p.fullCodecString && p.fullCodecString !== 'avc1.42001f')
        return 'The selected codec/settings cannot be encoded.';
      if (!encodes(config, values.codec.name)) return 'The selected codec cannot be encoded at this resolution.';
    },
    async create(config, values) {
      created.push(`${values.container} ${values.codec.name} ${config.width}x${config.height}`);
      return {
        addFrame() {},
        finalize: () => ({ data: new Uint8Array([1]), mimeType: 'video/mp4', extension: values.container }),
        dispose() {},
      };
    },
  };
}

/** H.264 at even sides up to `max` pixels a side (a browser's hardware encoder's bound), as WebCodecs answers. */
const browserAvc =
  (max = 4096) =>
  (c: VideoRendererConfig) =>
    c.width % 2 === 0 && c.height % 2 === 0 && c.width <= max && c.height <= max;

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function setupWith(options: VideoExportOptions) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [videoExport(options)],
    clock: manualClock(),
  });
  const r = await plugin.api.data.loadData({ data: bytes('1cbs_updated.cif'), format: 'mmcif' } as never, {
    origin: 'host',
  });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  await plugin.attachCanvas(withImagePass(standInCanvasHost([64, 48]), fakeImagePass()).host);
  return plugin;
}

const run = <T = unknown>(p: StructPlugin, args: object, options: object = {}) =>
  p.commands.run('video.export' as never, args as never, { origin: 'person', ...options } as never) as Promise<{
    ok: boolean;
    message: string;
    value?: T;
    detail?: { code?: string };
  }>;

const frame = (width: number, height: number) => ({ frame: { size: { width, height } } });

describe('MP4 is H.264 unless another codec is chosen', () => {
  it('an odd side: the sides rounded to even before H.264 is asked; the plan is H.264 at even sides', async () => {
    const backend = containerBackend(browserAvc());
    const p = await setupWith({ backend });
    const plan = await run<VideoPlan>(p, { animation: 'spin', ...frame(596, 577) }, { dryRun: true });
    expect(plan.ok, plan.message).toBe(true);
    expect(plan.value).toMatchObject({
      format: 'mp4',
      codec: 'avc',
      width: 596,
      height: 576,
      rounded: { width: 596, height: 577 },
    });
    const r = await run(p, { animation: 'spin', length: 0.1, fps: 10, ...frame(596, 577) });
    expect(r.ok, r.message).toBe(true);
    expect(backend.created).toEqual(['mp4 avc 596x576']);
  });

  it("a drawn crop's odd side made even outward before H.264 is asked: the region encoded is the box grown, no note", async () => {
    const backend = containerBackend(browserAvc());
    const p = await setupWith({ backend });
    const cropped = {
      frame: { size: { width: 1000, height: 1000 }, crop: { x: 0.1, y: 0.1, width: 0.5, height: 0.577 } },
    };
    const plan = await run<VideoPlan>(p, { animation: 'spin', ...cropped }, { dryRun: true });
    expect(plan.ok, plan.message).toBe(true);
    expect(plan.value).toMatchObject({ codec: 'avc', width: 500, height: 578, crop: 'drawn' });
    expect(plan.value?.rounded).toBeUndefined();
    const r = await run(p, { animation: 'spin', length: 0.1, fps: 10, ...cropped });
    expect(r.ok, r.message).toBe(true);
    expect(backend.created).toEqual(['mp4 avc 500x578']);
  });

  it('a backend refusing H.264 at the size: a refusal, never VP8 in the MP4', async () => {
    const backend = containerBackend(browserAvc(4096));
    const p = await setupWith({ backend });
    const plan = await run<VideoPlan>(p, { animation: 'spin', ...frame(4800, 2700) }, { dryRun: true });
    expect(plan.ok).toBe(false);
    expect(plan.detail?.code).toBe('struct.video.no-encoder');
    const r = await run(p, { animation: 'spin', length: 0.1, fps: 10, ...frame(4800, 2700) });
    expect(r.ok).toBe(false);
    expect(backend.created).toEqual([]);
  });

  it('a codec chosen stays possible: VP9 in an MP4 at the odd side (no rounding asked of it)', async () => {
    const p = await setupWith({ backend: containerBackend(browserAvc()) });
    const plan = await run<VideoPlan>(
      p,
      { animation: 'spin', ...frame(596, 577), encoding: { codec: 'vp9' } },
      { dryRun: true },
    );
    expect(plan.value).toMatchObject({ format: 'mp4', codec: 'vp9', width: 596, height: 577 });
    expect(plan.value?.rounded).toBeUndefined();
  });

  it('another format with no codec: its first that encodes, as before (WebM: VP8)', async () => {
    const p = await setupWith({ backend: containerBackend(browserAvc()) });
    const plan = await run<VideoPlan>(p, { animation: 'spin', format: 'webm', ...frame(596, 577) }, { dryRun: true });
    expect(plan.value).toMatchObject({ format: 'webm', codec: 'vp8', height: 577 });
  });
});

/** No WebCodecs: Mediabunny's answer where no encoder exists. */
const noWebCodecs: VideoRendererBackend = {
  name: 'No WebCodecs',
  dimensionAlignment: 1,
  getParams: async () => {
    throw new Error('No video encoder is available.');
  },
  validate: async () => undefined,
  create: async () => {
    throw new Error('No video encoder is available.');
  },
};

/** The sample entry of an MP4's first video track: the four letters after `stsd`'s count (`avc1`). */
function sampleEntry(file: Uint8Array): string {
  const text = new TextDecoder('latin1').decode(file);
  const at = text.indexOf('stsd');
  return at < 0 ? '' : text.slice(at + 16, at + 20);
}

describe("past the browser's H.264: the H.264 WASM encoder, the MP4 fallback", () => {
  it('opt-in: none by default, with the default backend or one of its own; the one given, lazily', async () => {
    expect(composedEncoders().fallback).toBeUndefined();
    expect(composedEncoders({ backend: noWebCodecs }).fallback).toBeUndefined();
    const loader = vi.fn(async () => H264WasmBackend);
    const given = composedEncoders({ fallback: loader });
    expect(loader).not.toHaveBeenCalled();
    expect(await given.fallback!()).toBe(H264WasmBackend);
    expect(await composedEncoders({ backend: noWebCodecs, fallback: H264WasmBackend }).fallback!()).toBe(
      H264WasmBackend,
    );
  });

  it('its own bound: H.264 level 5.1, 36,864 macroblocks (4096 × 2304), 8688 px a side, 983,040 a second', () => {
    for (const [w, h] of [
      [4096, 2304],
      [2304, 4096],
      [3840, 2160],
      [8688, 64],
    ])
      expect(h264WasmSizeReason(w, h), `${w} × ${h}`).toBeUndefined();
    for (const [w, h] of [
      [4098, 2304],
      [4800, 2700],
      [5120, 2880],
      [8704, 16],
    ])
      expect(h264WasmSizeReason(w, h), `${w} × ${h}`).toBe('At most 4096 × 2304 for MP4');
    // and 983,040 macroblocks a second: 4096 × 2304 up to 26 fps, 3840 × 2160 up to 30
    expect(h264WasmSizeReason(4096, 2304, 26)).toBeUndefined();
    expect(h264WasmSizeReason(4096, 2304, 30)).toBe('At most 26 fps at 4096 × 2304 for MP4');
    expect(h264WasmSizeReason(3840, 2160, 30)).toBeUndefined();
    expect(h264WasmSizeReason(3840, 2160, 60)).toBe('At most 30 fps at 3840 × 2160 for MP4');
    expect(h264WasmSizeReason(1920, 1080, 120)).toBeUndefined();
  });

  it("a size past the browser's H.264: the plan is H.264 in software, the fallback loaded only then", async () => {
    const fallback = vi.fn(async () => H264WasmBackend);
    const p = await setupWith({ backend: containerBackend(browserAvc(2048)), fallback });
    const small = await run<VideoPlan>(p, { animation: 'spin', ...frame(1920, 1080) }, { dryRun: true });
    expect(small.value).toMatchObject({ codec: 'avc' });
    expect(small.value?.software).toBeUndefined();
    expect(fallback).not.toHaveBeenCalled();
    const plan = await run<VideoPlan>(p, { animation: 'spin', fps: 25, ...frame(4096, 2304) }, { dryRun: true });
    expect(plan.ok, plan.message).toBe(true);
    expect(plan.value).toMatchObject({ format: 'mp4', codec: 'avc', width: 4096, height: 2304, software: true });
    expect(fallback).toHaveBeenCalledOnce();
    expect(outputLine(plan.value!)).toBe('4096 × 2304 · 100 frames · 4.0 s · H.264 in software');
    // at 30 fps past its macroblock rate: the highest rate at the size
    const fast = await run<VideoPlan>(p, { animation: 'spin', fps: 30, ...frame(4096, 2304) }, { dryRun: true });
    expect(fast.ok).toBe(false);
    expect(fast.message).toBe('At most 26 fps at 4096 × 2304 for MP4');
  });

  it('past its own bound: a refusal naming the largest size, never another codec', async () => {
    const backend = containerBackend(browserAvc(4096));
    const p = await setupWith({ backend, fallback: H264WasmBackend });
    const plan = await run<VideoPlan>(p, { animation: 'spin', ...frame(4800, 2700) }, { dryRun: true });
    expect(plan.ok).toBe(false);
    expect(plan.detail?.code).toBe('struct.video.no-encoder');
    expect(plan.message).toBe('At most 4096 × 2304 for MP4');
    const r = await run(p, { animation: 'spin', length: 0.1, fps: 10, ...frame(4800, 2700) });
    expect(r.ok).toBe(false);
    expect(backend.created).toEqual([]);
  });

  it("a codec chosen is not the fallback's: VP9 in an MP4 the backend refuses stays refused", async () => {
    const fallback = vi.fn(async () => H264WasmBackend);
    const p = await setupWith({
      backend: containerBackend(
        () => false,
        () => false,
      ),
      fallback,
    });
    const vp9 = await run<VideoPlan>(
      p,
      { animation: 'spin', ...frame(64, 48), encoding: { codec: 'vp9' } },
      { dryRun: true },
    );
    expect(vp9.ok).toBe(false);
    expect(vp9.detail?.code).toBe('struct.video.no-encoder');
    expect(fallback).not.toHaveBeenCalled();
  });

  it('a settings refusal where H.264 encodes stands: never the fallback (a bitrate ≤ 0, a profile)', async () => {
    const fallback = vi.fn(async () => H264WasmBackend);
    const p = await setupWith({ backend: containerBackend(browserAvc()), fallback });
    const bitrate = await run<VideoPlan>(
      p,
      { animation: 'spin', ...frame(64, 48), quality: 'bitrate', encoding: { bitrate: -1 } },
      { dryRun: true },
    );
    expect(bitrate.ok).toBe(false);
    expect(bitrate.message).toBe('Bitrate must be positive.');
    const profile = await run(p, {
      animation: 'spin',
      length: 0.1,
      fps: 10,
      ...frame(64, 48),
      encoding: { profile: 'avc1.640034' },
    });
    expect(profile.ok).toBe(false);
    expect(profile.detail?.code).toBe('struct.video.no-encoder');
    expect(profile.message).toBe('The selected codec/settings cannot be encoded.');
    expect(fallback).not.toHaveBeenCalled();
    // the same settings where H.264 itself cannot encode at the size: the fallback
    const past = await run<VideoPlan>(
      p,
      { animation: 'spin', ...frame(4200, 1000), encoding: { profile: 'avc1.640034' } },
      { dryRun: true },
    );
    expect(past.value).toMatchObject({ codec: 'avc', software: true });
  });

  it('Quality as a quantization in software (low 28 … very high 14); what has no equivalent said', async () => {
    const used: number[] = [];
    const recording: VideoRendererBackend = {
      ...H264WasmBackend,
      create: async (config, values) => (used.push(values.quantization), H264WasmBackend.create(config, values)),
    };
    const p = await setupWith({ backend: noWebCodecs, fallback: recording });
    const once = { animation: 'spin', length: 0.1, fps: 10, ...frame(64, 48) };
    for (const quality of ['low', 'medium', 'high', 'very-high'])
      expect((await run(p, { ...once, quality })).ok).toBe(true);
    expect(used).toEqual([28, 23, 18, 14]);
    const plain = await run<VideoPlan>(
      p,
      { ...once, encoding: { keyFrameInterval: 2, profile: '' } },
      { dryRun: true },
    );
    expect(plain.value?.unused).toBeUndefined();
    // software is what a preference for it gets: not said; one for hardware is
    const soft = await run<VideoPlan>(
      p,
      { ...once, encoding: { hardwareAcceleration: 'prefer-software' } },
      { dryRun: true },
    );
    expect(soft.value?.unused).toBeUndefined();
    const custom = await run<VideoPlan>(
      p,
      {
        ...once,
        quality: 'bitrate',
        encoding: { bitrate: 12, keyFrameInterval: 4, hardwareAcceleration: 'prefer-hardware' },
      },
      { dryRun: true },
    );
    expect(custom.value?.unused).toEqual(['bitrate', 'keyframe interval', 'hardware acceleration']);
    expect(outputLine(custom.value!)).toBe(
      '64 × 48 · 1 frames · 0.1 s · H.264 in software · bitrate, keyframe interval, hardware acceleration not used',
    );
  });

  it('a fallback that fails to load: a coded failure, not kept; the next use loads it again', async () => {
    let tries = 0;
    const fallback = async () => {
      if (++tries === 1) throw new Error('Failed to fetch dynamically imported module');
      return H264WasmBackend;
    };
    const p = await setupWith({ backend: noWebCodecs, fallback });
    const first = await run<VideoPlan>(p, { animation: 'spin', ...frame(64, 48) }, { dryRun: true });
    expect(first.ok).toBe(false);
    expect(first.detail?.code).toBe('struct.video.failed');
    expect(first.message).toMatch(/^The H.264 encoder could not load/);
    const again = await run<VideoPlan>(p, { animation: 'spin', ...frame(64, 48) }, { dryRun: true });
    expect(again.value).toMatchObject({ codec: 'avc', software: true });
    expect(tries).toBe(2);
  });

  it('no WebCodecs: an MP4 rendered by the WASM encoder, its sample entry avc1', async () => {
    const p = await setupWith({ backend: noWebCodecs, fallback: H264WasmBackend });
    const plan = await run<VideoPlan>(p, { animation: 'spin', ...frame(65, 49) }, { dryRun: true });
    expect(plan.value).toMatchObject({ codec: 'avc', width: 64, height: 48, software: true });
    const r = await run<VideoResult>(p, { animation: 'spin', length: 0.3, fps: 10, ...frame(65, 49) });
    expect(r.ok, r.message).toBe(true);
    expect(r.value!.file).toMatchObject({ type: 'video/mp4' });
    expect(r.value!.file.name).toMatch(/\.mp4$/);
    expect(sampleEntry(r.value!.file.bytes)).toBe('avc1');
  });
});
