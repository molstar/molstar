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
import { afterEach, describe, expect, it } from 'vitest';
import type { VideoRendererBackend, VideoRendererConfig } from '../backend.js';
import { type VideoExportOptions, type VideoPlan, videoExport } from '../struct-plugin.js';

// The codec of a format with none chosen (the package's `_spec`, Encoders): MP4 is H.264, the sides rounded to even
// before H.264 is asked; a backend that cannot encode H.264 at the size is a refusal, never VP8 in an MP4. A fake
// WebCodecs-shaped backend (formats and codecs), its H.264 refused at odd sides and past a size, as a browser's is.

const Examples = new URL('../../../../../data/examples/', import.meta.url);
const bytes = (name: string) => new Uint8Array(readFileSync(new URL(name, Examples)));

/** A WebCodecs-shaped backend: MP4 (H.264, VP8, VP9), WebM (VP8, VP9); `avc` says where H.264 encodes. */
function containerBackend(avc: (c: VideoRendererConfig) => boolean): VideoRendererBackend & {
  created: string[];
} {
  const created: string[] = [];
  const codecs = { mp4: ['avc', 'vp8', 'vp9'], webm: ['vp8', 'vp9'] } as Record<string, string[]>;
  const encodes = (c: VideoRendererConfig, codec: string) => codec !== 'avc' || avc(c);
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
