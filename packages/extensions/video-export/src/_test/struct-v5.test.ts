/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { manualClock, testStructPlugin } from '@molstar/struct-plugin/testing';
import { fakeImagePass, standInCanvasHost, withImagePass } from '@molstar/struct-plugin/testing-canvas';
import { CustomVideoEncoder, registerEncoder } from 'mediabunny';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { VideoRendererBackend } from '../backend.js';
import { H264WasmBackend } from '../backends/h264-wasm.js';
import { MediabunnyBackend } from '../backends/mediabunny.js';
import { backendValues } from '../struct/encoders.js';
import { framePass } from '../struct/tasks.js';
import type { VideoModel, VideoPlan, VideoResult } from '../struct-plugin.js';
import { videoExport } from '../struct-plugin.js';

// v5's options, each reachable (the package's `_spec`, v5's options): the source exporter's every row run against the
// Struct* command it maps onto. The WebCodecs encoder's checks are real Mediabunny ones over an encoder registered for
// this file's sizes only (642 px wide: no other file's capability checks see it).

class SizedEncoder extends CustomVideoEncoder {
  static supports(_codec: unknown, config: VideoEncoderConfig) {
    return config.width === 642;
  }
  init() {}
  encode() {}
  flush() {}
  close() {}
}
registerEncoder(SizedEncoder);
const At = { width: 642, height: 360, fps: 30 };

const Examples = new URL('../../../../../data/examples/', import.meta.url);

/** A recording encoder whose frames note the camera; the stand-in view. */
const seen: { position: number[] }[] = [];
let camera: () => number[] = () => [];
const recording: VideoRendererBackend = {
  name: 'Recording',
  dimensionAlignment: 1,
  getParams: async () => ({}),
  validate: async () => undefined,
  async create() {
    return {
      addFrame: () => void seen.push({ position: camera() }),
      finalize: () => ({ data: new Uint8Array(1), mimeType: 'video/mp4', extension: 'mp4' }),
      dispose: () => {},
    };
  },
};

let plugin: StructPlugin;
let standIn: ReturnType<typeof standInCanvasHost>;
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [videoExport({ backend: recording })],
    clock: manualClock(),
  });
  const r = await plugin.api.data.loadData(
    { data: new Uint8Array(readFileSync(new URL('1cbs_updated.cif', Examples))), format: 'mmcif' } as never,
    { origin: 'host' },
  );
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  standIn = withImagePass(standInCanvasHost([64, 48]), fakeImagePass());
  await plugin.attachCanvas(standIn.host);
  camera = () => [...standIn.canvas3d.camera.position];
  await plugin.extensions.load('video-export');
});
afterAll(() => plugin.dispose());

const run = <T>(args: object, options: object = {}) =>
  plugin.commands.run('video.export' as never, args as never, { origin: 'person', ...options } as never) as Promise<{
    ok: boolean;
    message: string;
    value?: T;
  }>;
const small = { frame: { size: { width: 64, height: 48 } } };

/** The camera's turn about its target at each frame, in radians from the first. */
function turns(): number[] {
  const t = standIn.canvas3d.camera.target;
  const a = (p: number[]) => Math.atan2(p[0] - t[0], p[2] - t[2]);
  const first = a(seen[0].position);
  return seen.map((s) => {
    const d = a(s.position) - first;
    return Math.atan2(Math.sin(d), Math.cos(d));
  });
}

describe("v5's video export options, each reachable on Struct*", () => {
  it('Animation select → Animation: the four tasks, then Other (the engine’s exportable animations)', async () => {
    const model = (plugin.models.ext['video-export'] as { video: VideoModel }).video;
    const options = model.animations.value;
    expect(options.slice(0, 4).map((o) => o.id)).toEqual(['spin', 'rock', 'story', 'trajectory']);
    expect(options.slice(4).every((o) => o.id.startsWith('animation:') && !o.task)).toBe(true);
    // Unwind assembly, Spin structure, Animate time: the engine's, registered by the engine hook (F-ANIM-3)
    expect(options.map((o) => o.label)).toEqual(
      expect.arrayContaining(['Unwind Assembly', 'Spin Structure', 'Animate Time']),
    );
  });

  it('Spin structure duration → Other with its own params; played on the held clock, the scene put back', async () => {
    seen.length = 0;
    const id = 'animation:built-in.animate-structure-spin';
    const model = (plugin.models.ext['video-export'] as { video: VideoModel }).video;
    expect(Object.keys(model.paramsOf(id) ?? {})).toContain('durationInMs');
    const r = await run<VideoResult>({ ...small, animation: id, params: { durationInMs: 500 }, fps: 8 });
    expect(r.ok, r.message).toBe(true);
    expect(r.value?.frames).toBe(4);
    expect(plugin.host.clock.held).toBe(false);
  });

  it('Camera Spin duration, speed, axis → Length, Turns, Axis: 2 turns in 1 s, a quarter frame a half turn', async () => {
    seen.length = 0;
    const r = await run<VideoResult>({ ...small, animation: 'spin', length: 1, fps: 8, params: { turns: 2 } });
    expect(r.ok, r.message).toBe(true);
    expect(seen).toHaveLength(8);
    // frame 2 of 8 is a quarter of the run: 2 turns × ¼ = half a turn
    expect(Math.abs(Math.abs(turns()[2]) - Math.PI)).toBeLessThan(1e-6);
  });

  it('Camera Spin axis → Axis: right turns the camera over (its height changes); clockwise reverses the turn', async () => {
    seen.length = 0;
    await run({ ...small, animation: 'spin', length: 1, fps: 4, params: { axis: 'right' } });
    expect(Math.abs(seen[1].position[1] - seen[0].position[1])).toBeGreaterThan(1);
    seen.length = 0;
    await run({ ...small, animation: 'spin', length: 1, fps: 8 });
    const ccw = turns()[1];
    seen.length = 0;
    await run({ ...small, animation: 'spin', length: 1, fps: 8, params: { direction: 'cw' } });
    expect(turns()[1]).toBeCloseTo(-ccw, 6);
  });

  it('Camera Rock duration, speed, angle, axis → Length, Swings, Angle, Axis: ±20° at a quarter, back at the half', async () => {
    seen.length = 0;
    await run({ ...small, animation: 'rock', length: 1, fps: 8, params: { angle: 20, swings: 1 } });
    const t = turns();
    expect(Math.abs(t[2])).toBeCloseTo((20 * Math.PI) / 180, 6);
    expect(Math.abs(t[4])).toBeLessThan(1e-6);
  });

  it('State snapshots → Story (the whole story); State snapshot transition → Story, this step’s animation', async () => {
    const steps = (id: string, args: object) => plugin.commands.run(id as never, args as never);
    await steps('snapshot.add', { title: 'a' });
    await steps('snapshot.add', { title: 'b' });
    await steps('snapshot.set-duration', { key: 'a', ms: 500 });
    await steps('snapshot.set-duration', { key: 'b', ms: 250 });
    // the whole story: each step for its duration (v5's State snapshots), 0.75 s at 8 fps
    seen.length = 0;
    const whole = await run<VideoResult>({ ...small, animation: 'story', params: { steps: 'all' }, fps: 8 });
    expect(whole.ok, whole.message).toBe(true);
    expect(whole.value?.frames).toBe(6);
    // this step's animation (v5's State snapshot transition): a step without one is refused naming it (EC-392)
    const t = await run({ ...small, animation: 'story', params: { steps: 'current' } }, { dryRun: true });
    expect(t.message).toBe('No animation in this step');
    await steps('snapshot.clear', { confirm: true });
  });

  it('Animate trajectory mode, direction, duration (fixed, computed, sequential) → Mode, Direction, Pacing', () => {
    expect(framePass(4, 'once', 'forward')).toEqual([0, 1, 2, 3]);
    expect(framePass(4, 'once', 'backward')).toEqual([3, 2, 1, 0]);
    expect(framePass(4, 'palindrome', 'forward')).toEqual([0, 1, 2, 3, 2, 1]);
    expect(framePass(4, 'loop', 'forward')).toEqual([0, 1, 2, 3]);
  });

  it('Resolution (size and crop) → the shared frame; Frame rate → Frame rate', async () => {
    const p = await run<VideoPlan>(
      {
        animation: 'spin',
        fps: 24,
        frame: { size: { width: 200, height: 100 }, crop: { x: 0, y: 0, width: 0.5, height: 1 } },
      },
      { dryRun: true },
    );
    expect(p.value).toMatchObject({ width: 100, height: 100, fps: 24, frames: 96, crop: 'drawn' });
  });

  it('Format and Codec → Format and Encoding › Codec: the container and the codec the encoder gets', async () => {
    for (const [format, codec] of [
      ['mp4', 'avc'],
      ['mp4', 'hevc'],
      ['webm', 'vp8'],
      ['webm', 'vp9'],
      ['mkv', 'av1'],
      ['mov', 'prores'],
    ] as const) {
      const r = await backendValues(MediabunnyBackend, At, { format, codec, quality: 'high' });
      expect([r.values.container, (r.values.codec as { name: string }).name]).toEqual([format, codec]);
    }
    // no codec given: the format's default (H.264 for MP4)
    expect((await backendValues(MediabunnyBackend, At, { format: 'mp4', quality: 'high' })).codec).toBe('avc');
  });

  it('Quality low … very high and Custom bitrate (Mbps, variable or constant) → Quality and Encoding’s bitrate', async () => {
    for (const quality of ['low', 'medium', 'high', 'very-high'] as const) {
      const r = await backendValues(MediabunnyBackend, At, { format: 'mp4', quality });
      expect((r.values.codec as { params: { rate: { name: string } } }).params.rate.name).toBe(quality);
    }
    const r = await backendValues(MediabunnyBackend, At, {
      format: 'mp4',
      quality: 'bitrate',
      encoding: { bitrate: 12.5, bitrateMode: 'constant' },
    });
    expect((r.values.codec as { params: { rate: object } }).params.rate).toEqual({
      name: 'bitrate',
      params: { bitrate: 12.5, mode: 'constant' },
    });
  });

  it('Hardware acceleration, Codec profile, Keyframe interval, Transparency (VP9 WebM/MKV) → Encoding › Advanced', async () => {
    const r = await backendValues(MediabunnyBackend, At, {
      format: 'webm',
      codec: 'vp9',
      quality: 'high',
      encoding: { hardwareAcceleration: 'prefer-software', profile: '', keyFrameInterval: 5, alpha: 'keep' },
    });
    expect((r.values.codec as { params: object }).params).toMatchObject({
      hardwareAcceleration: 'prefer-software',
      fullCodecString: '',
      keyFrameInterval: 5,
      alpha: 'keep',
    });
    // Transparency only where the codec carries alpha (EC-395): not offered for H.264
    const avc = await backendValues(MediabunnyBackend, At, { format: 'mp4', codec: 'avc', quality: 'high' });
    expect((avc.values.codec as { params: object }).params).not.toHaveProperty('alpha');
  });

  it("the WASM backend's Quantization → Quality's place where that encoder is composed (MP4, H.264 only)", async () => {
    const r = await backendValues(H264WasmBackend, At, {
      format: 'mp4',
      quality: 'high',
      encoding: { quantization: 28 },
    });
    expect(r.values).toEqual({ quantization: 28 });
    await expect(backendValues(H264WasmBackend, At, { format: 'webm', quality: 'high' })).rejects.toThrow(/MP4/);
  });

  it("the encoder's customBackground → the look's background: frames opaque unless VP9 keeps transparency", async () => {
    const p = await run<VideoPlan>({ ...small, animation: 'spin' }, { dryRun: true });
    expect(p.value?.codec).toBe('avc');
    // the frame renderer's request carries no transparency: the look's background is drawn (EC-395)
    const before = (plugin.models.export.request.value as { transparent?: boolean }).transparent;
    expect(before).toBeUndefined();
  });
});
