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
import { afterEach, describe, expect, it } from 'vitest';
import type { VideoRendererBackend } from '../backend.js';
import { H264WasmBackend } from '../backends/h264-wasm.js';
import {
  type EncodersResult,
  type VideoExportArgs,
  type VideoModel,
  type VideoPlan,
  type VideoResult,
  videoExport,
} from '../struct-plugin.js';

// Video export's Struct* plugin part (the package's `_spec`, Plugin part), lazy, on the default spec with the stand-in
// view and the fake image pass (no GPU), a recording encoder: the run on the held clock, its restore on every outcome.

const Examples = new URL('../../../../../data/examples/', import.meta.url);
const bytes = (name: string) => new Uint8Array(readFileSync(new URL(name, Examples)));

/** An encoder that records each frame (its first pixel, time and length), failing at frame `failAt` if given. */
function recordingBackend(o: { failAt?: number; none?: boolean; onFrame?: (i: number) => void } = {}) {
  const frames: { timestamp: number; duration: number; size: number }[] = [];
  const events: string[] = [];
  const backend: VideoRendererBackend = {
    name: 'Recording',
    dimensionAlignment: 1,
    async getParams() {
      if (o.none) throw new Error('No video encoder is available.');
      return {};
    },
    validate: async () => undefined,
    async create(config) {
      events.push(`create ${config.width}x${config.height}@${config.fps}`);
      return {
        addFrame(data, timestamp, duration) {
          if (frames.length === o.failAt) throw new Error('The encoder broke');
          frames.push({ timestamp, duration, size: data.length });
          o.onFrame?.(frames.length);
        },
        finalize: () => ({ data: new Uint8Array([1, 2, 3]), mimeType: 'video/mp4', extension: 'mp4' }),
        dispose: () => void events.push('dispose'),
      };
    },
  };
  return { backend, frames, events };
}

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function setup(backend: VideoRendererBackend, config: object = {}, load?: (p: StructPlugin) => Promise<void>) {
  const clock = manualClock();
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [videoExport({ backend })],
    clock,
    config,
  });
  const r = await plugin.api.data.loadData(
    { data: bytes('1cbs_updated.cif'), format: 'mmcif', label: '1CBS' } as never,
    { origin: 'host' },
  );
  if (!r.ok) throw new Error(r.message);
  await load?.(plugin);
  await plugin.settle();
  // the stand-in view attached after the load (attached before, the stand-in's scene derives nothing: a test quirk)
  const standIn = withImagePass(standInCanvasHost([64, 48]), fakeImagePass());
  await plugin.attachCanvas(standIn.host);
  return { plugin, standIn, clock };
}

const run = <T = unknown>(p: StructPlugin, id: string, args: object, options: object = {}) =>
  p.commands.run(id as never, args as never, { origin: 'person', ...options } as never) as Promise<{
    ok: boolean;
    message: string;
    value?: T;
    code?: string;
    detail?: { code?: string };
  }>;

const model = (p: StructPlugin) => (p.models.ext['video-export'] as { video: VideoModel } | undefined)?.video;
const position = (s: ReturnType<typeof standInCanvasHost>) => [...s.canvas3d.camera.position];
const small: VideoExportArgs = { frame: { size: { width: 64, height: 48 } } };

describe('video export (Struct* plugin part)', () => {
  it('is lazy: both commands listed from the stub, loaded by the first run', async () => {
    const { plugin: p } = await setup(recordingBackend().backend);
    const state = () => p.extensions.list.value.find((e) => e.id === 'video-export')?.state;
    expect(state()).toBe('stub');
    expect(p.commands.get('video.export')).toBeDefined();
    expect(p.commands.get('video.encoders')).toBeDefined();
    expect(model(p)).toBeUndefined();
    const r = await run<EncodersResult>(p, 'video.encoders', { width: 64, height: 48, fps: 30 });
    expect(r.ok).toBe(true);
    expect(state()).toBe('loaded');
  });

  it('a turntable: Spin 1 s at 10 fps is 10 frames, each a turn later, the last before the first again; restored', async () => {
    const rec = recordingBackend();
    const { plugin: p, standIn } = await setup(rec.backend);
    const seen: number[][] = [];
    rec.backend.create = ((create) => async (config, values) => {
      const s = await create(config, values);
      return { ...s, addFrame: (d, t, l) => (seen.push(position(standIn)), s.addFrame(d, t, l)) };
    })(rec.backend.create.bind(rec.backend));
    const before = position(standIn);
    const steps = p.models.history.steps.value.length;
    const labels: string[] = [];
    const r = await run<VideoResult>(
      p,
      'video.export',
      { ...small, animation: 'spin', length: 1, fps: 10 },
      { onProgress: (e: { label?: string }) => e.label && labels.push(e.label) },
    );
    expect(r.ok, r.message).toBe(true);
    expect(r.value).toMatchObject({ width: 64, height: 48, frames: 10, seconds: 1, bytes: 3 });
    expect(r.value!.file.name).toBe('1cbs_spin.mp4');
    expect(rec.events).toEqual(['create 64x48@10', 'dispose']);
    expect(rec.frames.map((f) => f.timestamp)).toEqual([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]);
    expect(rec.frames.every((f) => f.size === 64 * 48 * 4 && Math.abs(f.duration - 0.1) < 1e-9)).toBe(true);
    // the first frame is the view as it was; each next a tenth of a turn on; the file loops without a doubled frame
    expect(seen[0].map((v) => Math.round(v))).toEqual(before.map((v) => Math.round(v)));
    const c = standIn.canvas3d.camera.target;
    const angle = (a: number[]) => Math.atan2(a[0] - c[0], a[2] - c[2]);
    const turn = seen.map((s, i) =>
      i ? ((angle(s) - angle(seen[i - 1]) + 3 * Math.PI) % (2 * Math.PI)) - Math.PI : 0,
    );
    for (const d of turn.slice(1)) expect(Math.abs(Math.abs(d) - Math.PI / 5)).toBeLessThan(1e-6);
    expect(labels).toContain('Rendering frame 10 of 10');
    expect(labels.at(-1)).toBe('Finishing the file');
    // after the run: the camera as before, the clock released, no step, the file kept for Save again
    expect(position(standIn).map((v) => Math.round(v * 1e6))).toEqual(before.map((v) => Math.round(v * 1e6)));
    expect(p.host.clock.held).toBe(false);
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(model(p)!.last.value?.file.name).toBe('1cbs_spin.mp4');
    model(p)!.clear();
    expect(model(p)!.last.value).toBeUndefined();
  });

  it('the dry run: the plan; odd sides rounded down for H.264 (EC-394); a refused size; past maxFrames', async () => {
    const { plugin: p } = await setup(recordingBackend().backend, { video: { maxFrames: 200 } });
    const plan = await run<VideoPlan>(
      p,
      'video.export',
      { animation: 'spin', frame: { size: { width: 65, height: 49 } } },
      { dryRun: true },
    );
    expect(plan.ok, plan.message).toBe(true);
    expect(plan.value).toMatchObject({
      width: 64,
      height: 48,
      rounded: { width: 65, height: 49 },
      codec: 'avc',
      frames: 120,
      crop: 'whole',
    });
    const huge = await run(
      p,
      'video.export',
      { animation: 'spin', frame: { size: { width: 90000, height: 90000 } } },
      { dryRun: true },
    );
    expect(huge.ok).toBe(false);
    expect(huge.detail?.code).toBe('struct.export.too-large');
    // config.video.maxFrames: 200; 10 s at 30 fps is 300
    const r = await run(p, 'video.export', { ...small, animation: 'spin', length: 10 });
    expect(r.detail?.code).toBe('struct.video.too-many-frames');
  });

  it('the defaults are settings (config.video.defaults); a command’s own args win', async () => {
    const rec = recordingBackend();
    const { plugin: p } = await setup(rec.backend, { video: { defaults: { fps: 5, length: 2, animation: 'rock' } } });
    const plan = await run<VideoPlan>(p, 'video.export', small, { dryRun: true });
    expect(plan.value).toMatchObject({ fps: 5, frames: 10, animation: 'rock' });
    const own = await run<VideoPlan>(p, 'video.export', { ...small, fps: 10 }, { dryRun: true });
    expect(own.value).toMatchObject({ fps: 10, frames: 20 });
  });

  it('cancelled mid-run: the encoder disposed, nothing kept, the camera and the clock as before (EC-397)', async () => {
    const abort = new AbortController();
    const rec = recordingBackend({ onFrame: (n) => n === 3 && abort.abort() });
    const { plugin: p, standIn } = await setup(rec.backend);
    const before = position(standIn);
    const r = await run(
      p,
      'video.export',
      { ...small, animation: 'spin', length: 1, fps: 10 },
      { signal: abort.signal },
    );
    expect(r.ok).toBe(false);
    expect(r.code).toBe('aborted');
    expect(rec.frames).toHaveLength(3);
    expect(rec.events.at(-1)).toBe('dispose');
    expect(model(p)!.last.value).toBeUndefined();
    expect(p.host.clock.held).toBe(false);
    expect(position(standIn).map((v) => Math.round(v * 1e6))).toEqual(before.map((v) => Math.round(v * 1e6)));
  });

  it('a failure mid-run: struct.video.failed, restored and released (EC-397)', async () => {
    const rec = recordingBackend({ failAt: 2 });
    const { plugin: p, standIn } = await setup(rec.backend);
    const before = position(standIn);
    const r = await run(p, 'video.export', { ...small, animation: 'rock', length: 1, fps: 10 });
    expect(r.ok).toBe(false);
    expect(r.detail?.code).toBe('struct.video.failed');
    expect(rec.events.at(-1)).toBe('dispose');
    expect(p.host.clock.held).toBe(false);
    expect(position(standIn).map((v) => Math.round(v * 1e6))).toEqual(before.map((v) => Math.round(v * 1e6)));
  });

  it('no encoder (EC-197): video.encoders says so; Render is refused with it', async () => {
    const { plugin: p } = await setup(recordingBackend({ none: true }).backend);
    const list = await run<EncodersResult>(p, 'video.encoders', { width: 64, height: 48, fps: 30 });
    expect(list.value).toMatchObject({ options: [], reason: 'This browser cannot encode video' });
    const r = await run(p, 'video.export', { ...small, animation: 'spin' }, { dryRun: true });
    expect(r.detail?.code).toBe('struct.video.no-encoder');
    expect(r.message).toBe('This browser cannot encode video');
  });

  it('an animation that cannot play (EC-392) and one without a length (EC-393)', async () => {
    const { plugin: p } = await setup(recordingBackend().backend);
    // no story yet, one frame: greyed with their reasons; Spin and Rock play
    await p.extensions.load('video-export');
    const options = model(p)!.animations.value;
    expect(options.slice(0, 4).map((o) => [o.id, o.reason])).toEqual([
      ['spin', undefined],
      ['rock', undefined],
      ['story', 'No story: add a step in Snapshots'],
      ['trajectory', 'No structure has more than one frame'],
    ]);
    expect(model(p)!.defaultAnimation.value).toBe('spin');
    const story = await run(p, 'video.export', { ...small, animation: 'story' });
    expect(story.detail?.code).toBe('struct.video.cannot-play');
    const traj = await run(p, 'video.export', { ...small, animation: 'trajectory' });
    expect(traj.detail?.code).toBe('struct.video.cannot-play');
    // Other: the engine's exportable animations besides the four's own
    expect(options.slice(4).every((o) => !o.task && o.id.startsWith('animation:'))).toBe(true);
  });

  it('Story: each step for its duration on the held clock; the step shown before is shown again after', async () => {
    const rec = recordingBackend();
    const { plugin: p } = await setup(rec.backend);
    const shown: (string | undefined)[] = [];
    rec.backend.create = ((create) => async (config, values) => {
      const s = await create(config, values);
      return { ...s, addFrame: (d, t, l) => (shown.push(p.models.snapshots.current.value), s.addFrame(d, t, l)) };
    })(rec.backend.create.bind(rec.backend));
    await run(p, 'snapshot.add', { title: 'one' });
    await run(p, 'snapshot.add', { title: 'two' });
    await run(p, 'snapshot.set-duration', { key: 'one', ms: 300 });
    await run(p, 'snapshot.set-duration', { key: 'two', ms: 200 });
    await run(p, 'snapshot.apply', { key: 'two' });
    await p.extensions.load('video-export');
    expect(model(p)!.defaultAnimation.value).toBe('story');
    const r = await run<VideoResult>(p, 'video.export', { ...small, fps: 10 });
    expect(r.ok, r.message).toBe(true);
    expect(r.value!.frames).toBe(5);
    expect(shown).toEqual(['one', 'one', 'one', 'two', 'two']);
    expect(p.models.snapshots.current.value).toBe('two');
    expect(p.models.snapshots.playing.value).toBe(false);
    // the run changed nothing it says (no effect warning) and put everything back
    p.models.log.flush();
    const codes = p.models.log.entries.value.map((e) => e.code);
    expect(p.models.log.entries.value.filter((e) => e.code === 'struct.command.effect').map((e) => e.source)).toEqual(
      [],
    );
    expect(codes).not.toContain('struct.video.restore-failed');
  });

  it('Trajectory: a frame per video frame, each waiting for its data; the frame shown before restored', async () => {
    const rec = recordingBackend();
    const { plugin: p } = await setup(rec.backend, {}, async (q) => {
      const t = await q.api.data.loadTrajectory({
        model: { file: { name: 'protein.pdb', bytes: bytes('trajectory/protein.pdb') } },
        coordinates: { file: { name: 'protein.dcd', bytes: bytes('trajectory/protein.dcd') } },
      });
      if (!t.ok) throw new Error(t.message);
    });
    const structure = p.models.scene.roots.value.filter((n) => n.kind === 'structure').at(-1)!.id;
    const frames = p.models.frames.of(structure);
    await run(p, 'trajectory.set-frame', { structure, frame: 2 });
    const shown: number[] = [];
    rec.backend.create = ((create) => async (config, values) => {
      const s = await create(config, values);
      return { ...s, addFrame: (d, ts, l) => (shown.push(frames.value.frame), s.addFrame(d, ts, l)) };
    })(rec.backend.create.bind(rec.backend));
    const n = frames.value.frames;
    const r = await run<VideoResult>(p, 'video.export', {
      ...small,
      animation: 'trajectory',
      params: { structure, direction: 'backward' },
      fps: 25,
    });
    expect(r.ok, r.message).toBe(true);
    expect(r.value!.frames).toBe(n);
    expect(shown).toEqual(Array.from({ length: n }, (_, i) => n - 1 - i));
    expect(frames.value.frame).toBe(2);
    p.models.log.flush();
    expect(p.models.log.entries.value.filter((e) => e.code === 'struct.command.effect')).toEqual([]);
    // by Length: no length of its own (EC-393)
    const none = await run(p, 'video.export', { ...small, animation: 'trajectory', params: { pacing: 'length' } });
    expect(none.detail?.code).toBe('struct.video.no-length');
  });

  it('headless with the H.264 WASM encoder: an MP4 file', async () => {
    const { plugin: p } = await setup(H264WasmBackend);
    const list = await run<EncodersResult>(p, 'video.encoders', { width: 64, height: 48, fps: 10 });
    expect(list.value).toMatchObject({ quantization: true, options: [{ format: 'mp4', codec: 'avc', ok: true }] });
    const r = await run<VideoResult>(p, 'video.export', {
      ...small,
      animation: 'spin',
      length: 0.5,
      fps: 10,
      name: 'turn',
    });
    expect(r.ok, r.message).toBe(true);
    expect(r.value!.file).toMatchObject({ name: 'turn.mp4', type: 'video/mp4' });
    expect(new TextDecoder().decode(r.value!.file.bytes.subarray(4, 8))).toBe('ftyp');
  });
});
