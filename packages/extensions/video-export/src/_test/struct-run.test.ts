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
import { type VideoPlan, type VideoResult, videoExport } from '../struct-plugin.js';

// `video.export`'s run against what else happens (the package's `_spec`, The run, The restore): the whole document put
// back by the runner (every checkpoint level), the lane's other runs after it, a clock that does not start at zero,
// the pass's props every frame, a second run, the plugin going mid-run.

const Examples = new URL('../../../../../data/examples/', import.meta.url);
const bytes = (name: string) => new Uint8Array(readFileSync(new URL(name, Examples)));

/** An encoder that calls `onFrame(n)` (awaited) at each frame and records them. */
function encoder(onFrame?: (n: number) => unknown) {
  const frames: number[] = [];
  const events: string[] = [];
  const sizes: string[] = [];
  const backend: VideoRendererBackend = {
    name: 'Recording',
    dimensionAlignment: 1,
    getParams: async () => ({}),
    validate: async () => undefined,
    async create(config) {
      return {
        async addFrame(data) {
          sizes.push(`${config.width}x${config.height}:${data.length / 4 === config.width * config.height}`);
          frames.push(frames.length);
          await onFrame?.(frames.length);
        },
        finalize: () => ({ data: new Uint8Array([1]), mimeType: 'video/mp4', extension: 'mp4' }),
        dispose: () => void events.push('dispose'),
      };
    },
  };
  return { backend, frames, events, sizes };
}

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function setup(backend: VideoRendererBackend, o: { t0?: number; config?: object } = {}) {
  const clock = manualClock();
  if (o.t0) clock.step(o.t0);
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [videoExport({ backend })],
    clock,
    ...(o.config ? { config: o.config } : {}),
  });
  const r = await plugin.api.data.loadData({ data: bytes('1cbs_updated.cif'), format: 'mmcif' } as never, {
    origin: 'host',
  });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const fake = fakeImagePass();
  const standIn = withImagePass(standInCanvasHost([64, 48]), fake);
  await plugin.attachCanvas(standIn.host);
  return { plugin, fake, standIn };
}

const run = <T = unknown>(p: StructPlugin, id: string, args: object, options: object = {}) =>
  p.commands.run(id as never, args as never, { origin: 'person', ...options } as never) as Promise<{
    ok: boolean;
    message: string;
    value?: T;
    code?: string;
    detail?: { code?: string };
  }>;
const small = { frame: { size: { width: 64, height: 48 } } };
const background = (p: StructPlugin) => p.models.canvas.look('main').value.background.color;

describe('video.export against the rest of the plugin', () => {
  it('a story whose step changes the look: every checkpoint level put back (the background), History unchanged', async () => {
    const { plugin: p } = await setup(encoder().backend);
    await run(p, 'snapshot.add', { title: 'light' });
    await run(p, 'canvas.set', { look: { background: { color: 0x101418 } } });
    await run(p, 'snapshot.add', { title: 'dark' });
    await run(p, 'snapshot.set-duration', { key: 'light', ms: 200 });
    await run(p, 'snapshot.set-duration', { key: 'dark', ms: 200 });
    await run(p, 'snapshot.apply', { key: 'light' });
    const before = background(p);
    expect(before).not.toBe(0x101418);
    const steps = p.models.history.steps.value.length;
    const r = await run<VideoResult>(p, 'video.export', { ...small, animation: 'story', fps: 10 });
    expect(r.ok, r.message).toBe(true);
    expect(background(p)).toBe(before);
    expect(p.models.history.steps.value.length).toBe(steps);
    // undo goes back over the commits before the run, as if it never ran
    expect((await run(p, 'history.undo', {})).ok).toBe(true);
  });

  it('a commit asked for mid-run waits in the lane and is kept: the restore never undoes it', async () => {
    let gate!: () => void;
    let reached!: () => void;
    const at = new Promise<void>((r) => (reached = r));
    const held = new Promise<void>((r) => (gate = r));
    const { plugin: p } = await setup(encoder((n) => n === 2 && (reached(), held)).backend);
    const video = run(p, 'video.export', { ...small, animation: 'spin', length: 1, fps: 4 });
    await at;
    const node = p.models.scene.roots.value[0].id;
    let committed = false;
    const commit = run(p, 'scene.set-visibility', { node, visible: false }).then((r) => ((committed = true), r));
    for (let i = 0; i < 20; i++) await Promise.resolve();
    expect(committed).toBe(false);
    gate();
    expect((await video).ok).toBe(true);
    expect((await commit).ok).toBe(true);
    expect(p.models.scene.get(node)?.visible).toBe(false);
  });

  it('frames at exact times on a clock that does not start at zero (EC-309): a story step changes on its frame', async () => {
    const shown: (string | undefined)[] = [];
    let pp: StructPlugin | undefined;
    const rec = encoder(() => void shown.push(pp?.models.snapshots.current.value));
    const { plugin: p } = await setup(rec.backend, { t0: 1795940716646.123 });
    pp = p;
    await run(p, 'snapshot.add', { title: 'one' });
    await run(p, 'snapshot.add', { title: 'two' });
    await run(p, 'snapshot.set-duration', { key: 'one', ms: 300 });
    await run(p, 'snapshot.set-duration', { key: 'two', ms: 200 });
    const r = await run(p, 'video.export', { ...small, animation: 'story', fps: 10 });
    expect(r.ok, r.message).toBe(true);
    expect(shown).toEqual(['one', 'one', 'one', 'two', 'two']);
  });

  it("the pass's props set for every frame: a preview's export between frames never drops the overlays", async () => {
    let pp: StructPlugin | undefined;
    const { plugin: p, fake } = await setup(
      encoder(async (n) => {
        // what the Animation side's preview would do between frames: the shared pass with its own props
        if (n === 1) fake.pass.setProps({ cameraHelper: { axes: { name: 'off', params: {} } } });
        return pp;
      }).backend,
    );
    pp = p;
    const r = await run(p, 'video.export', {
      ...small,
      animation: 'spin',
      length: 0.5,
      fps: 4,
      frame: { ...small.frame, overlays: { axes: true } },
    });
    expect(r.ok, r.message).toBe(true);
    const axes = (fake.props.at(-1)!.cameraHelper as { axes: { name: string } }).axes;
    expect(axes.name).not.toBe('off');
  });

  it('the clock held by another run: refused with a code before anything is prepared', async () => {
    const { plugin: p, fake } = await setup(encoder().backend);
    const stepper = (p as unknown as { host: { clock: { hold(): { release(): void } } } }).host.clock.hold();
    try {
      const calls = fake.props.length;
      const r = await run(p, 'video.export', { ...small, animation: 'spin', length: 0.5, fps: 4 });
      expect(r.ok).toBe(false);
      expect(r.detail?.code).toBe('struct.video.busy');
      expect(fake.props.length).toBe(calls);
    } finally {
      stepper.release();
    }
  });

  it('two runs at once: the second waits in the lane, each its own frames', async () => {
    const rec = encoder();
    const { plugin: p } = await setup(rec.backend);
    const [a, b] = await Promise.all([
      run<VideoResult>(p, 'video.export', { ...small, animation: 'spin', length: 0.5, fps: 4 }),
      run<VideoResult>(p, 'video.export', { ...small, animation: 'rock', length: 0.5, fps: 4 }),
    ]);
    expect([a.ok, b.ok]).toEqual([true, true]);
    expect([a.value?.frames, b.value?.frames]).toEqual([2, 2]);
    expect(rec.frames).toHaveLength(4);
  });

  it('the plugin disposed mid-run: the run ends, the encoder disposed, nothing thrown unhandled', async () => {
    let pp: StructPlugin | undefined;
    // not awaited: disposal waits for the run in flight, which goes on to its end
    const rec = encoder((n) => void (n === 1 && pp?.dispose()));
    const { plugin: p } = await setup(rec.backend);
    pp = p;
    const r = await run(p, 'video.export', { ...small, animation: 'spin', length: 1, fps: 4 });
    expect(r.ok).toBe(false);
    expect(rec.events).toContain('dispose');
    plugin = undefined;
  });

  it('one rounding for the plan and the frames: a crop at fractions the encoder gets exactly', async () => {
    const rec = encoder();
    const { plugin: p } = await setup(rec.backend);
    const frame = { size: { width: 1000, height: 500 }, crop: { x: 0.1004, y: 0, width: 0.2014, height: 1 } };
    const plan = await run<VideoPlan>(p, 'video.export', { animation: 'spin', frame }, { dryRun: true });
    const r = await run<VideoResult>(p, 'video.export', { animation: 'spin', length: 0.25, fps: 4, frame });
    expect(r.ok, r.message).toBe(true);
    expect([r.value?.width, r.value?.height]).toEqual([plan.value?.width, plan.value?.height]);
    // each frame the encoder gets is the size it was made for
    expect(rec.sizes.every((s) => s.endsWith(':true'))).toBe(true);
  });

  it('each frame waits for its scene at most config.video.frameTimeoutMs (10,000 by default)', async () => {
    const steps: (number | undefined)[] = [];
    const { plugin: p } = await setup(encoder().backend, { config: { video: { frameTimeoutMs: 2500 } } });
    const clock = (p as unknown as { host: { clock: { hold(): { step: Function } } } }).host.clock;
    const hold = clock.hold.bind(clock);
    clock.hold = () => {
      const s = hold();
      const step = s.step.bind(s);
      s.step = (ms: number, signal?: AbortSignal, o?: { timeoutMs?: number }) => (
        steps.push(o?.timeoutMs), step(ms, signal, o)
      );
      return s;
    };
    const r = await run(p, 'video.export', { ...small, animation: 'spin', length: 0.5, fps: 4 });
    expect(r.ok, r.message).toBe(true);
    expect(steps).toEqual([2500, 2500]);
  });
});
