/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { manualClock, testStructPlugin } from '@molstar/struct-plugin/testing';
import { fakeImagePass, standInCanvasHost, withImagePass } from '@molstar/struct-plugin/testing-canvas';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { VideoRendererBackend } from '../backend.js';
import { type VideoPlan, type VideoResult, videoExport } from '../struct-plugin.js';
import { sampleSize } from '../struct/run.js';
import { outputLine, savedLine } from '../struct/animation-model.js';
import { axisVector, turnedCamera } from '../struct/tasks.js';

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
    await new Promise((r) => setTimeout(r, 0));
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

describe("Auto-crop with an animation: the box every frame's drawing fits", () => {
  type Region = { x: number; y: number; width: number; height: number };
  const region = (fake: Awaited<ReturnType<typeof setup>>['fake']) => fake.calls.at(-1)?.options?.region as Region;

  /**
   * The pass's pictures drawn by the test: a disc at `at()` (its centre, fractions of the frame; none: no disc), and,
   * while the props have the camera helper's axes on, a block in the frame's bottom-left corner (the axes' place).
   */
  function paint(s: Awaited<ReturnType<typeof setup>>, at: () => readonly [number, number] | undefined) {
    const { fake, standIn } = s;
    const own = fake.pass.getPixels.bind(fake.pass);
    fake.pass.getPixels = async (runtime, width, height, o) => {
      const px = await own(runtime, width, height, o);
      const box = o?.region ?? { x: 0, y: 0, width, height };
      const bg = standIn.canvas3d.props.renderer.backgroundColor as number;
      const helper = fake.props.at(-1)?.cameraHelper as { axes?: { name: string } } | undefined;
      const axes = !!helper?.axes && helper.axes.name !== 'off';
      const c = at();
      const rr = Math.min(width, height) / 10;
      for (let j = 0; j < box.height; j++)
        for (let i = 0; i < box.width; i++) {
          const x = box.x + i;
          const y = box.y + j;
          const disc = !!c && (x - c[0] * width) ** 2 + (y - c[1] * height) ** 2 < rr * rr;
          const corner = axes && x < width / 10 && y >= height - height / 10;
          px.data.set(
            disc || corner ? [200, 100, 50, 255] : [(bg >> 16) & 255, (bg >> 8) & 255, bg & 255, 255],
            (j * box.width + i) * 4,
          );
        }
      return px;
    };
  }

  it("a spin: the scene's sphere as a turn about the target draws it, every frame's projection inside the box", async () => {
    const rec = encoder();
    const { plugin: p, fake, standIn } = await setup(rec.backend);
    // the scene off the camera's target: a turn about the target moves it, the box holds every place it goes
    Vec3.add(standIn.visible.center, standIn.canvas3d.camera.getSnapshot().target, Vec3.create(10, 4, 0));
    standIn.visible.radius = 20;
    const frame = { size: { width: 400, height: 300 }, crop: 'auto' as const };
    const plan = await run<VideoPlan>(p, 'video.export', { animation: 'spin', frame }, { dryRun: true });
    expect(plan.ok, plan.message).toBe(true);
    expect(plan.value).toMatchObject({ crop: 'auto' });
    expect(plan.value?.upTo).toBeUndefined();
    expect(plan.value!.width).toBeLessThan(400);
    const start = standIn.canvas3d.camera.getSnapshot();
    const r = await run<VideoResult>(p, 'video.export', { animation: 'spin', length: 1, fps: 8, frame });
    expect(r.ok, r.message).toBe(true);
    const box = region(fake);
    expect([r.value?.width, r.value?.height]).toEqual([box.width, box.height]);
    expect([plan.value?.width, plan.value?.height]).toEqual([box.width, box.height]);
    // the sphere's surface projected at each frame's camera (the task's own turn): inside the box
    const camera = new Camera(start, Viewport.create(0, 0, 400, 300));
    const axis = axisVector('up', 1);
    const out = Vec4();
    const point = Vec3();
    for (let i = 0; i < 8; i++) {
      camera.setState({ ...start, ...turnedCamera(start, axis, (2 * Math.PI * i) / 8) });
      camera.update();
      for (let k = 0; k < 200; k++) {
        // Fibonacci points over the sphere
        const z = 1 - (2 * (k + 0.5)) / 200;
        const a = k * Math.PI * (3 - Math.sqrt(5));
        const s = Math.sqrt(1 - z * z);
        Vec3.scaleAndAdd(point, standIn.visible.center, Vec3.create(s * Math.cos(a), s * Math.sin(a), z), 20);
        camera.project(out, point);
        expect(out[0]).toBeGreaterThanOrEqual(box.x);
        expect(out[0]).toBeLessThanOrEqual(box.x + box.width);
        expect(out[1]).toBeGreaterThanOrEqual(box.y);
        expect(out[1]).toBeLessThanOrEqual(box.y + box.height);
      }
    }
  });

  it("a story: the union of what its steps draw, sampled before the run; the run's frames as without it", async () => {
    const shown: (string | undefined)[] = [];
    let pp: StructPlugin | undefined;
    const rec = encoder(() => void shown.push(pp?.models.snapshots.current.value));
    const { plugin: p, fake, standIn } = await setup(rec.backend);
    pp = p;
    // each step draws a disc of its own: the first on the left, the second on the right
    const own = fake.pass.getPixels.bind(fake.pass);
    fake.pass.getPixels = async (runtime, width, height, o) => {
      const px = await own(runtime, width, height, o);
      const at = o?.region ?? { x: 0, y: 0, width, height };
      const bg = standIn.canvas3d.props.renderer.backgroundColor as number;
      const cx = (p.models.snapshots.current.value === 'two' ? 0.75 : 0.25) * width;
      const rr = width / 20;
      for (let j = 0; j < at.height; j++)
        for (let i = 0; i < at.width; i++) {
          const inside = (at.x + i - cx) ** 2 + (at.y + j - height / 2) ** 2 < rr * rr;
          px.data.set(
            inside ? [200, 100, 50, 255] : [(bg >> 16) & 255, (bg >> 8) & 255, bg & 255, 255],
            (j * at.width + i) * 4,
          );
        }
      return px;
    };
    await run(p, 'snapshot.add', { title: 'one' });
    await run(p, 'snapshot.add', { title: 'two' });
    await run(p, 'snapshot.set-duration', { key: 'one', ms: 300 });
    await run(p, 'snapshot.set-duration', { key: 'two', ms: 200 });
    await run(p, 'snapshot.apply', { key: 'one' });
    const frame = { size: { width: 200, height: 100 }, crop: 'auto' as const };
    const plan = await run<VideoPlan>(p, 'video.export', { animation: 'story', fps: 10, frame }, { dryRun: true });
    // known when the run starts: the whole frame at most
    expect(plan.value).toMatchObject({ crop: 'auto', upTo: true, width: 200, height: 100 });
    const r = await run<VideoResult>(p, 'video.export', { animation: 'story', fps: 10, frame });
    expect(r.ok, r.message).toBe(true);
    // both discs (x 40–60 and 140–160), not the whole frame; every frame at the size the encoder was made for
    const box = region(fake);
    expect(box.x).toBeLessThanOrEqual(40);
    expect(box.x + box.width).toBeGreaterThanOrEqual(160);
    expect(box.width).toBeLessThan(200);
    expect(box.height).toBeLessThan(100);
    expect([r.value?.width, r.value?.height]).toEqual([box.width, box.height]);
    expect(rec.sizes.every((s) => s === `${box.width}x${box.height}:true`)).toBe(true);
    // the run's frames as a run without the samples has them
    expect(shown).toEqual(['one', 'one', 'one', 'two', 'two']);
  });

  it('a story of more steps than the samples: every step read (the clock stepped through every frame), the samples drafts', async () => {
    const rec = encoder();
    const set = await setup(rec.backend);
    const { plugin: p, fake } = set;
    // 12 steps of 100 ms, each its disc further right; more than the 8 frames spread over the run
    for (let k = 0; k < 12; k++) {
      await run(p, 'snapshot.add', { title: `s${k}` });
      await run(p, 'snapshot.set-duration', { key: `s${k}`, ms: 100 });
    }
    paint(set, () => {
      const k = Number(p.models.snapshots.current.value?.slice(1) ?? 0);
      return [(k + 0.5) / 12, 0.5];
    });
    const drafts: string[] = [];
    const setProps = fake.pass.setProps;
    fake.pass.setProps = (o) => {
      drafts.push((o.multiSample as { mode: string }).mode);
      setProps(o);
    };
    const frame = { size: { width: 600, height: 100 }, crop: 'auto' as const };
    const r = await run<VideoResult>(p, 'video.export', { animation: 'story', fps: 10, frame });
    expect(r.ok, r.message).toBe(true);
    // the first step's disc (centre 25, radius 10) and the last's (centre 575)
    const box = region(fake);
    expect(box.x).toBeLessThanOrEqual(15);
    expect(box.x + box.width).toBeGreaterThanOrEqual(585);
    expect(box.height).toBeLessThan(100);
    // the samples read as drafts (no multi-sampling), the run's frames multi-sampled
    expect(drafts).toContain('off');
    expect(drafts.at(-1)).toBe('on');
  });

  it("a sample keeps the frame's aspect: a 20:1 frame read at 640 × 32, its box the frame's", async () => {
    expect(sampleSize(1280, 64, 32)).toEqual({ width: 640, height: 32 });
    expect(sampleSize(4000, 200, 32)).toEqual({ width: 640, height: 32 });
    expect(sampleSize(1920, 1080, 32)).toEqual({ width: 512, height: 288 });
    expect(sampleSize(64, 48, 32)).toEqual({ width: 64, height: 48 });
    const rec = encoder();
    const set = await setup(rec.backend);
    const { plugin: p, fake } = set;
    await run(p, 'snapshot.add', { title: 'one' });
    await run(p, 'snapshot.set-duration', { key: 'one', ms: 300 });
    paint(set, () => [0.5, 0.5]);
    const frame = { size: { width: 1280, height: 64 }, crop: 'auto' as const };
    const r = await run<VideoResult>(p, 'video.export', { animation: 'story', fps: 10, frame });
    expect(r.ok, r.message).toBe(true);
    expect(fake.calls.some((c) => c.width === 640 && c.height === 32)).toBe(true);
    // the disc (radius 6.4 about 640, 32): a box about it, not stretched across the frame
    const box = region(fake);
    expect(box.x).toBeGreaterThan(600);
    expect(box.x + box.width).toBeLessThan(680);
  });

  it('the camera helper drawn in the frame (axes): the fitted region keeps it, a spin’s and a story’s', async () => {
    const rec = encoder();
    const set = await setup(rec.backend);
    const { plugin: p, fake, standIn } = set;
    Vec3.add(standIn.visible.center, standIn.canvas3d.camera.getSnapshot().target, Vec3.create(0, 0, 0));
    standIn.visible.radius = 5;
    paint(set, () => [0.5, 0.5]);
    const frame = { size: { width: 400, height: 300 }, crop: 'auto' as const, overlays: { axes: true } };
    // known when the run starts (the axes read then): at most the whole frame
    const plan = await run<VideoPlan>(p, 'video.export', { animation: 'spin', frame }, { dryRun: true });
    expect(plan.value).toMatchObject({ crop: 'auto', upTo: true, width: 400, height: 300 });
    const r = await run<VideoResult>(p, 'video.export', { animation: 'spin', length: 0.25, fps: 4, frame });
    expect(r.ok, r.message).toBe(true);
    // the block in the bottom-left corner (x < 40, y ≥ 270) inside the region encoded
    let box = region(fake);
    expect(box.x).toBe(0);
    expect(box.y + box.height).toBe(300);
    expect(box.width).toBeLessThan(400);
    await run(p, 'snapshot.add', { title: 'one' });
    await run(p, 'snapshot.set-duration', { key: 'one', ms: 200 });
    const story = await run<VideoResult>(p, 'video.export', { animation: 'story', fps: 10, frame });
    expect(story.ok, story.message).toBe(true);
    box = region(fake);
    expect(box.x).toBe(0);
    expect(box.y + box.height).toBe(300);
  });

  it('the output line: no "1291 → 1290" for a box fitted when the run starts (made even outward); a turn of an empty scene is the whole frame', async () => {
    const set = await setup(encoder().backend);
    const { plugin: p, standIn } = set;
    await run(p, 'snapshot.add', { title: 'one' });
    await run(p, 'snapshot.set-duration', { key: 'one', ms: 200 });
    const odd = { size: { width: 201, height: 101 } };
    const story = await run<VideoPlan>(
      p,
      'video.export',
      { animation: 'story', fps: 10, frame: { ...odd, crop: 'auto' } },
      { dryRun: true },
    );
    expect(story.value).toMatchObject({ crop: 'auto', upTo: true });
    expect(story.value?.rounded).toBeUndefined();
    // the whole frame (no crop): its odd side cut, said
    const whole = await run<VideoPlan>(
      p,
      'video.export',
      { animation: 'story', fps: 10, frame: odd },
      { dryRun: true },
    );
    expect(whole.value?.rounded).toEqual({ width: 201, height: 101 });
    // a spin of an empty scene: no box to fit, the plan says the crop it uses
    standIn.visible.radius = 0;
    const spin = await run<VideoPlan>(
      p,
      'video.export',
      { animation: 'spin', frame: { ...odd, crop: 'auto' } },
      { dryRun: true },
    );
    expect(spin.value).toMatchObject({ crop: 'whole' });
    expect(spin.value?.region).toBeUndefined();
  });

  it('a cancel and an error while fitting the crop: the story step and the camera put back', async () => {
    const set = await setup(encoder().backend);
    const { plugin: p, fake, standIn } = set;
    const camera = standIn.canvas3d.camera;
    await run(p, 'snapshot.add', { title: 'one' });
    camera.setState({ ...camera.getSnapshot(), position: Vec3.create(40, 0, 60) });
    await run(p, 'snapshot.add', { title: 'two' });
    await run(p, 'snapshot.set-duration', { key: 'one', ms: 200 });
    await run(p, 'snapshot.set-duration', { key: 'two', ms: 200 });
    await run(p, 'snapshot.apply', { key: 'one' });
    await p.settle();
    const step = p.models.snapshots.current.value;
    const at = [...camera.getSnapshot().position];
    const own = fake.pass.getPixels.bind(fake.pass);
    let fail: 'cancel' | 'error' = 'cancel';
    fake.pass.getPixels = async (runtime, width, height, o) => {
      // a draft is a sample: the run is fitting its crop; one past the first step
      const draft = (fake.props.at(-1)?.multiSample as { mode: string } | undefined)?.mode === 'off';
      if (draft && p.models.snapshots.current.value === 'two') {
        if (fail === 'error') throw new Error('lost');
        const task = p.models.tasks.list.value.find((t) => t.holds);
        if (task) p.models.tasks.cancel(task.id);
      }
      return own(runtime, width, height, o);
    };
    const frame = { size: { width: 200, height: 100 }, crop: 'auto' as const };
    const sync = vi.spyOn(p.models.snapshots, 'sync');
    for (const f of ['cancel', 'error'] as const) {
      fail = f;
      sync.mockClear();
      const r = await run(p, 'video.export', { animation: 'story', fps: 10, frame });
      expect(r.ok, f).toBe(false);
      await p.settle();
      // the story's model reads the engine's list again once the step is put back
      expect(sync, f).toHaveBeenCalled();
      expect([f, p.models.snapshots.current.value]).toEqual([f, step]);
      expect([...camera.getSnapshot().position].map((v) => +v.toFixed(6))).toEqual(at.map((v) => +v.toFixed(6)));
    }
  });

  it('a fitted box spanning an odd side: cut there by a pixel, said by the run (its result, the saved line)', async () => {
    const set = await setup(encoder().backend);
    const { plugin: p, fake, standIn } = set;
    await run(p, 'snapshot.add', { title: 'one' });
    await run(p, 'snapshot.set-duration', { key: 'one', ms: 200 });
    // a bar the frame's whole height in the middle
    const own = fake.pass.getPixels.bind(fake.pass);
    fake.pass.getPixels = async (runtime, width, height, o) => {
      const px = await own(runtime, width, height, o);
      const box = o?.region ?? { x: 0, y: 0, width, height };
      const bg = standIn.canvas3d.props.renderer.backgroundColor as number;
      for (let j = 0; j < box.height; j++)
        for (let i = 0; i < box.width; i++) {
          const x = (box.x + i) / width;
          px.data.set(
            x >= 0.45 && x < 0.55 ? [200, 100, 50, 255] : [(bg >> 16) & 255, (bg >> 8) & 255, bg & 255, 255],
            (j * box.width + i) * 4,
          );
        }
      return px;
    };
    const frame = { size: { width: 201, height: 101 }, crop: 'auto' as const };
    const r = await run<VideoResult>(p, 'video.export', { animation: 'story', fps: 10, frame });
    expect(r.ok, r.message).toBe(true);
    expect(r.value?.height).toBe(100);
    expect(r.value?.rounded?.height).toBe(101);
    expect(savedLine(r.value!)).toMatch(/ · 101 → 100 px for H\.264$/);
  });

  it('the saved line names both sides when both are cut, and none when neither', () => {
    const file = { name: 'a.mp4' } as VideoResult['file'];
    const base = { file, bytes: 1_048_576, codec: 'avc' } as VideoResult;
    expect(savedLine({ ...base, width: 100, height: 76, rounded: { width: 101, height: 77 } })).toMatch(
      / · 101 × 77 → 100 × 76 px for H\.264$/,
    );
    expect(savedLine({ ...base, width: 100, height: 77, rounded: { width: 101, height: 77 } })).toMatch(
      / · 101 → 100 px for H\.264$/,
    );
    expect(savedLine({ ...base, width: 100, height: 76, rounded: { width: 100, height: 76 } })).not.toContain('→');
    const plan = { frames: 10, seconds: 1, codec: 'avc' } as VideoPlan;
    expect(outputLine({ ...plan, width: 100, height: 76, rounded: { width: 101, height: 77 } })).toBe(
      '100 × 76 · 10 frames · 1.0 s · 101 × 77 → 100 × 76 px for H.264',
    );
  });

  it('a turn with Axes of an empty scene: the whole frame, as without them (no Auto-crop to fit, no region)', async () => {
    const set = await setup(encoder().backend);
    const { plugin: p, standIn } = set;
    standIn.visible.radius = 0;
    const frame = { size: { width: 200, height: 100 }, crop: 'auto' as const, overlays: { axes: true } };
    const plan = await run<VideoPlan>(p, 'video.export', { animation: 'spin', frame }, { dryRun: true });
    expect(plan.value).toMatchObject({ crop: 'whole', width: 200, height: 100 });
    expect(plan.value?.upTo).toBeUndefined();
    expect(plan.value?.region).toBeUndefined();
  });

  it('a sample is never larger than the frame on either side', () => {
    expect(sampleSize(100, 20, 32)).toEqual({ width: 100, height: 20 });
    expect(sampleSize(20, 20, 32)).toEqual({ width: 20, height: 20 });
  });
});
