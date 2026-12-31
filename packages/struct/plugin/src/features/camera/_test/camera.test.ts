/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { Snapshots } from '../../snapshots/index.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import type { EngineLoop } from '../../../engine/loop.js';
import type { ManualClock } from '../../../engine/ports.js';
import type { CameraState } from '../index.js';
import type { Loci } from '@molstar/model/model/loci';
import { frameSphere, frameSpheres } from '../headless.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
// each test on a plugin of its own: the camera's history is the commands'
beforeEach(async () => {
  p = await sceneTestPlugin();
  one = await load1cbs(p.engine);
});
afterEach(() => p.dispose());

const Home: Partial<Camera.Snapshot> = { position: Vec3.create(0, 0, 100), target: Vec3.create(0, 0, 0), radius: 50 };

/** The engine's canvas as the camera commands use it: a real camera, a reset applied at once (no frames). */
function standInCanvas() {
  const standIn = standInCanvasHost();
  return {
    camera: standIn.canvas3d.camera,
    get props() {
      return standIn.props;
    },
    moves: standIn.moves,
    canvas3d: standIn.canvas3d,
  };
}

function attach() {
  const canvas = standInCanvas();
  (p.engine as { canvas3d?: unknown }).canvas3d = canvas.canvas3d;
  return canvas;
}

function detach() {
  (p.engine as { canvas3d?: unknown }).canvas3d = undefined;
}

describe('the camera commands', () => {
  it('need a view: without one each is blocked, `when` says why; `camera.frame` frames the pending camera', async () => {
    expect(p.plugin.commands.describe('camera.frame')).toMatchObject({ available: true });
    for (const id of ['camera.reset', 'camera.back', 'camera.orient', 'camera.reset-axes']) {
      expect(p.plugin.commands.describe(id)).toMatchObject({ available: false, reason: 'No view is attached' });
      expect(p.command(id)!.effect).not.toBe('commit');
    }
  });

  it("reset axes (v5's): the Cartesian axes along the screen's, the target and distance kept, eased; Back undoes it", async () => {
    const canvas = attach();
    try {
      // a turned camera: looking along x, z up
      await p.run('camera.set', { camera: { position: [100, 5, 0], target: [0, 5, 0], up: [0, 0, 1] } });
      const before = canvas.camera.getSnapshot();
      const r = await p.run('camera.reset-axes');
      expect(r.changed).toBe(true);
      const after = canvas.camera.getSnapshot();
      // X right, Y up: the camera looks down -z with y up, at the same target and distance
      expect([...after.up].map((x) => Math.round(x))).toEqual([0, 1, 0]);
      const dir = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), after.target, after.position));
      expect([...dir].map((x) => Math.round(x))).toEqual([0, 0, -1]);
      expect(Vec3.distance(after.target, before.target)).toBeLessThan(1e-6);
      expect(Vec3.distance(after.position, after.target)).toBeCloseTo(Vec3.distance(before.position, before.target));
      expect(canvas.moves.at(-1)).toMatchObject({ durationMs: 250, easing: 'cubic-in-out' });
      expect((await p.run('camera.reset-axes')).changed).toBe(false);
      expect((await p.run('camera.back')).changed).toBe(true);
      expect([...canvas.camera.getSnapshot().up].map((x) => Math.round(x))).toEqual([0, 0, 1]);
    } finally {
      detach();
    }
  });

  it('frame a target, back to where the camera was; a second back has nothing (F-FOCUS-3)', async () => {
    const canvas = attach();
    try {
      const before = canvas.camera.getSnapshot();
      const r = await p.run('camera.frame', { target: 'ligand' });
      expect(r.changed).toBe(true);
      expect(Vec3.distance(canvas.camera.getSnapshot().target, before.target)).toBeGreaterThan(1);
      expect((await p.run('camera.frame', { target: 'ligand' })).changed).toBe(false);
      expect((await p.run('camera.back')).changed).toBe(true);
      expect(Vec3.distance(canvas.camera.getSnapshot().target, before.target)).toBeLessThan(1e-6);
      // nothing earlier: refused with why, asked again as the history changes
      const back = p.plugin.commands.get('camera.back')!;
      expect(p.plugin.commands.describe('camera.back')).toMatchObject({
        available: false,
        reason: 'No earlier camera',
      });
      let told = 0;
      const sub = back.whenChanged!.listen(() => told++);
      await p.run('camera.frame', { target: 'ligand' });
      expect(told).toBeGreaterThan(0);
      expect(p.plugin.commands.describe('camera.back')).toMatchObject({ available: true });
      await p.run('camera.back');
      sub();
      await expect(p.run('camera.frame', { target: 'A:9999' })).rejects.toMatchObject({
        code: 'struct.target.not-found',
      });
      await expect(p.run('camera.frame', { view: 'side' })).rejects.toMatchObject({ code: 'struct.view.not-found' });
    } finally {
      detach();
    }
  });

  it('frames a node; resets', async () => {
    const canvas = attach();
    try {
      await p.run('camera.frame', { target: `@${one.polymer}` });
      expect(Vec3.magnitude(canvas.camera.getSnapshot().target)).toBeGreaterThan(1);
      expect((await p.run('camera.reset')).changed).toBe(true);
      expect(Vec3.magnitude(canvas.camera.getSnapshot().target)).toBe(0);
    } finally {
      detach();
    }
  });

  it('frames as v5 by default: a single atom and a small ligand at v5’s focus (r + 4 Å, at least 1), the scene as its reset', async () => {
    expect(p.plugin.config.camera.framePadding).toBe(0);
    const canvas = attach();
    const reader = p.plugin.targets as unknown as { resolveLoci(t: string): { loci: Map<string, Loci> } };
    const view = () => canvas.camera.getSnapshot();
    try {
      for (const target of ['A:12.CA', 'ligand']) {
        // v5: the engine's focus with its own defaults
        canvas.camera.setState({ ...Home });
        p.engine.managers.camera.focusLoci([...reader.resolveLoci(target).loci.values()], { durationMs: 0 });
        const v5 = view();
        canvas.camera.setState({ ...Home });
        expect((await p.run('camera.frame', { target })).changed).toBe(true);
        const framed = view();
        expect(Vec3.distance(framed.target, v5.target)).toBeLessThan(1e-6);
        expect(Vec3.distance(framed.position, v5.position)).toBeLessThan(1e-6);
      }
      // the whole scene: v5's reset, nothing added
      canvas.camera.setState({ ...Home, position: Vec3.create(5, 5, 60) });
      await p.run('camera.frame');
      const framed = view();
      canvas.camera.setState({ ...Home, position: Vec3.create(5, 5, 60) });
      p.engine.managers.camera.reset(undefined, 0);
      expect(Vec3.distance(framed.position, view().position)).toBeLessThan(1e-6);
    } finally {
      detach();
    }
  });

  it('`config.camera.framePadding` adds r × padding on top of v5’s margin, on the canvas and headless alike', async () => {
    await p.dispose();
    p = await sceneTestPlugin({ config: { camera: { framePadding: 0.5 } } });
    one = await load1cbs(p.engine);
    const padding = 0.5;
    const reader = p.plugin.targets as unknown as { resolveLoci(t: string): { loci: Map<string, Loci> } };
    const sphere = frameSphere(frameSpheres(p.engine, [...reader.resolveLoci('ligand').loci.values()]))!;
    // headless: the pending camera framed at v5's radius plus the padding
    await p.run('camera.frame', { target: 'ligand' });
    const headless = (await p.run<CameraState>('camera.snapshot')).data!.radius;
    expect(headless).toBeCloseTo(Math.max(sphere.radius + 4 + sphere.radius * padding, 1), 4);
    const canvas = attach();
    // how far the camera stands back: a radius's distance on this frame (the stand-in's camera keeps its radius under
    // its own `radiusMax`, so the distance is what tells)
    const away = () => {
      const c = canvas.camera.getSnapshot();
      return Vec3.distance(c.position, c.target);
    };
    const near = (a: number, b: number) => expect(Math.abs(a - b) / b).toBeLessThan(0.01);
    try {
      await p.run('camera.frame', { target: 'ligand' });
      near(away(), canvas.camera.getTargetDistance(headless));
      // a command's own is used instead of it, 0 too
      await p.run('camera.frame', { target: 'ligand', padding: 0 });
      near(away(), canvas.camera.getTargetDistance(sphere.radius + 4));
      // the scene: the visible sphere the canvas resolves its reset on, padded
      expect((await p.run('camera.frame')).changed).toBe(true);
      const visible = (canvas.canvas3d as unknown as { boundingSphereVisible: { radius: number } })
        .boundingSphereVisible;
      near(away(), canvas.camera.getTargetDistance(visible.radius * (1 + padding)));
    } finally {
      detach();
    }
  });

  it('`padding` of one frame: more room, or closer with nothing more cut away; on the canvas and headless alike', async () => {
    const camera = async () => (await p.run<CameraState>('camera.snapshot')).data!;
    const away = ({ position, target }: CameraState) => Math.hypot(...position.map((x, i) => x - target[i]));
    const frames = async (target?: string) => {
      const seen: CameraState[] = [];
      for (const padding of [undefined, 0.5, -0.5]) {
        await p.run('camera.frame', {
          durationMs: 0,
          ...(target === undefined ? {} : { target }),
          ...(padding === undefined ? {} : { padding }),
        });
        seen.push(await camera());
      }
      return seen;
    };
    const check = async () => {
      // an atom's frame is nearly all margin: closer is closer for it too
      for (const target of ['A:12.CA', 'ligand', undefined]) {
        const [plain, wide, close] = await frames(target);
        expect(away(wide)).toBeGreaterThan(away(plain));
        // (the stand-in's own reset of the whole scene goes to a place of its own: its padded frames are compared)
        const [to, ratio] = target ? [plain, 0.5] : [wide, 0.5 / 1.5];
        expect(away(close) / away(to)).toBeCloseTo(ratio, 2);
        expect(close.target).toEqual(plain.target);
        expect(close.radius).toBeCloseTo(plain.radius, 4);
      }
    };
    await check();
    attach();
    try {
      await check();
      // in the middle of what it frames there is nothing to see
      await expect(p.run('camera.frame', { padding: -1 })).rejects.toThrow();
    } finally {
      detach();
    }
  });

  it('a moved structure is framed where it is: a target in it, padded or not, with a view and headless', async () => {
    const camera = async () => (await p.run<CameraState>('camera.snapshot')).data!;
    const frame = async (args: object) => {
      await p.run('camera.frame', { durationMs: 0, ...args });
      return Vec3.create(...(await camera()).target);
    };
    const target = 'ligand';
    const before = await frame({ target });
    const all = await frame({});
    const by = Vec3.create(200, -40, 15);
    await p.run('structure.transform', { structure: one.structure, matrix: Mat4.fromTranslation(Mat4(), by) });
    const moved = (from: Vec3) => Vec3.add(Vec3(), from, by);
    const check = async () => {
      for (const padding of [undefined, 0.5, -0.5])
        expect(Vec3.distance(await frame({ target, padding }), moved(before))).toBeLessThan(0.01);
    };
    await check();
    expect(Vec3.distance(await frame({}), moved(all))).toBeLessThan(0.01);
    attach();
    try {
      await check();
    } finally {
      detach();
    }
  });

  it('sets the projection as desired state; a snapshot reads it back; set writes it', async () => {
    const canvas = attach();
    try {
      expect((await p.run('camera.set-projection', { projection: 'orthographic' })).changed).toBe(true);
      expect((await p.run('camera.set-projection', { projection: 'orthographic' })).changed).toBe(false);
      await p.settle();
      expect(canvas.props.camera.mode).toBe('orthographic');
      const snap = (await p.run<CameraState>('camera.snapshot')).data!;
      expect(snap).toMatchObject({ projection: 'orthographic', target: [0, 0, 0] });
      expect(snap.fov).toBeCloseTo(45);
      expect((await p.run('camera.set', { camera: { target: [1, 2, 3] } })).changed).toBe(true);
      expect((await p.run<CameraState>('camera.snapshot')).data!.target).toEqual([1, 2, 3]);
      expect((await p.run('camera.set', { camera: { target: [1, 2, 3] } })).changed).toBe(false);
    } finally {
      detach();
    }
  });
});

describe('the camera without a view, or on nothing', () => {
  it('a run headless is blocked with its code', async () => {
    await expect(p.run('camera.reset')).rejects.toMatchObject({ code: 'struct.view.none', run: 'blocked' });
  });

  it('`camera.frame` headless frames the pending camera on what is loaded, away from the origin', async () => {
    const structure = p.engine.state.data.cells.get(one.structure)!.obj!.data as {
      boundary: { sphere: { center: Vec3 } };
    };
    const center = structure.boundary.sphere.center;
    // 1CBS sits away from the origin: the default camera does not look at it
    expect(Vec3.magnitude(center)).toBeGreaterThan(10);
    const r = await p.run('camera.frame');
    expect(r.changed).toBe(true);
    const framed = (await p.run<CameraState>('camera.snapshot')).data!;
    expect(Vec3.distance(Vec3.create(...framed.target), center)).toBeLessThan(1e-3);
    expect(Vec3.distance(Vec3.create(...framed.position), center)).toBeGreaterThan(framed.radius);
    expect((await p.run('camera.frame')).changed).toBe(false);
  });

  it('a target that selects nothing is not-found', async () => {
    attach();
    try {
      await expect(
        p.run('camera.frame', { target: '(sel.atom.atom-groups :residue-test (= atom.label_comp_id XXX))' }),
      ).rejects.toMatchObject({ code: 'struct.target.not-found' });
    } finally {
      detach();
    }
  });
});

describe('the camera model (plugin › Canvas › Camera)', () => {
  it('a camera move eases in and out by default: every move a command makes passes `cubic-in-out`', async () => {
    const canvas = attach();
    try {
      await p.run('camera.frame', { target: 'ligand' });
      await p.run('camera.reset');
      await p.run('camera.orient');
      await p.run('camera.set', { camera: { target: [3, 2, 1] }, durationMs: 100 });
      await p.run('camera.back');
      expect(canvas.moves.length).toBeGreaterThanOrEqual(5);
      for (const m of canvas.moves) expect(m.easing).toBe('cubic-in-out');
      expect(canvas.moves[0].durationMs).toBe(250);
      expect(p.plugin.config.camera.transition).toEqual({ durationMs: 250, easing: 'cubic-in-out' });
    } finally {
      detach();
    }
  });

  it('mirrors the engine camera per view; each finished move joins the history, Back steps it', async () => {
    const canvas = attach();
    try {
      const model = p.models.camera;
      await p.run('camera.set', { camera: { target: [1, 0, 0] } });
      expect(model.view('main').value.target).toEqual([1, 0, 0]);
      await p.run('camera.set', { camera: { target: [2, 0, 0] } });
      expect(model.history('main').value.map((c) => c.target[0])).toEqual([0, 1]);
      await p.run('camera.back');
      expect(model.history().value.map((c) => c.target[0])).toEqual([0]);
      expect(canvas.camera.getSnapshot().target[0]).toBe(1);
      expect(model.view().value.target[0]).toBe(1);
    } finally {
      detach();
    }
  });
});

/** A view the loop draws: the stand-in canvas with Canvas3D's deferred reset, its frames stepped on the manual clock. */
async function onLoop() {
  const standIn = standInCanvasHost(undefined, { deferredReset: true });
  await p.plugin.attachCanvas(standIn.host);
  const { clock, loop } = (p.plugin as unknown as { host: { clock: ManualClock; loop: EngineLoop } }).host;
  const cam = standIn.canvas3d.camera;
  const at = () => Vec3.clone(cam.state.position);
  // a frame, and the next one the loop asks for while the canvas has work (after the frame's tick)
  const step = async (ms: number) => {
    clock.step(ms);
    await loop.lastTick;
  };
  const drain = async () => {
    for (let i = 0; i < 100 && clock.pendingFrames > 0; i++) await step(16);
  };
  /** Distances from `from` sampled each 50 ms over the duration and a frame more, and whether it was moving. */
  const sample = async (from: Vec3, ms: number) => {
    const out: { d: number; moving: boolean }[] = [];
    for (let t = 0; t <= ms + 50; t += 50) {
      await step(50);
      out.push({ d: Vec3.distance(at(), from), moving: cam.transition.inTransition });
    }
    return out;
  };
  return { standIn, cam, at, step, drain, sample, clock };
}

describe('the camera on a view the loop draws (a reset resolved at the next frame, as Canvas3D does)', () => {
  it('after an idle gap, Reset then Orient each run a transition over the configured duration; each finished move is remembered, Back steps them', async () => {
    const { cam, at, step, drain, clock } = await onLoop();
    expect((await p.run('camera.set', { camera: { position: [80, 0, 0], target: [0, 0, 0] } })).changed).toBe(true);
    await drain();
    const start = at();
    const { durationMs } = p.plugin.config.camera.transition;
    const history = () => p.models.camera.history().value.map((c) => c.position.map(Math.round));
    const ends: Vec3[] = [];
    for (const id of ['camera.reset', 'camera.orient']) {
      // the canvas idle for seconds: no frame asked for, the clock moves on
      expect(clock.pendingFrames).toBe(0);
      clock.step(5000);
      const from = at();
      expect((await p.run(id)).changed).toBe(true);
      // sampled across the duration: away from where it was, short of where it goes, until the duration is over
      const samples: { d: number; moving: boolean }[] = [];
      for (let t = 0; t <= durationMs + 50; t += 50) {
        await step(50);
        samples.push({ d: Vec3.distance(at(), from), moving: cam.transition.inTransition });
      }
      const to = at();
      const total = Vec3.distance(to, from);
      expect(total).toBeGreaterThan(1);
      const during = samples.filter((x) => x.moving);
      expect(during.length).toBeGreaterThanOrEqual(Math.floor(durationMs / 50) - 1);
      for (let i = 1; i < during.length; i++) {
        expect(during[i].d).toBeGreaterThan(during[i - 1].d);
        expect(during[i].d).toBeLessThan(total);
      }
      expect(samples.at(-1)!.moving).toBe(false);
      ends.push(to);
    }
    // each move remembered at the commit that resolved it: the camera before Reset, then the one before Orient
    expect(history().slice(-2)).toEqual([[...start].map(Math.round), [...ends[0]].map(Math.round)]);
    expect((await p.run('camera.back')).changed).toBe(true);
    await drain();
    expect(Vec3.distance(at(), ends[0])).toBeLessThan(1e-3);
    expect((await p.run('camera.back')).changed).toBe(true);
    await drain();
    expect(Vec3.distance(at(), start)).toBeLessThan(1e-3);
  });

  it('a reset where the camera already is: "already there", nothing remembered; on an empty scene, nothing at all', async () => {
    const { standIn, at, drain } = await onLoop();
    const history = () => p.models.camera.history().value.length;
    await p.run('camera.set', { camera: { position: [80, 0, 0], target: [0, 0, 0] } });
    await drain();
    expect((await p.run('camera.reset')).changed).toBe(true);
    await drain();
    const n = history();
    const reset = at();
    const again = await p.run('camera.reset');
    expect(again.changed).toBe(false);
    expect(again.message).toBe('The camera is already there');
    await drain();
    expect(history()).toBe(n);
    expect(Vec3.distance(at(), reset)).toBeLessThan(1e-6);
    // nothing visible: Canvas3D's reset goes nowhere
    await p.run('camera.set', { camera: { position: [0, 80, 0], target: [0, 0, 0] } });
    await drain();
    standIn.visible.radius = 0;
    const away = at();
    const m = history();
    expect((await p.run('camera.reset')).changed).toBe(false);
    await drain();
    expect(history()).toBe(m);
    expect(Vec3.distance(at(), away)).toBeLessThan(1e-6);
  });

  it('a command right after `camera.set`, before the frame that makes it, starts from what was set', async () => {
    const { at, drain, cam } = await onLoop();
    const history = () => p.models.camera.history().value.map((c) => c.position.map(Math.round));
    await p.run('camera.set', { camera: { position: [80, 0, 0], target: [0, 0, 0] } });
    await drain();
    const side = (id: string, args: Record<string, unknown>) => async () => {
      const n = history().length;
      await p.run('camera.set', { camera: { position: [0, 80, 0], target: [0, 0, 0], up: [0, 0, 1] }, durationMs: 0 });
      expect((await p.run(id, args)).changed).toBe(true);
      await drain();
      // seen from the side that was set, both moves remembered
      const dir = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), at(), cam.state.target));
      expect([...dir].map((x) => Math.round(x)).map(Math.abs)).toEqual([0, 1, 0]);
      expect(history().length).toBe(n + 2);
      expect(history().at(-1)).toEqual([0, 80, 0]);
      await p.run('camera.set', { camera: { position: [80, 0, 0], target: [0, 0, 0], up: [0, 1, 0] } });
      await drain();
    };
    await side('camera.reset', {})();
    await side('camera.frame', {})();
    await side('camera.frame', { target: 'ligand' })();
    // read before its frame too
    await p.run('camera.set', { camera: { position: [0, 0, 70], target: [0, 0, 0] } });
    const read = await p.run<CameraState>('camera.snapshot');
    expect((read.data as CameraState).position).toEqual([0, 0, 70]);
  });

  it('a step added right after `camera.set` holds what was set', async () => {
    await p.dispose();
    p = await sceneTestPlugin({ features: [...sceneFeatures(), Snapshots] });
    one = await load1cbs(p.engine);
    const { at, drain } = await onLoop();
    await p.run('camera.set', { camera: { position: [0, 80, 0], target: [0, 0, 0] } });
    await p.run('snapshot.add', { title: 'Side', include: ['scene', 'camera'] });
    const [{ key }] = p.models.snapshots.steps.value;
    await p.run('camera.set', { camera: { position: [80, 0, 0], target: [0, 0, 0] } });
    await drain();
    await p.run('snapshot.apply', { key });
    await drain();
    expect(at()[1]).toBeCloseTo(80, 3);
  });

  it('a view detached before its move resolved: a move on the next view attached is remembered', async () => {
    await onLoop();
    await p.run('camera.set', { camera: { position: [80, 0, 0], target: [0, 0, 0] } });
    // no frame: the move never resolves on this view
    p.plugin.detachCanvas();
    const next = await onLoop();
    await next.drain();
    const n = p.models.camera.history().value.length;
    const before = next.at();
    expect((await p.run('camera.set', { camera: { position: [0, 80, 0], target: [0, 0, 0] } })).changed).toBe(true);
    await next.drain();
    const h = p.models.camera.history().value;
    expect(h.length).toBe(n + 1);
    expect(Vec3.distance(Vec3.create(...(h.at(-1)!.position as [number, number, number])), before)).toBeLessThan(1e-6);
  });

  it("a snapshot's camera eases in over the step's transition after an idle gap (Play's steps)", async () => {
    await p.dispose();
    p = await sceneTestPlugin({ features: [...sceneFeatures(), Snapshots] });
    one = await load1cbs(p.engine);
    const { at, drain, sample, clock } = await onLoop();
    await p.run('camera.set', { camera: { position: [80, 0, 0], target: [0, 0, 0] } });
    await drain();
    const add = await p.run<{ key: string }>('snapshot.add', { title: 'Side', include: ['scene', 'camera'] });
    const key = (add.data as { key: string } | undefined)?.key ?? 'side';
    await p.run('camera.set', { camera: { position: [0, 80, 0], target: [0, 0, 0] } });
    await drain();
    clock.step(5000);
    const from = at();
    await p.run('snapshot.apply', { key });
    const ms = p.models.snapshots.steps.value.find((s) => s.key === key)?.cameraMs ?? 250;
    const samples = await sample(from, ms);
    const total = Vec3.distance(at(), from);
    expect(total).toBeGreaterThan(1);
    const during = samples.filter((x) => x.moving);
    expect(during.length).toBeGreaterThanOrEqual(Math.floor(ms / 50) - 1);
    for (let i = 1; i < during.length; i++) expect(during[i].d).toBeGreaterThan(during[i - 1].d);
    expect(during[0].d).toBeLessThan(total);
  });
});

describe('the camera headless: a pending camera', () => {
  it('`camera.set` with no view writes the model; a snapshot reads it; set again is already so', async () => {
    expect((await p.run('camera.set', { camera: { target: [4, 5, 6], fov: 30 } })).changed).toBe(true);
    expect(p.models.camera.view().value).toMatchObject({ target: [4, 5, 6] });
    expect(p.models.camera.view().value.fov).toBeCloseTo(30);
    expect((await p.run<CameraState>('camera.snapshot')).data).toMatchObject({ target: [4, 5, 6] });
    expect((await p.run('camera.set', { camera: { target: [4, 5, 6] } })).changed).toBe(false);
  });
});

describe('the camera history is bounded', () => {
  it('keeps `config.camera.historySize` moves', async () => {
    await p.dispose();
    p = await sceneTestPlugin({ config: { camera: { historySize: 2 } } });
    one = await load1cbs(p.engine);
    attach();
    try {
      for (const x of [1, 2, 3, 4]) await p.run('camera.set', { camera: { target: [x, 0, 0] } });
      expect(p.models.camera.history().value.map((c) => c.target[0])).toEqual([2, 3]);
    } finally {
      detach();
    }
  });
});

describe('camera.set checks its camera (a file, a link, a session are untrusted)', () => {
  it('vectors three finite numbers, scalars finite, a known projection; else invalid before the engine sees it', async () => {
    const run = (camera: unknown) => p.plugin.commands.run('camera.set', { camera } as never);
    const before = JSON.stringify(p.models.camera.view('main').value);
    for (const [camera, message] of [
      [{ position: [0, 0, 1], up: [0, 1, 'x'] }, "The camera's up is not three numbers"],
      [{ target: [0, Number.NaN, 0] }, "The camera's target is not three numbers"],
      [{ position: [0, 0] }, "The camera's position is not three numbers"],
      [{ fov: Number.POSITIVE_INFINITY }, "The camera's fov is not a number"],
      [{ projection: 'fisheye' }, 'An unknown projection'],
      ['nope', 'Not a camera'],
    ] as const) {
      const r = await run(camera);
      expect(r, message).toMatchObject({ ok: false, code: 'invalid' });
      expect(JSON.stringify(r)).toContain(message);
    }
    expect(JSON.stringify(p.models.camera.view('main').value)).toBe(before);
    expect((await run({ position: [0, 50, 0], projection: 'orthographic' })).ok).toBe(true);
  });
});

describe('`camera.perPixel`', () => {
  it('how long a pixel is as drawn: told by a frame that changed it, none without a view or its context', async () => {
    const perPixel = p.plugin.models.camera.perPixel();
    expect(perPixel.value).toBeUndefined();
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    const { camera, didDraw } = standIn.canvas3d as unknown as { camera: Camera; didDraw: { next(v: number): void } };
    let frame = 0;
    const drawn = () => (didDraw.next(++frame), perPixel.value!);
    camera.setState({ position: Vec3.create(0, 0, 100), target: Vec3.create(0, 0, 0) }, 0);
    const at = drawn();
    // the height the camera sees at its target over the frame's (the stand-in's, 128 px)
    expect(at).toBeCloseTo((2 * Math.tan(camera.state.fov / 2) * 100) / 128, 9);
    const seen: unknown[] = [];
    const sub = perPixel.subscribe((v) => seen.push(v));
    // turned about its target: nothing told, whatever the rounding
    for (let i = 1; i < 20; i++) {
      camera.setState({ position: Vec3.create(100 * Math.sin(i / 3), 0, 100 * Math.cos(i / 3)) }, 0);
      drawn();
    }
    expect(seen).toEqual([at]);
    camera.setState({ position: Vec3.create(0, 0, 50) }, 0);
    expect(drawn()).toBeCloseTo(at / 2, 9);
    // a move by a command, the model told before its frame
    await p.run('camera.set', { camera: { position: [0, 0, 25] }, durationMs: 0 });
    expect(drawn()).toBeCloseTo(at / 4, 9);
    // the view shown at half its size: a CSS pixel of it is half as many of the canvas's
    Object.assign(standIn.canvas3d, { shownScale: 0.5 });
    expect(drawn()).toBeCloseTo(at / 8, 9);
    Object.assign(standIn.canvas3d, { shownScale: 1 });
    camera.setState({ position: Vec3.create(0, 0, 50) }, 0);
    (standIn.context as unknown as { contextLost: { next(v: number): void } }).contextLost.next(0);
    expect(perPixel.value).toBeUndefined();
    expect(drawn()).toBeCloseTo(at / 2, 9);
    await p.plugin.detachCanvas();
    expect(perPixel.value).toBeUndefined();
    sub.unsubscribe();
  });
});
