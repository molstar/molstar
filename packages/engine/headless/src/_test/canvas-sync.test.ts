/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createRequire } from 'node:module';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { now } from '@molstar/core/util/now';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { cameraProject } from '@molstar/graphics/canvas3d/camera/util';
import type { Canvas3DFrame } from '@molstar/graphics/canvas3d/frame-events';
import type { ViewPlan } from '@molstar/graphics/canvas3d/passes/draw';
import { getUnsupportedReasons } from '@molstar/graphics/canvas3d/passes/supported-props';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import type { ExternalModules } from '@molstar/engine-headless/screenshot';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ValueCell } from '@molstar/core/util/value-cell';
import { WebGPU } from './webgpu-module.js';

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  if (!glModule(1, 1)) glModule = undefined;
} catch {
  glModule = undefined;
}

/** a block of 5 × 5 × 5 carbons 1.5 Å apart about the origin: solid as spacefill, 3 Å from its center to a face */
const BlockPdb = `${Array.from({ length: 125 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const [x, y, z] = [(i % 5) - 2, (Math.floor(i / 5) % 5) - 2, Math.floor(i / 25) - 2].map((v) => v * 1.5);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  return `ATOM  ${serial}  C   ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;

type Backend = 'webgl' | 'webgpu';
const Backends: [Backend, ExternalModules | undefined][] = [
  ['webgl', glModule ? { gl: glModule } : undefined],
  ['webgpu', WebGPU.module ? { webgpu: WebGPU.module } : undefined],
];

/** A host driving the canvas's loop: ticks with `manualDraw`, draws with `renderView` */
async function setup(backend: Backend, modules: ExternalModules) {
  const plugin = await HeadlessPluginContext.create(
    modules,
    DefaultPluginSpec(),
    { width: Size, height: Size },
    { backend },
  );
  // Node has no `ImageData`; the setup restores stubbed globals after the file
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
  const data = await plugin.builders.data.rawData({ data: BlockPdb, label: 'block' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const repr = await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
  const canvas = plugin.canvas3d!;
  canvas.setProps((p) => ({
    multiSample: { ...p.multiSample, mode: 'off' },
    cameraFog: { name: 'off', params: {} },
  }));
  let time = now();
  const tick = () => canvas.tick((time += 16) as now.Timestamp, { isSynchronous: true, manualDraw: true });
  /**
   * ticks and draws until the canvas wants no more frames (programs compiled, the scene committed, reads such as the
   * Hi-Z levels' arrived): by time, not frames, as a software adapter (CI's lavapipe) answers reads late
   */
  const settle = async () => {
    const start = performance.now();
    for (let i = 0; performance.now() - start < 10_000; ++i) {
      tick();
      canvas.renderView({ isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      if (!canvas.wantsFrames) return i;
      await new Promise((r) => setTimeout(r, 5));
    }
    throw new Error('the canvas kept wanting frames for 10 s');
  };
  canvas.requestCameraReset({ durationMs: 0 });
  await settle();
  return { plugin, canvas, repr: repr.cell!.obj!.data.repr, tick, settle };
}

/** The default frame composed of the draw pass's parts, as a host would (`renderView`'s `plan`) */
const plan: ViewPlan = (b, view, props, draw) => {
  const spec = draw.planFrame(view, props);
  const target = draw.planScene(b, view, spec, props);
  draw.planHelpers(b, view, spec, target);
  const image = draw.planOutput(b, view, spec, props);
  draw.planAfterChain(b, view, image);
  draw.presentMarking(b, view, spec, props, image);
};

/** the events of the frames drawn while `f` runs, copied (the payload is valid in the callback only) */
async function recordFrames(canvas: Canvas3D, f: () => unknown) {
  const events: { event: 'started' | 'drawn'; kind: string; frameId: number; views: number; products: boolean }[] = [];
  const record = (event: 'started' | 'drawn') => (frame: Canvas3DFrame) =>
    events.push({
      event,
      kind: frame.kind,
      frameId: frame.frameId,
      views: frame.views.length,
      products: !!frame.products,
    });
  const subs = [canvas.frameStarted.subscribe(record('started')), canvas.frameDrawn.subscribe(record('drawn'))];
  try {
    await f();
  } finally {
    for (const s of subs) s.unsubscribe();
  }
  return events;
}

for (const [backend, modules] of Backends) {
  // WebGL with the native `gl` (the medium lane's GL job)
  const tags = backend === 'webgl' ? ['medium'] : [];
  describe.skipIf(!modules)(`a host driving the canvas on ${backend}`, { tags }, () => {
    let ctx: Awaited<ReturnType<typeof setup>>;
    beforeAll(async () => {
      ctx = await setup(backend, modules!);
    }, 60_000);
    afterAll(() => ctx?.plugin.dispose());

    it('is idle under manualDraw once nothing is due, and wants frames again on a request', async () => {
      const { canvas, tick, settle } = ctx;
      await settle();
      tick();
      expect(canvas.wantsFrames).toBe(false);
      expect(canvas.isIdle).toBe(true);
      const woken = vi.fn();
      const sub = canvas.wake.subscribe(woken);
      canvas.requestDraw();
      sub.unsubscribe();
      expect(woken).toHaveBeenCalledTimes(1);
      expect(canvas.wantsFrames).toBe(true);
      tick();
      expect(canvas.isIdle).toBe(false);
      expect(canvas.renderView()).toBe(true);
      // nothing due: no frame
      expect(canvas.renderView()).toBe(false);
      expect(canvas.wantsFrames).toBe(false);
    });

    it("leaves a changed scene's frame to the caller under manualDraw: the tick draws none", async () => {
      const { canvas, repr, tick, settle } = ctx;
      await settle();
      canvas.remove(repr);
      canvas.add(repr);
      const events = await recordFrames(canvas, () => tick());
      expect(events).toEqual([]);
      expect(canvas.wantsFrames).toBe(true);
      const drawn = await recordFrames(canvas, () => canvas.renderView({ isSynchronous: true }));
      expect(drawn.map((e) => `${e.event} ${e.kind}`)).toEqual(['started scene', 'drawn scene']);
      await settle();
    });

    it("draws a changed scene's frame once a tick, not again as a sample added to it", async () => {
      const { canvas, repr, settle } = ctx;
      await settle();
      const { multiSample } = canvas.props;
      canvas.setProps({ multiSample: { ...multiSample, mode: 'temporal' } });
      await settle();
      canvas.remove(repr);
      canvas.add(repr);
      const events = await recordFrames(canvas, () => canvas.tick(now(), { isSynchronous: true }));
      expect(events.map((e) => `${e.event} ${e.kind}`)).toEqual(['started scene', 'drawn scene']);
      canvas.setProps({ multiSample });
      await settle();
    });

    it("runs a host's loop as the docs give it: ticking until idle, woken by `wake`", async () => {
      const { canvas, tick, settle } = ctx;
      await settle();
      // the docs' loop (host-sync.md), its animation frames a queue
      const queue: (() => void)[] = [];
      let scheduled = false;
      const schedule = () => {
        if (scheduled) return;
        scheduled = true;
        queue.push(onFrame);
      };
      let drawn = 0;
      const onFrame = () => {
        scheduled = false;
        tick();
        if (canvas.renderView({ isSynchronous: true })) drawn += 1;
        if (!canvas.isIdle) schedule();
      };
      const run = async () => {
        for (let i = 0; i < 40 && queue.length; ++i) {
          queue.shift()!();
          await canvas.graphics.resources.pending.whenReady();
        }
        expect(queue).toEqual([]);
      };
      const sub = canvas.wake.subscribe(schedule);
      try {
        schedule();
        await run();
        expect(canvas.isIdle).toBe(true);
        // asleep: a draw requested wakes it, its frame drawn, asleep again
        drawn = 0;
        canvas.requestDraw();
        expect(queue.length).toBe(1);
        await run();
        expect(drawn).toBe(1);
        expect(canvas.isIdle).toBe(true);
      } finally {
        sub.unsubscribe();
      }
    });

    it('tells the frames drawn: started before, drawn after with the products, one view', async () => {
      const { canvas, tick, settle } = ctx;
      await settle();
      const camera = canvas.camera;
      let view: { viewport: number[]; projection: Mat4; near: number; far: number } | undefined;
      const sub = canvas.frameDrawn.subscribe((frame) => {
        const v = frame.views[0];
        view = {
          viewport: [v.viewport.x, v.viewport.y, v.viewport.width, v.viewport.height],
          projection: Mat4.clone(v.projection),
          near: v.near,
          far: v.far,
        };
      });
      const events = await recordFrames(canvas, () => {
        canvas.requestDraw();
        tick();
        canvas.renderView();
        canvas.renderView({ force: true });
      });
      sub.unsubscribe();
      expect(events.map((e) => `${e.event} ${e.kind} ${e.views} ${e.products}`)).toEqual([
        'started scene 1 false',
        'drawn scene 1 true',
        'started scene 1 false',
        'drawn scene 1 true',
      ]);
      expect(events[1].frameId).toBe(events[0].frameId);
      expect(events[2].frameId).toBe(events[0].frameId + 1);
      expect(view!.viewport).toEqual([0, 0, Size, Size]);
      expect(Mat4.areEqual(view!.projection, camera.projection, 1e-6)).toBe(true);
      expect([view!.near, view!.far]).toEqual([camera.near, camera.far]);
    });

    it('reports temporal multi-sampling accumulating: frames wanted until its samples are in', async () => {
      const { canvas, tick, settle } = ctx;
      canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: 'temporal', sampleLevel: 2 } }));
      try {
        await settle();
        canvas.requestDraw();
        const progress: number[] = [];
        for (let i = 0; i < 20; ++i) {
          tick();
          canvas.renderView();
          const a = canvas.accumulation;
          if (!a) break;
          expect(a.total).toBe(4);
          progress.push(a.done);
          expect(canvas.wantsFrames).toBe(true);
        }
        expect(progress.length).toBeGreaterThan(0);
        expect([...progress].sort((a, b) => a - b)).toEqual(progress);
        expect(canvas.accumulation).toBeUndefined();
        await settle();
      } finally {
        canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: 'off' } }));
        await settle();
      }
    });

    it("is idle under a host's frames with temporal multi-sampling or illumination on: they accumulate nothing", async () => {
      const { plugin, canvas, tick, settle } = ctx;
      const illumination = !getUnsupportedReasons(canvas.graphics, [], plugin.canvas3dPasses).illumination;
      const cases: Parameters<Canvas3D['setProps']>[0][] = [
        (p) => ({ multiSample: { ...p.multiSample, mode: 'temporal', sampleLevel: 2 } }),
        ...(illumination ? [(p: Canvas3D['props']) => ({ illumination: { ...p.illumination, enabled: true } })] : []),
      ];
      for (const props of cases) {
        canvas.setProps(props);
        try {
          // drawn while illumination compiles: no more frames wanted for that alone
          canvas.requestDraw();
          tick();
          if (canvas.renderView({ isSynchronous: true, plan })) expect(canvas.wantsFrames).toBe(false);
          // what settles asks for a frame, as any pending work
          await canvas.graphics.resources.pending.whenReady();
          canvas.requestDraw();
          let drawn = false;
          for (let i = 0; i < 40 && !drawn; ++i) {
            tick();
            drawn = canvas.renderView({ isSynchronous: true, plan });
            await canvas.graphics.resources.pending.whenReady();
            if (!drawn) await new Promise((r) => setTimeout(r, 1));
          }
          expect(drawn).toBe(true);
          tick();
          expect(canvas.wantsFrames).toBe(false);
          expect(canvas.renderView({ isSynchronous: true, plan })).toBe(false);
        } finally {
          canvas.setProps((p) => ({
            multiSample: { ...p.multiSample, mode: 'off' },
            illumination: { ...p.illumination, enabled: false },
          }));
          await settle();
        }
      }
    });

    it("wakes when a host's frame after an idle manualDraw tick leaves work to do", async () => {
      const { canvas, tick, settle } = ctx;
      canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: 'temporal', sampleLevel: 2 } }));
      try {
        await settle();
        tick();
        expect(canvas.isIdle).toBe(true);
        expect(canvas.accumulation).toBeUndefined();
        const woken = vi.fn();
        const sub = canvas.wake.subscribe(woken);
        try {
          // a forced frame restarts the samples: the next ticks have them to add
          expect(canvas.renderView({ force: true, isSynchronous: true })).toBe(true);
        } finally {
          sub.unsubscribe();
        }
        expect(canvas.accumulation).toBeDefined();
        expect(canvas.wantsFrames).toBe(true);
        expect(woken).toHaveBeenCalledTimes(1);
        expect(canvas.isIdle).toBe(false);
      } finally {
        canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: 'off' } }));
        await settle();
      }
    });

    it('reports no accumulation once illumination has converged', async (test) => {
      const { plugin, canvas, tick, settle } = ctx;
      if (getUnsupportedReasons(canvas.graphics, [], plugin.canvas3dPasses).illumination) test.skip();
      // 2^2 iterations
      canvas.setProps((p) => ({ illumination: { ...p.illumination, enabled: true, maxIterations: 2 } }));
      try {
        canvas.requestDraw();
        const totals = new Set<number>();
        const start = performance.now();
        while (performance.now() - start < 10_000) {
          tick();
          canvas.renderView({ isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          const a = canvas.accumulation;
          if (a) {
            totals.add(a.total);
            expect(a.done).toBeLessThan(a.total);
          }
          if (!canvas.wantsFrames) break;
          await new Promise((r) => setTimeout(r, 5));
        }
        expect(canvas.wantsFrames).toBe(false);
        // seen accumulating, then none once all its iterations are in
        expect([...totals]).toEqual([4]);
        expect(canvas.accumulation).toBeUndefined();
      } finally {
        canvas.setProps((p) => ({ illumination: { ...p.illumination, enabled: false, maxIterations: 5 } }));
        await settle();
      }
    });

    it('settles with illumination on and nothing in the scene', async (test) => {
      const { plugin, canvas, repr, settle } = ctx;
      if (getUnsupportedReasons(canvas.graphics, [], plugin.canvas3dPasses).illumination) test.skip();
      canvas.remove(repr);
      canvas.commit(true);
      canvas.setProps((p) => ({ illumination: { ...p.illumination, enabled: true } }));
      try {
        await settle();
        expect(canvas.wantsFrames).toBe(false);
      } finally {
        canvas.setProps((p) => ({ illumination: { ...p.illumination, enabled: false } }));
        canvas.add(repr);
        canvas.commit(true);
        await settle();
      }
    });

    it('draws with fixed clip planes as given, and fits them again when cleared', async () => {
      const { canvas, settle } = ctx;
      const camera = canvas.camera;
      expect(() => camera.setFixedClip({ near: 2, far: 1 })).toThrow(/near < far/);
      const fitted = [camera.near, camera.far];
      try {
        camera.setFixedClip({ near: 1, far: 500 });
        const planes: number[][] = [];
        const sub = canvas.frameDrawn.subscribe((frame) => planes.push([frame.views[0].near, frame.views[0].far]));
        await settle();
        sub.unsubscribe();
        expect(planes.at(-1)).toEqual([1, 500]);
      } finally {
        camera.setFixedClip(undefined);
        await settle();
      }
      expect([camera.near, camera.far]).toEqual(fitted);
    });

    it('draws a value written by `update` in `frameStarted` in that frame, and forces no frame after the last', async () => {
      const { canvas, repr, settle } = ctx;
      await settle();
      // the canvas's own loop (not `manualDraw`), on its clock
      let time = now() + 10_000;
      const loopTick = () => canvas.tick((time += 16) as now.Timestamp, { isSynchronous: true });
      const ro = repr.renderObjects[0];
      let writes = 5;
      let wrote: number | undefined;
      /** each scene frame drawn: the value written in its `frameStarted` (if any), the value its draw read */
      const frames: { wrote: number | undefined; drew: number }[] = [];
      const subs = [
        canvas.frameStarted.subscribe((frame) => {
          wrote = undefined;
          if (frame.kind !== 'scene' || writes === 0) return;
          writes -= 1;
          wrote = 0.5 + 0.05 * writes;
          ValueCell.update(ro.values.uRoughness, wrote);
          canvas.update(repr, true);
        }),
        canvas.frameDrawn.subscribe((frame) => {
          if (frame.kind === 'scene') frames.push({ wrote, drew: ro.values.uRoughness.ref.value });
        }),
      ];
      try {
        // the frames asked for while values are written (an animation driving them), then left to the canvas
        for (let i = 0; i < 20; ++i) {
          if (writes > 0) canvas.requestDraw();
          loopTick();
          await canvas.graphics.resources.pending.whenReady();
        }
      } finally {
        for (const s of subs) s.unsubscribe();
      }
      const last = frames.findLastIndex((f) => f.wrote !== undefined);
      expect(frames.filter((f) => f.wrote !== undefined).length).toBe(5);
      for (const f of frames) if (f.wrote !== undefined) expect(f.drew).toBe(f.wrote);
      expect(frames.length - 1 - last).toBe(0);
      await settle();
    });

    it('forces a frame for a value written in the `frameStarted` of a further sample: the accumulation restarts', async () => {
      const { canvas, repr, settle } = ctx;
      canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: 'temporal', sampleLevel: 2 } }));
      const ro = repr.renderObjects[0];
      const roughness = ro.values.uRoughness.ref.value;
      let sceneFrames = 0;
      let counting = false;
      const sub = canvas.frameStarted.subscribe((frame) => {
        if (!counting) return;
        if (frame.kind !== 'scene') return;
        sceneFrames += 1;
        // the second frame: a sample added over the first, not drawn anew
        if (sceneFrames !== 2) return;
        ValueCell.update(ro.values.uRoughness, roughness + 0.1);
        canvas.update(repr, true);
      });
      try {
        await settle();
        counting = true;
        let time = now() + 20_000;
        canvas.requestDraw();
        const done: number[] = [];
        for (let i = 0; i < 8; ++i) {
          canvas.tick((time += 16) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          done.push(canvas.accumulation?.done ?? -1);
        }
        // converged, every one of its samples (4) drawn after the write: the accumulation started again, not finished
        // over the old value
        expect(done.at(-1)).toBe(-1);
        expect(sceneFrames - 2).toBeGreaterThanOrEqual(4);
      } finally {
        sub.unsubscribe();
        ValueCell.update(ro.values.uRoughness, roughness);
        canvas.update(repr, true);
        canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: 'off' } }));
        await settle();
      }
    });

    it("tells marking's redraws over the last scene frame", async () => {
      const { canvas, repr, tick, settle } = ctx;
      // the marking pass (not the material's color marker, which draws the scene again)
      canvas.setProps((p) => ({ marking: { ...p.marking, enabled: true } }));
      const loci = { loci: repr.getAllLoci()[0], repr };
      const highlight = (action: MarkerAction) => {
        canvas.mark(loci, action);
        tick();
        canvas.renderView();
      };
      try {
        let sceneFrame = -1;
        const sub = canvas.frameDrawn.subscribe((f) => {
          if (f.kind === 'scene') sceneFrame = f.frameId;
        });
        canvas.requestDraw();
        await settle();
        // the first marking of the scene draws it whole (its objects' marking variants); then over its image
        highlight(MarkerAction.Highlight);
        await settle();
        sub.unsubscribe();
        const events = await recordFrames(canvas, () => highlight(MarkerAction.RemoveHighlight));
        expect(events.map((e) => `${e.event} ${e.kind} ${e.frameId} ${e.products}`)).toEqual([
          `started marking ${sceneFrame} false`,
          `drawn marking ${sceneFrame} true`,
        ]);
      } finally {
        canvas.mark(loci, MarkerAction.RemoveHighlight);
        canvas.setProps((p) => ({ marking: { ...p.marking, enabled: false } }));
        await settle();
      }
    });

    it('hides a label behind the molecule: its anchor deeper than the depth queried where it projects', async () => {
      const { canvas, tick, settle } = ctx;
      await settle();
      const camera = canvas.camera;
      const target = Vec3.clone(camera.target);
      const direction = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), target, camera.position));
      // before the block's front face and behind its back one (3 Å, the carbons' 1.7 Å radius over it)
      const anchors = {
        front: Vec3.scaleAndAdd(Vec3(), target, direction, -8),
        back: Vec3.scaleAndAdd(Vec3(), target, direction, 8),
      };

      // the host projects its anchors with the frame's view, as drawn
      let projected: Record<keyof typeof anchors, { point: Vec2; depth: number }> | undefined;
      const sub = canvas.frameDrawn.subscribe((frame) => {
        const v = frame.views[0];
        const project = (anchor: Vec3) => {
          const w = cameraProject(Vec4(), anchor, v.viewport, v.projectionView);
          const inView = Vec3.transformMat4(Vec3(), anchor, v.view);
          return { point: Vec2.create(w[0] / frame.pixelRatio, w[1] / frame.pixelRatio), depth: -inView[2] };
        };
        projected = { front: project(anchors.front), back: project(anchors.back) };
      });
      canvas.requestDraw();
      tick();
      canvas.renderView();
      sub.unsubscribe();

      const { front, back } = projected!;
      // both over the block's center
      expect(Vec2.distance(front.point, back.point)).toBeLessThan(1);
      const corner = Vec2.create(1, 1);
      const [depths, ids] = await Promise.all([
        canvas.queryDepth([front.point, back.point, corner]),
        canvas.queryIds([front.point, corner]),
      ]);
      const [frontSurface, backSurface, cornerDepth] = depths;
      expect(frontSurface).toBeDefined();
      expect(frontSurface).toBeCloseTo(backSurface!, 3);
      expect(cornerDepth).toBeUndefined();
      // the front surface: 3 + 1.7 Å before the target along an axis, up to 3√3 + 1.7 along a diagonal
      const targetDepth = (front.depth + back.depth) / 2;
      expect(targetDepth - frontSurface!).toBeGreaterThan(4.5);
      expect(targetDepth - frontSurface!).toBeLessThan(7.5);
      const visible = (anchor: { depth: number }, surface: number | undefined) =>
        surface === undefined || anchor.depth <= surface;
      expect(visible(front, frontSurface)).toBe(true);
      expect(visible(back, backSurface)).toBe(false);
      expect(ids[0]).toBeDefined();
      expect(ids[1]).toBeUndefined();
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    });
  });
}
