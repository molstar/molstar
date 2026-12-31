/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { until } from '@molstar/test-harness/wait';
import { Interval } from '@molstar/core/data/int/interval';
import { InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Clip } from '@molstar/core/util/clip';
import { Color } from '@molstar/core/util/color';
import { ColorNames } from '@molstar/core/util/color/names';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { cameraProject } from '@molstar/graphics/canvas3d/camera/util';
import { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { ClipGhostParams } from '@molstar/graphics/canvas3d/passes/params';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { createPosesTransform, type TransformData } from '@molstar/graphics/geo/geometry/transform-data';
import { PoseSetLimits } from '@molstar/graphics/gl/compute/pose-sets';
import { createMergedRenderObject, createRenderObject } from '@molstar/graphics/gl/render-object';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { Representation } from '@molstar/graphics/repr/representation';
import { Visual } from '@molstar/graphics/repr/visual';
import { EveryLoci } from '@molstar/model/model/loci';
import { watchPoseSets } from './pose-set-stats.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

const Size = 256;
const Columns = 8;
const Spacing = 8;
/** the particles in view, those out of it after them, and how many of these are placed */
const Seen = Columns * Columns;
const Hidden = 1000;
const Far = 400;
const Limits = { ...PoseSetLimits };
afterEach(() => void Object.assign(PoseSetLimits, Limits));

/** first particle and count of a member's copies */
type Range = readonly [number, number];

/** Two canvases of a context, objects of spheres at ranges of one list of particles in each */
async function createCanvases() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  await plugin.init();
  const canvas = plugin.canvas3d!;
  // frames by `frame` alone
  canvas.pause(true);
  const graphics = canvas.graphics as WebGPUContext;
  const getPoseSets = watchPoseSets(graphics.compute!);
  const usage = 0x10 | 0x01; // RENDER_ATTACHMENT | COPY_SRC
  const texture = graphics.device.createTexture({ size: [Size, Size], format: 'rgba8unorm', usage });
  const target = graphics.wrapTarget({ color: texture });
  canvas.setOutput(target);
  canvas.setProps({
    camera: { ...canvas.props.camera, manualReset: true },
    cameraFog: { name: 'off', params: {} },
    multiSample: { ...canvas.props.multiSample, mode: 'off' },
    marking: { ...canvas.props.marking, enabled: true },
    renderer: { ...canvas.props.renderer, colorMarker: false },
  });
  const other = Canvas3D.create(plugin.canvas3dContext!, canvas.props, {}, { effects: DefaultCanvasEffects });
  other.pause(true);

  const positions = Float32Array.from({ length: (Seen + Hidden) * 3 }, (_, k) => {
    const e = Math.floor(k / 3);
    return [e % Columns, Math.floor(e / Columns) + (e < Seen ? 0 : 1000), 0][k % 3] * Spacing;
  });
  const middle = Vec3.create(3.5, 3.5, 0);
  Vec3.scale(middle, middle, Spacing);
  const sphere = Sphere3D.create(Vec3(), 4);
  /** a plane through the middle of the particles in view, turned to `angle` */
  const clipAt = (angle: number): Clip.Props => ({
    variant: 'pixel',
    objects: [
      {
        type: 'plane',
        invert: false,
        position: middle,
        rotation: { axis: Vec3.create(0, 0, 1), angle },
        scale: Vec3.create(1, 1, 1),
        transform: Mat4.identity(),
      },
    ],
  });
  /** a sphere, `y` from each particle of the ranges, a member a range; `rasterOnly`: culled on the GPU for the raster */
  const createObject = (
    of: readonly Range[],
    y: number,
    color: Color,
    params: Partial<PD.Values<Spheres.Params>> = {},
    rasterOnly = false,
  ) => {
    const props = { ...PD.getDefaultValues(Spheres.Params), cellSize: 8, batchSize: 32, ...params };
    const setPoses = ([first, count]: Range, data?: TransformData) =>
      createPosesTransform(
        InstanceTransforms.ofPoses({ positions, count, first, center: Vec3() }),
        sphere,
        8,
        32,
        data,
        true,
      );
    const transforms = of.map((range) => setPoses(range));
    const members = transforms.map((transform) => {
      const spheres = Spheres.create(new Float32Array([0, y, 0]), new Float32Array(1), 1);
      const { locationIterator, theme } = BaseGeometry.createSimple(color, 1.8, transform);
      const values = Spheres.Utils.createValues(spheres, transform, locationIterator, theme, props);
      return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1);
    });
    const object = createMergedRenderObject(members, { gpuCulling: true, rasterOnly });
    const repr = Object.assign(Representation.fromRenderObject('spheres', object), {
      // the first three copies of each member
      mark: (_: unknown, action: MarkerAction) =>
        members
          .map((m) => Visual.mark(m, EveryLoci, action, (_l, apply) => apply(Interval.ofBounds(0, 3))))
          .some((changed) => changed),
    });
    const o = {
      ranges: of,
      repr,
      /** of other ranges, not drawn */
      place(on: Canvas3D, next: readonly Range[]) {
        expect(next.length).toBe(of.length);
        o.ranges = next;
        next.forEach((range, i) => setPoses(range, transforms[i]));
        on.update(repr);
      },
      /** with a clip plane turned to `angle`, not drawn */
      clip(on: Canvas3D, angle: number) {
        for (const m of members) BaseGeometry.updateClip(m.values, clipAt(angle));
        on.update(repr);
      },
      /** each copy's place, and what a pick there gives */
      copies: () => {
        const copies: { at: Vec3; id: string }[] = [];
        for (const [first, count] of o.ranges) {
          for (let e = first; e < first + count; ++e) {
            const at = Vec3.fromArray(Vec3(), positions, e * 3);
            at[1] += y;
            copies.push({ at, id: `${object.id} ${copies.length}` });
          }
        }
        return copies;
      },
    };
    return o;
  };

  const add = (to: Canvas3D, o: ReturnType<typeof createObject>) => {
    to.add(o.repr);
    to.commit(true);
  };
  const view = () => canvas.camera.setState(canvas.camera.getFocus(middle, 40), 0);
  let time: number = now();
  const frame = async (requested = true) => {
    if (requested) canvas.requestDraw();
    canvas.pause(false);
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    canvas.pause(true);
    await graphics.resources.pending.whenReady();
  };
  const image = () => graphics.readRenderTarget(target as never, 0, 0, Size, Size);
  const p = Vec4();
  /** what is picked at each copy of `objects`, and what is there */
  const pick = async (objects: readonly ReturnType<typeof createObject>[]) => {
    const { viewport, projectionView } = canvas.camera;
    const { pixelRatio } = graphics;
    const copies = objects.flatMap((o) => o.copies());
    const points = copies.map(({ at }) => {
      cameraProject(p, at, viewport, projectionView);
      return Vec2.create(p[0] / pixelRatio, p[1] / pixelRatio);
    });
    const ids = await canvas.queryIds(points);
    return { picked: ids.map((id) => id && `${id.objectId} ${id.instanceId}`), there: copies.map((c) => c.id) };
  };
  const ray = Ray3D.create(Vec3.add(Vec3(), middle, Vec3.create(0, 0, 100)), Vec3.create(0, 0, -1));
  /** the slots of the one set of poses, and of those in use */
  const slots = () => getPoseSets().map((s) => [s.used, s.capacity]);
  /** `o`, on the other canvas, of other ranges, much less: the set of poses made smaller, what lay after them moved */
  const shrink = async (o: ReturnType<typeof createObject>, next: readonly Range[]) => {
    const [[, capacity]] = slots();
    Object.assign(PoseSetLimits, { trimBytes: 1, trimIdleMs: 0 });
    o.place(other, next);
    other.commit(true);
    await until(() => slots()[0][1] < capacity / 2);
    Object.assign(PoseSetLimits, Limits);
  };
  return {
    canvas,
    other,
    graphics,
    passes: plugin.canvas3dContext!.passes,
    middle,
    createObject,
    clipAt,
    add,
    view,
    frame,
    image,
    pick,
    pickRay: async () => void (await canvas.asyncIdentify(ray)?.wait()),
    slots,
    shrink,
    now: () => (time += 1000) as now.Timestamp,
    dispose: () => {
      texture.destroy();
      other.dispose();
      plugin.dispose();
    },
  };
}

const countDiffer = (a: ArrayLike<number>, b: ArrayLike<number>) =>
  Array.from(a).reduce((n, v, i) => n + (v !== b[i] ? 1 : 0), 0);

// objects culled on the GPU draw what the last cull listed: a pick, marks or iterations drawn between frames cull again
// where that no longer holds, and another canvas's change leaves it as it is while a host's frame is open
describe.skipIf(!WebGPU.module)('drawn of the last cull on the GPU', { tags: ['medium'] }, () => {
  /** `o` on the other canvas and `a` and `b` on the drawn one of a common set of poses, those of `o`'s first range first */
  const createSharing = async () => {
    const canvases = await createCanvases();
    const { canvas, other, createObject, add, view, frame, slots } = canvases;
    const o = createObject(
      [
        [Seen, Far],
        [0, 4],
        [4, 4],
        [8, 12],
      ],
      -2,
      ColorNames.green,
    );
    add(other, o);
    const a = createObject(
      [
        [8, 12],
        [56, 8],
      ],
      -2,
      ColorNames.orange,
    );
    const b = createObject(
      [
        [8, 12],
        [32, 10],
      ],
      2,
      ColorNames.blue,
    );
    add(canvas, a);
    add(canvas, b);
    expect(slots().map(([used]) => used)).toEqual([Far + 38]);
    view();
    for (let i = 0; i < 6; ++i) await frame();
    return { ...canvases, o, a, b };
  };

  it('picks copies whose data another canvas moved, or changed since the last frame', async () => {
    const { canvas, other, graphics, frame, pick, slots, shrink, o, a, b, dispose } = await createSharing();
    try {
      /** each copy picked where it is, after `change`, no frame drawn since; one before it: a pick is drawn anew after a frame */
      const expectPicked = async (change?: () => unknown) => {
        await frame();
        await change?.();
        const { picked, there } = await pick([a, b]);
        expect(picked).toEqual(there);
      };
      await expectPicked();

      // the poses made again for more of the other canvas's, in a larger buffer
      const [[, capacity]] = slots();
      const rest: Range[] = [
        [20, 12],
        [4, 4],
        [8, 12],
      ];
      await expectPicked(() => {
        o.place(other, [[Seen, Far], ...rest]);
        other.commit(true);
        expect(slots()[0][1]).toBeGreaterThan(capacity);
      });
      // and for much less: those of these objects moved
      await expectPicked(() => shrink(o, [[Seen, 7], ...rest]));
      // changed itself
      await expectPicked(() =>
        a.place(canvas, [
          [8, 12],
          [48, 7],
        ]),
      );
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  }, 60_000);

  it('marks copies whose data another canvas moved since the last frame', async () => {
    const { canvas, graphics, frame, image, shrink, o, dispose } = await createSharing();
    try {
      canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      for (let i = 0; i < 4; ++i) await frame();
      const marked = Array.from(await image());
      await shrink(o, [
        [Seen, 1],
        [0, 4],
        [4, 4],
        [8, 12],
      ]);
      const kinds: string[] = [];
      canvas.frameDrawn.subscribe((f) => void kinds.push(f.kind));
      canvas.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);
      await frame(false);
      expect(countDiffer(await image(), marked)).toBeGreaterThan(1000);
      canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      await frame(false);
      // drawn alone, over the last image
      expect(kinds).toEqual(['marking', 'marking']);
      expect(countDiffer(await image(), marked)).toBe(0);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  }, 60_000);

  it.each([true, false])(
    "marks after a ray's pick as the frame did, no outline of copies its depth levels leave out: two phases %s",
    async (twoPhase) => {
      const { canvas, graphics, createObject, add, view, frame, image, pickRay, dispose } = await createCanvases();
      try {
        // one sphere before all marked copies, not marked itself: an outline behind it is drawn as a ghost
        const front = createObject([[27, 1]], 0, ColorNames.blue, { sizeFactor: 16 });
        add(canvas, { ...front, repr: Object.assign(front.repr, { mark: () => false }) });
        add(canvas, createObject([[18, 4]], 0, ColorNames.orange));
        canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
        view();
        const draw = async (gpu: boolean) => {
          canvas.setProps({ hiZ: { ...canvas.props.hiZ, gpu, twoPhase } });
          for (let i = 0; i < 4; ++i) await frame();
          return Array.from(await image());
        };
        const untested = await draw(false);
        const marked = await draw(true);
        expect(countDiffer(marked, untested)).toBeGreaterThan(100);

        const kinds: string[] = [];
        canvas.frameDrawn.subscribe((f) => void kinds.push(f.kind));
        for (const between of [undefined, pickRay]) {
          await between?.();
          for (const action of [MarkerAction.RemoveHighlight, MarkerAction.Highlight]) {
            canvas.mark({ loci: EveryLoci }, action);
            await frame(false);
          }
          expect(countDiffer(await image(), marked)).toBe(0);
        }
        expect(kinds).toEqual(['marking', 'marking', 'marking', 'marking']);
        expect(graphics.takeErrors()).toEqual([]);
      } finally {
        dispose();
      }
    },
    60_000,
  );

  it("draws a canvas whole in a host's frame in which another changes after it", async () => {
    const { canvas, other, graphics, middle, createObject, add, view, frame, image, now, slots, dispose } =
      await createCanvases();
    try {
      const o = createObject(
        [
          [0, 4],
          [4, 4],
          [8, 12],
        ],
        -2,
        ColorNames.green,
      );
      add(other, o);
      // in view near too
      const a = createObject(
        [
          [8, 12],
          [40, 8],
        ],
        0,
        ColorNames.orange,
      );
      add(canvas, a);
      // slots of the one set before its poses let go
      o.place(other, [
        [8, 1],
        [9, 1],
        [8, 12],
      ]);
      other.commit(true);
      expect(slots()).toEqual([[22, 28]]);
      const near = () => canvas.camera.setState(canvas.camera.getFocus(middle, 25), 0);
      near();
      for (let i = 0; i < 6; ++i) await frame();
      const alone = Array.from(await image());
      view();
      for (let i = 0; i < 4; ++i) await frame();
      expect(countDiffer(await image(), alone)).toBeGreaterThan(0);

      // its cull and draws recorded, then more on the other canvas than the set has room for
      const encoder = graphics.device.createCommandEncoder();
      near();
      canvas.pause(false);
      graphics.beginFrame({ encoder });
      canvas.tick(now(), { manualDraw: true });
      expect(canvas.renderView({ force: true })).toBe(true);
      o.place(other, [
        [20, 10],
        [56, 2],
        [8, 12],
      ]);
      other.commit(true);
      graphics.endFrame();
      graphics.device.queue.submit([encoder.finish()]);
      canvas.pause(true);
      const [[used, capacity], ...others] = slots();
      expect([used, others.length]).toEqual([32, 0]);
      expect(capacity).toBeGreaterThan(28);
      expect(countDiffer(await image(), alone)).toBe(0);
      // nor by the frames after it
      await frame();
      expect(countDiffer(await image(), alone)).toBe(0);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  }, 60_000);

  it("draws illumination's later iterations whole after a ray's pick or with the copies moved, and marks over them", async () => {
    const { canvas, other, graphics, passes, createObject, add, view, frame, image, pickRay, shrink, slots, dispose } =
      await createCanvases();
    try {
      const illumination = passes.illumination!;
      expect(illumination.supported).toBe(true);
      const ranges: Range[] = [
        [0, 20],
        [20, 44],
      ];
      // the poses of its first range lie before the others'
      const o = createObject([[Seen, Far], ...ranges], 0, ColorNames.green);
      add(other, o);
      // its glow is drawn in each iteration
      const a = createObject(ranges, 0, ColorNames.orange, { emissive: 0.5 } as never);
      add(canvas, a);
      expect(slots()).toEqual([[Far + Seen, Far + Seen]]);
      canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      view();
      const kinds: string[] = [];
      canvas.frameDrawn.subscribe((f) => void kinds.push(f.kind));
      const maxIterations = 2;
      /** the image once all iterations are drawn, `between` after the first */
      const iterate = async (between?: () => Promise<unknown>) => {
        illumination.resetQuality();
        kinds.length = 0;
        await frame();
        await between?.();
        for (let i = 0; i < 8; ++i) await frame(false);
        // all once, or started over once (a still view's records read back), then none more
        expect(kinds.length).toBeGreaterThanOrEqual(2 ** maxIterations);
        expect(kinds.length).toBeLessThanOrEqual(2 ** maxIterations + 1);
        return Array.from(await image());
      };
      for (const thicknessMode of ['auto', 'fixed'] as const) {
        canvas.setProps({
          userInteractionReleaseMs: 0,
          // one iteration a frame, whatever its time
          illumination: {
            ...canvas.props.illumination,
            enabled: true,
            maxIterations,
            rendersPerFrame: [1, 1],
            targetFps: 0,
            thicknessMode,
          },
        });
        for (let i = 0; i < 3; ++i) await frame();
        const plain = await iterate();
        const picked = await iterate(pickRay);
        expect(countDiffer(picked, plain), `${thicknessMode}, after a ray's pick`).toBe(0);

        // marks drawn over the image, which does not start over either
        kinds.length = 0;
        for (const action of [MarkerAction.RemoveHighlight, MarkerAction.Highlight, MarkerAction.RemoveHighlight]) {
          canvas.mark({ loci: EveryLoci }, action);
          for (let i = 0; i < 2; ++i) await frame(false);
        }
        expect(kinds).toEqual(['marking', 'marking', 'marking']);
        expect(countDiffer(await image(), plain)).toBeGreaterThan(1000);
        canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
        for (let i = 0; i < 2; ++i) await frame(false);
        expect(countDiffer(await image(), plain)).toBe(0);
      }
      const plain = await iterate();
      const moved = await iterate(() => shrink(o, [[Seen, 1], ...ranges]));
      expect(countDiffer(moved, plain), 'moved').toBe(0);

      // the glow is seen
      canvas.setProps({ postprocessing: { ...canvas.props.postprocessing, bloom: { name: 'off', params: {} } } });
      expect(countDiffer(await iterate(), plain)).toBeGreaterThan(1000);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  }, 60_000);

  it("draws an accumulation's later samples whole after a ray's pick and new marks", async () => {
    const { canvas, graphics, clipAt, createObject, add, view, frame, image, pickRay, dispose } =
      await createCanvases();
    try {
      // the upper half cut away, a ghost of it drawn
      const a = createObject(
        [
          [0, 20],
          [20, 44],
        ],
        0,
        ColorNames.orange,
        { clip: clipAt(20) } as never,
      );
      add(canvas, a);
      canvas.setProps({
        multiSample: { ...canvas.props.multiSample, mode: 'temporal', sampleLevel: 3 },
        clipGhost: { name: 'on', params: { ...PD.getDefaultValues(ClipGhostParams), alpha: 1 } },
      });
      canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      view();
      const remark = async () => {
        canvas.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);
        canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
        await frame(false);
      };
      /** the image as samples follow the first and what is drawn `between`, and what they add up to */
      const accumulate = async (...between: (() => Promise<void>)[]) => {
        await frame();
        for (const run of between) await run();
        await frame(false);
        const next = Array.from(await image());
        for (let i = 0; i < 12; ++i) await frame(false);
        return { next, all: Array.from(await image()) };
      };
      // compiled, the cull's counts read
      for (let i = 0; i < 3; ++i) await accumulate(pickRay, remark);
      const plain = await accumulate(remark);
      const picked = await accumulate(pickRay, remark);
      expect(countDiffer(picked.next, plain.next)).toBe(0);
      expect(countDiffer(picked.all, plain.all)).toBe(0);
      expect(countDiffer(plain.next, plain.all)).toBeGreaterThan(0);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  }, 60_000);

  it.each([
    ['the GPU', false],
    ["the GPU for the sphere raster, the CPU's lists drawn", true],
  ])(
    'draws and picks what a turned clip plane leaves, culled on %s',
    async (_, rasterOnly) => {
      const { canvas, graphics, clipAt, createObject, add, view, frame, image, pick, dispose } = await createCanvases();
      try {
        canvas.setProps({ renderer: { ...canvas.props.renderer, sphereRaster: 'off' } });
        const ranges: Range[] = [
          [0, 20],
          [20, 44],
        ];
        const a = createObject(ranges, 0, ColorNames.orange, { clip: clipAt(20) } as never, rasterOnly);
        add(canvas, a);
        const take = async () => ({ image: Array.from(await image()), picked: (await pick([a])).picked });
        /** the plane at `angle` culled anew: another view culled between */
        const settle = async (angle: number) => {
          a.clip(canvas, angle);
          canvas.camera.setState(canvas.camera.getFocus(Vec3.create(500, 0, 0), 30), 0);
          await frame();
          view();
          for (let i = 0; i < 4; ++i) await frame();
          return take();
        };
        const lower = await settle(20);
        const upper = await settle(200);
        const hits = [lower, upper].map(({ picked }) => picked.filter((id) => !!id).length);
        expect(Math.min(...hits)).toBeGreaterThan(20);
        expect(countDiffer(lower.image, upper.image)).toBeGreaterThan(1000);

        const kept = { upper, lower };
        for (const to of ['lower', 'upper', 'lower', 'upper'] as const) {
          const angle = to === 'lower' ? 20 : 200;
          // turned after a pick, drawn; then turned, picked with no frame since
          await pick([a]);
          a.clip(canvas, angle);
          await frame();
          const drawn = await take();
          expect(countDiffer(drawn.image, kept[to].image), `${to}, drawn`).toBe(0);
          expect(drawn.picked, `${to}, picked after its frame`).toEqual(kept[to].picked);
          const back = to === 'lower' ? 'upper' : 'lower';
          // a pick is drawn anew after a frame
          await frame();
          a.clip(canvas, angle + 180);
          expect((await pick([a])).picked, `${back}, picked before its frame`).toEqual(kept[back].picked);
        }
        expect(graphics.takeErrors()).toEqual([]);
      } finally {
        dispose();
      }
    },
    60_000,
  );
});
