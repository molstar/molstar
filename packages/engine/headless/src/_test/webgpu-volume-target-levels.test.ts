/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Quat, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type GraphicsRenderObject, getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { ParticleTargetRepresentationProvider } from '@molstar/graphics/repr/particles/representation/target/representation';
import { VolumeTargetSlots } from '@molstar/graphics/repr/particles/representation/target/volume';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleSites, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { type Grid, Volume } from '@molstar/model/model/volume';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { differing, getHeldSurfaces, getSurfaceCount } from './particle-target-scene.js';
import { stepClock } from './step-clock.js';

const Size = 128;
const N = 48;
const Spacing = 2;

/** An ellipsoid with a hollow of N³ points, `Spacing` apart, its longest axis along `axis` */
function createVolume(axis: number): Volume {
  const space = Tensor.Space([N, N, N], [2, 1, 0], Float32Array);
  const data = space.create();
  const c = (N - 1) / 2;
  for (let k = 0; k < N; k++) {
    for (let j = 0; j < N; j++) {
      for (let i = 0; i < N; i++) {
        const [u, v, w] = [i - c, j - c, k - c].map((d, a) => d / (a === axis ? 20 : 13));
        const hollow = Math.hypot(i - c, j - c - 9, k - c) / 6;
        space.set(data, i, j, k, 1.5 - Math.hypot(u, v, w) - 0.8 * Math.max(0, 1 - hollow));
      }
    }
  }
  return {
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.fromScaling(Mat4(), Vec3.create(Spacing, Spacing, Spacing)) },
      cells: Tensor.create(space, data),
      stats: { min: -1, max: 1.5, mean: 0, sigma: 0.5 },
    } satisfies Grid,
    instances: [{ transform: Mat4.identity() }],
    sourceData: { kind: 'test', name: 'test', data: {} } as never,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

function createSites(): ParticleSites {
  const positions = Float32Array.from({ length: 300 }, (_, i) => ((i * 7919) % 61) - 30);
  return { count: 100, positions, radii: new Float32Array(100).fill(4) };
}

/** The pixels not of the white background: near a surface may be at the corner, what a scene's `covered` goes by */
const covered = (image: number[]) => {
  let n = 0;
  for (let i = 0; i < image.length; i += 4) if (Math.min(image[i], image[i + 1], image[i + 2]) < 250) n += 1;
  return n;
};

/** The pixels of `image` that are neither `a`'s nor `b`'s: none of an image some copies of which are drawn as in each */
const ofNeither = (image: number[], a: number[], b: number[]) => {
  const isApart = (i: number, of: number[]) => [0, 1, 2].some((c) => Math.abs(image[i + c] - of[i + c]) > 12);
  let n = 0;
  for (let i = 0; i < image.length; i += 4) if (isApart(i, a) && isApart(i, b)) n += 1;
  return n;
};

/** frames a view settles in, at most */
const SettleFrames = 60;

const Side = 6;
const Step = 110;
/** `Side`² copies in a plane, of `targets` in turn, each turned otherwise */
function createCopies(targets: readonly ParticleTarget[]) {
  const count = Side * Side;
  const coordinates = new Float32Array(count * 3);
  const rotations = new Float32Array(count * 4);
  for (let i = 0; i < count; ++i) {
    coordinates.set([((i % Side) - (Side - 1) / 2) * Step, (Math.floor(i / Side) - (Side - 1) / 2) * Step, 0], i * 3);
    Quat.toArray(Quat.setAxisAngle(Quat(), Vec3.create(0, 0, 1), i), rotations, i * 4);
  }
  return Particle.create({
    coordinates,
    rotations,
    targets: Int32Array.from({ length: count }, (_, i) => i % targets.length),
    targetMapping: new Map(targets.map((t, i) => [i, t])),
  });
}

const ctx = {
  colorThemeRegistry: ColorTheme.createRegistry(),
  sizeThemeRegistry: SizeTheme.createRegistry(),
} as never;

/** what a view is of: how far (Å) from the copies' plane, above which copy; `middle` clear of the octahedron's band */
const Views = { far: [2000, undefined], middle: [600, undefined], near: [90, 14] } as const;
type View = keyof typeof Views;

async function createScene(targets: readonly ParticleTarget[], own = false) {
  const plugin = await createWebGPUPlugin(undefined, { width: Size, height: Size }, { own });
  const canvas = plugin.canvas3d!;
  // (another once a lost one is restored)
  const getGraphics = () => canvas.graphics;
  canvas.setProps({
    camera: { ...canvas.props.camera, mode: 'perspective', manualReset: true },
    // no spread of the copies' levels: by their placement, which the page store has its own of
    renderer: { ...canvas.props.renderer, backgroundColor: 0xffffff as never, levelSpread: 0 },
    cameraFog: { name: 'off', params: {} },
  });
  const list = createCopies(targets);
  const defaults = PD.getDefaultValues(ParticleTargetRepresentationProvider.getParams(ctx, list));

  // the worker's files share its context: what is drawn here let go with the scene, not left in its arenas
  const held = await getHeldSurfaces(plugin);
  const live = new Set<{ destroy(): void }>();
  const dispose = async () => {
    canvas.clear();
    for (const repr of live) repr.destroy();
    const left = await getHeldSurfaces(plugin);
    plugin.dispose();
    await clock.stop();
    expect(left, 'surfaces left').toBe(held);
  };

  const clock = stepClock();
  let time = now();
  const drawFrame = () => {
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
  };
  /** the work of a frame done, and time passed to the next */
  const next = async () => {
    await getGraphics().resources.pending.whenReady();
    await clock.pass(16);
  };
  const frames = async (n: number) => {
    for (let k = 0; k < n; ++k) {
      drawFrame();
      await next();
    }
  };
  /** the view drawn as the canvas asks for frames, till it asks for none: what the view wants made and drawn */
  const settle = async () => {
    drawFrame();
    let drew = true;
    const sub = canvas.didDraw.subscribe(() => (drew = true));
    // (a level made in a turn after the frame: two without a draw)
    for (let k = 0, still = 0; still < 2; ++k) {
      if (k === SettleFrames) throw new Error(`the view not at rest after ${SettleFrames} frames`);
      await next();
      drew = false;
      canvas.commit(true);
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      still = drew ? 0 : still + 1;
    }
    sub.unsubscribe();
  };

  const add = async (volume: object, props: object = {}) => {
    const repr = ParticleTargetRepresentationProvider.factory(ctx, ParticleTargetRepresentationProvider.getParams);
    repr.setGraphics?.(getGraphics());
    const getProps = (v: object, others: object = {}) =>
      ({
        ...defaults,
        ...props,
        ...others,
        volume: { ...defaults.volume, isoValue: Volume.IsoValue.absolute(0.5), ...v },
      }) as never;
    await repr.createOrUpdate(getProps(volume), list).run();
    canvas.add(repr);
    live.add(repr);
    const objects = () => repr.renderObjects as GraphicsRenderObject[];
    return {
      repr,
      objects,
      /** the levels of the objects' members */
      levels: () =>
        objects()
          .flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o) : [o]))
          .map((o) => (o.values as { lodLevels: { ref: { value: LodLevelsValue } } }).lodLevels.ref.value),
      surfaces: () => getSurfaceCount(objects()),
      update: (v: object, others?: object) => repr.createOrUpdate(getProps(v, others), list).run(),
      /** the canvas' picture after `n` frames */
      async frame(n = 1) {
        await frames(n);
        const { drawTarget } = plugin.renderer.canvas3dContext!.passes.draw;
        return Array.from(await getGraphics().readRenderTarget(drawTarget, 0, 0, Size, Size));
      },
      async image(view: View) {
        const [distance, copy] = Views[view];
        const target = Vec3();
        if (copy !== undefined) Vec3.fromArray(target, list.coordinates as Float32Array, copy * 3);
        canvas.camera.setState({
          target,
          position: Vec3.add(Vec3(), target, Vec3.create(0, 0, distance)),
          up: Vec3.create(0, 1, 0),
          radius: 400,
          radiusMax: 400,
        });
        await settle();
        const { drawTarget } = plugin.renderer.canvas3dContext!.passes.draw;
        return Array.from(await getGraphics().readRenderTarget(drawTarget, 0, 0, Size, Size));
      },
      remove() {
        canvas.remove(repr);
        canvas.commit(true);
        repr.destroy();
        live.delete(repr);
      },
    };
  };
  return {
    plugin,
    add,
    errors: () => (getGraphics() as { takeErrors?: () => string[] }).takeErrors?.() ?? [],
    dispose,
  };
}

const volumeTargets = () => [0, 1].map((a): ParticleTarget => ({ kind: 'volume', volume: createVolume(a) }));

describe.skipIf(!WebGPU.module)("volumes' isosurfaces as particle targets on WebGPU", () => {
  it('have levels made as a view comes near, an octahedron far away', async () => {
    const { plugin, add, errors, dispose } = await createScene(volumeTargets());
    try {
      const fine = await add({ lodTolerance: 0 });
      const views: View[] = ['far', 'middle', 'near'];
      const expected = new Map<View, number[]>();
      for (const view of views) expected.set(view, await fine.image(view));
      fine.remove();

      const leveled = await add({});
      expect(leveled.objects().map((o) => o.type)).toEqual(['texture-mesh']);
      for (const levels of leveled.levels()) expect(levels.length).toBe(VolumeTargetSlots + 1);
      const far = await leveled.image('far');
      // the octahedron alone, no grid made
      expect(leveled.surfaces()).toBe(1);
      expect(covered(far)).toBeGreaterThan(100);
      // along one of its axes, as here, an octahedron of a ball's area covers 1.15 times as much as the ball
      expect(covered(far) / covered(expected.get('far')!)).toBeGreaterThan(0.95);
      expect(covered(far) / covered(expected.get('far')!)).toBeLessThan(1.3);

      const middle = await leveled.image('middle');
      const made = leveled.surfaces();
      expect(made).toBeGreaterThan(1);
      expect(covered(middle) / covered(expected.get('middle')!)).toBeGreaterThan(0.95);
      expect(covered(middle) / covered(expected.get('middle')!)).toBeLessThan(1.1);

      const near = await leveled.image('near');
      expect(leveled.surfaces()).toBeGreaterThan(made);
      expect(differing(near, expected.get('near')!)).toBeLessThan(covered(near) * 0.05);
      expect(errors()).toEqual([]);
      leveled.remove();
    } finally {
      await dispose();
    }
  }, 60_000);

  it(
    'are drawn alike on the page store and made on the CPU',
    { tags: ['medium'] },
    async () => {
      const { plugin, add, errors, dispose } = await createScene(volumeTargets());
      try {
        const views: View[] = ['far', 'middle', 'near'];
        const images: number[][][] = [];
        const kinds: string[][] = [];
        for (const [volume, props] of [
          [{}, {}],
          [{}, { pageStore: 'on' }],
          [{ tryUseGpu: false }, {}],
          [{ tryUseGpu: false }, { pageStore: 'on' }],
        ]) {
          const drawn = await add(volume, props);
          const own: number[][] = [];
          for (const view of views) own.push(await drawn.image(view));
          images.push(own);
          kinds.push([...new Set(drawn.objects().map((o) => o.type))]);
          drawn.remove();
        }
        expect(kinds).toEqual([['texture-mesh'], ['texture-mesh'], ['mesh'], ['mesh']]);
        for (let i = 1; i < images.length; ++i) {
          views.forEach((view, v) => {
            const share = differing(images[i][v], images[0][v]) / covered(images[0][v]);
            expect([i, view, share < 0.08, share]).toEqual([i, view, true, share]);
          });
        }
        expect(errors()).toEqual([]);
      } finally {
        await dispose();
      }
    },
    120_000,
  );

  it(
    'are merged with the surfaces of structures, as many levels each, none less of the volumes',
    { tags: ['medium'] },
    async () => {
      const alone = await createScene(volumeTargets());
      const ranges = (levels: LodLevelsValue) => levels.map(([start, end]) => [start, end]);
      const expected: number[][][] = [];
      try {
        expected.push(...(await alone.add({})).levels().map(ranges));
        expect(expected.length).toBe(2);
      } finally {
        await alone.dispose();
      }
      const sites: ParticleTarget = { kind: 'sites', sites: createSites(), center: Vec3() };
      const { plugin, add, errors, dispose } = await createScene([...volumeTargets(), sites]);
      try {
        let offStore: number[] | undefined;
        for (const [type, quality, pageStore] of [
          ['gaussian-surface', 'auto', 'auto'],
          ['gaussian-surface', 'low', 'auto'],
          // of two grids
          ['blob-surface', 'low', 'auto'],
          ['blob-surface', 'low', 'on'],
        ]) {
          const drawn = await add({}, { pageStore, structure: { ...structureProps(), type, quality } });
          const image = await drawn.image('middle');
          expect(covered(image)).toBeGreaterThan(300);
          // one object, or two where the quality is of the structures' alone (their sides drawn)
          expect(new Set(drawn.objects().map((o) => o.type))).toEqual(new Set(['texture-mesh']));
          if (pageStore === 'on') {
            expect(differing(image, offStore!)).toBeLessThan(covered(image) * 0.08);
          } else {
            const levels = drawn.levels();
            expect(levels.map((l) => l.length)).toEqual([0, 1, 2].map(() => VolumeTargetSlots + 1));
            expect(levels.slice(0, 2).map(ranges)).toEqual(expected);
            await drawn.image('near');
            expect(drawn.surfaces()).toBeGreaterThan(1);
          }
          offStore = image;
          drawn.remove();
        }
        expect(errors()).toEqual([]);
      } finally {
        await dispose();
      }
    },
    120_000,
  );

  it.each(['auto', 'on'])(
    'are made again for another iso value, the page store %s',
    { tags: ['medium'] },
    async (pageStore) => {
      const { plugin, add, errors, dispose } = await createScene(volumeTargets());
      try {
        const isoValue = Volume.IsoValue.absolute(0.8);
        const fresh = await add({ isoValue }, { pageStore });
        const expected = [await fresh.image('middle'), await fresh.image('near')];
        fresh.remove();
        const moved = await add({}, { pageStore });
        const before = await moved.image('near');
        expect(differing(before, expected[1])).toBeGreaterThan(covered(before) * 0.05);
        await moved.update({ isoValue });
        // as it was till it is as it is to be, no octahedron between
        for (let k = 0; k < 8; ++k) {
          const image = await moved.frame();
          // (one volume's copies maybe before the other's)
          const share = ofNeither(image, before, expected[1]) / covered(expected[1]);
          expect([k, share < 0.05, share]).toEqual([k, true, share]);
        }
        const after = [await moved.image('middle'), await moved.image('near')];
        after.forEach((image, i) => expect(differing(image, expected[i])).toBeLessThan(covered(image) * 0.01));
        expect(errors()).toEqual([]);
        moved.remove();
      } finally {
        await dispose();
      }
    },
    120_000,
  );

  it(
    'are drawn on as what else is drawn of them changes, and the surfaces of structures, on the page store',
    { tags: ['medium'] },
    async () => {
      const sites: ParticleTarget = { kind: 'sites', sites: createSites(), center: Vec3() };
      const { add, errors, dispose } = await createScene([...volumeTargets(), sites]);
      try {
        const surfaces = (resolution: number) => ({
          ...structureProps(),
          type: 'gaussian-surface',
          quality: 'custom',
          resolution,
        });
        // an opacity: the same surfaces, by other uniforms; a resolution: the structures' others
        for (const change of [{ alpha: 0.5 }, { structure: surfaces(3) }]) {
          const props = { pageStore: 'on', structure: surfaces(1) };
          const fresh = await add({}, { ...props, ...change });
          const expected = await fresh.image('near');
          fresh.remove();
          const moved = await add({}, props);
          const before = await moved.image('near');
          expect(differing(before, expected)).toBeGreaterThan(covered(before) * 0.02);
          await moved.update({}, change);
          for (let k = 0; k < 8; ++k) {
            const share = ofNeither(await moved.frame(), before, expected) / covered(expected);
            expect([Object.keys(change), k, share < 0.05, share]).toEqual([Object.keys(change), k, true, share]);
          }
          expect(differing(await moved.image('near'), expected)).toBeLessThan(covered(expected) * 0.01);
          moved.remove();
        }
        expect(errors()).toEqual([]);
      } finally {
        await dispose();
      }
    },
    120_000,
  );

  it('let the values and grids on the GPU go with their volumes, made again where still asked for', async () => {
    const targets = volumeTargets();
    const { plugin, add, errors, dispose } = await createScene(targets);
    try {
      const drawn = await add({});
      const before = await drawn.image('middle');
      const count = () => (plugin.canvas3d!.graphics.stats.resourceCounts as { storageBuffer: number }).storageBuffer;
      const made = count();
      for (const target of targets) if (target.kind === 'volume') target.volume.customProperties.dispose();
      await new Promise((resolve) => setTimeout(resolve, 0));
      // each its values and two coarser grids of them
      expect(made - count()).toBe(targets.length * 3);
      // nothing drawn is of them; another iso value's surfaces are
      expect(differing(await drawn.image('middle'), before)).toBe(0);
      await drawn.update({ isoValue: Volume.IsoValue.absolute(0.8) });
      expect(covered(await drawn.image('middle'))).toBeGreaterThan(300);
      expect(drawn.surfaces()).toBeGreaterThan(1);
      expect(errors()).toEqual([]);
    } finally {
      await dispose();
    }
  }, 60_000);

  it(
    'are drawn by the page store after a lost context is restored, nothing of the lost one',
    { tags: ['medium'] },
    async () => {
      const { plugin, add, errors, dispose } = await createScene(volumeTargets(), true);
      try {
        const drawn = await add({ tryUseGpu: true }, { pageStore: 'on' });
        const octahedra = await getHeldSurfaces(plugin);
        const before = covered(await drawn.image('near'));
        const made = await getHeldSurfaces(plugin);
        expect(made).toBeGreaterThan(octahedra);
        const context = plugin.renderer.canvas3dContext!;
        const lost = new Promise<void>((resolve) => context.contextLost!.subscribe(() => resolve()));
        expect(context.release!()).toBe(true);
        await lost;
        expect(await context.restore!()).toBe(true);
        expect(covered(await drawn.image('near'))).toBe(before);
        expect(await getHeldSurfaces(plugin)).toBe(made);
        // the surfaces before drawn till the new ones are: of this context
        await drawn.update({ tryUseGpu: true, isoValue: Volume.IsoValue.absolute(0.4) });
        for (let k = 0; k < 6; ++k) expect(covered(await drawn.frame()), `frame ${k}`).toBeGreaterThan(0.8 * before);
        expect(errors()).toEqual([]);
      } finally {
        await dispose();
      }
    },
    120_000,
  );

  it(
    'are drawn as dots on the page store as off it',
    { tags: ['medium'] },
    async () => {
      const { plugin, add, errors, dispose } = await createScene(volumeTargets());
      try {
        const views: View[] = ['far', 'middle', 'near'];
        const images: number[][][] = [];
        // 4 pixels: no level changes within a copy in these views (there the store goes by the copy's center)
        for (const [pageStore, lodPixelSize] of [
          ['auto', 0],
          ['auto', 4],
          ['on', 4],
        ]) {
          const drawn = await add({ type: 'dot', sizeFactor: 1 }, { pageStore, lodPixelSize });
          expect([...new Set(drawn.objects().map((o) => o.type))]).toEqual(['spheres']);
          const own: number[][] = [];
          for (const view of views) own.push(await drawn.image(view));
          images.push(own);
          // the coarsest level: every 343rd dot of so few (`getVolumeDotStrideStep`)
          if (lodPixelSize) {
            for (const levels of drawn.levels()) {
              const counts = levels.map((l) => l[2] / 6);
              expect(counts[counts.length - 1]).toBe(Math.ceil(counts[0] / 343));
            }
          }
          drawn.remove();
        }
        const [all, leveled, stored] = images;
        views.forEach((_, v) => {
          expect(covered(leveled[v]) / covered(all[v])).toBeGreaterThan(0.7);
          expect(covered(leveled[v]) / covered(all[v])).toBeLessThan(1.3);
          expect(differing(stored[v], leveled[v])).toBeLessThan(covered(leveled[v]) * 0.05);
        });
        expect(errors()).toEqual([]);
      } finally {
        await dispose();
      }
    },
    120_000,
  );
});

function structureProps() {
  const list = createCopies([{ kind: 'sites', sites: createSites() }]);
  return PD.getDefaultValues(ParticleTargetRepresentationProvider.getParams(ctx, list)).structure;
}
