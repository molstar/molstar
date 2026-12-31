/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { until } from '@molstar/test-harness/wait';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Scheduler } from '@molstar/core/task';
import { getVertexArenas } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { TargetBatchTimes } from '@molstar/graphics/repr/particles/representation/target/target-batches';
import { writeParticlePack } from '@molstar/model/formats/particles/pack';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParticleTargetRepresentationParams } from '@molstar/graphics/repr/particles/representation/target/common';
import { ParticleTargetRepresentationProvider } from '@molstar/graphics/repr/particles/representation/target/representation';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { ParticlePackProvider } from '@molstar/engine/state/formats/particles/pack';
import { setSubtreeVisibility } from '@molstar/engine/behavior/static/state';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { drawSettled } from './level-change.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 128;
/** the targets a side of the grid: some a turn each, more where a store's room for them is what is told */
const Side = 10;
const ManySide = 16;
/** The first turns of an update that last a frame each, a time at most (`drawWhile`) */
const HeldTurns = 6;
const HeldMs = 1000;

/** A grid of targets in a plane, a particle of each: one missing is a hole, making them all takes several turns */
function createList(side = Side): ParticleList {
  const n = side * side;
  const mapping = new Map<number, ParticleTarget>();
  for (let id = 1; id <= n; ++id) {
    const count = 400;
    const positions = Float32Array.from({ length: count * 3 }, (_, k) => 12 * Math.sin(k * 12.9898 + id));
    const sites = { count, positions, radii: new Float32Array(count).fill(1.7) };
    mapping.set(id, { kind: 'sites', sites, center: Vec3() });
  }
  return {
    label: 'switch',
    count: n,
    targets: Int32Array.from({ length: n }, (_, i) => i + 1),
    targetMapping: mapping,
    targetInfo: new Map(Array.from({ length: n }, (_, i) => [i + 1, { name: `${i + 1}` }])),
    coordinates: Float32Array.from({ length: n * 3 }, (_, k) => {
      const i = Math.floor(k / 3);
      return 30 * [i % side, Math.floor(i / side), 0][k % 3];
    }),
  } as unknown as ParticleList;
}

/** The least of the targets' cells' shares of pixels not background in `image` */
function getLeastCovered(image: Float32Array, background: number, cells: readonly number[][]) {
  return Math.min(...cells.map((c) => c.filter((p) => Math.abs(image[p] - background) > 0.02).length / c.length));
}

type Plugin = Awaited<ReturnType<typeof createWebGPUPlugin>>;
/** `tiled`: the pack's particles ordered by tile, its spheres the page store's and its surfaces not (`pageStore` auto) */
type Pack = { tiled?: boolean; pageStore?: 'on' | 'auto' };

// The quick lane has what an update replaced and when it is returned (`target-batches.test.ts`).
describe.skipIf(!WebGPU.module)('a list switched to another representation', { tags: ['medium'] }, () => {
  const { turnMs, retiredMs } = TargetBatchTimes;
  let plugin: Plugin;
  const errors: string[] = [];

  beforeAll(async () => {
    const spec = DefaultPluginSpec();
    // its own context: a test counts the surfaces held to none, which files before may leave some of
    plugin = await createWebGPUPlugin(
      { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
      { width: Size, height: Size },
      { own: true },
    );
    await plugin.init();
    const { device } = plugin.canvas3d!.graphics as unknown as { device: GPUDevice };
    device.addEventListener('uncapturederror', (e) => errors.push((e as GPUUncapturedErrorEvent).error.message));
  });
  afterAll(() => plugin?.dispose());

  beforeEach(() => {
    errors.length = 0;
    // a turn a target: frames all through the update; nothing returned by a time waited
    TargetBatchTimes.turnMs = 0;
    TargetBatchTimes.retiredMs = 0;
    if (typeof ImageData !== 'undefined') return;
    // what a frame is read into
    const data = class {
      constructor(
        readonly data: Uint8ClampedArray,
        readonly width: number,
        readonly height: number,
      ) {}
    };
    vi.stubGlobal('ImageData', data);
  });
  afterEach(async () => {
    TargetBatchTimes.turnMs = turnMs;
    TargetBatchTimes.retiredMs = retiredMs;
    for (const ref of plugin.state.data.tree.children.get(plugin.state.data.tree.root.ref).toArray()) {
      await plugin.build().delete(ref).commit();
    }
    await drawSettled(plugin.canvas3d!, 1);
  });

  const typeOf = (type: string, pageStore: Pack['pageStore']) => ({
    name: 'target',
    params: { structure: { type, quality: 'low', tryUseGpu: true }, pageStore: pageStore ?? 'auto' },
  });

  async function load({ tiled }: Pack) {
    const pack = writeParticlePack(createList(), tiled ? { tiles: 64 } : {});
    const data = await plugin.builders.data.rawData({ data: pack, label: 'pack' });
    return (await ParticlePackProvider.parse(plugin, data)).list;
  }
  type ListRef = Awaited<ReturnType<typeof load>>;
  const add = (list: ListRef, type: string, pageStore: Pack['pageStore']) =>
    plugin
      .build()
      .to(list)
      .apply(ParticlesRepresentation3D, { type: typeOf(type, pageStore) } as never)
      .commit();
  type ReprRef = Awaited<ReturnType<typeof add>>;
  const show = (reprs: ReprRef[], type: string, pageStore: Pack['pageStore']) => {
    const b = plugin.build();
    for (const repr of reprs) {
      b.to(repr).update((o: any) => {
        o.type = typeOf(type, pageStore);
      });
    }
    return b.commit();
  };

  /** Blocks of pixels covered whole in all of `images`: of copies in view */
  function getCells(images: Float32Array[], least: number) {
    const cells: number[][] = [];
    const block = 4;
    for (let y = 0; y < Size; y += block) {
      for (let x = 0; x < Size; x += block) {
        const c = Array.from({ length: block * block }, (_, k) => (y + Math.floor(k / block)) * Size + x + (k % block));
        if (images.every((image) => c.every((p) => Math.abs(image[p] - image[0]) > 0.02))) cells.push(c);
      }
    }
    expect(cells.length).toBeGreaterThan(least);
    return cells;
  }

  /**
   * `f` called after each frame drawn while `update` runs; a failure of it thrown. The first turns of the update last a
   * frame each: all of an update of spheres takes 100 ms, as one frame may where others use the GPU too
   */
  async function drawWhile(update: Promise<unknown>, f: (image: Float32Array) => void) {
    let done = false;
    const ended = update.finally(() => (done = true));
    ended.catch(() => {});
    let held: (() => void)[] = [];
    let turns = 0;
    const { immediatePromise } = Scheduler;
    const turn = vi.spyOn(Scheduler, 'immediatePromise').mockImplementation(() => {
      if (++turns > HeldTurns) return immediatePromise();
      // (not for good: a frame may wait for what takes turns itself)
      return new Promise((r) => {
        held.push(r);
        setTimeout(r, HeldMs);
      });
    });
    try {
      while (!done) {
        f(await drawSettled(plugin.canvas3d!, 1));
        const last = held;
        held = [];
        for (const go of last) go();
      }
      await ended;
    } finally {
      turn.mockRestore();
    }
  }

  const getSurfaces = () =>
    getVertexArenas(plugin.canvas3d!.graphics!.compute!).reduce((sum, arena) => sum + arena.surfaces, 0);

  const cases: [string, Pack, string, string][] = [
    ['surfaces to spheres', {}, 'gaussian-surface', 'spacefill'],
    ['spheres to surfaces', {}, 'spacefill', 'gaussian-surface'],
    ['Gaussian surfaces to molecular ones', {}, 'gaussian-surface', 'molecular-surface'],
    ['molecular surfaces to blobs', {}, 'molecular-surface', 'blob-surface'],
    ['spheres of the page store to surfaces not of it', { tiled: true }, 'spacefill', 'gaussian-surface'],
    ['surfaces to spheres of the page store', { tiled: true }, 'gaussian-surface', 'spacefill'],
    ['spheres to surfaces, both of the page store', { pageStore: 'on' }, 'spacefill', 'gaussian-surface'],
    ['surfaces to spheres, both of the page store', { pageStore: 'on' }, 'gaussian-surface', 'spacefill'],
  ];
  it.each(cases)('%s: every copy drawn in each frame between', async (_, pack, from, to) => {
    const canvas = plugin.canvas3d!;
    const list = await load(pack);
    // the programs of both compiled: a first frame of an object draws none till they are
    const repr = await add(list, to, pack.pageStore);
    canvas.requestCameraReset({ durationMs: 0 });
    const last = await drawSettled(canvas, 6);
    await show([repr], from, pack.pageStore);
    // (39 of 100 sparse copies at least)
    const cells = getCells([await drawSettled(canvas, 6), last], 25);

    const before = [...canvas.getRenderObjects()];
    let between = 0;
    let least = 1;
    const watch = (image: Float32Array) => {
      if (before.every((o) => canvas.getRenderObjects().includes(o))) between += 1;
      least = Math.min(least, getLeastCovered(image, image[0], cells));
    };
    await drawWhile(show([repr], to, pack.pageStore), watch);
    for (let k = 0; k < 6; ++k) watch(await drawSettled(canvas, 1));
    expect(before.some((o) => canvas.getRenderObjects().includes(o))).toBe(false);
    expect(between).toBeGreaterThan(to === 'spacefill' && (pack.tiled || pack.pageStore) ? 0 : 2);
    expect(least).toBeGreaterThan(0.3);
    expect(errors).toEqual([]);
    // what was replaced returned
    if (to === 'spacefill') {
      await until(() => getSurfaces() === 0, { message: 'surfaces not returned' });
    }
  });

  it('a page store given more targets than it has room for: every copy drawn in each frame between', async () => {
    const canvas = plugin.canvas3d!;
    const all = createList(ManySide);
    // a list of pages whose targets come to be known with them, as it grows: no catalog to make room by
    const first = 20;
    const part = (n: number): ParticleList =>
      ({
        ...all,
        targetInfo: new Map([...all.targetInfo!].slice(0, n)),
        targetMapping: new Map([...all.targetMapping!].slice(0, n)),
        customProperties: new CustomProperties(),
        _propertyData: Object.create(null),
      }) as ParticleList;
    const pageOf = (a: number, b: number) => ({
      start: a,
      list: Particle.subset(
        part(all.count),
        Int32Array.from({ length: b - a }, (_, i) => a + i),
      ),
    });
    const pages = [pageOf(0, first)];
    const few = ParticleSlots.create(part(first), all.count, pages);
    const more = ParticleSlots.create(part(all.count), all.count, [...pages, pageOf(first, all.count)], few);
    const provider = ParticleTargetRepresentationProvider;
    const repr = provider.factory(
      {
        webgl: undefined,
        graphics: canvas.graphics,
        colorThemeRegistry: plugin.representation.particles.themes.colorThemeRegistry,
        sizeThemeRegistry: plugin.representation.particles.themes.sizeThemeRegistry,
      } as never,
      provider.getParams as never,
    );
    const props = PD.getDefaultValues(ParticleTargetRepresentationParams);
    const structure = { ...props.structure, type: 'gaussian-surface', quality: 'low', tryUseGpu: true };
    const update = (list: ParticleList) =>
      plugin.runTask(repr.createOrUpdate({ ...props, pageStore: 'on', structure } as never, list));
    try {
      await update(few);
      canvas.add(repr);
      canvas.requestCameraReset({ durationMs: 0 });
      const before = await drawSettled(canvas, 6);
      // the view kept as the scene grows: the copies at the same pixels
      canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
      const objects = [...canvas.getRenderObjects()];
      const cells = getCells([before], 15);
      let frames = 0;
      let least = 1;
      const watch = (image: Float32Array) => {
        frames += 1;
        least = Math.min(least, getLeastCovered(image, image[0], cells));
      };
      await drawWhile(update(more), watch);
      expect(frames).toBeGreaterThan(2);
      canvas.add(repr);
      for (let k = 0; k < 6; ++k) watch(await drawSettled(canvas, 1));
      expect(least).toBeGreaterThan(0.3);
      expect(objects.some((o) => canvas.getRenderObjects().includes(o))).toBe(false);
      expect(errors).toEqual([]);
    } finally {
      canvas.setProps({ camera: { ...canvas.props.camera, manualReset: false } });
      canvas.remove(repr);
      await drawSettled(canvas, 1);
      repr.destroy();
    }
  });

  it('keeps the surfaces of a list switched with another till both are done and its new objects are drawn', async () => {
    const canvas = plugin.canvas3d!;
    const list = await load({});
    const reprs = [await add(list, 'gaussian-surface', 'auto'), await add(list, 'gaussian-surface', 'auto')];
    canvas.requestCameraReset({ durationMs: 0 });
    await drawSettled(canvas, 4);
    const [first] = canvas.getRenderObjects();
    // finer ones may still be made: never fewer than in the frame before
    let last = getSurfaces();
    let frames = 0;
    let returned = 0;
    await drawWhile(show(reprs, 'spacefill', 'auto'), () => {
      if (!canvas.getRenderObjects().includes(first)) return;
      frames += 1;
      const surfaces = getSurfaces();
      returned += Math.max(0, last - surfaces);
      last = surfaces;
    });
    expect(frames).toBeGreaterThan(2);
    expect(returned).toBe(0);
    expect(errors).toEqual([]);
  });

  it('hides what is drawn while the list is made otherwise, and what is made', async () => {
    const canvas = plugin.canvas3d!;
    const list = await load({});
    const repr = await add(list, 'gaussian-surface', 'auto');
    canvas.requestCameraReset({ durationMs: 0 });
    await drawSettled(canvas, 4);
    const [before] = canvas.getRenderObjects();
    let done = false;
    let after = 0;
    let shown = 0;
    const update = show([repr], 'spacefill', 'auto').finally(() => (done = true));
    // hidden part way by turns of the event loop, one a target at least (`turnMs`), not by frames: a slow GPU's first one
    // may last as long as the update
    let hidden = false;
    const hide = (async () => {
      for (let turn = 0; turn < 20; ++turn) await new Promise((r) => setImmediate(r));
      expect(done).toBe(false);
      setSubtreeVisibility(plugin.state.data, repr.ref, true);
      hidden = true;
    })();
    await drawWhile(update, () => {
      if (!hidden) return;
      after += 1;
      if (before.state.visible) shown += 1;
    });
    await hide;
    expect(after).toBeGreaterThan(0);
    expect(shown).toBe(0);
    await drawSettled(canvas, 1);
    expect(canvas.getRenderObjects().map((o) => [o.type, o.state.visible])).toEqual([['spheres', false]]);
  });
});
