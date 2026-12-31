/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import { createPagedCuller, PagedPoseWords } from '@molstar/graphics/gl/compute/paged-cull';
import { createPagedMergedCuller } from '@molstar/graphics/gl/renderable/merged-paged-culler';
import { getPagedPosesStats } from '@molstar/graphics/gl/compute/paged-poses';
import { CulledPagedFlag } from '@molstar/graphics/gl/culled-data';
import {
  ParticlePageStore,
  type StorePlacement,
} from '@molstar/graphics/repr/particles/representation/target/page-store';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { StoreNumbers } from '@molstar/graphics/repr/particles/representation/target/store-numbers';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import { compareComposed, createList, createPagedMerged, createView, readRegions } from './paged-store-scene.js';
import { drawSettled } from './level-change.js';
import {
  countDiffering,
  createSheet,
  getSheetCenter,
  isOnStore,
  readImage,
  stubImageData,
  withTargetRepr,
} from './target-sheet.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

// The page stores of a list's layers (`StoreNumbers`) and what their cullers hold once (`paged-poses.ts`): each layer
// draws its copies where they are, whatever versions of the list the others are at.

/** a repeatable sequence of integers below `n` */
function createRandom(seed: number) {
  let state = seed;
  return (n: number) => {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    return Math.floor((state / 2 ** 32) * n);
  };
}

/** the header of a front of `words` (`CulledData` of a page store) */
const createFront = (words: number) => {
  const front = new Uint32Array(words).fill(7);
  front.set([0, 1, words / 4, CulledPagedFlag]);
  return front;
};

type Centers = ReadonlyMap<number, Vec3>;
/** a list as it is at a version: its blocks by their first slot, its targets' centers */
interface Version {
  readonly blocks: ReadonlyMap<number, ParticleList>;
  readonly centers: Centers;
}

/** slots a block has at most */
const BlockSlots = 20_000;
const TargetCount = 12;

/** A layer of a list: its store and culler, kept to the versions it is given */
function createLayer(compute: ComputeContext, resources: never, accepts: (target: number) => boolean, words: number) {
  let store = new ParticlePageStore();
  let culler: ReturnType<typeof createPagedCuller> | undefined;
  let at: Version = { blocks: new Map(), centers: new Map() };
  let read: Awaited<ReturnType<typeof readRegions>> | undefined;
  const view = createView(Vec3.create(50, 50, 2000), Vec3.create(50, 50, 40), 0.2, 4000);

  function placementOf(centers: Centers): StorePlacement {
    return { centerOf: (t) => centers.get(t)!, accepts, targets: centers };
  }
  return {
    get store() {
      return store;
    },
    /** the list whole, a store and culler made for it */
    reset(next: Version) {
      this.dispose();
      const pages = [...next.blocks].map(([start, list]) => ({ start, list }));
      store = new ParticlePageStore({ numbers: StoreNumbers.forPages(pages, next.centers) });
      culler = createPagedCuller(compute, resources, { regionRoomShare: 1 });
      culler.setPosesFront(createFront(words));
      for (const { start, list } of pages) store.add(start, list, start, placementOf(next.centers));
      at = next;
    },
    /** what changed since the version it is at */
    update(next: Version) {
      const placement = placementOf(next.centers);
      const moved = new Set<number>();
      for (const [t, c] of next.centers) {
        if (at.centers.get(t) !== c && store.pool.renew(t, placement.centerOf)) moved.add(t);
      }
      for (const [start, list] of at.blocks) {
        const now = next.blocks.get(start);
        if (now === list && !(list.targets as Int32Array).some((t) => moved.has(t))) continue;
        store.remove(start);
        if (now) store.add(start, now, start, placement);
      }
      for (const [start, list] of next.blocks) if (!at.blocks.has(start)) store.add(start, list, start, placement);
      at = next;
    },
    sync() {
      culler!.sync(store, store.takeChanges(), new Float32Array(store.pool.count).fill(3));
    },
    /** the copies drawn, what its store is at synced before or (a frame while it is updated) not */
    async cull(isSynced = true) {
      if (isSynced) this.sync();
      culler!.cull(view);
      read = await readRegions(culler!, culler!.counts);
      return read.total;
    },
    setFront(words: number) {
      culler!.setPosesFront(createFront(words));
    },
    /** its lists as last culled, the poses as they are now: every copy it accepts, where it is */
    async check(label: string) {
      const poses = new Uint32Array(await culler!.poses.readAsync(0, culler!.poses.byteLength));
      expect(poses[3], label).toBe(CulledPagedFlag);
      let all = 0;
      for (const block of store.blockList) {
        const { count, largest } = compareComposed(store, block, { regions: read!.regions, poses }, poses[2] * 4);
        expect(count, `${label}, block ${block.key}`).toBe(store.compose(block).slots.length);
        expect(largest, `${label}, block ${block.key}`).toBeLessThan(1e-3);
        all += count;
      }
      expect(read!.total, label).toBe(all);
      return all;
    },
    get pages() {
      return [...at.blocks.values()].reduce((n, l) => n + Math.ceil(l.count / 8192), 0);
    },
    dispose() {
      culler?.destroy();
      culler = undefined;
      store.dispose();
      at = { blocks: new Map(), centers: new Map() };
    },
  };
}

describe.skipIf(!WebGPU.module)("the page stores of a list's layers", () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    await plugin.init();
  });
  afterAll(() => plugin?.dispose());

  /** the device's compute context, its buffers of values and poses counted */
  function countBuffers() {
    const of = plugin.canvas3d!.graphics.compute!;
    const live = new Set<StorageBuffer>();
    const compute: ComputeContext = Object.create(of, {
      createBuffer: {
        value: (bytes: number, label?: string) => {
          const buffer = of.createBuffer(bytes, label);
          if (label !== 'paged cull poses' && label !== 'paged cull values') return buffer;
          const { destroy } = buffer;
          live.add(buffer);
          buffer.destroy = () => {
            live.delete(buffer);
            destroy();
          };
          return buffer;
        },
      },
    });
    return { compute, live };
  }

  /** a list's versions, one after another */
  function createVersions(random: (n: number) => number) {
    const center = () => Vec3.create(random(30) / 10, random(30) / 10, random(30) / 10);
    const create = () => {
      const from = random(TargetCount);
      const of = 1 + random(4);
      return createList(500 + random(16_000), (i) => (from + (Math.floor(i / 300) % of)) % TargetCount, true);
    };
    let version: Version = {
      blocks: new Map(Array.from({ length: 5 }, (_, k) => [k * BlockSlots, create()])),
      centers: new Map(Array.from({ length: TargetCount }, (_, t) => [t, center()])),
    };
    return {
      get last() {
        return version;
      },
      step() {
        const blocks = new Map(version.blocks);
        let { centers } = version;
        const start = random(8) * BlockSlots;
        const kind = random(5);
        if (kind === 0) blocks.delete(start);
        else if (kind < 3) blocks.set(start, create());
        else {
          // the targets' table another, one of them placed about another center or none
          const next = new Map(centers);
          if (kind === 3) next.set(random(TargetCount), center());
          centers = next;
        }
        version = { blocks, centers };
      },
    };
  }

  it('draws each layer its copies, at the versions they are at, through what the others take and let go', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const { compute, live } = countBuffers();
    const { graphics } = plugin.canvas3d!;
    const random = createRandom(11);
    const versions = createVersions(random);
    const resources = graphics.resources as never;
    const layers = [
      createLayer(compute, resources, () => true, 64),
      createLayer(compute, resources, (t) => t % 3 !== 1, 400),
      createLayer(compute, resources, (t) => t % 2 === 1, 2000),
    ];
    for (const l of layers) l.reset(versions.last);
    let drawn = 0;
    let shared = 0;
    for (let step = 0; step < 60; ++step) {
      for (let n = random(3); n > 0; --n) versions.step();
      for (const l of layers) {
        const what = random(12);
        if (what === 0) l.reset(versions.last);
        else if (what < 6) l.update(versions.last);
        else if (step > 0) continue;
        await l.cull();
      }
      // those at rest too: what they drew is where it was
      for (const [k, l] of layers.entries()) drawn += await l.check(`step ${step}, layer ${k}`);
      const numbers = new Set(layers.map((l) => l.store.numbers));
      const places = [...numbers].reduce(
        (n, s) => n + getPagedPosesStats(compute, s).reduce((m, { places }) => m + places, 0),
        0,
      );
      const held = layers.reduce((n, l) => n + l.pages, 0);
      expect(places).toBeLessThanOrEqual(held);
      if (places * 2 < held) shared += 1;
    }
    expect(drawn).toBeGreaterThan(1e6);
    expect(shared).toBeGreaterThan(20);

    // all at one version: once
    for (const l of layers) {
      l.reset(versions.last);
      await l.cull();
    }
    for (const [k, l] of layers.entries()) await l.check(`layer ${k}`);
    expect(new Set(layers.map((l) => l.store.numbers)).size).toBe(1);
    expect(getPagedPosesStats(compute, layers[0].store.numbers)).toMatchObject([
      { holders: 3, places: layers[0].pages },
    ]);
    expect(live.size).toBe(2);
    for (const l of layers) l.dispose();
    expect(live.size).toBe(0);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it('holds a page once for a layer made after the targets had other tables', async () => {
    const { compute } = countBuffers();
    const { graphics } = plugin.canvas3d!;
    const random = createRandom(5);
    const versions = createVersions(random);
    const create = () => createLayer(compute, graphics.resources as never, () => true, 64);
    const [first, second] = [create(), create()];
    first.reset(versions.last);
    await first.cull();
    const { blocks, centers } = versions.last;
    const later = new Map(blocks).set(
      7 * BlockSlots,
      createList(3000, () => 1, true),
    );
    first.update({ blocks: later, centers: new Map(centers) });
    await first.cull();
    second.reset({ blocks: later, centers: new Map(centers) });
    await second.cull();
    for (const l of [first, second]) await l.check('a layer');
    expect(getPagedPosesStats(compute, first.store.numbers)).toMatchObject([{ holders: 2, places: first.pages }]);
    for (const l of [first, second]) l.dispose();
  });

  it('has the draws of a layer at rest read the poses where another moved them', () => {
    const { compute, live } = countBuffers();
    const { graphics } = plugin.canvas3d!;
    const list = createList(5000, (i) => (i % 2 ? 1 : 3), true);
    const centers = new Map([1, 3].map((t) => [t, Vec3.create(t, 0, 0)]));
    const create = (lists: readonly ParticleList[], numbers?: StoreNumbers) => {
      const pages = lists.map((l, k) => ({ start: k * BlockSlots, list: l }));
      const store = new ParticlePageStore({ numbers: numbers ?? StoreNumbers.forPages(pages, centers) });
      for (const p of pages)
        store.add(p.start, p.list, p.start, { centerOf: (t) => centers.get(t)!, targets: centers });
      const { merged, members } = createPagedMerged(store);
      return { store, culler: createPagedMergedCuller(compute, graphics.resources, merged, members, false) };
    };
    const first = create([list]);
    first.culler.sync();
    const data = first.culler.values.sCulledData.ref;
    const before = data.value;
    // a page more: the poses in a larger buffer
    const second = create([list, createList(8000, () => 1, true)], first.store.numbers);
    second.culler.sync();
    expect(before.isDestroyed).toBe(true);
    expect(first.culler.values.sCulledData.ref.value.isDestroyed).toBe(false);
    expect(live.size).toBe(2);
    second.culler.destroy();
    first.culler.destroy();
    expect(live.size).toBe(0);
  });

  it.each([
    ['before its own pages are written', true],
    ['after them', false],
  ])(
    "leaves the others their copies where the device's limit has no room for a larger front, %s",
    async (_, isFirst) => {
      const { compute: of, live } = countBuffers();
      const { graphics } = plugin.canvas3d!;
      const compute: ComputeContext = Object.create(of, {
        maxStorageBufferSize: { value: 26_000 * PagedPoseWords * 4 },
      });
      const centers = new Map([0, 1, 2].map((t) => [t, Vec3.create(t, 0, 0)]));
      const create = (n: number) => createList(n, () => 1, true);
      const first: Version = { blocks: new Map([0, 1, 2].map((k) => [k * BlockSlots, create(8000)])), centers };
      const layers = [64, 64].map((words) => createLayer(compute, graphics.resources as never, () => true, words));
      for (const l of layers) {
        l.reset(first);
        expect(await l.cull()).toBe(24_000);
      }
      // the one's store at the next version, not synced yet: its members still made, frames drawn meanwhile
      const blocks = new Map(first.blocks);
      blocks.delete(0);
      blocks.set(5 * BlockSlots, create(3000));
      const [waiting, other] = layers;
      waiting.update({ blocks, centers });
      if (!isFirst) other.sync();
      other.setFront(36_000);
      expect(await waiting.cull(false)).toBe(24_000);
      // the one asking in a set of its own: what its front leaves room for
      expect(await other.cull(isFirst)).toBe(16_000);
      expect(await waiting.cull()).toBe(19_000);
      await waiting.check('its next version');
      for (const l of layers) l.dispose();
      expect(live.size).toBe(0);
    },
  );

  it("draws every copy of a list posed on where the device's limit has no room for it twice", async () => {
    const { compute: of, live } = countBuffers();
    const { graphics } = plugin.canvas3d!;
    // room for five blocks of three
    const compute: ComputeContext = Object.create(of, {
      maxStorageBufferSize: { value: 21_000 * PagedPoseWords * 4 },
    });
    const centers = new Map([0, 1, 2].map((t) => [t, Vec3.create(t, 0, 0)]));
    const create = (n: number): Version => ({
      blocks: new Map([0, 1, 2].map((k) => [k * BlockSlots, createList(4000 + n, () => k, true)])),
      centers,
    });
    const layers = [64, 400, 64].map((words) => createLayer(compute, graphics.resources as never, () => true, words));
    let version = create(0);
    for (const l of layers) {
      l.reset(version);
      await l.cull();
    }
    expect(live.size).toBe(2);
    for (let n = 1; n < 5; ++n) {
      version = create(n);
      for (const l of layers) {
        l.update(version);
        await l.cull();
        // the others at the version before
        for (const other of layers) await other.check(`version ${n}`);
      }
    }
    for (const l of layers) l.dispose();
    expect(live.size).toBe(0);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });
});

describe.skipIf(!WebGPU.module)('two representations of a list on the page store', () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  beforeAll(async () => {
    stubImageData();
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 200, height: 200 });
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
  });
  afterAll(() => plugin?.dispose());
  afterEach(() => vi.restoreAllMocks());

  const list = createSheet();
  /** the first drawn, then beside the second, then without it; the poses' buffers held with both */
  async function draw() {
    const canvas = plugin.canvas3d!;
    const compute = canvas.graphics.compute!;
    const live = new Set<StorageBuffer>();
    const { createBuffer } = compute;
    const spy = vi.spyOn(compute, 'createBuffer').mockImplementation((bytes, label) => {
      const buffer = createBuffer(bytes, label);
      // of a store with pages, not the least it begins with
      if (label !== 'paged cull poses' || bytes <= 16) return buffer;
      const { destroy } = buffer;
      live.add(buffer);
      buffer.destroy = () => {
        live.delete(buffer);
        destroy();
      };
      return buffer;
    });
    const image = async () => {
      await canvas.whenLevelsMade();
      await drawSettled(canvas, 5);
      return readImage(canvas);
    };
    const options = { list, target: getSheetCenter(4), pageStore: 'on' as const };
    try {
      return await withTargetRepr(canvas, { ...options, type: 'ball-and-stick' }, async (first) => {
        expect(isOnStore(first)).toBe(true);
        const images = [await image()];
        const held = await withTargetRepr(
          canvas,
          { ...options, type: 'spacefill', structure: { sizeFactor: 2 } },
          async (second) => {
            expect(isOnStore(second)).toBe(true);
            images.push(await image());
            expect(live.size).toBeGreaterThan(0);
            return live.size;
          },
        );
        images.push(await image());
        return { images, held };
      });
    } finally {
      spy.mockRestore();
    }
  }

  it('draws both as with poses of their own', { tags: ['medium'], timeout: 60_000 }, async () => {
    const shared = await draw();
    vi.spyOn(StoreNumbers, 'forPages').mockImplementation(() => new StoreNumbers());
    const own = await draw();
    expect([shared.held, own.held]).toEqual([1, 2]);
    shared.images.forEach((image, i) => expect(countDiffering(image, own.images[i]), `image ${i}`).toBe(0));
    expect(countDiffering(shared.images[0], shared.images[1])).toBeGreaterThan(200);
    expect(countDiffering(shared.images[0], shared.images[2])).toBe(0);
    expect((plugin.canvas3d!.graphics as WebGPUContext).takeErrors()).toEqual([]);
  });
});
