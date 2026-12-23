/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { type ParticlePage, ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { Theme } from '@molstar/graphics/theme/theme';
import { ParticleTargetRepresentationParams } from '../target/common.js';
import { ParticlePageStore } from '../target/page-store.js';
import { createTargetPagedObject } from '../target/paged.js';
import { createGl } from '../../../../gl/_test/gl.shim.js';
import { createContext } from '../../../../gl/webgl/context.js';

// The object a page store drops (a reset, the pool made again) is disposed, so the passes that hold buffers for it
// release them; its state its own, so the members and the objects made after it are not (particle-store.md §3).

const Count = 12;

const site = (): ParticleTarget => ({
  kind: 'sites',
  sites: { count: 1, positions: new Float32Array(3), radii: Float32Array.of(1) },
});

function createList(targetMapping: ReadonlyMap<number, ParticleTarget>): ParticleList {
  return {
    label: 'list',
    count: Count,
    targets: Int32Array.from({ length: Count }, (_, i) => (i < Count / 2 ? 1 : 2)),
    targetInfo: new Map([
      [1, { name: 'one' }],
      [2, { name: 'two' }],
    ]),
    targetMapping,
    coordinates: Float32Array.from({ length: Count * 3 }, (_, k) => k * 4),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

/** particles `[a, b)` of `list` as a page at slot `start` */
const pageOf = (list: ParticleList, start: number, a: number, b: number): ParticlePage => ({
  start,
  list: Particle.subset(
    list,
    Int32Array.from({ length: b - a }, (_, i) => a + i),
  ),
});

const ctx = { runtime: SyncRuntimeContext };
const props = PD.getDefaultValues(ParticleTargetRepresentationParams);
const theme = Theme.createEmpty();
/** a context the store draws its targets as spheres in (`checkSphereImpostorSupport`) */
const graphics = createContext(createGl(32, 32, {}));

function slotsOf(list: ParticleList, pages: [number, number, number][], from?: ParticleList) {
  return ParticleSlots.create(
    list,
    64,
    pages.map(([start, a, b]) => pageOf(list, start, a, b)),
    from,
  );
}

describe('a page store disposes what it drops', () => {
  it('disposes its object on a reset, the next object not', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, site()],
    ]);
    await paged.update(ctx, slotsOf(createList(targets), [[0, 0, 12]]), theme, props);
    const first = paged.renderObjects[0]!;
    expect(first).toBeDefined();
    expect(first.state.disposed ?? false).toBe(false);

    // a known target given another `ParticleTarget`: the store made again
    const changed = new Map([
      [1, site()],
      [2, targets.get(2)!],
    ]);
    await paged.update(ctx, slotsOf(createList(changed), [[0, 0, 12]]), theme, props);
    const second = paged.renderObjects[0]!;
    expect(second).not.toBe(first);
    expect(first.state.disposed).toBe(true);
    expect(second.state.disposed ?? false).toBe(false);
  });

  it('keeps its object on a next version of the list', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const list = createList(
      new Map([
        [1, site()],
        [2, site()],
      ]),
    );
    const before = slotsOf(list, [[0, 0, 6]]);
    await paged.update(ctx, before, theme, props);
    const first = paged.renderObjects[0]!;
    await paged.update(
      ctx,
      slotsOf(
        list,
        [
          [0, 0, 6],
          [20, 6, 12],
        ],
        before,
      ),
      theme,
      props,
    );
    expect(paged.renderObjects[0]).toBe(first);
    expect(first.state.disposed ?? false).toBe(false);
  });

  it('gives its object a state of its own: a reset keeping its members makes a live object', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const list = createList(
      new Map([
        [1, site()],
        [2, site()],
      ]),
    );
    await paged.update(ctx, slotsOf(list, [[0, 0, 12]]), theme, props);
    const first = paged.renderObjects[0]!;
    // the same targets, a list not the next version: reset, the members kept (their states those the objects copy)
    await paged.update(ctx, slotsOf(list, [[8, 0, 12]]), theme, props);
    const second = paged.renderObjects[0]!;
    expect(second).not.toBe(first);
    expect(first.state.disposed).toBe(true);
    expect(second.state).not.toBe(first.state);
    expect(second.state.disposed ?? false).toBe(false);
    // a whole state, read through its fields (an observable state's are accessors): drawn as the member's
    for (const k of ['visible', 'pickable', 'opaque', 'writeDepth', 'colorOnly'] as const) {
      expect(second.state[k], k).toBe(first.state[k]);
    }
    expect(second.state.opaque).toBe(true);
  });

  it('grown past the room of its pool: told apart before anything is changed where it may not be made again', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const first = createList(
      new Map([
        [1, site()],
        [2, site()],
      ]),
    );
    const before = slotsOf(first, [[0, 0, 12]]);
    await paged.update(ctx, before, theme, props);
    const object = paged.renderObjects[0]!;
    const { store } = paged;
    const { count, capacity } = store.pool;
    expect([count, Number.isFinite(capacity)]).toEqual([2, true]);
    const add = vi.spyOn(ParticlePageStore.prototype, 'add').mockClear();

    /** the list with a page more, of a particle of each of `n` targets new to it */
    const grown = (n: number, pages = before.pages!.pages) => {
      const ids = Array.from({ length: n }, (_, i) => 3 + i);
      const list: ParticleList = {
        ...first,
        count: Count + n,
        targets: Int32Array.from([...(first.targets as Int32Array), ...ids]),
        targetInfo: new Map([1, 2, ...ids].map((t) => [t, { name: `${t}` }])),
        targetMapping: new Map([...first.targetMapping!, ...ids.map((t) => [t, site()] as const)]),
        coordinates: Float32Array.from({ length: (Count + n) * 3 }, (_, k) => k * 4),
      };
      return ParticleSlots.create(list, 64, [...pages, pageOf(list, 12, Count, Count + n)], before);
    };
    // one target more than there is room for: nothing done, what is drawn as it was
    const past = grown(capacity - count + 1);
    expect(await paged.update(ctx, past, theme, props, false)).toBe(false);
    expect(add).not.toHaveBeenCalled();
    expect(paged.store).toBe(store);
    expect(paged.renderObjects).toEqual([object]);
    expect(object.state.disposed ?? false).toBe(false);
    expect(store.pool.count).toBe(count);
    // as many as there is room for, also the members of a page let go: kept
    expect(await paged.update(ctx, grown(capacity - count), theme, props, false)).toBe(true);
    expect(paged.renderObjects).toEqual([object]);
    expect(store.pool.count).toBe(capacity);
  });

  it('fills the members of pages let go before it grows past its room', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const n = 40;
    const list: ParticleList = {
      ...createList(new Map(Array.from({ length: n }, (_, i) => [1 + i, site()]))),
      count: n,
      targets: Int32Array.from({ length: n }, (_, i) => 1 + i),
      targetInfo: undefined,
      coordinates: new Float32Array(n * 3),
    };
    const before = slotsOf(list, [[0, 0, 10]]);
    await paged.update(ctx, before, theme, props);
    const object = paged.renderObjects[0]!;
    const { capacity } = paged.store.pool;
    expect(capacity).toBeLessThan(20);
    // ten targets for ten others; then both
    const next = slotsOf(list, [[10, 10, 20]], before);
    expect(await paged.update(ctx, next, theme, props, false)).toBe(true);
    expect(paged.renderObjects).toEqual([object]);
    const both = ParticleSlots.create(list, 64, [...next.pages!.pages, pageOf(list, 20, 20, 30)], next);
    expect(await paged.update(ctx, both, theme, props, false)).toBe(false);
    expect(paged.renderObjects).toEqual([object]);
  });

  it('disposes its object when destroyed', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const list = createList(
      new Map([
        [1, site()],
        [2, site()],
      ]),
    );
    await paged.update(ctx, slotsOf(list, [[0, 0, 12]]), theme, props);
    const object = paged.renderObjects[0]!;
    paged.destroy();
    expect(paged.renderObjects[0]).toBeUndefined();
    expect(object.state.disposed).toBe(true);
  });
});

// A page given other targets alone is `retargeted` by the slot list's next version: its slots, poses and target ids the
// same, the store keeps its block and its object where no id is newly mapped (particle-store.md §1).
describe('a page store keeps a page given other targets alone', () => {
  it('writes no page and keeps its object', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, site()],
    ]);
    const list = createList(targets);
    const page = pageOf(list, 0, 0, 12);
    const before = ParticleSlots.create(list, 64, [page]);
    await paged.update(ctx, before, theme, props);
    const object = paged.renderObjects[0]!;

    // another mapping of the same targets (no id new, none given another target): no member changes
    const same = new Map(targets);
    const retargeted = { start: 0, list: Particle.withTargets(page.list, same) };
    const next = ParticleSlots.create({ ...list, targetMapping: same }, 64, [retargeted], before);
    const add = vi.spyOn(ParticlePageStore.prototype, 'add').mockClear();
    const remove = vi.spyOn(ParticlePageStore.prototype, 'remove').mockClear();
    await paged.update(ctx, next, theme, props);
    expect(add).not.toHaveBeenCalled();
    expect(remove).not.toHaveBeenCalled();
    expect(paged.renderObjects[0]).toBe(object);
    expect(object.state.disposed ?? false).toBe(false);
  });

  it('writes it again where an id it holds is newly mapped: its particles drawn', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const one = site();
    // target 2 not mapped yet: its particles skipped by the store
    const list = createList(new Map([[1, one]]));
    const page = pageOf(list, 0, 0, 12);
    const before = ParticleSlots.create(list, 64, [page]);
    await paged.update(ctx, before, theme, props);
    const loaded = new Map([
      [1, one],
      [2, site()],
    ]);
    const retargeted = { start: 0, list: Particle.withTargets(page.list, loaded) };
    const next = ParticleSlots.create({ ...list, targetMapping: loaded }, 64, [retargeted], before);
    expect(ParticleSlots.getChanges(before, next)!.retargeted).toEqual([retargeted]);
    // a spy of this file's earlier case where one is: its calls cleared
    const add = vi.spyOn(ParticlePageStore.prototype, 'add').mockClear();
    await paged.update(ctx, next, theme, props);
    expect(add).toHaveBeenCalledTimes(1);
    expect(add.mock.calls[0][1]).toBe(retargeted.list);
  });
});
