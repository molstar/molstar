/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { EveryLoci, type Loci } from '@molstar/model/model/loci';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { type ParticlePage, ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { getMarkersAverage } from '@molstar/graphics/geo/geometry/marker-data';
import { Theme } from '@molstar/graphics/theme/theme';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { ParticleTargetRepresentationParams } from '../target/common.js';
import { StorePageSize } from '../target/page-store.js';
import { createTargetPagedObject } from '../target/paged.js';
import { createGl } from '../../../../gl/_test/gl.shim.js';
import { createContext } from '../../../../gl/webgl/context.js';

// A mark of the page store costs what it marks: the store keeps its marked count by every writer of its markers, its
// average that count's share, never a pass over its markers (particle-store.md §4, marking.md §1).

/** the marker entries read by the marker helpers (a pass over the layer: its whole count) */
const read = vi.hoisted(() => ({ entries: 0 }));
vi.mock('@molstar/graphics/geo/geometry/marker-data', async (importOriginal) => {
  const m = await importOriginal<typeof import('@molstar/graphics/geo/geometry/marker-data')>();
  return {
    ...m,
    getMarkersAverage: (array: Uint8Array, count: number) => {
      read.entries += count;
      return m.getMarkersAverage(array, count);
    },
    getMarkedCount: (array: Uint8Array, start: number, end: number) => {
      read.entries += end - start;
      return m.getMarkedCount(array, start, end);
    },
  };
});

/** a list page's particles */
const PageCount = 16;

const site = (): ParticleTarget => ({
  kind: 'sites',
  sites: { count: 1, positions: new Float32Array(3), radii: Float32Array.of(1) },
});

function createList(count: number): ParticleList {
  return {
    label: 'list',
    count,
    targets: Int32Array.from({ length: count }, (_, i) => 1 + (i % 2)),
    targetInfo: new Map([
      [1, { name: 'one' }],
      [2, { name: 'two' }],
    ]),
    targetMapping: new Map([
      [1, site()],
      [2, site()],
    ]),
    coordinates: Float32Array.from({ length: count * 3 }, (_, k) => k * 4),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

/** each list's pages by index, kept: a next version's pages its own by identity */
const pagesOf = new WeakMap<ParticleList, Map<number, ParticlePage>>();

/**
 * a slot list of `list`'s pages `pages` (a page `k` its particles `[k * PageCount, (k + 1) * PageCount)` at slot
 * `k * 64`), the next version of `from`
 */
function slotsOf(list: ParticleList, pages: number[], from?: ParticleList) {
  let made = pagesOf.get(list);
  if (!made) pagesOf.set(list, (made = new Map()));
  const of = (k: number) => {
    let page = made.get(k);
    if (!page) {
      const indices = Int32Array.from({ length: PageCount }, (_, i) => k * PageCount + i);
      made.set(k, (page = { start: k * 64, list: Particle.subset(list, indices) }));
    }
    return page;
  };
  return ParticleSlots.create(list, (list.count / PageCount) * 64, pages.map(of), from);
}

const ctx = { runtime: SyncRuntimeContext };
const props = PD.getDefaultValues(ParticleTargetRepresentationParams);
const theme = Theme.createEmpty();
const graphics = createContext(createGl(32, 32, {}));

const range = (n: number) => Array.from({ length: n }, (_, k) => k);

async function createStore(pages: number) {
  const list = createList(pages * PageCount);
  const slots = slotsOf(list, range(pages));
  const paged = createTargetPagedObject(0, graphics);
  await paged.update(ctx, slots, theme, props);
  return { paged, list, slots };
}

const lociOf = (slots: ParticleList, indices: number[]) =>
  Particle.Loci(slots, OrderedSet.ofSortedArray(Int32Array.from([...indices].sort((a, b) => a - b))));

/** the entries read by a hover's mark and clear of 4 slots, 4 others selected */
async function hoverReads(pages: number) {
  const { paged, slots } = await createStore(pages);
  paged.mark(lociOf(slots, [1, 2, 3, 4]), MarkerAction.Select);
  const hover = lociOf(slots, [64, 65, 66, 67]);
  read.entries = 0;
  expect(paged.mark(hover, MarkerAction.Highlight)).toBe(true);
  expect(paged.mark(hover, MarkerAction.RemoveHighlight)).toBe(true);
  const capacity = paged.store.pageCapacity * StorePageSize;
  return { entries: read.entries, capacity };
}

/** the object's marker average and the store's markers as read whole */
function expectAverage(paged: Awaited<ReturnType<typeof createStore>>['paged']) {
  const values = paged.renderObjects[0]!.values;
  const { array, count } = values.tMarker.ref.value as { array: Uint8Array; count: number };
  const capacity = paged.store.pageCapacity * StorePageSize;
  const before = read.entries;
  // none made while nothing of the store is marked
  const average = count === 1 ? 0 : getMarkersAverage(array, capacity);
  read.entries = before;
  expect(values.markerAverage.ref.value).toBe(average);
  expect(values.markerStatus.ref.value === 0).toBe(average === 0);
}

/**
 * the object's marker average by the store's markers read whole: theirs, or above 0 where a copy is marked and the
 * store's none (the copies' own markers)
 */
function expectStoreAverage(paged: Awaited<ReturnType<typeof createStore>>['paged']) {
  const values = paged.renderObjects[0]!.values;
  const { array, count } = values.tMarker.ref.value as { array: Uint8Array; count: number };
  const capacity = paged.store.pageCapacity * StorePageSize;
  const before = read.entries;
  // none made while nothing of the store is marked
  const average = count === 1 ? 0 : getMarkersAverage(array, capacity);
  read.entries = before;
  const object = values.markerAverage.ref.value;
  if (average > 0 || object === 0) expect(object).toBe(average);
  else expect(object).toBe(0.5);
}

describe('a mark of the page store', () => {
  it('reads the same marker entries on a store of N and of 2N slots', async () => {
    const n = await hoverReads(16);
    const n2 = await hoverReads(32);
    expect(n2.capacity).toBeGreaterThanOrEqual(2 * n.capacity);
    expect(n2.entries).toBe(n.entries);
    // the slots marked and cleared, read before and after each
    expect(n.entries).toBeLessThan(64);
  });

  it("keeps the average exact over the store's marks and its pages written while marked", async () => {
    const rng = new PCG(11);
    const pageCount = 6;
    const list = createList(pageCount * PageCount * 2);
    let pages = range(pageCount);
    let slots = slotsOf(list, pages);
    const paged = createTargetPagedObject(0, graphics);
    await paged.update(ctx, slots, theme, props);
    const actions = [
      MarkerAction.Highlight,
      MarkerAction.RemoveHighlight,
      MarkerAction.Select,
      MarkerAction.Deselect,
      MarkerAction.Toggle,
      MarkerAction.Clear,
    ];
    for (let step = 0; step < 200; ++step) {
      const kind = rng.float();
      if (kind < 0.1) {
        // a page let go or another added while marked (its store pages written: their markers cleared)
        const out = range(pageCount * 2).filter((p) => !pages.includes(p));
        const next =
          pages.length > 2 && (out.length === 0 || rng.float() < 0.5)
            ? pages.filter((p) => p !== pages[rng.int() % pages.length])
            : [...pages, out[rng.int() % out.length]];
        const nextSlots = slotsOf(list, next, slots);
        await paged.update(ctx, nextSlots, theme, props);
        pages = next;
        slots = nextSlots;
      } else {
        const action = actions[rng.int() % actions.length];
        let loci: Loci;
        if (kind < 0.15) loci = EveryLoci;
        else {
          const page = pages[rng.int() % pages.length];
          const start = page * 64 + (rng.int() % PageCount);
          const length = 1 + (rng.int() % 6);
          loci = lociOf(
            slots,
            range(length)
              .map((k) => start + k)
              .filter((s) => s < page * 64 + PageCount),
          );
        }
        paged.mark(loci, action);
      }
      expectAverage(paged);
    }
  });

  it("keeps the average exact through a template's marks: every copy's, one copy's, spread to its copies", async () => {
    const rng = new PCG(5);
    const template = createList(10);
    // the top list: an even particle a copy of the template, an odd one a site
    const top = createList(4 * PageCount);
    (top.targets as Int32Array).forEach((_, i, t) => {
      t[i] = i % 2 === 0 ? 0 : 2;
    });
    (top.targetInfo as Map<number, object>).set(0, { name: 'copy' });
    top.targetMapping = new Map<number, ParticleTarget>([
      [0, { kind: 'particles', particles: template, center: Vec3.create(0, 0, 0) }],
      [2, site()],
    ]);
    const paged = createTargetPagedObject(0, graphics);
    await paged.update(ctx, top, theme, props);
    const actions = [MarkerAction.Highlight, MarkerAction.RemoveHighlight, MarkerAction.Select, MarkerAction.Deselect];
    for (let step = 0; step < 150; ++step) {
      const kind = rng.float();
      const action = actions[rng.int() % actions.length];
      const locals = OrderedSet.ofBounds(rng.int() % 5, 5 + (rng.int() % 5));
      const copy = (rng.int() % (top.count / 2)) * 2;
      const loci: Loci =
        kind < 0.1
          ? EveryLoci
          : kind < 0.4
            ? ParticleNesting.ofTemplateParticles(top, template, locals)
            : kind < 0.7
              ? ParticleNesting.ofInstance(top, copy, rng.int() % 10)
              : lociOf(top, [copy, copy + 1]);
      paged.mark(loci, action);
      expectStoreAverage(paged);
    }
  });

  itWithin('marks and clears a hover of 4 slots on a store of 2 M slots', async (within) => {
    // the quick lane's representative a store of 4 store pages
    const pages = isBounded(within) ? Math.ceil(2_000_000 / StorePageSize) : 4;
    const { paged, slots } = await createStore(pages);
    paged.mark(lociOf(slots, [1, 2, 3, 4]), MarkerAction.Select);
    const hover = lociOf(slots, [64, 65, 66, 67]);
    within(5, () => {
      paged.mark(hover, MarkerAction.Highlight);
      paged.mark(hover, MarkerAction.RemoveHighlight);
    });
  });
});
