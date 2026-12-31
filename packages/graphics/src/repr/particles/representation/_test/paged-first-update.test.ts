/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { RuntimeContext } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { Theme } from '@molstar/graphics/theme/theme';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { ParticleTargetRepresentationParams } from '../target/common.js';
import { createTargetPagedObject } from '../target/paged.js';
import { createGl } from '../../../../gl/_test/gl.shim.js';
import { createContext } from '../../../../gl/webgl/context.js';

// The page store's update yields between the members it makes and the pages it writes while nothing of it is drawn
// (the first update, a reset): an update of many targets and pages is several tasks, each one member's or one page's
// (particle-store.md §2).

const site = (): ParticleTarget => ({
  kind: 'sites',
  sites: { count: 1, positions: new Float32Array(3), radii: Float32Array.of(1) },
});

/** `count` particles, of `targetCount` targets in turn */
function createList(count: number, targetCount: number): ParticleList {
  const ids = Array.from({ length: targetCount }, (_, i) => i + 1);
  return {
    label: 'list',
    count,
    targets: Int32Array.from({ length: count }, (_, i) => 1 + (i % targetCount)),
    targetInfo: new Map(ids.map((id) => [id, { name: `${id}` }])),
    targetMapping: new Map(ids.map((id) => [id, site()])),
    coordinates: Float32Array.from({ length: count * 3 }, (_, k) => (k * 7.31) % 1000),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

/** a slot list of `list` in pages of `size` slots, its sphere given (a tile set's) */
function slotsOf(list: ParticleList, size: number) {
  const pages = Math.ceil(list.count / size);
  return ParticleSlots.create(
    list,
    pages * size,
    Array.from({ length: pages }, (_, k) => ({
      start: k * size,
      list: Particle.subset(
        list,
        Int32Array.from({ length: Math.min(size, list.count - k * size) }, (_, i) => k * size + i),
      ),
    })),
    undefined,
    Sphere3D.create(Vec3.create(500, 500, 500), 870),
  );
}

/** a runtime that asks for every update, counting them and the longest time between them */
function countingRuntime() {
  let last = performance.now();
  const runtime = {
    updates: 0,
    longest: 0,
    shouldUpdate: true,
    isSynchronous: false,
    update() {
      const t = performance.now();
      runtime.longest = Math.max(runtime.longest, t - last);
      last = t;
      runtime.updates += 1;
    },
    /** the span from the last update to the update's end */
    end() {
      runtime.longest = Math.max(runtime.longest, performance.now() - last);
    },
  };
  return runtime;
}

const props = PD.getDefaultValues(ParticleTargetRepresentationParams);
const theme = Theme.createEmpty();
const graphics = createContext(createGl(32, 32, {}));

describe("a page store's update", () => {
  it('yields between the members it makes', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const list = createList(12, 12);
    const runtime = countingRuntime();
    await paged.update({ runtime: runtime as RuntimeContext }, list, theme, props);
    expect(paged.renderObjects[0]).toBeDefined();
    expect(runtime.updates).toBeGreaterThanOrEqual(11);

    // the same targets again (a reset, its members kept): none made, no yield
    const again = countingRuntime();
    await paged.update({ runtime: again as RuntimeContext }, list, theme, props);
    expect(again.updates).toBe(0);
  });

  it('yields between the pages it writes', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const runtime = countingRuntime();
    await paged.update({ runtime: runtime as RuntimeContext }, slotsOf(createList(12 * 8, 1), 8), theme, props);
    expect(paged.renderObjects[0]).toBeDefined();
    expect(runtime.updates).toBeGreaterThanOrEqual(11);
  });

  it("gives its list's pages room and no more, a nested list's templates and their levels with it", async () => {
    const ctx = { runtime: countingRuntime() as RuntimeContext };
    const flat = createTargetPagedObject(0, graphics);
    await flat.update(ctx, slotsOf(createList(40 * 8, 1), 8), theme, props);
    expect([flat.store.pageCount, flat.store.pageCapacity]).toEqual([40, 40]);

    // ten templates of 100 particles, a level each (every eighth), and their copies' list: a page each
    const templates = Array.from({ length: 10 }, () => createList(100, 1));
    const top: ParticleList = {
      ...createList(10, 10),
      targetMapping: new Map(
        templates.map((particles, i) => [i + 1, { kind: 'particles', particles, center: Vec3() }] as const),
      ),
    };
    expect(templates.map((t) => ParticleNesting.getTemplateLevels(top, t).length)).toEqual(templates.map(() => 1));
    const nested = createTargetPagedObject(0, graphics);
    await nested.update(ctx, top, theme, props);
    expect([nested.store.pageCount, nested.store.pageCapacity]).toEqual([21, 21]);
  });

  it('never yields while its object is drawn: a next version bringing new targets one task', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const list = createList(64, 8);
    const first = ParticleSlots.create(list, 64, [{ start: 0, list: Particle.subset(list, Int32Array.of(0)) }]);
    await paged.update({ runtime: countingRuntime() as RuntimeContext }, first, theme, props);
    const object = paged.renderObjects[0];
    expect(object).toBeDefined();
    // seven targets new, the object kept: a frame between would draw pages written before their colors
    const next = ParticleSlots.create(
      list,
      64,
      [
        first.pages!.pages[0],
        {
          start: 8,
          list: Particle.subset(
            list,
            Int32Array.from({ length: 7 }, (_, i) => i + 1),
          ),
        },
      ],
      first,
    );
    const runtime = countingRuntime();
    await paged.update({ runtime: runtime as RuntimeContext }, next, theme, props);
    expect(paged.renderObjects[0]).toBe(object);
    expect(runtime.updates).toBe(0);
  });

  itWithin('its first update of 2 M particles of 50 targets: no span between yields over 50 ms', async (within) => {
    // the quick lane's representative a list of 64 k particles
    const count = isBounded(within) ? 2_000_000 : 65_536;
    const slots = slotsOf(createList(count, 50), 8192);
    const paged = createTargetPagedObject(0, graphics);
    const runtime = countingRuntime();
    await paged.update({ runtime: runtime as RuntimeContext }, slots, theme, props);
    runtime.end();
    expect(paged.renderObjects[0]).toBeDefined();
    if (isBounded(within)) expect(runtime.longest).toBeLessThan(50);
  });
});
