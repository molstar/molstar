/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { getMergeLodKey } from '@molstar/graphics/gl/renderable/merge-lod-key';
import {
  getStoreObjectKey,
  MaxStoreTypeObjects,
  NoStoreLevels,
  setStoreMemberLevels,
} from '../target/paged-targets.js';
import { Shape } from '@molstar/model/model/shape';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { setMeshLodLevels } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import { describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { type ParticlePage, ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { Theme } from '@molstar/graphics/theme/theme';
import { Color } from '@molstar/core/util/color';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { ParticleTargetRepresentationParams } from '../target/common.js';
import { ParticlePageStore } from '../target/page-store.js';
import { createTargetPagedObject, type TargetSlotsObject } from '../target/paged.js';
import { createGl } from '../../../../gl/_test/gl.shim.js';
import { createContext } from '../../../../gl/webgl/context.js';

// A known target id given another `ParticleTarget` (`Particle.withTargets`: the pages `retargeted`) is replaced in place
// where the store draws it as before: its member's record filled again, its geometry replaced, no page written but
// those holding it where its center moved; turned to a geometry the store does not draw, all made again
// (particle-store.md §3).

const Count = 12;

/** two sites `spread` either side of `x` (their center there) */
const site = (spread = 1, x = 0): ParticleTarget => ({
  kind: 'sites',
  sites: { count: 2, positions: Float32Array.of(x - spread, 0, 0, x + spread, 0, 0), radii: Float32Array.of(1, 1) },
});

/** particles 0–3 of target 1, 4–7 of target 2, 8–11 of target 3 */
function createList(targetMapping: ReadonlyMap<number, ParticleTarget>): ParticleList {
  return {
    label: 'list',
    count: Count,
    targets: Int32Array.from({ length: Count }, (_, i) => 1 + Math.floor(i / 4)),
    targetInfo: new Map([
      [1, { name: 'one' }],
      [2, { name: 'two' }],
      [3, { name: 'three' }],
    ]),
    targetMapping,
    coordinates: Float32Array.from({ length: Count * 3 }, (_, k) => k * 4),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

/** particles `[a, b)` of `list` as a page at slot `a` */
const pageOf = (list: ParticleList, a: number, b: number): ParticlePage => ({
  start: a,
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

/** the pages of `before` (a slot list) given the targets `mapping` alone */
function retarget(before: ParticleList, list: ParticleList, mapping: ReadonlyMap<number, ParticleTarget>) {
  const pages = before.pages!.pages.map((p) => ({ start: p.start, list: Particle.withTargets(p.list, mapping) }));
  return ParticleSlots.create({ ...list, targetMapping: mapping }, before.count, pages, before);
}

/** the sphere of `target`'s member's record as `paged` holds it */
function memberSphere(paged: TargetSlotsObject, target: number) {
  const m = paged.store.pool.get(target);
  return paged.renderObjects[0]!.merged.records[m].invariantBoundingSphere.ref.value;
}

/** the color of `target`'s member's record (its object color, `setMemberColor`), rgb */
function memberColor(paged: TargetSlotsObject, target: number) {
  const m = paged.store.pool.get(target);
  const record = paged.renderObjects[0]!.merged.records[m] as unknown as {
    tColor: { ref: { value: { array: Uint8Array } } };
  };
  return Array.from(record.tColor.ref.value.array.subarray(0, 3));
}

/** `target`'s member's sphere in a store made with `mapping` from the start */
async function freshSphere(mapping: ReadonlyMap<number, ParticleTarget>, target: number) {
  const paged = createTargetPagedObject(0, graphics);
  const list = createList(mapping);
  await paged.update(ctx, ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]), theme, props);
  const sphere = memberSphere(paged, target);
  paged.destroy();
  return sphere;
}

describe('a page store given another target for a known id', () => {
  it('replaces its member in place: no page written, the store and its object kept, its geometry replaced', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, site()],
      [3, site()],
    ]);
    const list = createList(targets);
    const before = ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]);
    await paged.update(ctx, before, theme, props);
    const store = paged.store;
    const object = paged.renderObjects[0]!;
    const m = store.pool.get(2);

    // target 2 other sites, further apart, of the same center
    const mapping = new Map(targets).set(2, site(3));
    const next = retarget(before, list, mapping);
    expect(ParticleSlots.getChanges(before, next)!.retargeted.length).toBe(2);
    const add = vi.spyOn(ParticlePageStore.prototype, 'add').mockClear();
    const remove = vi.spyOn(ParticlePageStore.prototype, 'remove').mockClear();
    const replace = vi.spyOn(object.merged, 'replaceGeometry');
    await paged.update(ctx, next, theme, props);
    expect(add).not.toHaveBeenCalled();
    expect(remove).not.toHaveBeenCalled();
    expect(paged.store).toBe(store);
    expect(paged.renderObjects[0]).toBe(object);
    expect(object.state.disposed ?? false).toBe(false);
    expect(replace.mock.calls).toEqual([[m]]);
    expect(store.pool.get(2)).toBe(m);
    // its record the new target's (as a store made with it has), the others' as before
    const sphere = memberSphere(paged, 2);
    expect(sphere).toEqual(await freshSphere(mapping, 2));
    expect(sphere.radius).toBeGreaterThan(memberSphere(paged, 1).radius);
  });

  it('writes again the pages holding it where its center moved: their poses composed with it', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, site()],
      [3, site()],
    ]);
    const list = createList(targets);
    const before = ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]);
    await paged.update(ctx, before, theme, props);
    const store = paged.store;
    const object = paged.renderObjects[0]!;

    const mapping = new Map(targets).set(3, site(1, 5));
    const next = retarget(before, list, mapping);
    const add = vi.spyOn(ParticlePageStore.prototype, 'add').mockClear();
    const replace = vi.spyOn(object.merged, 'replaceGeometry');
    await paged.update(ctx, next, theme, props);
    expect(paged.store).toBe(store);
    expect(paged.renderObjects[0]).toBe(object);
    // the page of target 3 alone written again
    expect(add.mock.calls.map((c) => c[0])).toEqual([8]);
    expect(add.mock.calls[0][1]).toBe(next.pages!.pages[1].list);
    expect(replace).toHaveBeenCalledTimes(1);
    const m = store.pool.get(3);
    expect(Array.from(store.pool.centers.subarray(m * 3, m * 3 + 3))).toEqual([5, 0, 0]);
    // composed about the new center: a particle at p placed at p - c
    const { poses } = store.compose(store.getBlock(8)!);
    expect(poses[0]).toBeCloseTo(8 * 12 - 5, 4);
  });

  it("fills a free member again at its target's return, about its new center", async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, site()],
      [3, site()],
    ]);
    const list = createList(targets);
    const before = ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]);
    await paged.update(ctx, before, theme, props);
    const m = paged.store.pool.get(3);
    // target 3's page let go (its member free), then target 3 given another, then its page back
    const without = ParticleSlots.create(list, 64, [before.pages!.pages[0]], before);
    await paged.update(ctx, without, theme, props);
    expect(paged.store.pool.get(3)).toBe(-1);
    const mapping = new Map(targets).set(3, site(3, 5));
    const next = retarget(without, list, mapping);
    await paged.update(ctx, next, theme, props);
    const back = createList(mapping);
    await paged.update(
      ctx,
      ParticleSlots.create(back, 64, [next.pages!.pages[0], pageOf(back, 8, 12)], next),
      theme,
      props,
    );
    // its values and its center the new target's
    expect(paged.store.pool.get(3)).toBe(m);
    expect(memberSphere(paged, 3)).toEqual(await freshSphere(mapping, 3));
    expect(Array.from(paged.store.pool.centers.subarray(m * 3, m * 3 + 3))).toEqual([5, 0, 0]);
  });

  it('colors a replaced member by its target again where the theme colors by member, the others kept', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, site()],
      [3, site()],
    ]);
    // colors by member (`targetColor`), read again for a replaced target
    const colors = new Map([
      [1, Color(0xff0000)],
      [2, Color(0x00ff00)],
      [3, Color(0x0000ff)],
    ]);
    const byTarget: Theme = { ...theme, color: { ...theme.color, targetColor: (t: number) => colors.get(t) } as never };
    const list = createList(targets);
    const before = ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]);
    await paged.update(ctx, before, byTarget, props);
    const object = paged.renderObjects[0]!;
    expect(memberColor(paged, 2)).toEqual([0, 255, 0]);

    colors.set(2, Color(0xffff00));
    await paged.update(ctx, retarget(before, list, new Map(targets).set(2, site(3))), byTarget, props);
    expect(paged.renderObjects[0]).toBe(object);
    expect(memberColor(paged, 2)).toEqual([255, 255, 0]);
    expect(memberColor(paged, 1)).toEqual([255, 0, 0]);
    expect(memberColor(paged, 3)).toEqual([0, 0, 255]);
  });

  it('replaces several targets in one update: each member, the pages of those whose center moved alone', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, site()],
      [3, site()],
    ]);
    const list = createList(targets);
    const before = ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]);
    await paged.update(ctx, before, theme, props);
    const store = paged.store;
    const object = paged.renderObjects[0]!;
    const m1 = store.pool.get(1);
    const m3 = store.pool.get(3);

    // target 1 spread wider (its center kept), target 3 moved
    const mapping = new Map(targets).set(1, site(3)).set(3, site(1, 5));
    const next = retarget(before, list, mapping);
    const add = vi.spyOn(ParticlePageStore.prototype, 'add').mockClear();
    const replace = vi.spyOn(object.merged, 'replaceGeometry');
    await paged.update(ctx, next, theme, props);
    expect(paged.store).toBe(store);
    expect(paged.renderObjects[0]).toBe(object);
    expect(replace.mock.calls.map((c) => c[0]).sort()).toEqual([m1, m3].sort());
    expect(add.mock.calls.map((c) => c[0])).toEqual([8]);
    expect(memberSphere(paged, 1)).toEqual(await freshSphere(mapping, 1));
    expect(memberSphere(paged, 3)).toEqual(await freshSphere(mapping, 3));
  });

  it('replaces a target in place while another is gained in the same update', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, site()],
      [3, site()],
    ]);
    /** 16 particles, 12–15 of target 4 (in the catalog from the start, mapped once gained) */
    const listOf = (mapping: ReadonlyMap<number, ParticleTarget>): ParticleList => ({
      ...createList(mapping),
      count: 16,
      targets: Int32Array.from({ length: 16 }, (_, i) => 1 + Math.floor(i / 4)),
      targetInfo: new Map([1, 2, 3, 4].map((id) => [id, { name: `${id}` }])),
      coordinates: Float32Array.from({ length: 16 * 3 }, (_, k) => k * 4),
    });
    const list = listOf(targets);
    const before = ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]);
    await paged.update(ctx, before, theme, props);
    const store = paged.store;
    const object = paged.renderObjects[0]!;
    const m2 = store.pool.get(2);

    // target 2 spread wider, target 4 gained with a page of its own
    const mapping = new Map(targets).set(2, site(3)).set(4, site());
    const after = listOf(mapping);
    const pages = before.pages!.pages.map((p) => ({ start: p.start, list: Particle.withTargets(p.list, mapping) }));
    const next = ParticleSlots.create(after, 64, [...pages, pageOf(after, 12, 16)], before);
    const replace = vi.spyOn(object.merged, 'replaceGeometry');
    await paged.update(ctx, next, theme, props);
    expect(paged.store).toBe(store);
    expect(paged.renderObjects[0]).toBe(object);
    expect(store.pool.get(2)).toBe(m2);
    expect(replace.mock.calls.map((c) => c[0])).toContain(m2);
    expect(memberSphere(paged, 2)).toEqual(await freshSphere(mapping, 2));
    // the gained target drawn: its member and its page's particles in the store
    expect(store.pool.get(4)).toBeGreaterThanOrEqual(0);
    expect(store.getBlock(12)).toBeDefined();
  });

  it('makes all again where the target is turned to a geometry the store does not draw', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, site()],
      [3, site()],
    ]);
    const list = createList(targets);
    const before = ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]);
    await paged.update(ctx, before, theme, props);
    const store = paged.store;
    const object = paged.renderObjects[0]!;
    const mapping = new Map<number, ParticleTarget>(targets).set(2, { kind: 'shape', shape: { name: 'two' } as never });
    await paged.update(ctx, retarget(before, list, mapping), theme, props);
    expect(paged.store).not.toBe(store);
    expect(object.state.disposed).toBe(true);
    // target 2's particles left out of the store
    expect(paged.store.pool.get(2)).toBe(-1);
    expect(paged.store.pool.get(1)).toBeGreaterThanOrEqual(0);
  });

  itWithin('replaces one of 50 targets of 2 M particles in place: no page written, under 20 ms', async (within) => {
    // the quick lane's representative a list of 64 k particles
    const count = isBounded(within) ? 2_000_000 : 65_536;
    const size = 8192;
    const targetCount = 50;
    const ids = Array.from({ length: targetCount }, (_, i) => i + 1);
    const list: ParticleList = {
      ...createList(new Map(ids.map((id) => [id, site()]))),
      count,
      targets: Int32Array.from({ length: count }, (_, i) => 1 + (i % targetCount)),
      targetInfo: new Map(ids.map((id) => [id, { name: `${id}` }])),
      coordinates: Float32Array.from({ length: count * 3 }, (_, k) => (k * 7.31) % 1000),
    };
    const pages = Array.from({ length: Math.ceil(count / size) }, (_, k) =>
      pageOf(list, k * size, Math.min(count, (k + 1) * size)),
    );
    const before = ParticleSlots.create(list, pages.length * size, pages);
    const paged = createTargetPagedObject(0, graphics);
    await paged.update(ctx, before, theme, props);
    const store = paged.store;
    const mapping = new Map(list.targetMapping!).set(7, site(3));
    const next = retarget(before, list, mapping);
    const add = vi.spyOn(ParticlePageStore.prototype, 'add').mockClear();
    await within(20, () => paged.update(ctx, next, theme, props));
    expect(add).not.toHaveBeenCalled();
    expect(paged.store).toBe(store);
    paged.destroy();
  });
});

describe("a store's mesh member's levels of detail", () => {
  const levels = (starts: number[], counts: number[], pixelSize = 1): LodLevelsValue =>
    Object.assign(
      starts.map((min, j): LodLevelsValue[0] => [min, starts[j + 1] ?? Infinity, counts[j], 1, 1, j * 100]),
      { pixelSize, ranges: true, fade: 0.1 },
    ) as LodLevelsValue;
  const member = (value: LodLevelsValue, draws = 999) => ({
    drawCount: ValueCell.create(draws),
    lodLevels: ValueCell.create(value),
  });

  it("makes the first member's the store's, none where it has none", () => {
    const own = levels([0, 2], [60, 12]);
    expect(setStoreMemberLevels(member(own), undefined)).toBe(own);
    expect(setStoreMemberLevels(member(NoStoreLevels), undefined)).toBe(NoStoreLevels);
  });

  it('keeps a member of the same ranges, whatever its counts', () => {
    const store = levels([0, 2], [60, 12]);
    const m = member(levels([0, 2], [600, 120]));
    expect(setStoreMemberLevels(m, store)).toBe(store);
    expect(m.lodLevels.ref.value.map((l) => l[2])).toEqual([600, 120]);
  });

  it("draws a member of other ranges or of none at its finest in each of the store's", () => {
    const store = levels([0, 2, 8], [60, 12, 6]);
    const other = member(levels([0, 5], [600, 120]));
    setStoreMemberLevels(other, store);
    expect(other.lodLevels.ref.value.map((l) => [l[0], l[1], l[2], l[5]])).toEqual([
      [0, 2, 600, 0],
      [2, 8, 600, 0],
      [8, Infinity, 600, 0],
    ]);
    expect(getMergeLodKey(other.lodLevels)).toBe(getMergeLodKey(ValueCell.create(store)));
    const none = member(NoStoreLevels, 300);
    setStoreMemberLevels(none, store);
    expect(none.lodLevels.ref.value.map((l) => l[2])).toEqual([300, 300, 300]);
    expect(getMergeLodKey(none.lodLevels)).toBe(getMergeLodKey(ValueCell.create(store)));
  });

  it('leaves a member of an object of no levels as it is', () => {
    const own = levels([0, 2], [60, 12]);
    const m = member(own);
    expect(setStoreMemberLevels(m, NoStoreLevels)).toBe(NoStoreLevels);
    expect(m.lodLevels.ref.value).toBe(own);
    expect(setStoreMemberLevels(member(NoStoreLevels), NoStoreLevels)).toBe(NoStoreLevels);
  });
});

// A store's objects (particle-store.md §2): a member in the object of its merge, the empty record in the others.

/** a ball's mesh of `radius`, with a coarser level of detail where `error` is given */
const ballMesh = (radius: number, detail = 1) => {
  const state = MeshBuilder.createState(256, 128);
  addSphere(state, Vec3(), radius, detail);
  return MeshBuilder.getMesh(state);
};
const ball = (radius = 2, error?: number): ParticleTarget => ({
  kind: 'shape',
  shape: Shape.create(
    'ball',
    {},
    error ? setMeshLodLevels(ballMesh(radius, 2), [{ mesh: ballMesh(radius, 0), error }], 1) : ballMesh(radius),
    () => Color(0xffffff),
    () => 1,
    () => '',
  ),
});

/** `target`'s member in `paged`'s objects: the type of the one whose it is, and the others' reaches and counts of it */
function memberObjects(paged: TargetSlotsObject, target: number) {
  const m = paged.store.pool.get(target);
  const own: string[] = [];
  const others: number[][] = [];
  for (const object of paged.renderObjects) {
    const source = object.merged.source!;
    const reach = source.paged!.reaches[m];
    const count = source.counts!.instanceCounts[m];
    if (reach >= 0) own.push(`${object.type}:${count}`);
    else others.push([reach, count, object.merged.records[m].drawCount.ref.value]);
  }
  return { own, others };
}

describe("a page store's objects", () => {
  const slots = (list: ParticleList) => ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]);

  it('draws targets of several kinds by an object each, a member in one', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const list = createList(
      new Map([
        [1, site()],
        [2, ball()],
        [3, site()],
      ]),
    );
    await paged.update(ctx, slots(list), theme, props);
    expect(paged.renderObjects.map((o) => o.type).sort()).toEqual(['mesh', 'spheres']);
    // a member its object's (its four instances), the empty record of no instances in the other
    expect(memberObjects(paged, 1)).toEqual({ own: ['spheres:4'], others: [[-1, 0, 0]] });
    expect(memberObjects(paged, 2)).toEqual({ own: ['mesh:4'], others: [[-1, 0, 0]] });
    expect(memberObjects(paged, 3)).toEqual({ own: ['spheres:4'], others: [[-1, 0, 0]] });
    paged.destroy();
    expect(paged.renderObjects).toEqual([]);
  });

  it('moves a member to the object of its new target in place: no page written, the objects kept', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const targets = new Map([
      [1, site()],
      [2, ball()],
      [3, site()],
    ]);
    const list = createList(targets);
    const before = slots(list);
    await paged.update(ctx, before, theme, props);
    const objects = [...paged.renderObjects];
    const add = vi.spyOn(ParticlePageStore.prototype, 'add').mockClear();
    // target 3 a ball as well: the mesh object's now, the spheres' record of it empty again
    await paged.update(ctx, retarget(before, list, new Map(targets).set(3, ball(3))), theme, props);
    expect(add).not.toHaveBeenCalled();
    expect(paged.renderObjects).toEqual(objects);
    expect(memberObjects(paged, 3)).toEqual({ own: ['mesh:4'], others: [[-1, 0, 0]] });
    expect(memberObjects(paged, 1)).toEqual({ own: ['spheres:4'], others: [[-1, 0, 0]] });
    add.mockRestore();
    paged.destroy();
  });

  it('gives meshes of other level ranges an object each, of one set of ranges', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const list = createList(
      new Map([
        [1, ball(2)],
        [2, ball(2, 3)],
        [3, ball(4, 3)],
      ]),
    );
    await paged.update(ctx, slots(list), theme, props);
    // one of no levels, the two of the same error's ranges together
    expect(paged.renderObjects.map((o) => o.type)).toEqual(['mesh', 'mesh']);
    const leveled = paged.renderObjects.find((o) => o.merged.source!.paged!.reaches[paged.store.pool.get(2)] >= 0)!;
    expect(leveled.merged.source!.paged!.reaches[paged.store.pool.get(3)]).toBeGreaterThan(0);
    expect(leveled.merged.source!.paged!.reaches[paged.store.pool.get(1)]).toBe(-1);
    paged.destroy();
  });

  it('past the objects a type has, draws a mesh of further ranges by the first of levels, at its finest', async () => {
    const paged = createTargetPagedObject(0, graphics);
    // a ball of no levels, then balls of an error each (ranges of their own): two more than the type's objects
    const n = MaxStoreTypeObjects + 2;
    const mapping = new Map<number, ParticleTarget>([[1, ball(2)]]);
    for (let k = 2; k <= n; ++k) mapping.set(k, ball(2, k));
    const list: ParticleList = {
      ...createList(mapping),
      count: n * 2,
      targets: Int32Array.from({ length: n * 2 }, (_, i) => 1 + Math.floor(i / 2)),
      targetInfo: new Map(Array.from({ length: n }, (_, k) => [k + 1, { name: `target ${k + 1}` }])),
      coordinates: Float32Array.from({ length: n * 6 }, (_, k) => k * 4),
    };
    await paged.update(ctx, ParticleSlots.create(list, 64, [pageOf(list, 0, n * 2)]), theme, props);
    expect(paged.renderObjects.length).toBe(MaxStoreTypeObjects);
    const ownerOf = (target: number) =>
      paged.renderObjects.find((o) => o.merged.source!.paged!.reaches[paged.store.pool.get(target)] >= 0)!;
    const ranges = (target: number) => {
      const record = ownerOf(target).merged.records[paged.store.pool.get(target)] as unknown as {
        lodLevels: ValueCell<LodLevelsValue>;
      };
      return record.lodLevels.ref.value.map((l) => [l[0], l[1]]);
    };
    const counts = (target: number) => {
      const record = ownerOf(target).merged.records[paged.store.pool.get(target)] as unknown as {
        lodLevels: ValueCell<LodLevelsValue>;
      };
      return record.lodLevels.ref.value.map((l) => l[2]);
    };
    // the last two in target 2's object (the first of levels): its ranges, their finest in each
    for (const t of [n - 1, n]) {
      expect(ownerOf(t)).toBe(ownerOf(2));
      expect(ranges(t)).toEqual(ranges(2));
      expect(new Set(counts(t)).size).toBe(1);
    }
    expect(new Set(counts(2)).size).toBe(2);
    expect(ownerOf(3)).not.toBe(ownerOf(2));
    paged.destroy();
  });

  it('keys a member by its kind, a mesh by its ranges, a tube by its finest grid', () => {
    const lod = (starts: number[]) =>
      ValueCell.create(
        Object.assign(
          starts.map((min, j): LodLevelsValue[0] => [min, starts[j + 1] ?? Infinity, 10, 1, 1, j * 10]),
          { pixelSize: 1, ranges: true, fade: 0 },
        ) as LodLevelsValue,
      );
    expect(getStoreObjectKey('spheres', { lodLevels: lod([0, 2]) })).toBe(getStoreObjectKey('spheres', {}));
    expect(getStoreObjectKey('mesh', { lodLevels: lod([0, 2]) })).toBe(
      getStoreObjectKey('mesh', { lodLevels: lod([0, 2]) }),
    );
    expect(getStoreObjectKey('mesh', { lodLevels: lod([0, 2]) })).not.toBe(
      getStoreObjectKey('mesh', { lodLevels: lod([0, 3]) }),
    );
    expect(getStoreObjectKey('tubes', { itemLevel: ValueCell.create(0) })).not.toBe(
      getStoreObjectKey('tubes', { itemLevel: ValueCell.create(1) }),
    );
    expect(MaxStoreTypeObjects).toBeGreaterThan(1);
  });
});
