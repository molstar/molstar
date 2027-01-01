/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { ValueCell } from '@molstar/core/util/value-cell';
import { getArenaKey } from '@molstar/graphics/gl/renderable/merge-key';
import { createStoreSurfaceLevels, getTargetSurfaceCost } from '../target/paged-surface-levels.js';
import { LevelsOnDemandTurnCost } from '../../../levels-on-demand.js';
import { GaussianSurfaceTargetGpuLevelGrids } from '../target/surface-gpu-levels.js';

const theme = { size: { granularity: 'uniform', size: () => 1.7, props: {} } } as any;

// A page store's surface levels: each level's entry names the level whose surface draws it (`LodLevelsValue` `level`,
// the Debug Levels tint), not the level asked.

describe("a store's surface levels", () => {
  it('name the level whose surface draws each: the coarsest where no finer one is made', () => {
    const host = {
      make: async () => undefined,
      written() {},
      release() {},
      told() {},
      run: async () => {},
      getMemory: () => 0,
      isLive: () => true,
    };
    const levels = createStoreSurfaceLevels(host);
    const props = { lodTolerance: 2, tryUseGpu: true, quality: 'auto', resolution: 1 } as any;
    expect(levels.add(1, { kind: 'shape' } as any, props, theme)).toBeDefined();
    const arena = { vertexArena: {} };
    const values = {
      drawCount: ValueCell.create(300),
      drawIndirect: ValueCell.create({ count: 300, firstIndex: 0 }),
      uIsoTableBase: ValueCell.create(0),
      meta: ValueCell.create({ arena }),
    };
    levels.setMember(1, { renderObject: { values }, geometry: {} } as any);
    const value = levels.getLevels(1, getArenaKey(values as never), values, () => true)!;
    // the grids, then the far octahedron (the coarsest: the member's)
    const count = GaussianSurfaceTargetGpuLevelGrids.length + 1;
    expect(value).toHaveLength(count);
    // every level drawn by the coarsest's surface, its index the tint's
    expect(value.map((l) => l[6])).toEqual(new Array(count).fill(count - 1));
    expect(value.map((l) => l[2])).toEqual(new Array(count).fill(300));
    levels.dispose();
  });
});

/** surface levels of targets `ids`, the surfaces its host makes settled by hand; a batch open till its scope is closed */
function createBatched(ids: readonly number[]) {
  type Making = { id: number; resolve: (member: any) => void; reject: (e: unknown) => void; batch: number };
  const making: Making[] = [];
  const released: unknown[] = [];
  const state = { live: true, open: false, batches: 0 };
  let turns: Promise<void> = Promise.resolve();
  const createMember = () => ({
    renderObject: {
      values: {
        drawCount: ValueCell.create(300),
        drawIndirect: ValueCell.create({ count: 300, firstIndex: 0 }),
        uIsoTableBase: ValueCell.create(0),
        meta: ValueCell.create({ arena: { vertexArena: {}, active: ValueCell.create(undefined) } }),
      },
    },
    geometry: {},
  });
  const levels = createStoreSurfaceLevels({
    make: (id) =>
      new Promise((resolve, reject) => {
        making.push({ id, resolve, reject, batch: state.open ? state.batches : 0 });
      }),
    openBatch() {
      state.open = true;
      state.batches += 1;
      return { close: () => (state.open = false) };
    },
    written() {},
    release: (member) => released.push(member),
    told() {},
    run: (turn) => (turns = turn(undefined as never)),
    getMemory: () => 0,
    isLive: () => state.live,
  });
  const props = { lodTolerance: 2, tryUseGpu: true, quality: 'auto', resolution: 1 } as any;
  const add = (id: number) => {
    levels.add(id, { kind: 'shape' } as any, props, theme);
    levels.setMember(id, createMember() as any);
  };
  for (const id of ids) add(id);
  const coarsest = GaussianSurfaceTargetGpuLevelGrids.length;
  return {
    levels,
    making,
    released,
    state,
    add,
    createMember,
    /** the targets' coarsest grid wanted, the turn that makes them started */
    async want() {
      levels.tell(
        ids,
        ids.map(() => coarsest - 1),
        ids.map((id) => id),
      );
      await vi.advanceTimersByTimeAsync(1);
    },
    turn: () => turns,
  };
}

describe("a turn's surfaces", () => {
  beforeEach(() => {
    vi.useFakeTimers();
  });
  afterEach(() => {
    vi.useRealTimers();
  });

  it('are started together in a batch, closed before they are waited for', async () => {
    const { levels, making, state, want, turn, createMember, released } = createBatched([1, 2, 3]);
    await want();
    expect(making.map((m) => m.id)).toEqual([1, 2, 3]);
    expect(making.map((m) => m.batch)).toEqual([1, 1, 1]);
    expect(state.open).toBe(false);
    const members = making.map(() => createMember());
    making.forEach((m, i) => m.resolve(members[i]));
    await turn();
    for (const id of [1, 2, 3]) expect(levels.getSurfaces(id).map((s) => s.member)).toEqual([members[id - 1]]);
    expect(released).toEqual([]);
    levels.dispose();
  });

  it('are kept where another of the batch failed, the failed one alone made again', async () => {
    const { levels, making, want, turn, createMember, released } = createBatched([1, 2]);
    await want();
    const member = createMember();
    making[0].reject(new Error('make failed'));
    making[1].resolve(member);
    await turn();
    expect(levels.getSurfaces(1)).toEqual([]);
    await want();
    expect(making.map((m) => m.id)).toEqual([1, 2, 1]);
    const again = createMember();
    making[2].resolve(again);
    await turn();
    expect(levels.getSurfaces(1).map((s) => s.member)).toEqual([again]);
    expect(levels.getSurfaces(2).map((s) => s.member)).toEqual([member]);
    expect(released).toEqual([]);
    levels.dispose();
  });

  it("draw another store's target till the first of its own does, then each store's let go", async () => {
    const before = createBatched([1]);
    await before.want();
    const member = before.createMember();
    before.making[0].resolve(member);
    await before.turn();
    const drawn = before.levels.getDrawn(1)!;
    expect(drawn.filter((m) => m)).toEqual([member]);

    const { levels, making, want, turn, createMember, released } = createBatched([1]);
    expect(levels.getDrawn(1)).toBe(undefined);
    expect(levels.getLevelProps(1)).toHaveLength(drawn.length);
    levels.setBefore(1, [...drawn]);
    expect(levels.getSurfaces(1).map((s) => s.member)).toEqual([member]);
    // handed on again, none of its own made yet
    expect(levels.getDrawn(1)).toEqual(drawn);
    await want();
    expect(released).toEqual([]);
    const own = createMember();
    making[0].resolve(own);
    await turn();
    expect(levels.getSurfaces(1).map((s) => s.member)).toEqual([own]);
    expect(released).toEqual([member]);
    levels.dispose();
    before.levels.dispose();
  });

  it('are released where their target was made again meanwhile, and all where nothing is live', async () => {
    const { levels, making, want, turn, createMember, released, add, state } = createBatched([1, 2]);
    await want();
    const first = making.map(() => createMember());
    add(1);
    making.forEach((m, i) => m.resolve(first[i]));
    await turn();
    expect(released).toEqual([first[0]]);
    expect(levels.getSurfaces(1)).toEqual([]);
    expect(levels.getSurfaces(2).map((s) => s.member)).toEqual([first[1]]);

    await want();
    expect(making.map((m) => m.id)).toEqual([1, 2, 1]);
    const last = createMember();
    state.live = false;
    making[2].resolve(last);
    await turn();
    expect(released).toEqual([first[0], last]);
    levels.dispose();
  });

  it('are bounded by their number and their elements', () => {
    expect(getTargetSurfaceCost(1000)).toBeLessThan(LevelsOnDemandTurnCost / 100);
    // many small ones, or one large one
    expect(getTargetSurfaceCost(0)).toBeGreaterThan(0);
    expect(getTargetSurfaceCost(2 ** 20)).toBeGreaterThan(LevelsOnDemandTurnCost);
  });
});
