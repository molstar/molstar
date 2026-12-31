/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { Clip } from '@molstar/core/util/clip';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ValueCell } from '@molstar/core/util/value-cell';
import type { MergedWants } from '@molstar/graphics/gl/renderable/merged-wants';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  type GraphicsRenderObject,
  getFinestMergedMembers,
  getMergedMembers,
  isMergedRenderObject,
} from '@molstar/graphics/gl/render-object';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList, ParticleSiteTrace, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { LevelsOnDemandTimes } from '../../../levels-on-demand.js';
import { createCartoonTarget } from '../target/cartoon.js';
import { ParticleTargetRepresentationProvider } from '../target/representation.js';
import { TargetBatchTimes } from '../target/target-batches.js';

// A list's surfaces made on the CPU as a view nears its targets: a turn at a time, each a task of the list's queue,
// the nearest first; a target's octahedron stands in till its surface is drawn. Cartoons drawn as meshes the same, their
// coarsest grid standing in.

const Times = { turnMs: TargetBatchTimes.turnMs, letGoCooldownMs: LevelsOnDemandTimes.letGoCooldownMs };
afterEach(() => {
  TargetBatchTimes.turnMs = Times.turnMs;
  LevelsOnDemandTimes.letGoCooldownMs = Times.letGoCooldownMs;
  vi.useRealTimers();
});

const Targets = 12;

/** targets of a few sites with a trace, target `t` of `t + 1` copies: what is drawn told apart by its count */
function createList(targetCount = Targets): ParticleList {
  let seed = 11;
  const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  const targets = Array.from({ length: targetCount }, (): ParticleTarget => {
    const count = 30;
    const positions = Float32Array.from({ length: count * 3 }, () => random() * 14);
    const trace = {
      count,
      positions,
      directions: Float32Array.from({ length: count * 3 }, (_, i) => (i % 3 === 2 ? 1 : 0)),
      kinds: Uint8Array.from({ length: count }, (_, i) => (i > 8 && i < 20 ? 1 : 0)),
      caps: Uint8Array.from({ length: count }, (_, i) => (i === 0 ? 1 : i === count - 1 ? 2 : 0)),
      before: Uint8Array.from({ length: count }, (_, i) => (i === 0 ? 0 : 1)),
      after: Uint8Array.from({ length: count }, (_, i) => (i === count - 1 ? 0 : 1)),
    } as unknown as ParticleSiteTrace;
    return { kind: 'sites', sites: { count, positions, radii: new Float32Array(count).fill(2), trace } };
  });
  const of = targets.flatMap((_, t) => Array.from({ length: t + 1 }, () => t));
  return {
    count: of.length,
    keys: Int32Array.from(of, (_, i) => i),
    targets: Int32Array.from(of),
    targetInfo: new Map(targets.map((_, t) => [t, {}])),
    targetMapping: new Map(targets.map((target, t) => [t, target])),
    coordinates: Float32Array.from({ length: of.length * 3 }, () => random() * 500),
    radii: new Float32Array(of.length).fill(1),
    getParticleLabel: (i) => `${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

const context = {
  colorThemeRegistry: ColorTheme.createRegistry(),
  sizeThemeRegistry: SizeTheme.createRegistry(),
} as never;

/** a backend without tubes */
const graphics = {
  capabilities: { fragDepth: true },
  isProgramSupported: () => false,
} as unknown as GraphicsContext;

type Values = {
  readonly instanceCount: ValueCell<number>;
  readonly drawCount: ValueCell<number>;
  readonly aPosition: ValueCell<Float32Array>;
  readonly elements: ValueCell<Uint32Array>;
  readonly lodLevels: ValueCell<LodLevelsValue>;
};

async function create(type: 'gaussian-surface' | 'cartoon' = 'gaussian-surface', targetCount = Targets) {
  const list = createList(targetCount);
  const defaults = PD.getDefaultValues(ParticleTargetRepresentationProvider.getParams(context, list));
  const structure = { ...defaults.structure, type, tryUseGpu: false, lodTolerance: 4 };
  const repr = ParticleTargetRepresentationProvider.factory(context, ParticleTargetRepresentationProvider.getParams);
  repr.setGraphics?.(graphics);
  await repr.createOrUpdate({ ...defaults, pageStore: 'off' as const, structure }, list).run();
  const members = (o: GraphicsRenderObject) =>
    (isMergedRenderObject(o) ? getMergedMembers(o) : [o]).map((m) => m.values as unknown as Values);
  const wantsOf = (o: GraphicsRenderObject) => (isMergedRenderObject(o) ? (o.merged.wants as MergedWants) : undefined);
  const far = () => (repr.renderObjects as GraphicsRenderObject[]).find((o) => wantsOf(o))!;
  /** the targets drawn by a surface of their own, in the order made */
  const near = () =>
    (repr.renderObjects as GraphicsRenderObject[])
      .filter((o) => !wantsOf(o))
      .flatMap(members)
      .map((v) => ({ target: v.instanceCount.ref.value - 1, values: v }));
  return {
    repr,
    list,
    structure,
    wants: () => wantsOf(far())!,
    far: () => members(far()).map((v) => ({ target: v.instanceCount.ref.value - 1, values: v })),
    /** what an export reads: each member's finest geometry (`getFinestMergedMembers`) */
    exported: () =>
      (repr.renderObjects as GraphicsRenderObject[])
        .flatMap((o) => (isMergedRenderObject(o) ? getFinestMergedMembers(o) : [o]) as GraphicsRenderObject[])
        .map((m) => m.values as unknown as Values)
        .filter((v) => v.drawCount.ref.value > 0),
    near,
    /** the targets neither their octahedron stands in for nor a surface of their own draws */
    missing() {
      const drawn = new Set(near().map((n) => n.target));
      return members(far())
        .filter((v) => !(v.lodLevels.ref.value[0][2] > 0))
        .map((v) => v.instanceCount.ref.value - 1)
        .filter((t) => !drawn.has(t));
    },
    /** the targets drawn by both */
    twice() {
      const stands = members(far()).filter((v) => v.lodLevels.ref.value[0][2] > 0);
      const standing = new Set(stands.map((v) => v.instanceCount.ref.value - 1));
      return near()
        .map((n) => n.target)
        .filter((t) => standing.has(t));
    },
    /** `targets` told wanted at `level`, their finest, the higher the number the nearer */
    tell(targets: readonly number[], level = 0) {
      const w = wantsOf(far())!;
      const at = members(far()).map((v) => v.instanceCount.ref.value - 1);
      w.want(
        targets.map((t) => at.indexOf(t)),
        targets.map(() => level),
        targets.map((t) => 1000 - t),
      );
    },
  };
}

const all = Array.from({ length: Targets }, (_, t) => t);
const nextTurn = () => new Promise<void>((resolve) => setImmediate(resolve));

describe("a list's surfaces made as a view nears", () => {
  it('are made a turn at a time, the nearest first, each target drawn by one or the other at any time', async () => {
    TargetBatchTimes.turnMs = 0;
    const { repr, wants, near, missing, tell } = await create();
    expect(near()).toEqual([]);
    expect(missing()).toEqual([]);
    tell(all);
    const made = wants().whenMade!()!;
    let done = false;
    void made.then(() => (done = true));
    let first: number[] | undefined;
    const counts = new Set<number>();
    while (!done) {
      expect(missing()).toEqual([]);
      if (near().length > 0) first ??= near().map((n) => n.target);
      counts.add(wants().madeCount!());
      await nextTurn();
    }
    // drawn as soon as one is made, not once all are
    expect(first).toEqual([Targets - 1]);
    expect(counts.size).toBeGreaterThan(Targets / 2);
    expect(near().map((n) => n.target)).toEqual([...all].reverse());
    expect(missing()).toEqual([]);
    expect(wants().whenMade!()).toBeUndefined();
    repr.destroy();
  });

  it('let an update of the list come between, and come to what they are made at once', async () => {
    const surfaces = async (turnMs: number, update: boolean) => {
      TargetBatchTimes.turnMs = turnMs;
      const { repr, wants, near, missing, twice, tell } = await create();
      tell(all);
      const made = wants().whenMade!()!;
      if (update) {
        while (wants().madeCount!() < 2) await nextTurn();
        await repr.createOrUpdate({ alpha: 0.9 }).run();
        expect(wants().madeCount!()).toBeLessThan(Targets);
        expect(missing()).toEqual([]);
        // those made and not drawn yet too
        expect(twice()).toEqual([]);
      }
      await made;
      expect(missing()).toEqual([]);
      const out = near()
        .sort((a, b) => a.target - b.target)
        .map(({ target, values }) => ({
          target,
          draws: values.drawCount.ref.value,
          positions: values.aPosition.ref.value.slice(),
        }));
      repr.destroy();
      return out;
    };
    const atOnce = await surfaces(Infinity, false);
    expect(atOnce.map((s) => s.target)).toEqual(all);
    expect(await surfaces(0, true)).toEqual(atOnce);
  });

  it('are not made of the targets no view told for a while, but where one waits for them', async () => {
    TargetBatchTimes.turnMs = 0;
    LevelsOnDemandTimes.letGoCooldownMs = 0;
    for (const isWaited of [false, true]) {
      const { repr, wants, near, missing, tell } = await create();
      tell(all);
      // an image's view, the canvas's another
      const made = isWaited ? wants().whenMade!()! : undefined;
      while (wants().madeCount!() < 1) await nextTurn();
      tell([0]);
      while (!near().some((n) => n.target === 0)) await nextTurn();
      await made;
      if (isWaited) expect(near().length).toBe(Targets);
      else expect(near().length).toBeLessThan(Targets);
      expect(missing()).toEqual([]);
      repr.destroy();
    }
  });

  it('are not drawn in place of a list with templates that came as some were not drawn yet', async () => {
    TargetBatchTimes.turnMs = 0;
    const expanding = { ...graphics, resources: { limits: { maxTextureSize: 4096 } } } as unknown as GraphicsContext;
    (expanding as { capabilities: object }).capabilities = { fragDepth: true, instanceExpansion: true };
    const { repr, wants, tell } = await create();
    repr.setGraphics?.(expanding);
    tell(all);
    while (wants().madeCount!() < 4) await nextTurn();
    const nested = {
      ...createList(),
      count: 2,
      keys: Int32Array.of(0, 1),
      targets: Int32Array.of(1, 1),
      targetInfo: new Map([[1, {}]]),
      targetMapping: new Map([[1, { kind: 'particles', particles: createList(), center: Vec3() }]]),
      coordinates: Float32Array.of(0, 0, 0, 900, 0, 0),
      radii: Float32Array.of(1, 1),
    } as unknown as ParticleList;
    await repr.createOrUpdate({}, nested).run();
    const count = repr.renderObjects.length;
    expect(count).toBeGreaterThan(0);
    for (let i = 0; i < 20; ++i) await nextTurn();
    expect(repr.renderObjects.length).toBe(count);
    repr.destroy();
  });

  it('are cut where a clip moved to as some were not drawn yet', { tags: ['medium'] }, async () => {
    TargetBatchTimes.turnMs = 0;
    // more than a merged object of them takes
    const { repr, wants, tell } = await create('gaussian-surface', 80);
    const clip = (x: number): Clip.Props => ({
      variant: 'pixel',
      objects: [
        {
          type: 'plane',
          invert: false,
          position: Vec3.create(x, 0, 0),
          rotation: { axis: Vec3.create(1, 0, 0), angle: 0 },
          scale: Vec3.create(1, 1, 1),
          transform: Mat4.identity(),
        },
      ],
    });
    const cuts = () =>
      (repr.renderObjects as GraphicsRenderObject[]).map((o) => {
        const values = (isMergedRenderObject(o) ? o.shared : o.values) as { clipObjects: ValueCell<Clip.Objects> };
        return values.clipObjects.ref.value.position[0];
      });
    await repr.createOrUpdate({ clip: clip(1) }).run();
    tell(Array.from({ length: 80 }, (_, t) => t));
    while (wants().madeCount!() < 70) await nextTurn();
    await repr.createOrUpdate({ clip: clip(2) }).run();
    await wants().whenMade!();
    expect(cuts().length).toBeGreaterThan(2);
    expect(new Set(cuts())).toEqual(new Set([2]));
    repr.destroy();
  });

  it('let go over the memory amid an update that pauses are drawn once after it', async () => {
    LevelsOnDemandTimes.letGoCooldownMs = 0;
    const { repr, structure, wants, near, missing, twice, tell } = await create();
    // a frame's view amid it, early and late: some targets of the update done, others to come
    for (const at of [0.2, 0.5, 0.8]) {
      const update = async (resolution: number, onTurn?: (i: number) => void) => {
        let isDone = false;
        const props = { ...structure, lodNearMemory: 0.001, resolution, quality: 'custom' };
        const run = repr
          .createOrUpdate({ structure: props, quality: 'custom' } as never)
          .run(() => {}, 1)
          .then(() => (isDone = true));
        let turns = 0;
        while (!isDone) {
          await nextTurn();
          onTurn?.(turns);
          ++turns;
        }
        await run;
        return turns;
      };
      tell(all);
      await wants().whenMade!();
      const turns = await update(0.6);
      tell(all);
      await wants().whenMade!();
      expect(turns).toBeGreaterThan(5);
      const tellAt = Math.floor(turns * at);
      await update(0.61, (i) => i === tellAt && tell([0]));
      expect(twice()).toEqual([]);
      tell([0]);
      while (near().length > 1) await nextTurn();
      expect(twice()).toEqual([]);
      expect(missing()).toEqual([]);
    }
    repr.destroy();
  });

  it('are made but one that fails, drawn as before', async () => {
    const logged = vi.spyOn(console, 'error').mockImplementation(() => {});
    const { repr, list, wants, near, missing, tell } = await create();
    const failing = list.targetMapping!.get(5) as { sites: object };
    Object.defineProperty(failing.sites, 'positions', {
      get() {
        throw new Error('no positions');
      },
    });
    for (let i = 0; i < 2; ++i) {
      tell(all);
      await wants().whenMade!();
    }
    expect(near().map((n) => n.target)).toEqual(all.filter((t) => t !== 5).reverse());
    expect(missing()).toEqual([]);
    // not tried at every view
    expect(logged).toHaveBeenCalledTimes(1);
    repr.destroy();
  });

  it('are drawn on, let go and made again as before where an update of the list failed midway', async () => {
    LevelsOnDemandTimes.letGoCooldownMs = 0;
    for (const type of ['gaussian-surface', 'cartoon'] as const) {
      const { repr, list, structure, wants, near, missing, twice, tell } = await create(type);
      const props = { ...structure, lodNearMemory: 0.0001, quality: 'custom' };
      await repr.createOrUpdate({ structure: props, quality: 'custom' } as never, list).run();
      tell(all);
      await wants().whenMade!();
      const failing = list.targetMapping!.get(6) as { sites: object };
      const { sites } = failing;
      const bad = () => {
        throw new Error('no sites');
      };
      Object.defineProperty(failing, 'sites', { configurable: true, get: bad });
      const other = { ...props, resolution: 1.7, radialSegments: 9 };
      await expect(repr.createOrUpdate({ structure: other } as never, list).run()).rejects.toThrow('no sites');
      Object.defineProperty(failing, 'sites', { configurable: true, value: sites });
      expect([missing(), twice()]).toEqual([[], []]);
      tell([1]);
      while (near().length > 1) await nextTurn();
      expect([near()[0].target, missing(), twice()]).toEqual([1, [], []]);
      tell([2, 1]);
      await wants().whenMade!();
      expect(near().some((n) => n.target === 2)).toBe(true);
      expect([missing(), twice()]).toEqual([[], []]);
      repr.destroy();
    }
  });

  it('are let go for a still view though one waited for them after another', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'hrtime'] });
    LevelsOnDemandTimes.letGoCooldownMs = 200;
    const { repr, list, structure, wants, near, tell } = await create('cartoon');
    const props = { ...structure, lodNearMemory: 0.0001, quality: 'custom' };
    await repr.createOrUpdate({ structure: props, quality: 'custom' } as never, list).run();
    // a canvas: the view tells again where the wants are of another version
    let version = -1;
    let view: readonly [targets: readonly number[], level: number] = [all, 1];
    const frame = () => {
      if (wants().version === version) return;
      version = wants().version;
      tell(...view);
    };
    const look = (...to: typeof view) => {
      view = to;
      version = -1;
      frame();
      return wants().whenMade!();
    };
    await look(all, 1);
    look([1], 1);
    vi.advanceTimersByTime(150);
    await look([1], 0);
    for (let i = 0; i < 100; ++i) {
      frame();
      vi.advanceTimersByTime(16);
      await nextTurn();
    }
    expect(near().map((n) => n.target)).toEqual([1]);
    repr.destroy();
  });

  it('are all let go though some were to be, amid an update', async () => {
    LevelsOnDemandTimes.letGoCooldownMs = 0;
    const { repr, structure, wants, near, missing, tell } = await create();
    const update = (resolution: number) => {
      const props = { ...structure, lodNearMemory: 0.001, resolution, quality: 'custom' };
      return repr.createOrUpdate({ structure: props, quality: 'custom' } as never).run(() => {}, 1);
    };
    await update(0.6);
    tell(all);
    await wants().whenMade!();
    let isDone = false;
    const updated = update(0.61).then(() => (isDone = true));
    await nextTurn();
    tell([0]);
    // till what lets go of the others is queued, behind the update
    while (wants().whenMade!() === undefined) await nextTurn();
    wants().letGoAll!();
    expect(isDone).toBe(false);
    await wants().whenMade!();
    expect([near(), missing()]).toEqual([[], []]);
    await updated;
    repr.destroy();
  });
});

/** the corners of what is drawn of `values` where a pixel covers `y` Å, a triangle after another, by its levels */
function getDrawn(values: Values, y: number) {
  const out: string[] = [];
  const level = values.lodLevels.ref.value.find((l) => y >= l[0] && y < l[1])!;
  const positions = values.aPosition.ref.value;
  const elements = values.elements.ref.value;
  const first = level[5] ?? 0;
  for (let i = first; i < first + level[2]; ++i)
    out.push(Array.from(positions.subarray(3 * elements[i], 3 * elements[i] + 3)).join());
  return out;
}

describe("a list's cartoons as meshes, made as a view nears", () => {
  /** each target's cartoon with every grid in one mesh, as without a view (no backend) */
  async function whole(props: { readonly lodTolerance: number }, list: ParticleList) {
    const meshes: Values[] = [];
    for (const target of list.targetMapping!.values()) {
      const ctx = { runtime: SyncRuntimeContext };
      const mesh = (await createCartoonTarget(ctx, target as never, props as never, 'cartoon-mesh')) as Mesh;
      meshes.push({
        aPosition: mesh.vertexBuffer,
        elements: mesh.indexBuffer,
        lodLevels: mesh.lodLevels,
      } as unknown as Values);
    }
    return meshes;
  }

  it('are drawn as the meshes of all their grids are at every size, once made', { tags: ['medium'] }, async () => {
    const { repr, list, structure, near, far, tell, wants, missing } = await create('cartoon');
    const meshes = await whole(structure, list);
    const levels = meshes[0].lodLevels.ref.value;
    expect(levels.length).toBeGreaterThan(2);
    const start = levels[levels.length - 1][0];
    // the coarsest grid alone at first, before its range too
    expect(near()).toEqual([]);
    for (const { target, values } of far()) {
      const coarsest = getDrawn(meshes[target], start);
      expect(coarsest.length).toBeGreaterThan(0);
      expect(values.elements.ref.value.length).toBe(coarsest.length);
      for (const y of [0, start * 0.5, start, start * 9]) expect(getDrawn(values, y)).toEqual(coarsest);
    }
    // half of them from a coarser grid on
    const last = levels.length - 2;
    tell(all.filter((t) => t % 2 === 0));
    tell(
      all.filter((t) => t % 2 === 1),
      last,
    );
    await wants().whenMade!();
    expect(missing()).toEqual([]);
    const nearOf = new Map(near().map((n) => [n.target, n.values]));
    const farOf = new Map(far().map((n) => [n.target, n.values]));
    for (const t of all) {
      const from = t % 2 === 0 ? 0 : last;
      for (const [j, l] of levels.entries()) {
        for (const y of [l[0], Math.min(l[1], l[0] + 9) * 0.999]) {
          // a finer grid than made: the finest made in its place
          const expected = getDrawn(meshes[t], j < from ? levels[from][0] : y);
          expect([...getDrawn(nearOf.get(t)!, y), ...getDrawn(farOf.get(t)!, y)]).toEqual(expected);
        }
      }
    }
    repr.destroy();
  });

  it('are made of all their copies, whatever the view, and held at the finest for an export', {
    tags: ['medium'],
  }, async () => {
    const { repr, list, structure, near, wants, exported, tell } = await create('cartoon');
    const meshes = await whole(structure, list);
    // a view of the copies about a corner, some made for it
    const plane = Plane3D.create(Vec3.create(0, 0, -1), 0);
    const frustum = Frustum3D.create(
      Plane3D.create(Vec3.create(1, 0, 0), 60),
      Plane3D.create(Vec3.create(-1, 0, 0), 60),
      Plane3D.create(Vec3.create(0, 1, 0), 60),
      Plane3D.create(Vec3.create(0, -1, 0), 60),
      Plane3D.create(Vec3.create(0, 0, -1), 0),
      Plane3D.create(Vec3.create(0, 0, 1), 1e5),
    );
    const lod = { depthScale: 0.01, pixelSize: 0, version: 1, still: false };
    wants().view!(plane, frustum, lod);
    tell(all.slice(6), 1);
    await wants().whenMade!();
    // none missing where the view jumps to another
    expect(near().map((n) => n.values.instanceCount.ref.value - 1)).toEqual(all.slice(6).reverse());
    const written = () =>
      exported()
        .map((v) => v.instanceCount.ref.value - 1)
        .sort((a, b) => a - b);
    expect(written()).toEqual(all);

    const release = wants().holdFinest!();
    await wants().whenMade!();
    // a view told meanwhile lets none go
    wants().view!(plane, frustum, { ...lod, version: 2 });
    await nextTurn();
    const out = exported().sort((a, b) => a.instanceCount.ref.value - b.instanceCount.ref.value);
    expect(written()).toEqual(all);
    for (const t of all) expect(getDrawn(out[t], 0)).toEqual(getDrawn(meshes[t], 0));
    expect(wants().whenMade!()).toBeUndefined();

    // another list as they are held, its targets found one after another
    const other = createList();
    let isDone = false;
    const update = repr
      .createOrUpdate({}, other)
      .run(() => {}, 1)
      .then(() => (isDone = true));
    // amid it: it pauses rarely, so step by step
    for (let i = 1; wants().whenMade!() === undefined && !isDone; ++i) await (i % 50 === 0 ? nextTurn() : undefined);
    expect(isDone).toBe(false);
    await wants().whenMade!();
    await update;
    for (const v of exported()) expect(getDrawn(v, 0)).toEqual(getDrawn(meshes[v.instanceCount.ref.value - 1], 0));
    expect(written()).toEqual(all);
    release();
    repr.destroy();
  });

  it('are made no further for an export given up', async () => {
    TargetBatchTimes.turnMs = 0;
    const { repr, wants, near } = await create('cartoon');
    const release = wants().holdFinest!();
    const made = wants().whenMade!()!;
    while (wants().madeCount!() < 2) await nextTurn();
    release();
    await made;
    expect(near().length).toBeLessThan(Targets);
    repr.destroy();
  });
});
