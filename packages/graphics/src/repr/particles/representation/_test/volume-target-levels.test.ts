/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  type GraphicsRenderObject,
  getFinestMergedMembers,
  getMergedMembers,
  isMergedRenderObject,
} from '@molstar/graphics/gl/render-object';
import type { MergedWants } from '@molstar/graphics/gl/renderable/merged-wants';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { type Grid, Volume } from '@molstar/model/model/volume';
import {
  createParticleTargetPropsProvider,
  getListLodMemory,
  getVolumeTargetLod,
  type ParticleTargetRepresentationProps,
} from '../target/params.js';
import { getSurfaceTargetGpuLevels } from '../target/surface-gpu-levels.js';
import { getMaxParticleRadius } from '../target/particle-transform.js';
import { ParticleTargetRepresentationProvider } from '../target/representation.js';
import { TargetBatchTimes } from '../target/target-batches.js';
import {
  getVolumeDotStrideStep,
  getVolumeTargetFarStart,
  getVolumeTargetGpuLevels,
  getVolumeTargetStarts,
  type VolumeTargetProps,
  volumeTargetGeometryPropsChanged,
  VolumeTargetSlots,
} from '../target/volume.js';

const { turnMs } = TargetBatchTimes;
afterEach(() => {
  TargetBatchTimes.turnMs = turnMs;
});

/** A ball of `n`³ points, `spacing` apart */
function createVolume(n: number, spacing = 2): Volume {
  const space = Tensor.Space([n, n, n], [2, 1, 0], Float32Array);
  const data = space.create();
  const c = (n - 1) / 2;
  for (let k = 0; k < n; k++) {
    for (let j = 0; j < n; j++) {
      for (let i = 0; i < n; i++) space.set(data, i, j, k, 1 - Math.hypot(i - c, j - c, k - c) / (0.8 * c));
    }
  }
  return {
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.fromScaling(Mat4(), Vec3.create(spacing, spacing, spacing)) },
      cells: Tensor.create(space, data),
      stats: { min: -1, max: 1, mean: 0, sigma: 0.5 },
    } satisfies Grid,
    instances: [{ transform: Mat4.identity() }],
    sourceData: { kind: 'test', name: 'test', data: {} } as never,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

const volumeOf = (n: number): ParticleTarget => ({ kind: 'volume', volume: createVolume(n) });
const sites = (): ParticleTarget => {
  const positions = Float32Array.from({ length: 90 }, (_, i) => (i * 7919) % 41);
  return { kind: 'sites', sites: { count: 30, positions, radii: new Float32Array(30).fill(2) } };
};

/** target `t` of `t + 1` copies: what is drawn told apart by its count */
function createList(targets: readonly ParticleTarget[], radii?: Float32Array) {
  const of = targets.flatMap((_, t) => Array.from({ length: t + 1 }, () => t));
  const list = Particle.create({
    coordinates: Float32Array.from({ length: of.length * 3 }, (_, i) => ((i * 7919) % 97) * 20),
    targets: Int32Array.from(of),
    targetMapping: new Map(targets.map((t, i) => [i, t])),
  });
  return radii ? { ...list, radii } : list;
}

const context = {
  colorThemeRegistry: ColorTheme.createRegistry(),
  sizeThemeRegistry: SizeTheme.createRegistry(),
} as never;

const getDefaults = (list: ReturnType<typeof createList>) =>
  PD.getDefaultValues(
    ParticleTargetRepresentationProvider.getParams(context, list),
  ) as unknown as ParticleTargetRepresentationProps;

const getProps = (props: Partial<VolumeTargetProps> = {}) =>
  ({
    ...getDefaults(createList([volumeOf(8)])).volume,
    isoValue: Volume.IsoValue.absolute(0.3),
    ...props,
  }) as unknown as VolumeTargetProps;

describe("the levels of a volume target's isosurface", () => {
  it('start where half of a cell is the tolerance, farther for larger copies', () => {
    const volume = createVolume(64);
    const starts = getVolumeTargetStarts(volume, getProps({ lodTolerance: 4 }));
    // cells of 2, about 4, 8, .. Å (the coarser ones' ends the grid's own)
    [0, 0.5, 1, 2].forEach((start, j) => expect(Math.abs(starts[j] - start)).toBeLessThanOrEqual(0.05 * start));
    expect(getVolumeTargetStarts(volume, getProps({ lodTolerance: 2 }))[1]).toBeCloseTo(2 * starts[1], 8);
    expect(getVolumeTargetStarts(volume, getProps({ lodTolerance: 4, lodScale: 3 }))[2]).toBeCloseTo(3 * starts[2], 8);
    const far = getVolumeTargetFarStart(volume, getProps());
    expect(getVolumeTargetFarStart(volume, getProps({ lodScale: 3 }))).toBeCloseTo(3 * far, 8);
  });

  it('are as many for every volume, those a small one lacks of no range', () => {
    for (const n of [6, 24, 64]) {
      const volume = createVolume(n);
      const { levels, count, costs } = getVolumeTargetGpuLevels(volume, getProps({ lodTolerance: 4 }))!;
      expect(levels.length).toBe(VolumeTargetSlots);
      expect(costs.length).toBe(VolumeTargetSlots);
      expect(count).toBe(Math.min(VolumeTargetSlots, getVolumeTargetStarts(volume, getProps()).length));
      const ranges = levels.map((l) => (l as unknown as { lodRange: readonly number[] }).lodRange);
      for (let j = 0; j < levels.length; ++j) {
        if (j < count) expect(ranges[j][0]).toBeLessThan(ranges[j][1]);
        else expect(ranges[j].slice(0, 2)).toEqual([Infinity, Infinity]);
      }
    }
    expect(getVolumeTargetGpuLevels(createVolume(24), getProps({ lodTolerance: 0 }))).toBeUndefined();
  });

  it('are as many as those of the surfaces of structures they are merged with', () => {
    const list = createList([volumeOf(8), sites()]);
    const defaults = getDefaults(list);
    const [volume, atoms] = [0, 1].map((t) => list.targetMapping!.get(t)!);
    for (const structure of [
      { type: 'gaussian-surface' },
      { type: 'blob-surface' },
      { type: 'blob-surface', blobSize: 1 },
      { type: 'blob-surface', adjustResolution: false },
    ]) {
      const props = { ...defaults, structure: { ...defaults.structure, ...structure } } as typeof defaults;
      const lod = getVolumeTargetLod(props, list.targetMapping!);
      expect(lod).toEqual({ lodScale: 1 });
      for (const lodFirst of [0, 2]) {
        const getOwn = createParticleTargetPropsProvider(props, lodFirst, lod);
        const own = getSurfaceTargetGpuLevels({ ...getOwn(atoms), tryUseGpu: true, lodTolerance: 4 } as never)!;
        expect(own.length).toBe(VolumeTargetSlots);
        expect(getVolumeTargetGpuLevels(createVolume(8), getOwn(volume))!.levels.length).toBe(VolumeTargetSlots);
      }
      // without volumes its own alone
      const alone = createList([sites()]).targetMapping!;
      expect(getVolumeTargetLod(props, alone)).toBeUndefined();
      const own = createParticleTargetPropsProvider(props, 1)(atoms);
      expect(getSurfaceTargetGpuLevels({ ...own, tryUseGpu: true, lodTolerance: 4 } as never)!.length).toBeLessThan(
        VolumeTargetSlots,
      );
    }
  });

  it('are by the largest copy where copies are of sizes', () => {
    const list = createList([volumeOf(8), volumeOf(8)], Float32Array.of(1, 4, 2));
    const defaults = getDefaults(list);
    const scaled = { ...defaults, volume: { ...defaults.volume, scaleByRadius: true } };
    const radius = () => getMaxParticleRadius(list);
    expect(getVolumeTargetLod(scaled, list.targetMapping!, radius)?.lodScale).toBe(4);
    // rounded up, a fifth at most: the same for radii that change a little
    const lodScaleOf = (r: number) => getVolumeTargetLod(scaled, list.targetMapping!, () => r)!.lodScale;
    expect(lodScaleOf(3.6)).toBe(4);
    for (const r of [0.013, 0.7, 1, 3, 170]) {
      expect(lodScaleOf(r) / r).toBeGreaterThanOrEqual(1);
      expect(lodScaleOf(r) / r).toBeLessThan(1.2);
    }
    expect(lodScaleOf(0)).toBe(1);
    const plain = { ...defaults, volume: { ...defaults.volume, scaleByRadius: false } };
    expect(getVolumeTargetLod(plain, list.targetMapping!, radius)?.lodScale).toBe(1);
  });

  it('are kept within the memory of the kinds a list has', () => {
    const volumes = createList([volumeOf(8)]).targetMapping!;
    const mixed = createList([volumeOf(8), sites()]).targetMapping!;
    const defaults = getDefaults(createList([volumeOf(8), sites()]));
    const props = (volume: object, structure: object = {}) =>
      ({
        ...defaults,
        volume: { ...defaults.volume, ...volume },
        structure: { ...defaults.structure, type: 'gaussian-surface', gaussianLodMemory: 100, ...structure },
      }) as unknown as ParticleTargetRepresentationProps;
    expect(getListLodMemory(props({ isosurfaceLodMemory: 30 }), volumes)).toBe(30);
    expect(getListLodMemory(props({ isosurfaceLodMemory: 30 }), mixed)).toBe(130);
    expect(getListLodMemory(props({ isosurfaceLodMemory: 0 }), mixed)).toBe(0);
    expect(getListLodMemory(props({ type: 'dot', isosurfaceLodMemory: 30 }), mixed)).toBe(100);
    expect(getListLodMemory(props({ lodNearMemory: 7 }, { lodNearMemory: 5 }), mixed, true)).toBe(12);
  });
});

type Values = {
  readonly instanceCount: ValueCell<number>;
  readonly drawCount: ValueCell<number>;
  readonly lodLevels: ValueCell<LodLevelsValue>;
};

describe("a volume target's dots", () => {
  it('thin to as many whatever their count, a small one as a structure', () => {
    // every 343rd of the most a chain of strides by 7 takes to 700
    expect(getVolumeDotStrideStep(100, 1)).toBe(7);
    expect(getVolumeDotStrideStep(700 * 343, 1)).toBe(7);
    for (const count of [1_000_000, 5_000_000, 40_000_000]) {
      // the steps whole numbers, so about
      const left = count / getVolumeDotStrideStep(count, 1) ** 3;
      expect(left).toBeGreaterThan(560);
      expect(left).toBeLessThan(870);
      // the strides are by the dots' size too
      const larger = count / (getVolumeDotStrideStep(count, 1.5) ** 3 / 1.5 ** 3);
      expect(larger).toBeGreaterThan(560);
      expect(larger).toBeLessThan(870);
    }
  });

  it('are made again, in a spatial order, where they get levels', () => {
    const volume = createVolume(8);
    const props = { ...getProps(), type: 'dot' };
    const none = { ...props, lodPixelSize: 0 };
    expect(volumeTargetGeometryPropsChanged(volume, none, { ...none, lodPixelSize: 3 })).toBe(true);
    expect(volumeTargetGeometryPropsChanged(volume, { ...none, lodPixelSize: 3 }, none)).toBe(false);
    expect(volumeTargetGeometryPropsChanged(volume, { ...none, lodPixelSize: 2 }, { ...none, lodPixelSize: 3 })).toBe(
      false,
    );
  });
});

describe("volume targets' isosurfaces made on the CPU", () => {
  it('are octahedra till a view nears, then of the level it wants', async () => {
    TargetBatchTimes.turnMs = Infinity;
    const list = createList([volumeOf(40), volumeOf(24)]);
    const graphics = {
      capabilities: { fragDepth: true },
      isProgramSupported: () => false,
    } as unknown as GraphicsContext;
    const defaults = getDefaults(list);
    const volume = { ...defaults.volume, isoValue: Volume.IsoValue.absolute(0.3), lodTolerance: 4 };
    const repr = ParticleTargetRepresentationProvider.factory(context, ParticleTargetRepresentationProvider.getParams);
    repr.setGraphics?.(graphics);
    await repr.createOrUpdate({ ...defaults, pageStore: 'off', volume } as never, list).run();

    const objects = () => repr.renderObjects as GraphicsRenderObject[];
    const wantsOf = (o: GraphicsRenderObject) =>
      isMergedRenderObject(o) ? (o.merged.wants as MergedWants) : undefined;
    const far = objects().find((o) => wantsOf(o))!;
    expect(objects()).toEqual([far]);
    const members = (o: GraphicsRenderObject) =>
      (isMergedRenderObject(o) ? getMergedMembers(o) : [o]).map((m) => m.values as unknown as Values);
    // 8 triangles each
    expect(members(far).map((v) => v.drawCount.ref.value)).toEqual([24, 24]);
    // standing in before their far level, and at it
    for (const v of members(far)) expect(v.lodLevels.ref.value.length).toBe(2);

    const triangles: number[] = [];
    for (const level of [1, 0]) {
      wantsOf(far)!.want([0, 1], [level, level], [1, 2]);
      await wantsOf(far)!.whenMade!();
      const near = objects().filter((o) => o !== far && !wantsOf(o));
      const drawn = near
        .flatMap((o) => (isMergedRenderObject(o) ? getFinestMergedMembers(o) : [o]) as GraphicsRenderObject[])
        .map((o) => o.values as unknown as Values);
      expect(drawn.map((v) => v.instanceCount.ref.value).sort()).toEqual([1, 2]);
      triangles.push(drawn.reduce((sum, v) => sum + v.lodLevels.ref.value[0][2] / 3, 0));
      // no octahedron stands in for a target with a surface
      for (const v of members(far)) expect(v.lodLevels.ref.value[0][2]).toBe(0);
    }
    // wanted finer: made again of its own grid, about four times the triangles
    expect(triangles[1] / triangles[0]).toBeGreaterThan(3);
    repr.destroy();
  });

  it('of a template start by its largest copy too', async () => {
    const template = createList([volumeOf(24), volumeOf(24)], Float32Array.of(1, 4, 2));
    const list = createList([{ kind: 'particles', particles: template } as ParticleTarget]);
    const defaults = getDefaults(template);
    // the template's copies placed by the vertex stage, the list not flattened (WebGL2)
    const graphics = {
      capabilities: { fragDepth: true, instanceExpansion: true },
      resources: { limits: { maxTextureSize: 4096 } },
      isProgramSupported: () => false,
    } as unknown as GraphicsContext;
    const starts: number[] = [];
    for (const scaleByRadius of [false, true]) {
      const volume = { ...defaults.volume, isoValue: Volume.IsoValue.absolute(0.3), lodTolerance: 4, scaleByRadius };
      const repr = ParticleTargetRepresentationProvider.factory(
        context,
        ParticleTargetRepresentationProvider.getParams,
      );
      repr.setGraphics?.(graphics);
      await repr.createOrUpdate({ ...defaults, pageStore: 'off', volume } as never, list).run();
      const [object] = repr.renderObjects as GraphicsRenderObject[];
      const [first] = isMergedRenderObject(object) ? getMergedMembers(object) : [object];
      const levels = (first.values as unknown as Values).lodLevels.ref.value;
      starts.push(levels[levels.length - 1][0]);
      repr.destroy();
    }
    expect(starts[0]).toBeGreaterThan(0);
    expect(starts[1] / starts[0]).toBeCloseTo(4, 5);
  });
});
