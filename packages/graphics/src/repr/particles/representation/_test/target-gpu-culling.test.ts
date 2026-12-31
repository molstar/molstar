/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { getRenderObjectSignature, type ObjectSignature } from '@molstar/graphics/gl/precompile';
import { getMergedMembers, type GraphicsRenderObject, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { InstanceStorageLimits } from '@molstar/graphics/gl/instance-storage';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { SignatureContext } from '../../../signatures.js';
import { getParticleTargetSignatures } from '../target/representation-support.js';
import { ParticleTargetRepresentationProvider } from '../target/representation.js';

/** a device that culls on the GPU, as far as its objects are made and told apart */
const graphics = {
  capabilities: { fragDepth: true, indirectInstanceRanges: true },
  isProgramSupported: () => true,
  compute: { isKernelSupported: () => true },
} as unknown as GraphicsContext;

/** a molecule of a trace of `count` points */
function traced(count: number) {
  const positions = Float32Array.from({ length: count * 3 }, (_, i) => (i % 3 === 0 ? i * 1.3 : Math.sin(i) * 2));
  const trace = {
    count,
    positions,
    directions: Float32Array.from({ length: count * 3 }, (_, i) => (i % 3 === 2 ? 1 : 0)),
    kinds: new Uint8Array(count),
    caps: new Uint8Array(count),
    before: new Float32Array(3),
    after: new Float32Array(3),
  };
  const sites = { count, positions, radii: new Float32Array(count).fill(1.7), trace };
  return { kind: 'sites', sites } as unknown as ParticleTarget;
}

/** `copies` of each of `targets`, over a box `size` wide (Å) */
function createList(targets: ParticleTarget[], copies: number, size: number): ParticleList {
  const count = targets.length * copies;
  let seed = 1;
  const random = () => {
    seed = (seed * 16807) % 2147483647;
    return seed / 2147483647;
  };
  return {
    count,
    keys: Int32Array.from({ length: count }, (_, i) => i),
    targets: Int32Array.from({ length: count }, (_, i) => Math.floor(i / copies)),
    targetInfo: new Map(targets.map((_, i) => [i, {}])),
    targetMapping: new Map(targets.map((t, i) => [i, t])),
    coordinates: Float32Array.from({ length: count * 3 }, () => random() * size),
    radii: new Float32Array(count).fill(1),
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

/** `list` as a cartoon, `gpuCulling` the default where not given */
async function draw(list: ParticleList, gpuCulling: 'auto' | false = 'auto') {
  const defaults = PD.getDefaultValues(ParticleTargetRepresentationProvider.getParams(context, list));
  const structure = { ...defaults.structure, type: 'cartoon' as const };
  const props = { ...defaults, pageStore: 'off' as const, structure, gpuCulling };
  const repr = ParticleTargetRepresentationProvider.factory(context, ParticleTargetRepresentationProvider.getParams);
  repr.setGraphics?.(graphics);
  await repr.createOrUpdate(props, list).run();
  return { repr, props };
}

/** what surfaces made on the GPU need */
const SurfaceCapabilities = { texture3d: true, flatInterpolation: true };

/** the signatures `list` is prepared with, of `props`, on a device with `capabilities` more */
function tell(
  list: ParticleList,
  props: Parameters<typeof getParticleTargetSignatures>[0],
  capabilities = {},
  more = {},
) {
  const types = { types: ['uniform', 'instance'] };
  const device = { ...graphics, ...more, capabilities: { ...graphics.capabilities, ...capabilities } };
  const ctx = { graphics: device, data: list, size: types, color: types, layers: {} };
  return getParticleTargetSignatures(props, ctx as unknown as SignatureContext);
}

describe("a list's cartoon culled on the GPU", () => {
  it('has the cells the CPU culls by once the GPU culls it no more', async () => {
    // a few copies far apart: a cell each, but for the GPU's coarse ones
    const { repr } = await draw(createList([traced(12)], 400, 8000));
    const cellSize = () => {
      const [ro] = repr.renderObjects as GraphicsRenderObject[];
      const { instanceCellSize } = (isMergedRenderObject(ro) ? getMergedMembers(ro)[0] : ro).values;
      return instanceCellSize.ref.value;
    };
    expect(repr.renderObjects.map((o) => o.type)).toEqual(['tubes']);
    const coarse = cellSize();
    await repr.createOrUpdate({ gpuCulling: false }).run();
    const fine = cellSize();
    expect(fine).toBeLessThan(coarse / 10);
    await repr.createOrUpdate({ gpuCulling: 'auto' }).run();
    expect(cellSize()).toBe(coarse);
  });

  it('is drawn by programs told ahead, whatever its count and the objects it is split into', async () => {
    const variant = (s: ObjectSignature) => `${s.type} ${!!s.merged} ${!!s.gpuCulled} ${!!s.itemClasses}`;
    const check = async (list: ParticleList) => {
      const { repr, props } = await draw(list);
      const told = tell(list, props);
      const drawn = (repr.renderObjects as GraphicsRenderObject[]).map((o) => variant(getRenderObjectSignature(o)!));
      const known = new Set(told.map(variant));
      expect(drawn.filter((v) => !known.has(v))).toEqual([]);
      return drawn.sort();
    };
    expect(await check(createList([traced(8)], 1, 100))).toEqual(['tubes true true false']);
    // the chains too long for the finest grid an object of their own, not drawn by class
    const many = [...Array.from({ length: 500 }, () => traced(8)), traced(20_000), traced(20_000)];
    expect(await check(createList(many, 2, 8000))).toEqual(['tubes true true false', 'tubes true true true']);
  });
});

// a surface made on the GPU is culled there whatever its count, its levels drawn by class (`createResidentSurfaceLevels`)
it("a list's surfaces are told by class, their levels' band by where its share is taken", async () => {
  const list = createList([traced(40)], 5, 100);
  const { props } = await draw(list, false);
  const surface = { ...props.structure, type: 'gaussian-surface' as const, lodTolerance: 2, tryUseGpu: true };
  const drawn = (lodFadeBy: 'instance' | 'fragment', structure: {} = {}) =>
    tell(
      list,
      { ...props, gpuCulling: 'auto', structure: { ...surface, ...structure }, lodFadeBy },
      SurfaceCapabilities,
    )
      .filter((s) => s.merged)
      .map((s) => [s.type, !!s.gpuCulled, !!s.isoClasses, !!s.levelBand, s.defines.dVaryingGroup]);
  expect(drawn('fragment')).toContainEqual(['texture-mesh', true, true, true, false]);
  expect(drawn('instance')).toContainEqual(['texture-mesh', true, true, false, false]);
  // without levels a surface as any other
  expect(drawn('fragment', { lodTolerance: 0 }).some((s) => s[2] || s[3])).toBe(false);
});

it("a list's surfaces made on the CPU are drawn by programs told ahead, their levels' band by the fragment", async () => {
  const list = createList([traced(40), traced(41)], 5, 100);
  const { props } = await draw(list, false);
  const structure = { ...props.structure, type: 'gaussian-surface' as const, lodTolerance: 2, tryUseGpu: false };
  for (const lodFadeBy of ['instance', 'fragment'] as const) {
    const of = { ...props, structure, lodFadeBy };
    const repr = ParticleTargetRepresentationProvider.factory(context, ParticleTargetRepresentationProvider.getParams);
    repr.setGraphics?.(graphics);
    await repr.createOrUpdate(of, list).run();
    const variant = (s: ObjectSignature) => `${s.type} ${!!s.merged} ${!!s.levelBand} ${!!s.defines.dVaryingGroup}`;
    const drawn = (repr.renderObjects as GraphicsRenderObject[]).map((o) => variant(getRenderObjectSignature(o)!));
    expect(drawn).toEqual([`mesh true ${lodFadeBy === 'fragment'} false`]);
    expect(tell(list, of).map(variant)).toContain(drawn[0]);
  }
});

it("a list's cartoons drawn as meshes are told without a band by the fragment: theirs is by the instance", async () => {
  const list = createList([traced(40), traced(41)], 5, 100);
  // as WebGL: no program of tubes, nothing culled on the GPU
  const without = { compute: undefined, isProgramSupported: (c: { name: string }) => c.name !== 'tubes' };
  const device = { ...graphics, ...without };
  const { props } = await draw(list, false);
  const of = { ...props, structure: { ...props.structure, type: 'cartoon' as const, lodTolerance: 4 } };
  for (const lodFadeBy of ['instance', 'fragment'] as const) {
    const repr = ParticleTargetRepresentationProvider.factory(context, ParticleTargetRepresentationProvider.getParams);
    repr.setGraphics?.(device as unknown as GraphicsContext);
    await repr.createOrUpdate({ ...of, lodFadeBy }, list).run();
    const drawn = (repr.renderObjects as GraphicsRenderObject[]).map((o) => getRenderObjectSignature(o)!);
    expect(drawn.map((s) => [s.type, !!s.levelBand])).toEqual([['mesh', false]]);
    const told = tell(list, { ...of, lodFadeBy }, {}, without);
    expect(told.map((s) => [s.type, !!s.levelBand])).toContainEqual(['mesh', false]);
    expect(told.some((s) => s.levelBand)).toBe(false);
  }
});

it('a list is told to have an occluder grid where its props and its targets let it', async () => {
  const list = createList([traced(8)], 5, 100);
  const { props } = await draw(list, false);
  const spacefill = { ...props.structure, type: 'spacefill' as const };
  const grids = (p: Partial<typeof props>) =>
    new Set(tell(list, { ...props, structure: spacefill, ...p }).map((s) => !!s.occluderGrid));
  expect([...grids({ occluder: 'auto' })]).toEqual([false]);
  expect([...grids({ occluder: 'compute' })]).toEqual([true]);
  expect([...grids({ occluder: 'compute', structure: props.structure })]).toEqual([false]);
});

// where the GPU does not cull: many instances read from storage, few packed as rows (`InstanceStorageLimits`)
it("a list's programs are told by the instances of each object, not of all of them together", async () => {
  const { minInstances } = InstanceStorageLimits;
  InstanceStorageLimits.minInstances = 5;
  try {
    const list = {
      ...createList([traced(8), traced(8)], 5, 100),
      targets: Int32Array.of(0, 0, 1, 1, 1, 1, 1, 1, 1, 1),
    };
    const { repr, props } = await draw(list, false);
    const variant = (s: ObjectSignature) => `${s.merged ? 'merged' : 'plain'} ${!!s.instancePoses}`;
    const told = new Set(tell(list, props).map(variant));
    expect([...told].sort()).toEqual(['merged true', 'plain false', 'plain true']);
    const drawn = (repr.renderObjects as GraphicsRenderObject[]).map((o) => variant(getRenderObjectSignature(o)!));
    expect(drawn.filter((v) => !told.has(v))).toEqual([]);
  } finally {
    InstanceStorageLimits.minInstances = minInstances;
  }
});
