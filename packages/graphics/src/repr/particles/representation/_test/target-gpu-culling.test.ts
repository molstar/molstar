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

/** `list` as a cartoon, `gpuCulling` the default */
async function draw(list: ParticleList) {
  const defaults = PD.getDefaultValues(ParticleTargetRepresentationProvider.getParams(context, list));
  const structure = { ...defaults.structure, type: 'cartoon' as const };
  const props = { ...defaults, pageStore: 'off' as const, structure };
  const repr = ParticleTargetRepresentationProvider.factory(context, ParticleTargetRepresentationProvider.getParams);
  repr.setGraphics?.(graphics);
  await repr.createOrUpdate(props, list).run();
  return { repr, props };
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
      const types = { types: ['uniform', 'instance'] };
      const told = getParticleTargetSignatures(props, {
        graphics,
        data: list,
        size: types,
        color: types,
        layers: {},
      } as unknown as SignatureContext);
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
