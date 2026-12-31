/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ParticleSites, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { describe, expect, it } from 'vitest';
import { targetGeometryPropsChanged } from '../target/geometry.js';
import {
  createParticleTargetPropsProvider,
  getTargetMaterialId,
  ParticleTargetRepresentationParams,
} from '../target/params.js';
import { createTargetSticks, getSticksEnd, getTargetSticksProps, withPreparedSticks } from '../target/sticks.js';
import { CylinderStride } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { MaxSiteTypes } from '@molstar/graphics/gl/renderable/site-color';
import type { GraphicsContext } from '@molstar/graphics/gl/context';

const createTarget = (element: number): ParticleTarget => ({
  kind: 'sites',
  sites: {
    count: 4,
    positions: new Float32Array(12),
    radii: new Float32Array(4).fill(1.7),
    elements: new Uint8Array(4).fill(element),
  } as ParticleSites,
});

const getProps = (structure: object) => {
  const props = PD.getDefaultValues(ParticleTargetRepresentationParams);
  return { ...props, structure: { ...props.structure, type: 'ball-and-stick', ...structure } } as typeof props;
};

describe('the props of ball & stick targets', () => {
  it('are of their atoms or beads, whichever is asked first', () => {
    for (const elements of [
      [6, 0],
      [0, 6],
    ]) {
      const get = createParticleTargetPropsProvider(getProps({}));
      const types = elements.map((e) => [e, (get(createTarget(e)) as { type: string }).type]);
      expect(Object.fromEntries(types)).toEqual({ 0: 'spacefill', 6: 'ball-and-stick' });
    }
  });

  it('have the sticks made again by another thickness, least width, pixel size or end, drawn at any distance with meshes', () => {
    const target = createTarget(6);
    const of = (structure: object) =>
      getTargetSticksProps(createParticleTargetPropsProvider(getProps(structure))(target));
    const changed = (structure: object) => targetGeometryPropsChanged(target, of({}), of(structure), undefined);
    expect(changed({})).toBe(false);
    expect(changed({ stickSize: 0.3 })).toBe(true);
    expect(changed({ stickMinPixels: 2 })).toBe(true);
    expect(changed({ lodPixelSize: 1 })).toBe(true);
    expect(changed({ sticksUntil: 0.4 })).toBe(true);
    expect(getSticksEnd(of({ sticksUntil: 0.4 }) as never)).toBe(0.4);
    expect(getSticksEnd(of({ tryUseImpostor: false }) as never)).toBe(Infinity);
  });
});

describe('the props of what stands in for a cartoon or a ball & stick', () => {
  const traced = createTarget(6);
  (traced as { sites: { trace?: object } }).sites.trace = { count: 1 };
  const shape = { kind: 'shape', shape: { geometry: {} } } as unknown as ParticleTarget;
  const range = Vec3.create(0.1, 0.4, 0.4);
  const lod = Vec3.create(-1, 0.4, 0.4);
  type Flat = { type: string; sizeFactor: number; lod: Vec3 };
  const provide = (structure: object) => {
    const get = createParticleTargetPropsProvider({ ...getProps(structure), lod });
    return (target: ParticleTarget) => {
      const { type, sizeFactor, lod } = get(target) as unknown as Flat;
      return { type, sizeFactor, lod };
    };
  };

  it("are a cartoon's atoms by its size and range, beads as they are, one with a trace by the layer's", () => {
    const get = provide({ type: 'cartoon', fallbackSize: 0.7, fallbackLod: range });
    expect(get(traced)).toMatchObject({ type: 'cartoon', lod });
    expect(get(createTarget(6))).toEqual({ type: 'spacefill', sizeFactor: 0.7, lod: range });
    expect(get(createTarget(0))).toEqual({ type: 'spacefill', sizeFactor: 1, lod: range });
    expect(get(shape).lod).toEqual(range);
  });

  it('are as solid as spacefill, a cartoon and a ball & stick a fifth of it, meshes of one material alike', () => {
    const densities = (type: string, density?: number) => {
      const props = getProps({ type });
      const get = createParticleTargetPropsProvider(density === undefined ? props : { ...props, density });
      return [traced, createTarget(6), createTarget(0), shape].map((t) => get(t).density);
    };
    expect(densities('spacefill')).toEqual([0.5, 0.5, 0.5, 0.5]);
    expect(densities('gaussian-surface')).toEqual([0.5, 0.5, 0.5, 0.5]);
    expect(densities('cartoon')).toEqual([0.1, 0.5, 0.5, 0.1]);
    expect(densities('ball-and-stick')).toEqual([0.1, 0.1, 0.5, 0.1]);
    expect(densities('cartoon', 1)).toEqual([0.2, 1, 1, 0.2]);
  });

  it('are of a material each, whichever the representation: their sizes and densities are its uniforms', () => {
    const ids = [0, 1, 2].flatMap((id) => {
      const get = createParticleTargetPropsProvider(getProps({ type: 'cartoon' }));
      return [traced, createTarget(6), createTarget(0)].map((t) => getTargetMaterialId(get(t), id));
    });
    expect(new Set(ids).size).toBe(9);
    expect(ids).not.toContain(-1);
  });

  it("are of a ball & stick its beads and shapes, not its atoms; the layer's range where none is given", () => {
    const get = provide({ fallbackLod: range });
    expect(get(createTarget(6))).toMatchObject({ type: 'ball-and-stick', lod });
    expect(get(createTarget(0))).toEqual({ type: 'spacefill', sizeFactor: 1, lod: range });
    expect(get(shape).lod).toEqual(range);
    expect(provide({ type: 'cartoon' })(createTarget(6))).toEqual({ type: 'spacefill', sizeFactor: 1, lod });
    // a type that draws all itself has no use of it
    expect(provide({ type: 'spacefill', fallbackLod: range })(createTarget(0)).lod).toEqual(lod);
  });
});

describe('the sticks of quantized sites', () => {
  // a chain along x 1.5 Å apart, carbons and nitrogens in turn: types 1 and 2 of three
  const count = 40_000;
  const create = () => {
    const data = new Int16Array(count * 4);
    for (let i = 0; i < count; ++i) {
      // rows of 200, 10 Å apart
      data.set([(i % 200) * 15, Math.floor(i / 200) * 100, 0, 1 + (i % 2)], i * 4);
    }
    const quantized = {
      data,
      origin: [1, 2, 3],
      scale: 0.1,
      typeRadii: new Float32Array([9, 2, 1]),
      typeElements: new Uint8Array([0, 6, 7]),
    };
    return { kind: 'sites', sites: { count, quantized } } as unknown as Extract<ParticleTarget, { kind: 'sites' }>;
  };
  const props = getTargetSticksProps(getProps({}).structure as never);
  const gpu = (backend: string) => ({ capabilities: { backend } }) as unknown as GraphicsContext;

  it('hold the types of both ends and the share of the smaller ball', () => {
    const sticks = createTargetSticks(create(), props, gpu('webgpu'));
    expect(sticks.cylinderCount).toBe(count - count / 200);
    expect(sticks.siteTypes.ref.value).toBe(true);
    const { array } = sticks.cylinderData.ref.value;
    const words = new Int32Array(array.buffer);
    for (let o = 0; o < array.length; o += CylinderStride) {
      const [a, b] = [words[o + 3], array[o + 10]];
      const types = array[o + 11];
      if (types % MaxSiteTypes !== 1 + (a % 2) || Math.floor(types / MaxSiteTypes) !== 1 + (b % 2)) {
        expect.fail(`types ${types} of ${a} and ${b}`);
      }
    }
    const a = words[3];
    expect(array[0]).toBeCloseTo(1 + (a % 200) * 1.5, 3);
    expect(array[1]).toBeCloseTo(2 + Math.floor(a / 200) * 10, 3);
    expect(array[2]).toBeCloseTo(3, 5);
    // from the thinner of the two, as thick as it by its size: a nitrogen (1), not a carbon (2)
    expect(a % 2).toBe(1);
    expect(array[7]).toBe(1);
  });

  it('are by group where the spheres are not drawn from the types (WebGL1)', () => {
    expect(createTargetSticks(create(), props, gpu('webgl')).siteTypes.ref.value).toBe(false);
  });

  it('are the same filled in turns, and kept as only props change', async () => {
    const target = create();
    const { array } = createTargetSticks(create(), props, gpu('webgpu')).cylinderData.ref.value;
    const sticks = await withPreparedSticks(target, undefined, async () =>
      createTargetSticks(target, props, gpu('webgpu')),
    );
    const cell = sticks.cylinderData;
    expect(Buffer.from(cell.ref.value.array.buffer).equals(Buffer.from(array.buffer))).toBe(true);
    const { version } = cell.ref;
    expect(createTargetSticks(target, props, gpu('webgpu'), sticks)).toBe(sticks);
    expect(cell.ref.version).toBe(version);
    // nor filled anew by an update of them, or for a second geometry of the same bonds
    const again = await withPreparedSticks(target, undefined, async () =>
      createTargetSticks(target, props, gpu('webgpu')),
    );
    expect(again).not.toBe(sticks);
    expect(again.cylinderData.ref.value.array).toBe(cell.ref.value.array);
  });
});
