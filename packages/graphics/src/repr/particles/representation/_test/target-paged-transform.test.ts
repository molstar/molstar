/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { Sphere3D } from '@molstar/core/math/geometry';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { type ParticlePage, ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { MergedGraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { getDrawnBoundingSphere } from '@molstar/graphics/gl/renderable/util';
import { ParticleTargetRepresentationProvider } from '../target/representation.js';
import { createGl } from '../../../../gl/_test/gl.shim.js';
import { createContext } from '../../../../gl/webgl/context.js';

// A slot list's object (a page store's, its poses composed on the GPU) placed by the representation's transform as a
// visual is (particle-store.md §5): drawn and culled where it puts it (`uObjectTransform`: the transform, then the
// transient one), its bounds placed (what fits the camera) and as drawn, its picks by slot as before; kept across
// updates; the identity by default.

const Count = 12;

const site = (): ParticleTarget => ({
  kind: 'sites',
  sites: { count: 1, positions: Float32Array.of(0, 0, 0), radii: Float32Array.of(1) },
});

/** particles 0–5 of target 1, 6–11 of target 2, along x from 1 */
function createList(): ParticleList {
  return {
    label: 'list',
    count: Count,
    targets: Int32Array.from({ length: Count }, (_, i) => 1 + Math.floor(i / 6)),
    targetInfo: new Map([
      [1, { name: 'one' }],
      [2, { name: 'two' }],
    ]),
    targetMapping: new Map([
      [1, site()],
      [2, site()],
    ]),
    coordinates: Float32Array.from({ length: Count * 3 }, (_, k) => (k % 3 === 0 ? 1 + k / 3 : 0)),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

const pageOf = (list: ParticleList, a: number, b: number): ParticlePage => ({
  start: a,
  list: Particle.subset(
    list,
    Int32Array.from({ length: b - a }, (_, i) => a + i),
  ),
});

function createSlots() {
  const list = createList();
  return ParticleSlots.create(list, 64, [pageOf(list, 0, 8), pageOf(list, 8, 12)]);
}

/** the shim's context, culling merged objects on the GPU (`canCullOnGpu`): a slot list drawn by its store's object */
function createGraphics(): GraphicsContext {
  const gl = createContext(createGl(32, 32, {}));
  return Object.assign(Object.create(gl), {
    capabilities: { ...gl.capabilities, indirectInstanceRanges: true },
    compute: { isKernelSupported: () => true },
  });
}

function create() {
  const provider = ParticleTargetRepresentationProvider;
  return provider.factory(
    {
      graphics: createGraphics(),
      colorThemeRegistry: ColorTheme.createRegistry(),
      sizeThemeRegistry: SizeTheme.createRegistry(),
    },
    provider.getParams,
  );
}

const object = (repr: ReturnType<typeof create>) => {
  expect(repr.renderObjects).toHaveLength(1);
  const ro = repr.renderObjects[0] as MergedGraphicsRenderObject;
  expect(ro.merged.source?.paged).toBeDefined();
  ro.merged.sync();
  return ro;
};

const copy = (s: Sphere3D) => ({ center: Array.from(s.center), radius: s.radius });

function expectSphere(actual: Sphere3D, center: ArrayLike<number>, radius: number) {
  for (let k = 0; k < 3; ++k) expect(actual.center[k]).toBeCloseTo(center[k], 4);
  expect(actual.radius).toBeCloseTo(radius, 4);
}

const scale10 = Mat4.fromScaling(Mat4(), Vec3.create(10, 10, 10));
const moveY = Mat4.fromTranslation(Mat4(), Vec3.create(0, 5, 0));

describe("a slot list's object placed by the representation's transform", () => {
  it('is drawn, culled and bounded where a scale puts it; its picks by slot as before', async () => {
    const repr = create();
    await repr.createOrUpdate({}, createSlots()).run();
    let ro = object(repr);
    // the identity by default: nothing moved
    expect(Mat4.isIdentity(ro.values.uObjectTransform.ref.value)).toBe(true);
    const rest = copy(ro.values.boundingSphere.ref.value);
    expect(rest.radius).toBeGreaterThan(0);
    const pickingId = { objectId: ro.id, instanceId: 3, groupId: 0 };
    const picked = repr.getLoci(pickingId);
    expect(Particle.isLoci(picked)).toBe(true);

    repr.setState({ transform: scale10 });
    ro = object(repr);
    const scaled = Vec3.scale(Vec3(), Vec3.ofArray(rest.center), 10);
    // drawn (the vertex stages, the cull, the sphere raster) and culled by the transform
    expect(Mat4.areEqual(ro.values.uObjectTransform.ref.value, scale10, 1e-6)).toBe(true);
    // bounded where it puts it: at rest (what fits the camera) and as drawn (what culls and bounds the scene)
    expectSphere(ro.values.boundingSphere.ref.value, scaled, rest.radius * 10);
    expectSphere(getDrawnBoundingSphere(ro.values), scaled, rest.radius * 10);
    // a pick's slot unchanged
    expect(repr.getLoci(pickingId)).toEqual(picked);

    // a transient transform after it: drawn moved, at rest where placed
    repr.setState({ previewTransform: moveY });
    ro = object(repr);
    expect(Mat4.areEqual(ro.values.uObjectTransform.ref.value, Mat4.mul(Mat4(), moveY, scale10), 1e-6)).toBe(true);
    expectSphere(ro.values.boundingSphere.ref.value, scaled, rest.radius * 10);
    expectSphere(getDrawnBoundingSphere(ro.values), Vec3.add(Vec3(), scaled, Vec3.create(0, 5, 0)), rest.radius * 10);
    repr.setState({ previewTransform: Mat4.identity() });

    // back to the identity: as before
    repr.setState({ transform: Mat4.identity() });
    ro = object(repr);
    expect(Mat4.isIdentity(ro.values.uObjectTransform.ref.value)).toBe(true);
    expectSphere(ro.values.boundingSphere.ref.value, rest.center, rest.radius);
    expectSphere(getDrawnBoundingSphere(ro.values), rest.center, rest.radius);
  });

  it('keeps the transform across updates and a reset (the object made again)', async () => {
    const repr = create();
    await repr.createOrUpdate({}, createSlots()).run();
    const rest = copy(object(repr).values.boundingSphere.ref.value);
    repr.setState({ transform: scale10 });
    const before = object(repr);

    // another list: the store reset, its object made again
    await repr.createOrUpdate({}, createSlots()).run();
    const ro = object(repr);
    expect(ro).not.toBe(before);
    expect(Mat4.areEqual(ro.values.uObjectTransform.ref.value, scale10, 1e-6)).toBe(true);
    const scaled = Vec3.scale(Vec3(), Vec3.ofArray(rest.center), 10);
    expectSphere(ro.values.boundingSphere.ref.value, scaled, rest.radius * 10);
    expectSphere(getDrawnBoundingSphere(ro.values), scaled, rest.radius * 10);
  });
});
