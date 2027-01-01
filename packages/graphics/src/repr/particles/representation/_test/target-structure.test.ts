/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { TubeHidden, TubeOctahedron } from '@molstar/graphics/gl/quad-indices';
import { createStructureSiteTrace } from '@molstar/model/formats/particles/site-trace';
import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Structure, StructureElement, Unit } from '@molstar/model/model/structure';
import type { Location } from '@molstar/model/model/location';
import { createGroupSize } from '@molstar/graphics/geo/geometry/size-data';
import { getPhysicalRadius } from '@molstar/graphics/theme/size/physical';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ParticleSites, ParticleSiteTrace } from '@molstar/model/model/particles/particle-list';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry';
import { getFastBoundary } from '@molstar/core/math/geometry/boundary';
import { BoundaryHelper } from '@molstar/core/math/geometry/boundary-helper';
import { OrderedSet } from '@molstar/core/data/int';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import type { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { ElementIterator } from '../../../structure/visual/util/element.js';
import { DefaultBlobDensityProps } from '../../../structure/visual/util/blob-surface.js';
import {
  createStructureTargetGeometry,
  createStructureTargetSizes,
  structureTargetUseImpostor,
} from '../target/structure.js';
import {
  cartoonTargetGeometryPropsChanged,
  cartoonTargetUseTubes,
  createCartoonSitesTargetGeometry,
  createCartoonTargetGeometry,
  getCartoonTargetFinest,
  setCartoonTargetLevel,
  isCartoonTargetGeometry,
} from '../target/cartoon.js';
import { createTargetGeometry } from '../target/geometry.js';
import { Tubes, TubeStride } from '@molstar/graphics/geo/geometry/tubes/tubes';
import { BlobSurfaceCoreParams } from '../../../structure/visual/util/blob-surface.js';
import { PolymerFrameCap, PolymerFrameKind } from '@molstar/model/props/computed/polymer-trace/frames';
import { BlobSurfaceTargetLevelGrids, createBlobSurfaceTargetGeometry } from '../target/blob-surface.js';
import { capSurfaceLevels, getTargetFarStart } from '../target/surface-levels.js';
import { getSitesSurfacePoints, getStructureSurfacePoints } from '../target/surface-points.js';
import { GaussianSurfaceTargetLevelGrids, createGaussianSurfaceTargetGeometry } from '../target/gaussian-surface.js';
import {
  GaussianSurfaceTargetGpuAutoGrid,
  GaussianSurfaceTargetGpuLevelGrids,
  getSurfaceTargetGpuFinest,
  getSurfaceTargetGpuFirst,
  getSurfaceTargetGpuLevelGrids,
  getSurfaceTargetGpuLevels,
} from '../target/surface-gpu-levels.js';
import { createMolecularSurfaceTargetGeometry, MolecularSurfaceTargetLevelGrids } from '../target/molecular-surface.js';
import {
  createSitesBlobSurfaceGeometry,
  createSitesGaussianSurfaceGeometry,
  createSitesMolecularSurfaceGeometry,
  createSitesTargetGeometry,
  createSitesTargetSizes,
  getSitesSignatureDefines,
  setSitesTargetSiteColor,
} from '../target/sites.js';
import { createSiteColorValues } from '@molstar/graphics/gl/renderable/site-color';
import { getStructureSignatureDefines, setStructureTargetSiteColor } from '../target/site-color.js';
import { ElementSymbolColors, elementSymbolColor } from '@molstar/graphics/theme/color/element-symbol';
import { Color } from '@molstar/core/util/color';

let _1cbs: Promise<Structure> | undefined;
/** the fixture parsed once for the file */
function load1cbs() {
  _1cbs ??= _load1cbs();
  return _1cbs;
}

async function _load1cbs() {
  const data = fs.readFileSync(
    path.resolve(import.meta.dirname, '../../../../../../../data/examples/1cbs_updated.cif'),
    'utf8',
  );
  const parsed = await CIF.parse(data).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  return Structure.ofModel(trajectory.representative);
}

/**
 * a target surface's level `j`'s start at a tolerance of 2: half its grid's cell, the coarsest's (one octahedron) `far`
 * (`getTargetFarStart`), none later than it
 */
const levelStart = (grids: readonly number[], j: number, far: number) =>
  j === grids.length ? far : Math.min((0.5 * grids[j - 1]) / 2, far);

describe('createStructureTargetSizes', () => {
  it("writes each element's physical radius in the structure's serial order", async () => {
    const structure = await load1cbs();
    expect(structure.units.length).toBeGreaterThan(1);
    for (const scale of [1, 1.5]) {
      const theme = { color: {} as any, size: { granularity: 'group', props: { scale }, size: () => 1 } as any };
      const sizes = createStructureTargetSizes(structure, theme).tSize.ref.value.array;
      // as through a location per element, in the serial mapping's order
      const expected = createGroupSize(
        ElementIterator.fromStructure(structure),
        (l: Location) =>
          getPhysicalRadius((l as StructureElement.Location).unit, (l as StructureElement.Location).element) * scale,
      ).tSize.ref.value.array;
      expect(Array.from(sizes)).toEqual(Array.from(expected));
    }
  });
});

/** The structure's elements as sites: positions and physical radii in its serial order, a unit a chain */
function sitesOf(structure: Structure): ParticleSites {
  const count = structure.elementCount;
  const positions = new Float32Array(count * 3);
  const radii = new Float32Array(count);
  const offsets = new Int32Array(structure.units.length + 1);
  const v = [0, 0, 0] as any;
  let g = 0;
  for (let u = 0; u < structure.units.length; ++u) {
    const unit = structure.units[u];
    offsets[u + 1] = offsets[u] + unit.elements.length;
    for (let i = 0, il = unit.elements.length; i < il; ++i, ++g) {
      unit.conformation.position(unit.elements[i], v);
      positions.set(v, g * 3);
      radii[g] = getPhysicalRadius(unit, unit.elements[i]);
    }
  }
  return { count, positions, radii, chains: { offsets, labels: structure.units.map((u) => `${u.id}`) } };
}

/** The structure's units (all, or those given), with fast boundaries (their boxes' spheres): as a target structure */
function targetOf(structure: Structure, units = structure.units) {
  const builder = new Structure.StructureBuilder({ representativeModel: structure.representativeModel });
  for (const u of units) {
    builder.addUnit(
      u.kind,
      u.model,
      u.conformation.operator,
      u.elements,
      u.traits | Unit.Trait.FastBoundary,
      u.invariantId,
    );
  }
  return builder.getStructure();
}

describe('structure targets colored near the camera', () => {
  const on = (carbonColor: 'particle' | 'element') => ({
    siteColor: { name: 'element' as const, params: { carbonColor, radius: [3, 9] as [number, number] } },
  });

  it('by element, a texel an element in the serial order, a carbon alpha 0 where it keeps the particle color', async () => {
    const structure = await load1cbs();
    const values = createSiteColorValues();
    setStructureTargetSiteColor(structure, on('particle'), values);
    expect(values.dSiteColor.ref.value).toBe('group');
    expect(values.tSiteColor.ref.value.count).toBe(structure.elementCount);
    expect(Array.from(values.uSiteColorRange.ref.value)).toEqual([3, 9]);
    const array = values.tSiteColor.ref.value.array;
    let g = 0;
    let carbons = 0;
    for (const unit of structure.units) {
      const symbols = (unit as Unit.Atomic).model.atomicHierarchy.atoms.type_symbol;
      for (let i = 0; i < unit.elements.length; ++i, ++g) {
        const symbol = symbols.value(unit.elements[i]);
        const texel = Array.from(array.subarray(g * 4, g * 4 + 4));
        if (symbol === 'C') {
          carbons += 1;
          expect(texel[3]).toBe(0);
        } else {
          expect(texel).toEqual([...Color.toRgb(elementSymbolColor(ElementSymbolColors, symbol)), 255]);
        }
      }
    }
    expect(carbons).toBeGreaterThan(0);
    // carbons their element's, or off
    setStructureTargetSiteColor(structure, on('element'), values);
    expect(Array.from(values.tSiteColor.ref.value.array).filter((_, k) => k % 4 === 3 && _ === 0)).toEqual([]);
    setStructureTargetSiteColor(structure, { siteColor: { name: 'off', params: {} } }, values);
    expect(values.dSiteColor.ref.value).toBe('off');
    expect(getStructureSignatureDefines(on('particle'))).toEqual({ dSiteColor: ['group'] });
    expect(getStructureSignatureDefines({ siteColor: { name: 'off', params: {} } })).toEqual({ dSiteColor: ['off'] });
  });
});

describe('sites targets', () => {
  const ctx = { runtime: SyncRuntimeContext } as any;
  const theme = (scale: number) =>
    ({ color: {} as any, size: { granularity: 'group', props: { scale }, size: () => 1 } as any }) as any;
  const graphics = { capabilities: { fragDepth: true } } as any;
  const props = (tryUseImpostor: boolean) => ({ type: 'spacefill', sizeFactor: 1.2, detail: 1, tryUseImpostor });

  it("are sized as a structure's elements, to a step of the packed size", async () => {
    const structure = await load1cbs();
    const sites = sitesOf(structure);
    // the radii as float32: a size at a half of the packing's step (0.01) can round to its neighbor
    const unpack = (a: ArrayLike<number>, i: number) => a[i * 4] * 65536 + a[i * 4 + 1] * 256 + a[i * 4 + 2];
    for (const scale of [1, 1.5]) {
      const a = createSitesTargetSizes(sites, theme(scale)).tSize.ref.value.array;
      const b = createStructureTargetSizes(structure, theme(scale)).tSize.ref.value.array;
      expect(a.length).toBe(b.length);
      let maxStep = 0;
      for (let i = 0; i < sites.count; ++i) maxStep = Math.max(maxStep, Math.abs(unpack(a, i) - unpack(b, i)));
      expect(maxStep).toBeLessThanOrEqual(1);
    }
  });

  it("is bound as the fast boundaries of its chains' decoded positions are, from the quantized integers", () => {
    // two chains, a third empty, odd scales and offsets: the float32 positions' boxes, decoded from the extremes
    const n = 40;
    const data = new Int16Array(n * 4);
    for (let i = 0; i < n; ++i) data.set([((i * 37) % 201) - 100, ((i * 53) % 301) - 150, (i * 11) % 97, 0], i * 4);
    const quantized = { data, origin: Vec3.create(103.17, -7.3, 2.2), scale: 0.0137, typeRadii: Float32Array.of(1.5) };
    const chains = { offsets: Int32Array.of(0, 15, 15, n), labels: ['A', 'B', 'C'] };
    const sites = ParticleSites.ofQuantized(n, quantized, undefined, chains);
    const sphere = createSitesTargetGeometry(sites, theme(1), props(true), graphics).boundingSphere;
    // the reference: the fast boundaries (`getFastBoundary`) of the decoded float32 positions a chain, merged as the target does
    const positions = sites.positions;
    const helper = new BoundaryHelper('98');
    const spheres = [
      [0, 15],
      [15, n],
    ].map(([a, b]) => {
      const x = new Float32Array(n);
      const y = new Float32Array(n);
      const z = new Float32Array(n);
      for (let i = 0; i < n; ++i) [x[i], y[i], z[i]] = [positions[i * 3], positions[i * 3 + 1], positions[i * 3 + 2]];
      return getFastBoundary({ x, y, z, indices: OrderedSet.ofBounds(a, b) }).sphere;
    });
    helper.reset();
    for (const s of spheres) helper.includeSphere(s);
    helper.finishedIncludeStep();
    for (const s of spheres) helper.radiusSphere(s);
    const expected = Sphere3D.expand(Sphere3D(), helper.getSphere(), 1.5 * 1.2 + 0.05);
    expect(Array.from(sphere.center)).toEqual(Array.from(expected.center));
    expect(sphere.radius).toBe(expected.radius);
  });

  it("draws coarse sites (every stride-th) as their stride's: levels from it without quantized ones, meshes larger", () => {
    const n = 40;
    const data = new Int16Array(n * 4);
    for (let i = 0; i < n; ++i) data.set([i * 10, (i * 7) % 50, 0, 0], i * 4);
    const quantized = { data, origin: Vec3(), scale: 0.1, typeRadii: Float32Array.of(1.5) };
    const whole = ParticleSites.ofQuantized(n, quantized);
    const coarse: ParticleSites = { ...whole, stride: 4 };
    const lod = { lodPixelSize: 3, sizeFactor: 1.2 };
    const levelsOf = (s: Spheres | Mesh) => {
      const spheres = s as Spheres;
      spheres.shaderData.update(lod);
      return spheres.shaderData.lodLevels.ref.value as LodLevelsValue & { base?: number };
    };
    // quantized (WebGL2, WebGPU) and built (WebGL1): the same levels, of the stride's base
    const sites = levelsOf(createSitesTargetGeometry(coarse, theme(1), props(true), graphics));
    const webgl1 = { capabilities: { fragDepth: true, backend: 'webgl' } } as any;
    const built = createSitesTargetGeometry(coarse, theme(1), props(true), webgl1) as Spheres;
    expect(built.sites).toBeUndefined();
    const levels = levelsOf(built);
    expect(levels.base).toBe(4);
    expect(Array.from(levels, (l) => [...l])).toEqual(Array.from(sites, (l) => [...l]));
    // a mesh (no levels): its spheres larger by the stride's cube root, its bounds with them
    const radiusOf = (s: ParticleSites) =>
      createSitesTargetGeometry(s, theme(1), props(false), graphics).boundingSphere.radius;
    expect(radiusOf(coarse) - radiusOf(whole)).toBeCloseTo(1.5 * 1.2 * (Math.cbrt(4) - 1), 4);
    // a fiber's coarse sites too: a mesh has no levels, its spheres so at every distance (not 4 times as large)
    expect(radiusOf({ ...coarse, dimension: 1 }) - radiusOf(whole)).toBeCloseTo(1.5 * 1.2 * (Math.cbrt(4) - 1), 4);
  });

  it('declares the defines its impostors take from its data, for the precompile', () => {
    const data = Int16Array.of(0, 0, 0, 0, 1, 0, 0, 0);
    const quantized = { data, origin: Vec3(), scale: 1, typeRadii: Float32Array.of(1.5) };
    const withElements = ParticleSites.ofQuantized(2, { ...quantized, typeElements: Uint8Array.of(8) });
    const without = ParticleSites.ofQuantized(2, quantized);
    const on = {
      siteColor: {
        name: 'element' as const,
        params: { carbonColor: 'particle' as const, radius: [4, 12] as [number, number] },
      },
    };
    const off = { siteColor: { name: 'off' as const, params: {} } };
    const webgpu = { capabilities: { backend: 'webgpu' } } as any;
    const webgl = { capabilities: { backend: 'webgl' } } as any;
    expect(getSitesSignatureDefines(withElements, on, webgpu)).toEqual({ dSites: [true], dSiteColor: ['siteType'] });
    // where quantized sites are not drawn as they are: by group
    expect(getSitesSignatureDefines(withElements, on, webgl)).toEqual({ dSites: [false], dSiteColor: ['group'] });
    expect(getSitesSignatureDefines(withElements, off, webgpu)).toEqual({ dSites: [true], dSiteColor: ['off'] });
    expect(getSitesSignatureDefines(without, on, webgpu)).toEqual({ dSites: [true], dSiteColor: ['off'] });
  });

  it("is bound alike from a pack's extremes of its chains, with no pass over the sites", () => {
    const n = 40;
    const data = new Int16Array(n * 4);
    for (let i = 0; i < n; ++i) data.set([((i * 37) % 201) - 100, ((i * 53) % 301) - 150, (i * 11) % 97, 0], i * 4);
    const quantized = { data, origin: Vec3.create(103.17, -7.3, 2.2), scale: 0.0137, typeRadii: Float32Array.of(1.5) };
    for (const offsets of [Int32Array.of(0, 15, 15, n), undefined]) {
      const chains = offsets ? { offsets, labels: ['A', 'B', 'C'] } : undefined;
      const runs = offsets ?? Int32Array.of(0, n);
      const extremes = new Int16Array((runs.length - 1) * 6);
      for (let c = 0; c + 1 < runs.length; ++c)
        ParticleSites.getQuantizedExtremes(data, runs[c], runs[c + 1], extremes, c * 6);
      const scanned = ParticleSites.ofQuantized(n, quantized, undefined, chains);
      const given = ParticleSites.ofQuantized(n, { ...quantized, extremes }, undefined, chains);
      const a = createSitesTargetGeometry(scanned, theme(1), props(true), graphics).boundingSphere;
      const b = createSitesTargetGeometry(given, theme(1), props(true), graphics).boundingSphere;
      expect(Array.from(b.center)).toEqual(Array.from(a.center));
      expect(b.radius).toBe(a.radius);
    }
  });

  it("are colored near the camera by element: a table by type (a carbon alpha 0, its particle's), or a texel a site", () => {
    // C, O, S: three types, the sites' types 0, 1, 2, 0
    const data = Int16Array.of(0, 0, 0, 0, 1, 0, 0, 1, 2, 0, 0, 2, 3, 0, 0, 0);
    const quantized = { data, origin: Vec3(), scale: 1, typeRadii: Float32Array.of(1.7, 1.52, 1.8) };
    const withElements = ParticleSites.ofQuantized(4, { ...quantized, typeElements: Uint8Array.of(6, 8, 16) });
    const rgb = (c: Color) => Color.toRgb(c);
    const range = {
      siteColor: {
        name: 'element' as const,
        params: { carbonColor: 'particle' as const, radius: [3, 9] as [number, number] },
      },
    };
    const byType = createSiteColorValues();
    setSitesTargetSiteColor(withElements, range, byType, true);
    expect(byType.dSiteColor.ref.value).toBe('siteType');
    expect(byType.tSiteColor.ref.value.count).toBe(3);
    const table = Array.from(byType.tSiteColor.ref.value.array.subarray(0, 12));
    expect(table).toEqual([
      ...rgb(ElementSymbolColors.C),
      0,
      ...rgb(ElementSymbolColors.O),
      255,
      ...rgb(ElementSymbolColors.S),
      255,
    ]);
    expect(Array.from(byType.uSiteColorRange.ref.value)).toEqual([3, 9]);
    // a site each (spheres not drawn from the types), carbons their element's
    const bySite = createSiteColorValues();
    const element = {
      siteColor: { ...range.siteColor, params: { ...range.siteColor.params, carbonColor: 'element' as const } },
    };
    setSitesTargetSiteColor(withElements, element, bySite, false);
    expect(bySite.dSiteColor.ref.value).toBe('group');
    expect(bySite.tSiteColor.ref.value.count).toBe(4);
    expect(Array.from(bySite.tSiteColor.ref.value.array.subarray(12, 16))).toEqual([
      ...rgb(ElementSymbolColors.C),
      255,
    ]);
    // off where asked, or where the elements are not known
    setSitesTargetSiteColor(withElements, { siteColor: { name: 'off', params: {} } }, bySite, false);
    expect(bySite.dSiteColor.ref.value).toBe('off');
    const unknown = createSiteColorValues();
    setSitesTargetSiteColor(ParticleSites.ofQuantized(4, quantized), range, unknown, true);
    expect(unknown.dSiteColor.ref.value).toBe('off');
  });

  it('drawn from quantized sites: the sites as they are, sized by a table of their types', () => {
    const data = Int16Array.of(0, 0, 0, 1, 4, 0, 0, 0, 0, 8, 0, 1);
    const sites = ParticleSites.ofQuantized(3, {
      data,
      origin: Vec3.create(1, 2, 3),
      scale: 0.5,
      typeRadii: Float32Array.of(1.5, 1.75),
    });
    const spheres = createSitesTargetGeometry(sites, theme(1), props(true), graphics) as Spheres;
    expect(spheres.sites!.data).toBe(data);
    const unpack = (a: ArrayLike<number>, i: number) => (a[i * 4] * 65536 + a[i * 4 + 1] * 256 + a[i * 4 + 2]) / 100;
    // the table: a size a type, the theme's scale applied
    const byType = createSitesTargetSizes(sites, theme(2), undefined, true);
    expect(byType.sizeType.ref.value).toBe('siteType');
    expect(byType.uSizeIndexType.ref.value).toBe(5);
    expect(byType.tSize.ref.value.count).toBe(2);
    // to a step of the packing (0.01)
    const close = (a: number[], b: number[]) =>
      a.forEach((v, i) => expect(Math.abs(v - b[i])).toBeLessThanOrEqual(0.011));
    close(
      [0, 1].map((i) => unpack(byType.tSize.ref.value.array, i)),
      [3, 3.5],
    );
    // a site each otherwise (a float copy of the centers)
    const bySite = createSitesTargetSizes(sites, theme(2));
    expect(bySite.sizeType.ref.value).toBe('group');
    close(
      [0, 1, 2].map((i) => unpack(bySite.tSize.ref.value.array, i)),
      [3.5, 3, 3.5],
    );
  });

  it("are the spheres of a structure's elements: impostor centers and groups", async () => {
    const structure = await load1cbs();
    const a = createSitesTargetGeometry(sitesOf(structure), theme(1), props(true), graphics) as Spheres;
    const b = createStructureTargetGeometry(ctx, structure, theme(1), props(true), graphics) as Spheres;
    expect(a.kind).toBe('spheres');
    expect(b.kind).toBe('spheres');
    expect(a.sphereCount).toBe(b.sphereCount);
    expect(Array.from(a.positionGroup.ref.value.array)).toEqual(Array.from(b.positionGroup.ref.value.array));
  });

  it('are bounded as a target structure, a chain a unit', async () => {
    const structure = await load1cbs();
    expect(structure.units.length).toBeGreaterThan(1);
    for (const target of [targetOf(structure, structure.units.slice(0, 1)), targetOf(structure)]) {
      const a = createSitesTargetGeometry(sitesOf(target), theme(1), props(true), graphics) as Spheres;
      const b = createStructureTargetGeometry(ctx, target, theme(1), props(true), graphics) as Spheres;
      for (let k = 0; k < 3; ++k) expect(a.boundingSphere.center[k]).toBeCloseTo(b.boundingSphere.center[k], 4);
      expect(a.boundingSphere.radius).toBeCloseTo(b.boundingSphere.radius, 4);
      expect(a.boundingSphere.extrema?.map((e) => Array.from(e))).toEqual(
        b.boundingSphere.extrema?.map((e) => Array.from(e)),
      );
    }
  });

  it("are the sphere mesh of a structure's elements", async () => {
    const structure = await load1cbs();
    const a = createSitesTargetGeometry(sitesOf(structure), theme(1.5), props(false)) as Mesh;
    const b = createStructureTargetGeometry(ctx, structure, theme(1.5), props(false)) as Mesh;
    expect(a.kind).toBe('mesh');
    expect(a.vertexCount).toBe(b.vertexCount);
    expect(a.triangleCount).toBe(b.triangleCount);
    const va = a.vertexBuffer.ref.value;
    const vb = b.vertexBuffer.ref.value;
    for (let i = 0; i < a.vertexCount * 3; ++i) expect(va[i]).toBeCloseTo(vb[i], 4);
    expect(Array.from(a.groupBuffer.ref.value.subarray(0, a.vertexCount))).toEqual(
      Array.from(b.groupBuffer.ref.value.subarray(0, b.vertexCount)),
    );
  });

  it('are its blob surface at coarser grids too with a tolerance: levels of the one mesh', async () => {
    const chain = targetOf(await load1cbs());
    const { blobMethod, blobShape, radiusOffset, smoothness } = DefaultBlobDensityProps;
    const blob = {
      blobSize: 8,
      blobMethod,
      blobShape,
      radiusOffset,
      smoothness,
      resolution: 1,
      adjustResolution: true,
    };
    const grids = BlobSurfaceTargetLevelGrids;
    for (const create of [
      (props: object) => createBlobSurfaceTargetGeometry(ctx, chain, theme(1), { ...blob, lodTolerance: 0, ...props }),
      (props: object) =>
        createSitesBlobSurfaceGeometry(ctx, sitesOf(chain), theme(1), { ...blob, lodTolerance: 0, ...props }),
    ]) {
      const plain = await create({});
      expect(plain.lodLevels.ref.value.length).toBe(0);
      const leveled = await create({ lodTolerance: 2 });
      const levels = leveled.lodLevels.ref.value;
      // a range a grid whatever the target: the meshes of a list's targets merge
      expect(levels.length).toBe(grids.length + 1);
      expect(levels.ranges).toBe(true);
      // the finest the surface as without levels, the coarser ones after it with no more triangles each
      expect(levels[0][2]).toBe(plain.triangleCount * 3);
      expect(levels[0][5]).toBe(0);
      let end = 0;
      for (let j = 0; j < levels.length; ++j) {
        if (j > 0) {
          expect(levels[j][2]).toBeLessThanOrEqual(levels[j - 1][2]);
          // from where a pixel covers half its grid's cell over the tolerance (the octahedra's the grid after it)
          expect(levels[j][0]).toBeCloseTo(
            levelStart(grids, j, getTargetFarStart(getSitesSurfacePoints(sitesOf(chain)))),
            6,
          );
        }
        end = Math.max(end, levels[j][5]! + levels[j][2]);
      }
      expect(levels[levels.length - 1][2]).toBeLessThan(levels[0][2]);
      expect(leveled.triangleCount * 3).toBe(end);
      // its bounds the finest's, out by a coarser level's offset to the finest's volume (within half its cell)
      expect(leveled.boundingSphere.radius).toBeGreaterThanOrEqual(plain.boundingSphere.radius - 1e-5);
      expect(leveled.boundingSphere.radius).toBeLessThan(plain.boundingSphere.radius + 0.5 * grids[grids.length - 1]);

      // as many levels at another quality and blob size (its far start its own), the levels it has no surface for
      // the one before's
      const other = (await create({ lodTolerance: 2, resolution: 3, blobSize: 30 })).lodLevels.ref.value;
      expect(other.length).toBe(levels.length);
      expect(other.own).toBe(true);
      expect(other[1][5]).toBe(0);
      expect(other[1][2]).toBe(other[0][2]);
    }
  });

  it('are its Gaussian surface, at coarser grids too with a tolerance: levels of the one mesh', async () => {
    const chain = targetOf(await load1cbs());
    const { radiusOffset, smoothness } = DefaultBlobDensityProps;
    const gaussian = { resolution: 1, radiusOffset, smoothness, lodTolerance: 0 };
    const create = (props: object) =>
      createGaussianSurfaceTargetGeometry(ctx, chain, theme(1), { ...gaussian, ...props });
    const grids = GaussianSurfaceTargetLevelGrids;
    const plain = await create({});
    // of its sites the same surface, levels too
    const ofSites = await createSitesGaussianSurfaceGeometry(ctx, sitesOf(chain), theme(1), {
      ...gaussian,
      lodTolerance: 2,
    });
    expect(ofSites.lodLevels.ref.value[0][2]).toBe(plain.triangleCount * 3);
    expect(ofSites.lodLevels.ref.value.length).toBe(grids.length + 1);
    expect(plain.triangleCount).toBeGreaterThan(1000);
    expect(plain.lodLevels.ref.value.length).toBe(0);
    const levels = (await create({ lodTolerance: 2 })).lodLevels.ref.value;
    expect(levels.length).toBe(grids.length + 1);
    expect(levels.ranges).toBe(true);
    expect(levels[0][2]).toBe(plain.triangleCount * 3);
    for (let j = 1; j < levels.length; ++j) {
      // a surface of its own a grid, of fewer triangles, from where a pixel covers half its cell over the tolerance
      expect(levels[j][2]).toBeLessThan(levels[j - 1][2]);
      expect(levels[j][0]).toBeCloseTo(levelStart(grids, j, getTargetFarStart(getStructureSurfacePoints(chain))), 6);
    }
    // as many levels from a coarser finest grid (its far start its own): the first level the finest's
    const other = (await create({ lodTolerance: 2, resolution: 3 })).lodLevels.ref.value;
    expect(other.length).toBe(levels.length);
    expect(other.own).toBe(true);
    expect(other[1][5]).toBe(0);
    expect(other[1][2]).toBe(other[0][2]);
  });

  it('are its molecular surface, at coarser grids too with a tolerance: levels of the one mesh', async () => {
    const chain = targetOf(await load1cbs());
    const molecular = { resolution: 1, probeRadius: 1.4, lodTolerance: 0 };
    const create = (props: object) =>
      createMolecularSurfaceTargetGeometry(ctx, chain, theme(1), { ...molecular, ...props });
    const grids = MolecularSurfaceTargetLevelGrids;
    const plain = await create({});
    expect(plain.triangleCount).toBeGreaterThan(1000);
    expect(plain.lodLevels.ref.value.length).toBe(0);
    // within the elements' bounds, out by their radii
    expect(plain.boundingSphere.radius).toBeGreaterThan(chain.boundary.sphere.radius);
    // of its sites the same surface, levels too
    const ofSites = await createSitesMolecularSurfaceGeometry(ctx, sitesOf(chain), theme(1), {
      ...molecular,
      lodTolerance: 2,
    });
    expect(ofSites.lodLevels.ref.value[0][2]).toBe(plain.triangleCount * 3);
    expect(ofSites.lodLevels.ref.value.length).toBe(grids.length + 1);
    const levels = (await create({ lodTolerance: 2 })).lodLevels.ref.value;
    expect(levels.length).toBe(grids.length + 1);
    expect(levels.ranges).toBe(true);
    expect(levels[0][2]).toBe(plain.triangleCount * 3);
    // a coarser grid of fewer triangles (or the level before's, where the grid holds the surface no more), every
    // target's ranges: from where a pixel covers half a grid's cell over the tolerance
    expect(levels[1][2]).toBeLessThan(levels[0][2]);
    for (let j = 1; j < levels.length; ++j) {
      expect(levels[j][2]).toBeLessThanOrEqual(levels[j - 1][2]);
      expect(levels[j][0]).toBeCloseTo(levelStart(grids, j, getTargetFarStart(getStructureSurfacePoints(chain))), 6);
    }
    // a wider probe: another surface
    expect((await create({ probeRadius: 3 })).triangleCount).not.toBe(plain.triangleCount);
  });

  it('have the levels of a blob surface made on the GPU by the size of its blobs', () => {
    const { blobSize, blobMethod, blobShape } = PD.getDefaultValues(BlobSurfaceCoreParams);
    const props = { type: 'blob-surface', resolution: 1, blobSize, blobMethod, blobShape, adjustResolution: true };
    const grids = getSurfaceTargetGpuLevelGrids(props);
    expect(grids.length).toBe(4);
    expect(grids[0]).toBeCloseTo(2.6, 1);
    expect(grids[1]).toBeCloseTo(2 * grids[0], 6);
    expect(grids[2]).toBeCloseTo(4 * grids[0], 6);
    expect(grids[3]).toBe(20);
    const leveled = { ...props, lodTolerance: 2, tryUseGpu: true };
    const levels = getSurfaceTargetGpuLevels(leveled)!;
    expect(levels.map((l) => l.resolution)).toEqual([...grids]);
    // a level's grid made as it is, not made coarser by the blobs again
    expect(levels.every((l) => l.adjustResolution === false)).toBe(true);
    expect(levels[1].lodRange).toEqual([(0.5 * grids[1]) / 2, (0.5 * grids[2]) / 2, 1]);
    // the quality's grid as the blobs make it; by the target's size the finest
    expect(getSurfaceTargetGpuFinest({ ...leveled, quality: 'low', resolution: 2 })).toBe(2);
    expect(getSurfaceTargetGpuFinest({ ...leveled, quality: 'auto', resolution: 8 })).toBe(0);
    // small blobs: finer; large ones: two grids still; the grid as it is without the adjustment
    expect(getSurfaceTargetGpuLevelGrids({ ...props, blobSize: 4 }).length).toBeGreaterThan(4);
    expect(getSurfaceTargetGpuLevelGrids({ ...props, blobSize: 400 })).toEqual([10, 20]);
    expect(getSurfaceTargetGpuLevelGrids({ ...props, adjustResolution: false })).toEqual([0.5, 1, 2, 4, 8, 20]);
  });

  it('have two levels at least of a blob surface made on the GPU, ever coarser, at any of its options', () => {
    const { blobMethod } = PD.getDefaultValues(BlobSurfaceCoreParams);
    const shapes = [0, 2, 12].map((degree) => ({
      name: 'sphericalHarmonics' as const,
      params: { degree, regularization: 0.05 },
    }));
    for (const blobSize of [4, 30, 200]) {
      for (const method of [blobMethod, { name: 'grid' as const, params: {} }]) {
        for (const blobShape of [{ name: 'ellipsoid' as const, params: {} }, ...shapes]) {
          for (const adjustResolution of [true, false]) {
            const base = { type: 'blob-surface', blobSize, blobMethod: method, blobShape, adjustResolution };
            for (const quality of ['lowest', 'highest', 'auto']) {
              const props = { ...base, quality, resolution: quality === 'lowest' ? 10 : 0.1, tryUseGpu: true };
              const lodFirst = getSurfaceTargetGpuFirst(props, () => false);
              const levels = getSurfaceTargetGpuLevels({ ...props, lodTolerance: 0.5, lodFirst })!;
              const label = JSON.stringify(props);
              expect(levels.length, label).toBeGreaterThan(1);
              levels.forEach(({ resolution, lodRange }, j) => {
                expect(resolution, label).toBeGreaterThan(j === 0 ? 0 : levels[j - 1].resolution * 1.4);
                expect(lodRange![0], label).toBe(j === 0 ? 0 : levels[j - 1].lodRange![1]);
              });
              expect(levels[levels.length - 1].resolution, label).toBe(20);
              expect(levels[levels.length - 1].lodRange![1], label).toBe(Infinity);
            }
          }
        }
      }
    }
  });

  it('have the levels of a Gaussian surface made on the GPU: the same grids and ranges for every target', () => {
    const props = { resolution: 0.7, radiusOffset: 0, smoothness: 1.5, lodTolerance: 2, tryUseGpu: true };
    const grids = GaussianSurfaceTargetGpuLevelGrids;
    const levels = getSurfaceTargetGpuLevels(props)!;
    expect(levels.map((l) => l.resolution)).toEqual([...grids]);
    // a level from where a pixel covers half its grid over the tolerance, to the next one's start
    expect(levels[0].lodRange).toEqual([0, (0.5 * grids[1]) / 2, 0]);
    expect(levels[1].lodRange![0]).toBe(levels[0].lodRange![1]);
    expect(levels[grids.length - 1].lodRange![1]).toBe(Infinity);
    // of another target's quality: the same
    expect(getSurfaceTargetGpuLevels({ ...props, resolution: 5 })!.map((l) => l.lodRange)).toEqual(
      levels.map((l) => l.lodRange),
    );
    // as many as a list's volumes have: those past its grids of no range, of the coarsest's
    const padded = getSurfaceTargetGpuLevels({ ...props, lodFirst: 3, lodSlots: 5 })!;
    expect(padded.map((l) => l.resolution)).toEqual([8, 16, 32, 32, 32]);
    expect(padded.map((l) => l.lodRange![0])).toEqual([0, 4, 8, Infinity, Infinity]);
    expect(padded.map((l) => l.lodRange![1])).toEqual([4, 8, Infinity, Infinity, Infinity]);
    expect(getSurfaceTargetGpuLevels({ ...props, lodSlots: 2 })!.length).toBe(grids.length);
    // none without a tolerance, or made on the CPU (levels of the one mesh)
    expect(getSurfaceTargetGpuLevels({ ...props, lodTolerance: 0 })).toBeUndefined();
    expect(getSurfaceTargetGpuLevels({ ...props, tryUseGpu: false })).toBeUndefined();

    // a target made no finer than its quality's grid; by its size: no finer than the grid for that
    expect(getSurfaceTargetGpuFinest({ ...props, quality: 'custom', resolution: 0.7 })).toBe(0);
    expect(getSurfaceTargetGpuFinest({ ...props, quality: 'custom', resolution: 3 })).toBe(grids.indexOf(4));
    expect(getSurfaceTargetGpuFinest({ ...props, quality: 'custom', resolution: 20 })).toBe(grids.length - 1);
    expect(getSurfaceTargetGpuFinest({ ...props, quality: 'auto' })).toBe(
      grids.indexOf(GaussianSurfaceTargetGpuAutoGrid),
    );

    // a list's levels from the finest grid any target of its quality is made at
    const first = (quality: string, resolution: number, sites = false) =>
      getSurfaceTargetGpuFirst({ quality, resolution }, () => sites);
    expect(first('auto', 1)).toBe(grids.indexOf(GaussianSurfaceTargetGpuAutoGrid));
    // sites: each by its count
    expect(first('auto', 1, true)).toBe(0);
    expect(first('low', 1.3, true)).toBe(grids.indexOf(2));
    expect(first('lowest', 8)).toBe(grids.indexOf(8));
    expect(first('custom', 0.3)).toBe(0);
    // two grids at least: one is not drawn in levels
    expect(first('custom', 50)).toBe(grids.length - 2);
    const lodFirst = grids.indexOf(4);
    const fewer = getSurfaceTargetGpuLevels({ ...props, lodFirst })!;
    expect(fewer.map((l) => l.resolution)).toEqual(grids.slice(lodFirst));
    // the first from 0 on, the others' starts as with all of them
    expect(fewer[0].lodRange).toEqual([0, levels[lodFirst].lodRange![1], 0]);
    expect(fewer.slice(1).map((l) => l.lodRange!.slice(0, 2))).toEqual(
      levels.slice(lodFirst + 1).map((l) => l.lodRange!.slice(0, 2)),
    );
    const custom = { ...props, quality: 'custom', lodFirst };
    expect(getSurfaceTargetGpuFinest({ ...custom, resolution: 3 })).toBe(0);
    expect(getSurfaceTargetGpuFinest({ ...custom, resolution: 8 })).toBe(1);
    // a target thinner than the first of them: the grid of all that holds it
    const of = (levels: readonly { resolution: number }[]) => levels.map((l) => l.resolution);
    expect(of(capSurfaceLevels(fewer, 2.5, grids))).toEqual(fewer.map(() => 2));
    expect(of(capSurfaceLevels(fewer, 0.5, grids))).toEqual(fewer.map(() => 1));
    expect(of(capSurfaceLevels(fewer, 10, grids))).toEqual([4, 8, 8, 8]);
    expect(capSurfaceLevels(fewer, 100, grids)).toBe(fewer);
  });

  it('are the blob surface of a target structure', async () => {
    const chain = targetOf(await load1cbs());
    const { blobSize, blobMethod, resolution, adjustResolution, blobShape, radiusOffset, smoothness } =
      DefaultBlobDensityProps;
    const one = { blobSize, blobMethod, resolution, adjustResolution, blobShape, radiusOffset, smoothness };
    const blob = { ...one, lodTolerance: 0 };
    const a = await createSitesBlobSurfaceGeometry(ctx, sitesOf(chain), theme(1), blob);
    const b = await createBlobSurfaceTargetGeometry(ctx, chain, theme(1), blob);
    expect(a.vertexCount).toBeGreaterThan(0);
    expect(a.vertexCount).toBe(b.vertexCount);
    expect(a.triangleCount).toBe(b.triangleCount);
    const va = a.vertexBuffer.ref.value;
    const vb = b.vertexBuffer.ref.value;
    for (let i = 0; i < a.vertexCount * 3; ++i) expect(va[i]).toBeCloseTo(vb[i], 3);
  });
});

describe('a cartoon target', () => {
  it("is one tube of its structure's traces, a point a residue, with levels by the tolerance", async () => {
    const structure = await load1cbs();
    const ctx = { runtime: SyncRuntimeContext };
    const tube = await createCartoonTargetGeometry(ctx, structure, {
      type: 'cartoon',
      linearSegments: 8,
      lodTolerance: 0,
    });
    expect(tube.kind).toBe('tubes');
    // 1cbs: 137 residues, one chain; its octahedron the first point, hidden in the grids
    const pointCount = tube.pointCount - 1;
    expect(pointCount).toBe(structure.polymerResidueCount);
    const whole = tube.pointData.ref.value.array;
    expect(whole[9]).toBe(TubeHidden | TubeOctahedron);
    const data = whole.subarray(TubeStride);
    const words = new Int32Array(data.buffer, data.byteOffset, data.length);
    const elements = Array.from(structure.units[0].elements);
    let ends = 0;
    for (let i = 0; i < pointCount; ++i) {
      // its trace atom's index in the structure's elements (what a pick names): a residue each, in their order
      const group = words[i * TubeStride + 3];
      expect(group).toBeLessThan(structure.elementCount);
      if (i > 0) expect(group).toBeGreaterThan(words[(i - 1) * TubeStride + 3]);
      expect(group).toBe(elements.indexOf(structure.units[0].polymerElements[i]));
      const code = data[i * TubeStride + 9];
      // a chain's first point has none before it
      if ((code & 3) === 0) ends += 1;
    }
    expect(ends).toBe(1);
    // helices and sheets: wider than high somewhere (the secondary structure attached)
    let wide = 0;
    for (let i = 0; i < pointCount; ++i) if (data[i * TubeStride + 7] > data[i * TubeStride + 8]) wide += 1;
    expect(wide).toBeGreaterThan(20);
    expect(tube.lodLevels.ref.value.length).toBe(0);
    expect(tube.boundingSphere.radius).toBeGreaterThan(10);

    const leveled = await createCartoonTargetGeometry(ctx, structure, {
      type: 'cartoon',
      linearSegments: 8,
      lodTolerance: 2,
    });
    // the grids and strips, then the octahedron from where its reach covers 6 pixels, or as many as set
    const levels = leveled.lodLevels.ref.value;
    expect(levels.length).toBe(5);
    expect(levels[4][1]).toBe(Infinity);
    expect(levels[3][1]).toBe(levels[4][0]);
    expect(levels[4][0] * 6).toBeGreaterThan(15);
    expect(levels[4][0] * 6).toBeLessThanOrEqual(leveled.boundingSphere.radius + 1e-3);
    const later = { type: 'cartoon', linearSegments: 8, lodTolerance: 2, lodFarPixels: 3 };
    const started = await createCartoonTargetGeometry(ctx, structure, later);
    expect(started.lodLevels.ref.value[4][0]).toBeCloseTo(levels[4][0] * 2, 5);
    expect(cartoonTargetGeometryPropsChanged({ ...later, lodFarPixels: 6 }, later)).toBe(true);
    // from the grid of its quality on
    expect(getCartoonTargetFinest({ type: 'cartoon', linearSegments: 8, lodTolerance: 2 })).toBe(0);
    expect(getCartoonTargetFinest({ type: 'cartoon', linearSegments: 1, lodTolerance: 2 })).toBe(3);
    // of many points: the first grid whose indices of as many are within the memory (13,056 bytes a point at the
    // finest grid, 3,456 at the next, 960 after), no further than the coarsest grid; none without a limit
    const limited = { type: 'cartoon', linearSegments: 8, lodTolerance: 2, lodMemory: 32 };
    expect(getCartoonTargetFinest(limited, 2_000)).toBe(0);
    expect(getCartoonTargetFinest(limited, 3_000)).toBe(1);
    expect(getCartoonTargetFinest(limited, 10_000)).toBe(2);
    expect(getCartoonTargetFinest(limited, 100_000_000)).toBe(4);
    expect(getCartoonTargetFinest({ ...limited, lodMemory: 0 }, 100_000)).toBe(0);
    // the grid drawn by the trace's points, as the levels are made by: its octahedron's not counted
    expect(getCartoonTargetFinest(limited, 2_570)).toBe(0);
    expect(getCartoonTargetFinest(limited, 2_571)).toBe(1);
    for (const [octahedron, finest] of [
      [true, 0],
      [false, 1],
    ] as const) {
      const tubes = Tubes.create(new Float32Array(2_571 * TubeStride), 2_571, undefined, octahedron);
      const values = { itemLevel: ValueCell.create(4), drawCount: ValueCell.create(0) };
      setCartoonTargetLevel(tubes, limited, values);
      expect(values.itemLevel.ref.value).toBe(finest);
    }
    expect(cartoonTargetGeometryPropsChanged(limited, { ...limited, lodMemory: 64 })).toBe(true);
    expect(
      cartoonTargetGeometryPropsChanged(
        { type: 'cartoon', linearSegments: 8, lodTolerance: 2 },
        { type: 'cartoon', linearSegments: 2, lodTolerance: 2 },
      ),
    ).toBe(true);
    expect(
      cartoonTargetGeometryPropsChanged(
        { type: 'cartoon', linearSegments: 8, lodTolerance: 0 },
        { type: 'cartoon', linearSegments: 2, lodTolerance: 0 },
      ),
    ).toBe(false);
  });

  it("is drawn from its sites' trace as from its structure, the trace through a pack's block too", async () => {
    const structure = await load1cbs();
    const ctx = { runtime: SyncRuntimeContext };
    const props = { type: 'cartoon', linearSegments: 8, lodTolerance: 2 };
    const fromStructure = await createCartoonTargetGeometry(ctx, structure, props);
    const trace = await createStructureSiteTrace(SyncRuntimeContext, structure);
    // the stored values are the frames'
    expect([
      ParticleSiteTrace.Kind.Coil,
      ParticleSiteTrace.Kind.Helix,
      ParticleSiteTrace.Kind.Sheet,
      ParticleSiteTrace.Kind.Nucleic,
      ParticleSiteTrace.Kind.Coarse,
    ]).toEqual([
      PolymerFrameKind.Coil,
      PolymerFrameKind.Helix,
      PolymerFrameKind.Sheet,
      PolymerFrameKind.Nucleic,
      PolymerFrameKind.Coarse,
    ]);
    expect(ParticleSiteTrace.Cap).toEqual(PolymerFrameCap);
    expect(trace.count).toBe(structure.polymerResidueCount);

    const fromTrace = createCartoonSitesTargetGeometry(trace, props);
    expect(fromTrace.pointCount).toBe(fromStructure.pointCount);
    // but a point's group: a trace's its index in it (no atom to name), a structure's its trace atom's
    const withoutGroups = (tube: typeof fromTrace) => {
      const array = Array.from(tube.pointData.ref.value.array);
      const groups: number[] = [];
      const words = new Int32Array(tube.pointData.ref.value.array.buffer);
      for (let i = 0; i < tube.pointCount; ++i) {
        groups.push(words[i * TubeStride + 3]);
        array[i * TubeStride + 3] = 0;
      }
      return { array, groups };
    };
    expect(withoutGroups(fromTrace).array).toEqual(withoutGroups(fromStructure).array);
    expect(withoutGroups(fromTrace).groups).toEqual([0, ...Array.from({ length: trace.count }, (_, i) => i)]);
    expect(fromTrace.lodLevels.ref.value.length).toBe(5);

    // as a pack holds it: the points within a step of the sites' grid, the directions about a degree
    const origin = Vec3.clone(structure.boundary.sphere.center);
    const scale = structure.boundary.sphere.radius / 32767;
    const read = ParticleSiteTrace.unpack(ParticleSiteTrace.pack(trace, origin, scale), origin, scale);
    const packed = createCartoonSitesTargetGeometry(read, props).pointData.ref.value.array;
    const exact = fromStructure.pointData.ref.value.array;
    for (let i = 1; i < fromStructure.pointCount; ++i) {
      const o = i * TubeStride;
      for (let d = 0; d < 3; ++d) {
        expect(Math.abs(packed[o + d] - exact[o + d])).toBeLessThan(scale);
        expect(Math.abs(packed[o + 4 + d] - exact[o + 4 + d])).toBeLessThan(0.03);
      }
      // sizes, code, arrow and tension
      for (let d = 7; d < TubeStride; ++d) expect(packed[o + d]).toBe(exact[o + d]);
    }
  });

  it('is one tube of any count of points, none hidden', async () => {
    const structure = await load1cbs();
    const one = await createStructureSiteTrace(SyncRuntimeContext, structure);
    // the trace 40 times over: 5,480 points
    const times = 40;
    const tile = <A extends Float32Array | Uint8Array>(a: A) => {
      const out = new (a.constructor as new (n: number) => A)(a.length * times);
      for (let k = 0; k < times; ++k) out.set(a, k * a.length);
      return out;
    };
    const trace = {
      count: one.count * times,
      positions: tile(one.positions),
      directions: tile(one.directions),
      kinds: tile(one.kinds),
      caps: tile(one.caps),
      before: tile(one.before),
      after: tile(one.after),
    };
    const props = { type: 'cartoon', linearSegments: 8, lodTolerance: 2 };
    expect(trace.count).toBeGreaterThan(2048);
    const tube = createCartoonSitesTargetGeometry(trace, props);
    expect(tube.pointCount).toBe(trace.count + 1);
    expect(tube.lodLevels.ref.value.length).toBe(5);
    const data = tube.pointData.ref.value.array.subarray(TubeStride);
    let hidden = 0;
    for (let i = 0; i < trace.count; ++i) if ((data[i * TubeStride + 9] & TubeHidden) !== 0) hidden += 1;
    expect(hidden).toBe(0);
    // each copy of the trace the same points but their groups (a point's index in them all)
    const single = createCartoonSitesTargetGeometry(one, props).pointData.ref.value.array.subarray(TubeStride);
    const n = one.count * TubeStride;
    for (const k of [1, times - 1]) {
      for (let i = 0; i < n; ++i) {
        if (i % TubeStride !== 3) expect(data[k * n + i]).toBe(single[i]);
      }
    }
  });

  it("leaves its mesh (a context without tubes) to the cartoon: another type's geometry not made into it", async () => {
    const structure = await load1cbs();
    const ctx = { runtime: SyncRuntimeContext } as any;
    const theme = {
      color: {} as any,
      size: { granularity: 'group', props: { scale: 1 }, size: () => 1 } as any,
    } as any;
    const target = { kind: 'structure', structure } as any;
    const cartoon = (await createTargetGeometry(ctx, target, theme, {
      type: 'cartoon',
      linearSegments: 8,
      lodTolerance: 0,
    } as any)) as Mesh;
    expect(cartoon.kind).toBe('mesh');
    expect(isCartoonTargetGeometry(cartoon)).toBe(true);
    const spacefill = (await createTargetGeometry(
      ctx,
      target,
      theme,
      { type: 'spacefill', sizeFactor: 1, detail: 0, tryUseImpostor: false } as any,
      undefined,
      cartoon,
    )) as Mesh;
    expect(spacefill.kind).toBe('mesh');
    // not drawn as a cartoon's (without its solid interior)
    expect(isCartoonTargetGeometry(spacefill)).toBe(false);
    expect(spacefill).not.toBe(cartoon);
  });

  it('is drawn as spacefill without a context that draws tubes', () => {
    expect(cartoonTargetUseTubes({ type: 'cartoon' }, undefined)).toBe(false);
    expect(structureTargetUseImpostor({ type: 'cartoon', sizeFactor: 1, detail: 0, tryUseImpostor: false })).toBe(
      false,
    );
  });
});
