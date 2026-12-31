/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it, vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { setTimingMode } from '@molstar/core/util/debug';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { TimerResult } from '@molstar/graphics/gl/timer';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import { openComputeBatch } from '@molstar/graphics/gl/compute/batch';
import { createPackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
import { getBlobShMaxDegree } from '@molstar/graphics/gl/compute/blob-surface';
import { releaseScratchBuffers, ScratchIdleMs } from '@molstar/graphics/gl/compute/scratch';
import { UnitsRepresentation } from '@molstar/graphics/repr/structure/units-representation';
import {
  BlobSurfaceMeshParams,
  BlobSurfaceVisual,
  createBlobSurfaceTextureMesh,
  createStructureBlobSurfaceTextureMesh,
  getBlobSurfaceGpuFallbackReason,
  StructureBlobSurfaceMeshParams,
} from '@molstar/graphics/repr/structure/visual/blob-surface-mesh';
import {
  computeStructureBlobSurface,
  computeUnitBlobSurface,
  getBlobSurfaceBoundingSphere,
} from '@molstar/graphics/repr/structure/visual/util/blob-surface';
import {
  type BlobSurfaceGpuProps,
  type BlobSurfaceMeta,
  computeArenaBlobSurface,
  estimateBlobSurfaceVertexCount,
  getBlobSurfaceAtoms,
} from '@molstar/graphics/repr/structure/visual/util/blob-surface-gpu';
import { Theme } from '@molstar/graphics/theme/theme';
import { PhysicalSizeThemeProvider } from '@molstar/graphics/theme/size/physical';
import { Structure, type Unit } from '@molstar/model/model/structure';
import type { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

type Props = PD.Values<typeof StructureBlobSurfaceMeshParams>;

/** 1cbs in a WebGPU plugin, its graphics and its physical size theme */
async function load1cbs() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
  await plugin.init();
  const graphics = plugin.canvas3d!.graphics as GraphicsContext;
  const file = path.resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif');
  const data = await plugin.builders.data.rawData({ data: fs.readFileSync(file, 'utf8'), label: '1cbs' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = (await plugin.builders.structure.createStructure(model)).data as Structure;
  return { plugin, graphics, structure };
}

/**
 * `count` atoms in a ball (a spiral, about 3 Å apart, `spread` times that), as PDB lines of chain `chain` at `x`: with
 * `pairs` a residue of two (CA, CB: its trace every other atom), else a CA each
 */
function ballPdb(chain: string, count: number, x: number, pairs: boolean, serial: number, spread: number) {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const lines: string[] = [];
  const radius = 3 * spread * Math.cbrt(count);
  for (let i = 0; i < count; ++i) {
    const r = radius * Math.cbrt((i + 0.5) / count);
    const z = 1 - (2 * (i + 0.5)) / count;
    const a = i * 2.399963;
    const h = Math.sqrt(1 - z * z);
    const name = pairs && i % 2 === 1 ? 'CB' : 'CA';
    const residue = String((pairs ? Math.floor(i / 2) : i) + 1).padStart(4);
    const n = String(serial + i).padStart(5);
    const p = [x + r * h * Math.cos(a), r * h * Math.sin(a), r * z];
    lines.push(`ATOM  ${n}  ${name}  ALA ${chain}${residue}    ${f(p[0])}${f(p[1])}${f(p[2])}  1.00  0.00           C`);
  }
  return lines;
}

/** Chains of balls 120 Å apart (`counts`, every other of residues of two) in a WebGPU plugin, and its graphics */
async function loadChains(counts: readonly number[]) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
  await plugin.init();
  const graphics = plugin.canvas3d!.graphics as GraphicsContext;
  const structure = await chainsStructure(plugin, counts);
  return { plugin, graphics, structure };
}

/** The structure of `loadChains`' balls, each `spreads` times as far apart where given */
async function chainsStructure(plugin: PluginContext, counts: readonly number[], spreads?: readonly number[]) {
  const lines: string[] = [];
  counts.forEach((count, c) => {
    const chain = String.fromCharCode(65 + c);
    lines.push(...ballPdb(chain, count, c * 120, c % 2 === 0, lines.length + 1, spreads?.[c] ?? 1));
  });
  const data = await plugin.builders.data.rawData({ data: `${lines.join('\n')}\nEND\n`, label: 'balls' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  return (await plugin.builders.structure.createStructure(model)).data as Structure;
}

const physicalSize = (structure: Structure) =>
  PhysicalSizeThemeProvider.factory({ structure }, PhysicalSizeThemeProvider.defaultValues);

/**
 * The structure's blob surface on the GPU (into `textureMesh` where given) and on the CPU
 * (`computeStructureBlobSurface`, its marching cubes), as `measure`
 */
async function compare(
  graphics: GraphicsContext,
  structure: Structure,
  props: Props,
  textureMesh?: TextureMesh,
  size = physicalSize(structure),
) {
  const theme = { size } as Theme;
  const mesh = await createStructureBlobSurfaceTextureMesh(
    { runtime: SyncRuntimeContext, graphics },
    structure,
    theme,
    props,
    textureMesh,
  );
  const cpu = await computeStructureBlobSurface(structure, size, props).run();
  return { ...(await measure(graphics, mesh, cpu, props, structure.elementCount, structure.boundary.sphere)), size };
}

/**
 * The units' blob surfaces on the GPU, in one batch (`openComputeBatch`, into `meshes` where given) or each alone, and
 * on the CPU (`computeUnitBlobSurface`), as `measure`; `submits` the compute submits while the GPU's were made (a stack
 * of units its own: their clustering's buffers written after the last's commands)
 */
async function compareUnits(
  graphics: GraphicsContext,
  structure: Structure,
  props: Props,
  batched: boolean,
  meshes?: readonly TextureMesh[],
) {
  const size = physicalSize(structure);
  const ctx = { runtime: SyncRuntimeContext, graphics };
  const create = (unit: Unit, k: number) =>
    createBlobSurfaceTextureMesh(ctx, unit, structure, { size } as Theme, props, meshes?.[k]);
  let created: TextureMesh[];
  const submit = vi.spyOn(graphics.compute!, 'submit');
  if (batched) {
    const scope = openComputeBatch(graphics.compute!);
    const all = structure.units.map(create);
    scope.close();
    created = await Promise.all(all);
  } else {
    created = [];
    for (let k = 0; k < structure.units.length; ++k) created.push(await create(structure.units[k], k));
  }
  const submits = submit.mock.calls.length;
  submit.mockRestore();
  const results = [];
  for (let k = 0; k < structure.units.length; ++k) {
    const unit = structure.units[k];
    const cpu = await computeUnitBlobSurface(structure, unit, size, props).run();
    results.push(await measure(graphics, created[k], cpu, props, unit.elements.length, unit.boundary.sphere));
  }
  return Object.assign(results, { submits });
}

/**
 * A blob surface on the GPU (`mesh`, once extracted) against the CPU's field (`cpu`, its marching cubes): their
 * triangle counts, each GPU vertex's distance to the nearest CPU vertex (in cells) and whether its group is that
 * vertex's, the GPU's groups all below `groupCount`; its bounding sphere against the CPU's (of `boundary`, the CPU's
 * largest radius and resolution: `sphereOff` the largest difference of its centre's coordinates and its radius) and
 * its vertices outside it
 */
async function measure(
  graphics: GraphicsContext,
  mesh: TextureMesh,
  cpu: Awaited<ReturnType<ReturnType<typeof computeStructureBlobSurface>['run']>>,
  props: Props,
  groupCount: number,
  boundary: Sphere3D,
) {
  await mesh.arena.extracted;
  const gpu = (await mesh.arena.read(graphics.compute!, mesh.vertexCount))!;
  const isoLevel = Math.exp(-props.smoothness) / cpu.radiusFactor;
  const cpuMesh = await computeMarchingCubesMesh({ isoLevel, scalarField: cpu.field, idField: cpu.idField }).run();
  Mesh.transform(cpuMesh, cpu.transform);
  const resolution = Vec3.distance(
    Vec3.transformMat4(Vec3(), Vec3.create(1, 0, 0), cpu.transform),
    Vec3.transformMat4(Vec3(), Vec3.create(0, 0, 0), cpu.transform),
  );

  // the CPU's vertices hashed by cell
  const cv = cpuMesh.vertexBuffer.ref.value;
  const cg = cpuMesh.groupBuffer.ref.value;
  const cells = new Map<string, number[]>();
  const cellOf = (x: number, y: number, z: number) =>
    `${Math.floor(x / resolution)},${Math.floor(y / resolution)},${Math.floor(z / resolution)}`;
  for (let v = 0; v < cpuMesh.vertexCount; ++v) {
    const k = cellOf(cv[3 * v], cv[3 * v + 1], cv[3 * v + 2]);
    const list = cells.get(k);
    if (list) list.push(v);
    else cells.set(k, [v]);
  }
  let distanceSum = 0;
  let maxDistance = 0;
  let sameGroup = 0;
  let ungrouped = 0;
  let outsideSphere = 0;
  const sphere = mesh.boundingSphere;
  const expected = getBlobSurfaceBoundingSphere(Sphere3D(), boundary, cpu.maxAtomRadius, props, cpu.resolution);
  const sphereOff = Math.max(
    Math.abs(sphere.radius - expected.radius),
    ...[0, 1, 2].map((d) => Math.abs(sphere.center[d] - expected.center[d])),
  );
  for (let i = 0; i < gpu.vertexCount; ++i) {
    const [x, y, z] = [gpu.vertices[4 * i], gpu.vertices[4 * i + 1], gpu.vertices[4 * i + 2]];
    const fromCenter = Math.hypot(x - sphere.center[0], y - sphere.center[1], z - sphere.center[2]);
    if (fromCenter > sphere.radius + 1e-3) outsideSphere++;
    const group = gpu.groups[4 * i] * 65536 + gpu.groups[4 * i + 1] * 256 + gpu.groups[4 * i + 2] - 1;
    if (group < 0 || group >= groupCount) ungrouped++;
    let best = Infinity;
    let bestVertex = -1;
    const [cx, cy, cz] = [x, y, z].map((c) => Math.floor(c / resolution));
    for (let dx = -1; dx <= 1; ++dx) {
      for (let dy = -1; dy <= 1; ++dy) {
        for (let dz = -1; dz <= 1; ++dz) {
          for (const v of cells.get(`${cx + dx},${cy + dy},${cz + dz}`) ?? []) {
            const d = Math.hypot(cv[3 * v] - x, cv[3 * v + 1] - y, cv[3 * v + 2] - z);
            if (d < best) {
              best = d;
              bestVertex = v;
            }
          }
        }
      }
    }
    const cellsAway = best / resolution;
    distanceSum += Math.min(cellsAway, 2);
    maxDistance = Math.max(maxDistance, cellsAway);
    if (bestVertex >= 0 && cg[bestVertex] === group) sameGroup++;
  }
  return {
    mesh,
    gpuTriangles: gpu.vertexCount / 3,
    cpuTriangles: cpuMesh.triangleCount,
    meanDistance: distanceSum / gpu.vertexCount,
    maxDistance,
    sameGroup: sameGroup / gpu.vertexCount,
    ungrouped,
    sphereOff,
    outsideSphere,
    foreignSlots: gpu.foreignSlots,
    errors: graphics.takeErrors?.() ?? [],
  };
}

/**
 * The GPU's surface the CPU's: the triangles within 1 %, the vertices on the CPU's within a few hundredths of a cell
 * (the GPU's `exp` against the CPU's `fasterExp`, f32) and all within a cell, the groups the CPU's but where the atoms
 * nearest a blob's centre tie (`minSameGroup`), every vertex of a group
 */
function expectCpuSurface(c: Awaited<ReturnType<typeof measure>>, minSameGroup = 0.98) {
  expect(c.errors).toEqual([]);
  expect(c.cpuTriangles).toBeGreaterThan(1000);
  expect(Math.abs(c.gpuTriangles - c.cpuTriangles) / c.cpuTriangles).toBeLessThan(0.01);
  expect(c.meanDistance).toBeLessThan(0.05);
  expect(c.maxDistance).toBeLessThan(1);
  expect(c.sameGroup).toBeGreaterThan(minSameGroup);
  expect(c.foreignSlots).toBe(0);
  expect(c.ungrouped).toBe(0);
  expect(c.sphereOff).toBeLessThan(1e-4);
  expect(c.outsideSphere).toBe(0);
}

const defaults = (overrides: Partial<Props>): Props => ({
  ...PD.getDefaultValues(StructureBlobSurfaceMeshParams),
  blobSize: 8,
  ...overrides,
});

const Sh6 = { name: 'sphericalHarmonics', params: { degree: 6, regularization: 0.05 } } as const;
const Sh8 = { name: 'sphericalHarmonics', params: { degree: 8, regularization: 0.05 } } as const;
const Sh4 = { name: 'sphericalHarmonics', params: { degree: 4, regularization: 0.05 } } as const;

describe.skipIf(!WebGPU.module)('blob surfaces on WebGPU', () => {
  // a trace's atoms (Cα, 3.8 Å apart) make groups of two at `blobSize` 8: both atoms nearest its centre; spherical
  // harmonics' groups where two blobs' densities near a tie (the GPU's radius from the coefficients, the CPU's a table)
  for (const [name, overrides, minSameGroup, options] of [
    ['grid', { blobMethod: { name: 'grid', params: {} } }, 0.98, {}],
    ['clustering', { blobMethod: { name: 'clustering', params: { iterations: 2 } } }, 0.98, { tags: ['medium'] }],
    ['emeans', { blobMethod: { name: 'emeans', params: { epochs: 2 } } }, 0.98, { tags: ['medium'] }],
    ['grid, trace only', { blobMethod: { name: 'grid', params: {} }, traceOnly: true }, 0.9, { tags: ['medium'] }],
    [
      'grid, spherical harmonics of degree 6',
      { blobMethod: { name: 'grid', params: {} }, blobShape: Sh6 },
      0.95,
      { tags: ['medium'] },
    ],
    [
      'clustering, spherical harmonics of degree 4',
      { blobMethod: { name: 'clustering', params: { iterations: 2 } }, blobShape: Sh4 },
      0.95,
      { tags: ['medium'] },
    ],
  ] as const) {
    it(`extracts a structure's surface as the CPU's marching cubes: 1cbs, ${name}`, options, async () => {
      const { plugin, graphics, structure } = await load1cbs();
      try {
        expectCpuSurface(await compare(graphics, structure, defaults(overrides as Partial<Props>)), minSameGroup);
      } finally {
        plugin.dispose();
      }
    });
  }

  // past the registered kernels' degree 6, kernels generated for it where the device's workgroup memory holds its
  // normal equations (degree 8 in 32 KiB)
  it("extracts a structure's surface as the CPU's marching cubes: 1cbs, spherical harmonics of degree 8", {
    tags: ['medium'],
  }, async (ctx) => {
    const { plugin, graphics, structure } = await load1cbs();
    try {
      if (getBlobShMaxDegree(graphics.compute!) < 8) ctx.skip();
      const props = defaults({ blobMethod: { name: 'grid', params: {} }, blobShape: Sh8 });
      expectCpuSurface(await compare(graphics, structure, props), 0.95);
    } finally {
      plugin.dispose();
    }
  });

  // its clustering's, fits' and field's passes timed in a group of their own, the marching cubes' in theirs; where the
  // device has timestamp queries (the timer's source)
  it('times its passes in a group (timing mode)', async () => {
    const { plugin, graphics, structure } = await load1cbs();
    if (!(graphics as WebGPUContext).device.features.has('timestamp-query')) {
      plugin.dispose();
      return;
    }
    const log = vi.spyOn(console, 'log').mockImplementation(() => {});
    setTimingMode(true);
    try {
      const props = defaults({ blobMethod: { name: 'clustering', params: { iterations: 1 } }, blobShape: Sh4 });
      const theme = { size: physicalSize(structure) } as Theme;
      const mesh = await createStructureBlobSurfaceTextureMesh(
        { runtime: SyncRuntimeContext, graphics },
        structure,
        theme,
        props,
      );
      await mesh.arena.extracted;
      // the timestamps resolved after their submit's work
      const results: TimerResult[] = [];
      const find = (label: string) => results.find((r) => r.label === label);
      for (let i = 0; i < 100 && !(find('computeBlobSurfaceField') && find('extractArenaIsosurface')); ++i) {
        graphics.compute!.submit();
        await new Promise((resolve) => setTimeout(resolve, 10));
        results.push(...graphics.timer.resolve());
      }
      const field = find('computeBlobSurfaceField')!;
      expect(field.children.map((c) => c.label)).toEqual([
        'pass blob grid seeds',
        'pass blob lloyd pass',
        'pass blob fits',
        'pass blob field',
      ]);
      expect(field.gpuElapsed).toBeGreaterThan(0);
      expect(find('extractArenaIsosurface')).toBeDefined();
    } finally {
      setTimingMode(false);
      log.mockRestore();
      plugin.dispose();
    }
  });

  for (const [name, counts, options] of [
    ['alone and in a batch, each uploaded once', [200, 900, 50, 3000], { tags: ['medium'] }],
    ['one surface', [200], {}],
  ] as const) {
    it(`reads packed atoms on the GPU as those gathered on the CPU: ${name}`, options, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
      try {
        await plugin.init();
        const graphics = plugin.canvas3d!.graphics as Parameters<typeof computeArenaBlobSurface>[0];
        const store = createPackedAtomStore();
        const radii = Float32Array.of(1.2, 1.7, 2.4);
        const scale = 0.01;
        const props: BlobSurfaceGpuProps = {
          blobSize: 12,
          method: 'clustering',
          iterations: 3,
          radiusOffset: 1,
          smoothness: 1.5,
          resolution: 2,
        };
        const sets = counts.map((count, s) => {
          const n = Math.ceil(Math.cbrt(count));
          const origin = Vec3.create(500 * s, -70, 3);
          const data = new Int16Array(4 * count);
          for (let i = 0; i < count; ++i) {
            for (let d = 0; d < 3; ++d) {
              data[4 * i + d] = Math.round(
                (3 * ((Math.floor(i / n ** d) % n) - n / 2) + Math.sin(i * (d + 1))) / scale,
              );
            }
            data[4 * i + 3] = i % 3;
          }
          const at = (d: number) => Float32Array.from({ length: count }, (_, i) => origin[d] + scale * data[4 * i + d]);
          const position = { x: at(0), y: at(1), z: at(2), indices: OrderedSet.ofBounds(0, count) };
          const box = Box3D.create(
            Vec3.create(
              ...([position.x, position.y, position.z].map((a) => Math.min(...a)) as [number, number, number]),
            ),
            Vec3.create(
              ...([position.x, position.y, position.z].map((a) => Math.max(...a)) as [number, number, number]),
            ),
          );
          const plain = getBlobSurfaceAtoms(position, box, (i) => radii[i % 3]);
          const packed = { count, packed: { count, data, origin, scale, radii }, box, maxRadius: radii[2], store };
          return { plain, packed, sphere: Sphere3D.fromBox3D(Sphere3D(), box) };
        });
        const create = ({ plain, packed, sphere }: (typeof sets)[0], isPacked: boolean, batched: boolean) => {
          const atoms = isPacked ? packed : plain;
          const estimate = estimateBlobSurfaceVertexCount(graphics.compute, atoms, props);
          expect(estimate).toBe(estimateBlobSurfaceVertexCount(graphics.compute, plain, props));
          return computeArenaBlobSurface(graphics, atoms, props, atoms.count, sphere, estimate, undefined, batched);
        };
        const read = async (mesh: TextureMesh) => {
          await mesh.arena.extracted;
          const { vertexCount, vertices, groups } = (await mesh.arena.read(graphics.compute, mesh.vertexCount))!;
          const center = Vec3();
          let group = 0;
          for (let i = 0; i < vertexCount; ++i) {
            for (let k = 0; k < 3; ++k) center[k] += vertices[4 * i + k] / vertexCount;
            group += (groups[i * 4] * 65536 + groups[i * 4 + 1] * 256 + groups[i * 4 + 2] - 1) / vertexCount;
          }
          return { vertexCount, center, group };
        };
        const batch = async (isPacked: (i: number) => boolean) => {
          const scope = openComputeBatch(graphics.compute);
          const all = sets.map((s, i) => create(s, isPacked(i), true));
          scope.close();
          return Promise.all((await Promise.all(all)).map(read));
        };
        const alone = async (isPacked: boolean) => {
          const all = [];
          for (const s of sets) all.push(await read(await create(s, isPacked, false)));
          return all;
        };
        const uploads = vi.spyOn(store, 'get');
        const expected = await alone(false);
        const packed = [await alone(true)];
        if (sets.length > 1) packed.push(await batch(() => true), await batch((i) => i % 2 === 0));
        for (const actual of packed) {
          sets.forEach((s, i) => {
            const { vertexCount, center, group } = expected[i];
            expect(vertexCount).toBeGreaterThan(0);
            expect(Math.abs(actual[i].vertexCount - vertexCount), `${i}`).toBeLessThanOrEqual(vertexCount * 0.005);
            expect(Vec3.distance(actual[i].center, center), `${i}`).toBeLessThan(0.05);
            expect(group).toBeGreaterThan(s.plain.count * 0.2);
            expect(Math.abs(actual[i].group - group), `${i}`).toBeLessThan(s.plain.count * 0.01);
          });
        }
        const starts = uploads.mock.results.flatMap((r) => r.value.starts);
        expect([...new Set(starts)].sort((a, b) => a - b)).toEqual([0, 200, 1100, 1150].slice(0, sets.length));
        store.dispose();
      } finally {
        plugin.dispose();
      }
    });
  }

  // radii and offset 0: blobs of one atom, or of collinear or coplanar atoms, have a zero semi-axis; the CPU's `q`
  // there is not finite and they add nothing, the GPU's skip them too (no NaN in the field, no vertex of one)
  it('leaves out blobs with a zero semi-axis, as the CPU', async () => {
    const { plugin, graphics, structure } = await load1cbs();
    try {
      const size = { ...physicalSize(structure), size: () => 0 };
      for (const blobShape of [{ name: 'ellipsoid', params: {} } as const, Sh4]) {
        const props = defaults({ blobSize: 3, radiusOffset: 0, blobShape });
        const c = await compare(graphics, structure, props, undefined, size);
        expect(c.errors).toEqual([]);
        const { vertices, vertexCount } = (await c.mesh.arena.read(graphics.compute!, c.mesh.vertexCount))!;
        for (let i = 0; i < 4 * vertexCount; ++i) expect(Number.isFinite(vertices[i])).toBe(true);
        // the ellipsoids' as the CPU's; spherical harmonics of radii 0 a few triangles apart: the CPU's radius table
        // (rows by the blob's size), radii near the clamp making the density steep (the GPU's from the coefficients)
        if (blobShape.name === 'ellipsoid') expect(c.gpuTriangles).toBe(c.cpuTriangles);
      }
    } finally {
      plugin.dispose();
    }
  });

  // the clustering's buffers (grown to the largest stack) released once no stack ran for a while, as scratch buffers
  it('releases its clustering buffers once idle', async () => {
    const { plugin, graphics, structure } = await load1cbs();
    // the release armed after the extraction: faked from before it
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'], shouldAdvanceTime: true });
    try {
      const compute = graphics.compute!;
      const theme = { size: physicalSize(structure) } as Theme;
      const mesh = await createStructureBlobSurfaceTextureMesh(
        { runtime: SyncRuntimeContext, graphics },
        structure,
        theme,
        defaults({}),
      );
      await mesh.arena.extracted;
      await graphics.resources.pending.whenReady();
      // the scratch buffers released first: what drops after is the clustering's
      releaseScratchBuffers(compute);
      const held = compute.getStorageBufferByteCount();
      vi.advanceTimersByTime(ScratchIdleMs + 100);
      // at least its atoms' (16 B each)
      expect(held - compute.getStorageBufferByteCount()).toBeGreaterThanOrEqual(16 * structure.elementCount);
    } finally {
      vi.useRealTimers();
      plugin.dispose();
    }
  });

  // the positions and radii gathered once for its props' changes (the GPU's work alone), again for another structure or
  // filter
  it('keeps its atoms across changes of the blobs, not of the structure or the atoms taken', async () => {
    const { plugin, graphics, structure } = await load1cbs();
    try {
      const props = defaults({ blobMethod: { name: 'grid', params: {} } });
      const first = await compare(graphics, structure, props);
      const atoms = (first.mesh.meta as BlobSurfaceMeta).blobAtoms;
      expect(atoms).toBeDefined();
      const smoother = await compare(graphics, structure, { ...props, smoothness: 1.2, blobSize: 10 }, first.mesh);
      expectCpuSurface(smoother);
      expect((smoother.mesh.meta as BlobSurfaceMeta).blobAtoms).toBe(atoms);
      // the filters and the size theme those kept: the structure alone tells
      const moved = Structure.transform(structure, Mat4.fromTranslation(Mat4(), Vec3.create(5, 0, 0)));
      const other = await compare(graphics, moved, props, first.mesh, first.size);
      expectCpuSurface(other);
      // the geometry the same: its atoms as each extraction left them
      const movedAtoms = (other.mesh.meta as BlobSurfaceMeta).blobAtoms;
      expect(movedAtoms).not.toBe(atoms);
      const trace = await compare(graphics, moved, { ...props, traceOnly: true }, first.mesh, first.size);
      expectCpuSurface(trace, 0.9);
      expect((trace.mesh.meta as BlobSurfaceMeta).blobAtoms).not.toBe(movedAtoms);
    } finally {
      plugin.dispose();
    }
  });

  // its grid then what its last field reached (read back with the count); moved past that, extracted again with the
  // grid its record asks for
  it('extracts again into its geometry, the grid of its last field, and past it', async () => {
    const { plugin, graphics, structure } = await load1cbs();
    try {
      const props = defaults({ blobMethod: { name: 'grid', params: {} } });
      const first = await compare(graphics, structure, props);
      expectCpuSurface(first);
      const again = await compare(graphics, structure, props, first.mesh);
      expectCpuSurface(again);
      expect(again.mesh).toBe(first.mesh);
      expect(again.gpuTriangles).toBe(first.gpuTriangles);
      const moved = Structure.transform(structure, Mat4.fromTranslation(Mat4(), Vec3.create(30, -20, 25)));
      const past = await compare(graphics, moved, props, first.mesh);
      expectCpuSurface(past);
    } finally {
      plugin.dispose();
    }
  });

  // a unit's atoms its segment's, its grid its slab of the stack; a trace's atoms (every other) mapped to the unit's
  // elements
  for (const [traceOnly, options] of [
    [false, {}],
    [true, { tags: ['medium'] }],
  ] as const) {
    it(`extracts a batch's units as each unit's own surface${traceOnly ? ', trace only' : ''}`, options, async () => {
      const { plugin, graphics, structure } = await loadChains([1200, 450, 800]);
      try {
        expect(structure.units.length).toBe(3);
        const props = defaults({ blobMethod: { name: 'grid', params: {} }, traceOnly });
        const batched = await compareUnits(graphics, structure, props, true);
        const alone = await compareUnits(graphics, structure, props, false);
        // one stack: its buffers written once
        expect(batched.submits).toBeLessThan(alone.submits);
        for (let k = 0; k < batched.length; ++k) {
          expectCpuSurface(batched[k], traceOnly ? 0.9 : 0.98);
          expect(batched[k].gpuTriangles).toBe(alone[k].gpuTriangles);
        }
      } finally {
        plugin.dispose();
      }
    });
  }

  // each unit's grid of its last field, in the stack again; a unit's atoms past it (its chain spread: a unit's surface
  // of its model's coordinates, a structure's transform its instances'), extracted again (alone) with its record's
  it("extracts a batch's units again into their geometries, and past their grids", { tags: ['medium'] }, async () => {
    const counts = [1200, 450, 800];
    const { plugin, graphics, structure } = await loadChains(counts);
    try {
      const props = defaults({ blobMethod: { name: 'grid', params: {} } });
      const first = await compareUnits(graphics, structure, props, true);
      const meshes = first.map((c) => c.mesh);
      const again = await compareUnits(graphics, structure, props, true, meshes);
      for (let k = 0; k < again.length; ++k) {
        expectCpuSurface(again[k]);
        expect(again[k].mesh).toBe(meshes[k]);
        expect(again[k].gpuTriangles).toBe(first[k].gpuTriangles);
      }
      const spread = await chainsStructure(plugin, counts, [1, 1.8, 1]);
      const past = await compareUnits(graphics, spread, props, true, meshes);
      // the spread chain's atoms 5.4 Å apart: blobs of two at `blobSize` 8, both nearest its centre (as a trace's; the
      // same alone and fresh)
      past.forEach((c, k) => expectCpuSurface(c, k === 1 ? 0.85 : 0.98));
      expect(past[1].gpuTriangles).toBeGreaterThan(2 * first[1].gpuTriangles);
    } finally {
      plugin.dispose();
    }
  });

  // a change of `blobSize` from the grid its last field reached (grown by the blobs' reach), not the first, padded one:
  // in one pass; its props' own needs kept for a change back
  it('derives its grid from its last field across changes of the blobs', { tags: ['medium'] }, async () => {
    const { plugin, graphics, structure } = await load1cbs();
    try {
      const props = defaults({ blobMethod: { name: 'grid', params: {} } });
      const volume = (mesh: TextureMesh) => Box3D.volume(mesh.meta.vertexBox as Box3D);
      const submits = async (fn: () => Promise<Awaited<ReturnType<typeof compare>>>) => {
        const submit = vi.spyOn(graphics.compute!, 'submit');
        const c = await fn();
        const n = submit.mock.calls.length;
        submit.mockRestore();
        return { c, n };
      };
      // the first grid of `blobSize` 10 and radii 4 Å larger, and one pass at its own needs
      const padded = await compare(graphics, structure, { ...props, blobSize: 10, radiusOffset: 4 });
      const paddedVolume = volume(padded.mesh);
      const own = await submits(() =>
        compare(graphics, structure, { ...props, blobSize: 10, radiusOffset: 4 }, padded.mesh),
      );
      expectCpuSurface(own.c);
      const first = await compare(graphics, structure, props);
      // its own grid, again where its props come back
      const firstOwnVolume = volume((await compare(graphics, structure, props, first.mesh)).mesh);
      const grown = await submits(() =>
        compare(graphics, structure, { ...props, blobSize: 10, radiusOffset: 4 }, first.mesh),
      );
      expectCpuSurface(grown.c);
      // the derived grid well within the padded one (grown by the reach bound), its bricks enough for one pass
      const grownVolume = volume(grown.c.mesh);
      expect(grownVolume).toBeLessThan(0.5 * paddedVolume);
      expect(grown.n).toBe(own.n);
      // back: its own needs; smaller blobs: the last range kept
      const back = await compare(graphics, structure, props, first.mesh);
      expectCpuSurface(back);
      expect(volume(back.mesh)).toBe(firstOwnVolume);
      const smaller = await submits(() => compare(graphics, structure, { ...props, blobSize: 6 }, first.mesh));
      expectCpuSurface(smaller.c);
      expect(smaller.n).toBe(own.n);
    } finally {
      plugin.dispose();
    }
  });

  // as the Gaussian surface's compute path: small surfaces on the CPU unless their units are batched
  it('chooses the GPU or the CPU by the props and the size', async () => {
    const { plugin, graphics, structure } = await load1cbs();
    try {
      const props = { ...defaults({}), tryUseGpu: true };
      const reason = (target: Structure | Unit, p: Partial<typeof props> = {}, groups?: number) =>
        getBlobSurfaceGpuFallbackReason(target, { ...props, ...p }, graphics, groups);
      expect(reason(structure)).toMatch(/small/);
      const unit = structure.units[0];
      expect(reason(unit, {}, 2)).toMatch(/small/);
      // batched at the scale of a few dozen groups and more
      expect(reason(unit, {}, 40)).toBeUndefined();
      expect(reason(unit, { tryUseGpu: false }, 40)).toMatch(/tryUseGpu/);
      // spherical harmonics up to the device's degree (6 at least), regularized
      expect(reason(unit, { blobShape: Sh6 }, 40)).toBeUndefined();
      const sh = (degree: number, regularization: number) =>
        ({ name: 'sphericalHarmonics', params: { degree, regularization } }) as const;
      const maxDegree = getBlobShMaxDegree(graphics.compute!);
      expect(maxDegree).toBeGreaterThanOrEqual(6);
      expect(reason(unit, { blobShape: sh(maxDegree, 0.05) }, 40)).toBeUndefined();
      expect(reason(unit, { blobShape: sh(maxDegree + 1, 0.05) }, 40)).toMatch(`degree past ${maxDegree}`);
      expect(reason(unit, { blobShape: sh(4, 0) }, 40)).toMatch(/unregularized/);
      expect(reason(unit, { includeParent: true }, 40)).toMatch(/includeParent/);
      expect(getBlobSurfaceGpuFallbackReason(unit, props, undefined, 40)).toMatch(/no graphics/);
      // many atoms: the GPU
      const large = await chainsStructure(plugin, [6000]);
      expect(reason(large)).toBeUndefined();
      expect(reason(large.units[0], {}, 1)).toBeUndefined();
      // a grid past the bricks' limit or the device's slots
      expect(reason(large, { resolution: 0.1, adjustResolution: false })).toMatch(/bricks/);
    } finally {
      plugin.dispose();
    }
  });

  // the representation's units visual (`BlobSurfaceVisual`): its units' surfaces on the GPU where chosen, else the
  // CPU's
  it("builds a representation's units on the GPU where chosen", { tags: ['medium'] }, async () => {
    const { plugin, graphics, structure } = await loadChains([6000, 6000]);
    try {
      const registries = {
        colorThemeRegistry: plugin.representation.structure.themes.colorThemeRegistry,
        sizeThemeRegistry: plugin.representation.structure.themes.sizeThemeRegistry,
      };
      const types = async (tryUseGpu: boolean) => {
        const repr = UnitsRepresentation(
          'test',
          { graphics, ...registries },
          () => BlobSurfaceMeshParams as any,
          BlobSurfaceVisual as any,
        );
        repr.setTheme(
          Theme.create(
            registries,
            { structure },
            { colorTheme: { name: 'chain-id' }, sizeTheme: { name: 'physical' } },
          ),
        );
        const props = { ...PD.getDefaultValues(BlobSurfaceMeshParams), blobSize: 8, tryUseGpu };
        await repr.createOrUpdate(props as any, structure).run();
        await graphics.resources.pending.whenReady();
        const result = repr.renderObjects.map((o) => o.type);
        repr.destroy();
        return result;
      };
      const gpu = await types(true);
      expect(gpu.length).toBeGreaterThan(0);
      expect(new Set(gpu)).toEqual(new Set(['texture-mesh']));
      expect(new Set(await types(false))).toEqual(new Set(['mesh']));
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});
