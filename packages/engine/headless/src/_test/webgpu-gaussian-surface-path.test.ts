/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { getBoundary } from '@molstar/core/math/geometry/boundary';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { createPackedAtomStore, type PackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
import { openComputeBatch } from '@molstar/graphics/gl/compute/batch';
import { releaseScratchBuffers } from '@molstar/graphics/gl/compute/scratch';
import {
  DefaultGaussianDensityProps,
  preparePositionGaussianDensity,
} from '@molstar/graphics/repr/structure/visual/util/gaussian';
import {
  computeBatchedGaussianSurface,
  GaussianSurfaceBatchLimits,
} from '@molstar/graphics/repr/structure/visual/util/gaussian-surface-batch';
import {
  createPositionGaussianSurfaceTextureMesh,
  GaussianSurfaceMeshParams,
  getGaussianSurfaceGpuFallbackReason,
} from '@molstar/graphics/repr/structure/visual/gaussian-surface-mesh';
import type { Structure, Unit } from '@molstar/model/model/structure';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import { readArenaVertices } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';

/** `count` carbon atoms on a grid in a ball at protein density (11 Å³ per atom), as PDB */
function globulePdb(count: number) {
  const spacing = Math.cbrt(11);
  const n = Math.ceil(Math.cbrt(count)) + 2;
  const points: number[][] = [];
  for (let i = 0; i < n; ++i) {
    for (let j = 0; j < n; ++j) {
      for (let k = 0; k < n; ++k) points.push([i - n / 2, j - n / 2, k - n / 2].map((v) => v * spacing));
    }
  }
  points.sort((a, b) => Math.hypot(...a) - Math.hypot(...b));
  const f = (v: number) => v.toFixed(3).padStart(8);
  const lines = points.slice(0, count).map((p, i) => {
    const serial = String((i % 99999) + 1).padStart(5);
    const residue = String((i % 9999) + 1).padStart(4);
    return `ATOM  ${serial}  CA  ALA A${residue}    ${f(p[0])}${f(p[1])}${f(p[2])}  1.00  0.00           C`;
  });
  return `${lines.join('\n')}\nEND\n`;
}

/** a globule (`globulePdb`) of each of `counts` atoms, chains `A`, `B`, … on a line `distance` Å apart, as PDB */
function chainsPdb(counts: number[], distance: number) {
  const lines: string[] = [];
  counts.forEach((count, c) => {
    const chain = String.fromCharCode(65 + c);
    for (const line of globulePdb(count).split('\n').slice(0, count)) {
      const x = (Number.parseFloat(line.slice(30, 38)) + c * distance).toFixed(3).padStart(8);
      lines.push(`${line.slice(0, 21)}${chain}${line.slice(22, 30)}${x}${line.slice(38)}`);
    }
  });
  return `${lines.join('\n')}\nEND\n`;
}

/** `n`³ carbon atoms on a lattice `spacing` Å apart, slightly jittered, as PDB */
function latticePdb(n: number, spacing: number) {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const lines: string[] = [];
  for (let i = 0; i < n * n * n; ++i) {
    const p = [i % n, Math.floor(i / n) % n, Math.floor(i / (n * n))].map(
      (v, k) => v * spacing + 0.7 * Math.sin(i * (k + 1.3)),
    );
    const serial = String((i % 99999) + 1).padStart(5);
    const residue = String((i % 9999) + 1).padStart(4);
    lines.push(`ATOM  ${serial}  CA  ALA A${residue}    ${f(p[0])}${f(p[1])}${f(p[2])}  1.00  0.00           C`);
  }
  return `${lines.join('\n')}\nEND\n`;
}

type ComputeGraphics = GraphicsContext & { compute: ComputeContext };

/** The surface of `count` points on a lattice `spacing` Å apart, slightly jittered */
function createLatticeSurface(graphics: ComputeGraphics, count: number, spacing: number, resolution: number) {
  const n = Math.ceil(Math.cbrt(count));
  const at = (d: number) =>
    Float32Array.from({ length: count }, (_, i) => spacing * (Math.floor(i / n ** d) % n) + Math.sin(i * (d + 1)));
  const position = { x: at(0), y: at(1), z: at(2), indices: OrderedSet.ofBounds(0, count) };
  const { box, sphere } = getBoundary(position);
  const props = { ...DefaultGaussianDensityProps, resolution, radiusOffset: 1 };
  return createPositionGaussianSurfaceTextureMesh(
    graphics,
    () => position,
    box,
    sphere,
    () => 1.7,
    count,
    props,
  )!;
}

/** The vertices of `mesh` read back: how many, their center and their mean group */
async function readSurface(graphics: ComputeGraphics, mesh: TextureMesh) {
  await mesh.arena.extracted;
  const { vertexCount, vertices, groups } = (await mesh.arena.read(graphics.compute, mesh.vertexCount))!;
  const center = Vec3();
  let group = 0;
  for (let i = 0; i < vertexCount; ++i) {
    for (let k = 0; k < 3; ++k) center[k] += vertices[4 * i + k] / vertexCount;
    // packed as group + 1
    group += (groups[i * 4] * 65536 + groups[i * 4 + 1] * 256 + groups[i * 4 + 2] - 1) / vertexCount;
  }
  return { vertexCount, center, group };
}

describe.skipIf(!WebGPU.module)('Gaussian surfaces on WebGPU: CPU or GPU', () => {
  it('computes small surfaces on the CPU, others on the GPU at any resolution', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics;
      const structure = async (count: number) => {
        const data = await plugin.builders.data.rawData({ data: globulePdb(count), label: `${count}` });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        return (await plugin.builders.structure.createStructure(model)).data as Structure;
      };
      const reason = (s: Structure | Unit, resolution: number) =>
        getGaussianSurfaceGpuFallbackReason(
          s,
          { ...PD.getDefaultValues(GaussianSurfaceMeshParams), resolution },
          graphics,
        );

      const small = await structure(300);
      expect(small.elementCount).toBe(300);
      // under 100k density cells and 5000 atoms: faster on the CPU, at resolution 1 and above
      expect(reason(small, 1)).toMatch(/small/);
      expect(reason(small, 2)).toMatch(/small/);
      // fine grids are not small
      expect(reason(small, 0.5)).toBeUndefined();

      const large = await structure(6000);
      // many atoms: the GPU also at coarse resolutions (the CPU cutoff of the WebGL path doesn't apply)
      expect(reason(large, 1)).toBeUndefined();
      expect(reason(large, 3)).toBeUndefined();
      // as asked for
      const off = { ...PD.getDefaultValues(GaussianSurfaceMeshParams), tryUseGpu: false };
      expect(getGaussianSurfaceGpuFallbackReason(large, off, graphics)).toMatch(/tryUseGpu/);

      // a unit's surface by the unit's own box and atoms, not the structure's: chains far apart fit the GPU where the
      // structure's box would not, and small chains of a large structure stay on the CPU
      const data = await plugin.builders.data.rawData({
        data: chainsPdb([3000, 3000, 3000, 3000], 1000),
        label: 'chains',
      });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const chains = (await plugin.builders.structure.createStructure(model)).data as Structure;
      expect(chains.units.length).toBe(4);
      expect(reason(chains, 0.5)).toMatch(/along an axis/);
      for (const unit of chains.units) expect(reason(unit, 0.5)).toBeUndefined();
      expect(reason(chains, 2)).toBeUndefined();
      for (const unit of chains.units) expect(reason(unit, 2)).toMatch(/small/);
    } finally {
      plugin.dispose();
    }
  });

  it('extracts position sets in a batch as each alone, an empty surface among them', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as ComputeGraphics;
      // of two grids, one alone at its own; points too far apart for a surface at theirs
      const sets: [count: number, spacing: number, resolution: number][] = [
        [200, 3, 1],
        [900, 3, 1],
        [50, 3, 1],
        [400, 3, 2],
        [27, 60, 30],
        [8, 60, 30],
      ];
      const read = (mesh: TextureMesh) => readSurface(graphics, mesh);
      const alone = [];
      for (const s of sets) alone.push(await read(await createLatticeSurface(graphics, ...s)));
      const passes = vi.spyOn(graphics.compute, 'beginComputePass');
      const scope = openComputeBatch(graphics.compute);
      const all = sets.map((s) => createLatticeSurface(graphics, ...s));
      scope.close();
      const batched = await Promise.all((await Promise.all(all)).map(read));
      // a stack of each grid of several sets
      const stacks = passes.mock.calls.filter(([props]) => props?.label === 'gaussian density bricks');
      expect(stacks).toHaveLength(2);
      expect(alone.slice(0, 4).every((s) => s.vertexCount > 0)).toBe(true);
      expect(alone[4].vertexCount).toBe(0);
      for (let i = 0; i < sets.length; ++i) {
        // the dense density's half floats move a corner across the isolevel now and then
        const { vertexCount, center } = alone[i];
        expect(Math.abs(batched[i].vertexCount - vertexCount), `${i}`).toBeLessThanOrEqual(vertexCount * 0.005);
        expect(Vec3.distance(batched[i].center, center), `${i}`).toBeLessThan(0.05);
      }
      passes.mockRestore();
    } finally {
      plugin.dispose();
    }
  });

  it('makes a large surface in the bricks its atoms touch as over its whole grid, alone and in a batch', {
    tags: ['medium'],
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    const { slots } = GaussianSurfaceBatchLimits;
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as ComputeGraphics;
      // one small beside the margin of its grid; the last one's atoms far apart: few of its grid's bricks
      const sets: [count: number, spacing: number, resolution: number][] = [
        [900, 3, 1],
        [400, 3, 0.8],
        [8, 3, 1],
        [8, 80, 1],
      ];
      const create = (s: (typeof sets)[0]) => createLatticeSurface(graphics, ...s);
      const read = (mesh: TextureMesh) => readSurface(graphics, mesh);
      const passes = vi.spyOn(graphics.compute, 'beginComputePass');
      const whole = [];
      for (const s of sets) whole.push(await read(await create(s)));
      // one a surface and one for each short of pages
      const extractions = passes.mock.calls.filter(([props]) => props?.label === 'gaussian density').length;
      passes.mockClear();
      // none left of another test's
      releaseScratchBuffers(graphics.compute);
      const buffers = vi.spyOn(graphics.compute, 'createBuffer');
      const count = (label: string) => passes.mock.calls.filter(([props]) => props?.label === label).length;
      const expectAsWhole = (surfaces: Awaited<ReturnType<typeof read>>[]) => {
        // each counted, then made in as many bricks: none short of them and extracted again, none over its whole grid
        expect(count('gaussian density bricks count')).toBe(extractions);
        expect(count('gaussian density bricks')).toBe(extractions);
        expect(count('gaussian density')).toBe(0);
        sets.forEach(([atoms], i) => {
          const { vertexCount, center, group } = whole[i];
          expect(vertexCount).toBeGreaterThan(0);
          expect(Math.abs(surfaces[i].vertexCount - vertexCount), `${i}`).toBeLessThanOrEqual(vertexCount * 0.005);
          expect(Vec3.distance(surfaces[i].center, center), `${i}`).toBeLessThan(0.05);
          expect(Math.abs(surfaces[i].group - group), `${i}`).toBeLessThan(atoms * 0.005);
        });
        passes.mockClear();
      };
      GaussianSurfaceBatchLimits.slots = 8;
      const alone = [];
      for (const s of sets) alone.push(await read(await create(s)));
      expectAsWhole(alone);
      const scope = openComputeBatch(graphics.compute);
      const all = sets.map(create);
      scope.close();
      expectAsWhole(await Promise.all((await Promise.all(all)).map(read)));
      // about 100 cells a side the last one's grid, 8 bytes a cell
      const sizes = buffers.mock.calls.filter(([, label]) => label === 'gaussian bricks density').map(([size]) => size);
      expect(sizes.length).toBeGreaterThan(0);
      expect(Math.max(...sizes)).toBeLessThan((100 ** 3 * 8) / 2);
    } finally {
      GaussianSurfaceBatchLimits.slots = slots;
      vi.restoreAllMocks();
      plugin.dispose();
    }
  });

  it('lays out the atoms of a long surface once, and none of one no longer wanted', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as ComputeGraphics;
      const passes = vi.spyOn(graphics.compute, 'beginComputePass');
      const count = (label: string) => passes.mock.calls.filter(([props]) => props?.label === label).length;
      // 600 Å long: a cube of that size were large, its own grid is not
      const at = (step: number) => Float32Array.from({ length: 200 }, (_, i) => i * step);
      const position = { x: at(3), y: at(0), z: at(0), indices: OrderedSet.ofBounds(0, 200) };
      const { box, sphere } = getBoundary(position);
      const props = { ...DefaultGaussianDensityProps, resolution: 1, radiusOffset: 1 };
      const radius = () => 1.7;
      const getPosition = vi.fn(() => position);
      const mesh = await createPositionGaussianSurfaceTextureMesh(
        graphics,
        getPosition,
        box,
        sphere,
        radius,
        200,
        props,
      )!;
      expect((await readSurface(graphics, mesh)).vertexCount).toBeGreaterThan(0);
      expect(count('gaussian density')).toBeGreaterThan(0);
      expect(getPosition).toHaveBeenCalledTimes(count('gaussian density'));

      passes.mockClear();
      const { slots } = GaussianSurfaceBatchLimits;
      GaussianSurfaceBatchLimits.slots = 8;
      try {
        const density = preparePositionGaussianDensity(position, box, radius, props, graphics.compute);
        const target = { isCurrent: () => false } as Parameters<typeof computeBatchedGaussianSurface>[1]['target'];
        const request = { graphics, density, smoothness: props.smoothness, key: {}, target };
        expect(await computeBatchedGaussianSurface(undefined, request)).toEqual({ skipped: true });
        expect(passes).not.toHaveBeenCalled();
      } finally {
        GaussianSurfaceBatchLimits.slots = slots;
      }
    } finally {
      vi.restoreAllMocks();
      plugin.dispose();
    }
  });

  it('makes the surface and wireframe of a large unit and of a whole structure in bricks', {
    tags: ['medium'],
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    const { slots } = GaussianSurfaceBatchLimits;
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: latticePdb(8, 12), label: 'lattice' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      const canvas = plugin.canvas3d!;
      const passes = vi.spyOn(canvas.graphics.compute!, 'beginComputePass');
      const count = (label: string) => passes.mock.calls.filter(([props]) => props?.label === label).length;
      for (const visual of [
        'gaussian-surface-mesh',
        'gaussian-surface-wireframe',
        'structure-gaussian-surface-mesh',
        'structure-gaussian-surface-wireframe',
      ]) {
        const drawn: number[] = [];
        for (const limit of [slots, 8]) {
          GaussianSurfaceBatchLimits.slots = limit;
          passes.mockClear();
          const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
            type: 'gaussian-surface',
            typeParams: { quality: 'custom', resolution: 1, lodTolerance: 0, tryUseGpu: true, visuals: [visual] },
          });
          canvas.commit(true);
          await canvas.graphics.resources.pending.whenReady();
          expect(count('gaussian density') > 0, `${visual} ${limit}`).toBe(limit === slots);
          expect(count('gaussian density bricks') > 0, `${visual} ${limit}`).toBe(limit !== slots);
          const [surface] = canvas.getRenderObjects();
          drawn.push(surface.values.drawCount.ref.value);
          await plugin.build().delete(repr!).commit();
        }
        expect(drawn[0], visual).toBeGreaterThan(0);
        expect(Math.abs(drawn[1] - drawn[0]), visual).toBeLessThanOrEqual(drawn[0] * 0.005);
      }
    } finally {
      GaussianSurfaceBatchLimits.slots = slots;
      vi.restoreAllMocks();
      plugin.dispose();
    }
  });

  it('reads packed atoms on the GPU as those gathered on the CPU, alone and in a batch, each uploaded once', {
    tags: ['medium'],
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext };
      const store = createPackedAtomStore();
      // radii of their own, as many as their types
      const tables = [[1.2, 1.7, 2.4], [1.9], [1.5, 2], [1.2, 1.7, 2.4, 1.6]].map((t) => Float32Array.from(t));
      const offset = 1;
      // quantized, negative values and an origin of its own among them
      const sets = [200, 900, 50, 3000].map((count, s) => {
        const radii = tables[s];
        const n = Math.ceil(Math.cbrt(count));
        const origin = Vec3.create(500 * s, -70, 3);
        const scale = 0.01;
        const data = new Int16Array(4 * count);
        for (let i = 0; i < count; ++i) {
          for (let d = 0; d < 3; ++d) {
            data[4 * i + d] = Math.round((3 * ((Math.floor(i / n ** d) % n) - n / 2) + Math.sin(i * (d + 1))) / scale);
          }
          data[4 * i + 3] = i % radii.length;
        }
        const at = (d: number) => Float32Array.from({ length: count }, (_, i) => origin[d] + scale * data[4 * i + d]);
        const position = { x: at(0), y: at(1), z: at(2), indices: OrderedSet.ofBounds(0, count) };
        const atoms = { count, data, origin, scale, radii: radii.map((r) => r + offset) };
        return { count, position, boundary: getBoundary(position), atoms, radii };
      });
      type Source = PackedAtomStore | undefined | 'gathered';
      const create = ({ count, position, boundary, atoms, radii }: (typeof sets)[0], source: Source) => {
        const isPacked = source !== 'gathered';
        const props = { ...DefaultGaussianDensityProps, resolution: 1, radiusOffset: offset };
        const packed = isPacked ? { atoms, maxRadius: Math.max(...radii) + offset, store: source } : undefined;
        const getPosition = () => {
          if (isPacked) throw new Error('read on the CPU');
          return position;
        };
        const radius = (i: number) => radii[i % radii.length];
        const { box, sphere } = boundary;
        return createPositionGaussianSurfaceTextureMesh(
          graphics,
          getPosition,
          box,
          sphere,
          radius,
          count,
          props,
          undefined,
          undefined,
          packed,
        )!;
      };
      const read = async (mesh: TextureMesh) => {
        await mesh.arena.extracted;
        const { vertexCount, vertices, groups } = (await mesh.arena.read(graphics.compute, mesh.vertexCount))!;
        const center = Vec3();
        let group = 0;
        for (let i = 0; i < vertexCount; ++i) {
          for (let k = 0; k < 3; ++k) center[k] += vertices[4 * i + k] / vertexCount;
          // packed as group + 1
          group += (groups[i * 4] * 65536 + groups[i * 4 + 1] * 256 + groups[i * 4 + 2] - 1) / vertexCount;
        }
        return { vertexCount, center, group };
      };
      const batch = async (source: Source) => {
        const scope = openComputeBatch(graphics.compute);
        const all = sets.map((s) => create(s, source));
        scope.close();
        return Promise.all((await Promise.all(all)).map(read));
      };
      const alone = async (source: Source) => {
        const all = [];
        for (const s of sets) all.push(await read(await create(s, source)));
        return all;
      };
      const uploads = vi.spyOn(store, 'get');
      // without a store, or room in it, uploaded for each density
      const full = { ...createPackedAtomStore(), get: vi.fn(() => undefined) };
      for (const make of [alone, batch]) {
        const expected = await make('gathered');
        for (const source of [store, undefined, full]) {
          const actual = await make(source);
          sets.forEach((s, i) => {
            const { vertexCount, center, group } = expected[i];
            expect(vertexCount).toBeGreaterThan(0);
            // float32 sums in another order move a corner across the isolevel now and then
            expect(Math.abs(actual[i].vertexCount - vertexCount), `${i}`).toBeLessThanOrEqual(vertexCount * 0.005);
            expect(Vec3.distance(actual[i].center, center), `${i}`).toBeLessThan(0.05);
            expect(group).toBeGreaterThan(s.count * 0.3);
            expect(Math.abs(actual[i].group - group), `${i}`).toBeLessThan(s.count * 0.005);
          });
        }
        expect(full.get).toHaveBeenCalled();
        full.get.mockClear();
      }
      // of the store all along, its buffer kept: each set's atoms where first put
      const results = uploads.mock.results.map((r) => r.value);
      expect(results.length).toBeGreaterThan(sets.length);
      expect(new Set(results.map((r) => r.buffer)).size).toBe(1);
      expect([...new Set(results.flatMap((r) => r.starts))].sort((a, b) => a - b)).toEqual([0, 200, 1100, 1150]);
      store.dispose();
    } finally {
      plugin.dispose();
    }
  });

  // a cell's group is its first corner's; at coarse resolutions that corner may lie beyond the range the density records
  // the nearest atom in (no group: drawn black), as for the separate atoms of a trace-only surface of a large structure
  it('gives every vertex of a coarse GPU surface a group', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: latticePdb(18, 12), label: 'lattice' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      const canvas = plugin.canvas3d!;
      for (const resolution of [3, 8]) {
        const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
          type: 'gaussian-surface',
          typeParams: {
            quality: 'custom',
            resolution,
            lodTolerance: 0,
            tryUseGpu: true,
            radiusOffset: 2,
            smoothness: 1,
          },
        });
        canvas.commit(true);
        await canvas.graphics.resources.pending.whenReady();
        const [surface] = canvas.getRenderObjects().filter((o) => o.type === 'texture-mesh');
        const values = surface.values as typeof surface.values & {
          sIsoTable: { ref: { value: StorageBuffer } };
          sIsoVertices: { ref: { value: StorageBuffer } };
          uGroupCount: { ref: { value: number } };
        };
        const table = values.sIsoTable.ref.value;
        // the surface's range of the arena's table buffer
        const tableBase = (values as unknown as { uIsoTableBase: { ref: { value: number } } }).uIsoTableBase.ref.value;
        const count = new Uint32Array(await table.readAsync(tableBase * 4, 16))[3];
        const chunks = {
          table,
          tableBase,
          vertices: () => values.sIsoVertices.ref.value,
          triangles: () => values.isoIndices.ref.value as StorageBuffer,
        };
        const { groups, vertexCount, foreignSlots } = await readArenaVertices(canvas.graphics.compute!, chunks, count);
        expect(vertexCount).toBeGreaterThan(0);
        expect(foreignSlots).toBe(0);
        let missing = 0;
        for (let i = 0; i < vertexCount; ++i) {
          // packed as group + 1, 0 for none
          const packed = groups[i * 4] * 65536 + groups[i * 4 + 1] * 256 + groups[i * 4 + 2];
          if (packed === 0 || packed > values.uGroupCount.ref.value) missing += 1;
        }
        expect(missing).toBe(0);
        await plugin.build().delete(repr!).commit();
      }
    } finally {
      plugin.dispose();
    }
  });

  it('chooses the GPU or the CPU per unit, and again when the props change', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: chainsPdb([6000, 300, 300], 100), label: 'chains' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      const canvas = plugin.canvas3d!;
      // per unit: a merged object's members (`getMergedMembers`), merged said
      const types = async () => {
        canvas.commit(true);
        await canvas.graphics.resources.pending.whenReady();
        return canvas
          .getRenderObjects()
          .flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o).map(() => `${o.type} merged`) : [o.type]))
          .sort();
      };
      const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'gaussian-surface',
        typeParams: { quality: 'custom', resolution: 1, lodTolerance: 0, tryUseGpu: true },
      });
      // the large chain on the GPU, the small ones on the CPU: each kind merged (the GPU surfaces by their arena)
      expect(await types()).toEqual(['mesh merged', 'mesh merged', 'texture-mesh merged']);
      // on a fine grid the small chains are not small: recreated on the GPU
      await plugin
        .build()
        .to(repr!)
        .update((old) => {
          old.type.params = { ...old.type.params, resolution: 0.5 };
        })
        .commit();
      expect(await types()).toEqual(['texture-mesh merged', 'texture-mesh merged', 'texture-mesh merged']);
    } finally {
      plugin.dispose();
    }
  });

  it('draws the GPU wireframe with about the lines of the CPU wireframe, the WebGL-only path not for lines', {
    tags: ['medium'],
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: globulePdb(6000), label: 'globule' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      const canvas = plugin.canvas3d!;
      const props = { ...PD.getDefaultValues(GaussianSurfaceMeshParams), resolution: 1 };
      const s = structure.data as Structure;
      expect(getGaussianSurfaceGpuFallbackReason(s, props, canvas.graphics, 'lines')).toBeUndefined();
      expect(
        getGaussianSurfaceGpuFallbackReason(s, { ...props, floodfill: 'inside' }, canvas.graphics, 'lines'),
      ).toMatch(/floodfill/);

      /** the drawn vertices of the wireframe, 6 a line, and whether in the vertex arena */
      const drawn = async (tryUseGpu: boolean) => {
        const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
          type: 'gaussian-surface',
          typeParams: { quality: 'custom', resolution: 1, tryUseGpu, visuals: ['gaussian-surface-wireframe'] },
        });
        canvas.commit(true);
        await canvas.graphics.resources.pending.whenReady();
        const objects = canvas.getRenderObjects().filter((o) => o.type === 'lines');
        expect(objects.length).toBe(1);
        const values = objects[0].values as (typeof objects)[0]['values'] & {
          dIsoArena: { ref: { value: boolean } };
          sIsoTable: { ref: { value: StorageBuffer } };
          drawCount: { ref: { value: number } };
        };
        const arena = values.dIsoArena.ref.value;
        const count = arena
          ? new Uint32Array(
              await values.sIsoTable.ref.value.readAsync(
                (values as unknown as { uIsoTableBase: { ref: { value: number } } }).uIsoTableBase.ref.value * 4,
                16,
              ),
            )[3]
          : values.drawCount.ref.value;
        await plugin.build().delete(repr!).commit();
        return { arena, count };
      };
      const gpu = await drawn(true);
      const cpu = await drawn(false);
      expect(gpu.arena).toBe(true);
      expect(cpu.arena).toBe(false);
      expect(cpu.count).toBeGreaterThan(0);
      // the GPU density (fp16) and the CPU's: about the same lines
      expect(Math.abs(gpu.count - cpu.count) / cpu.count).toBeLessThan(0.02);
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});
