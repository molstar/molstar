/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  getMolecularSurfaceGpuFallbackReason,
  MolecularSurfaceMeshParams,
} from '@molstar/graphics/repr/structure/visual/molecular-surface-mesh';
import type { Structure } from '@molstar/model/model/structure';
import type { StorageBuffer } from '@molstar/graphics/gl/compute';
import { getVertexArenas, readArenaVertices } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

/** `count` carbon atoms in a ball at protein density (11 Å³ per atom), jittered off a grid, as PDB */
function globulePdb(count: number, chain = 'A', offset = 0) {
  const spacing = Math.cbrt(11);
  const n = Math.ceil(Math.cbrt(count)) + 2;
  const points: number[][] = [];
  for (let i = 0; i < n; ++i) {
    for (let j = 0; j < n; ++j) {
      for (let k = 0; k < n; ++k) {
        const q = [i, j, k];
        points.push(q.map((v, a) => (v - n / 2) * spacing + 0.4 * Math.sin(1.7 * q[(a + 1) % 3] + 2.3 * v)));
      }
    }
  }
  points.sort((a, b) => Math.hypot(...a) - Math.hypot(...b));
  const f = (v: number) => v.toFixed(3).padStart(8);
  return points.slice(0, count).map((p, i) => {
    const serial = String((i % 99999) + 1).padStart(5);
    const residue = String((i % 9999) + 1).padStart(4);
    return `ATOM  ${serial}  CA  ALA ${chain}${residue}    ${f(p[0] + offset)}${f(p[1])}${f(p[2])}  1.00  0.00           C`;
  });
}

/**
 * Two atoms 1.5 Å apart and 32 on a ring about them, each meeting their circle (probe 1.4 Å) in an interval of its
 * own: 32 gaps, more than the circle kernel's segments hold
 */
function ringPdb() {
  const atoms: number[][] = [
    [0, 0, 0],
    [0, 0, 1.5],
  ];
  for (let i = 0; i < 32; ++i) {
    const t = (2 * Math.PI * i) / 32;
    atoms.push([6.097 * Math.cos(t), 6.097 * Math.sin(t), 0.75]);
  }
  const f = (v: number) => v.toFixed(3).padStart(8);
  return atoms.map((p, i) => {
    const serial = String(i + 1).padStart(5);
    const residue = String(i + 1).padStart(4);
    return `HETATM${serial}  C   UNL A${residue}    ${f(p[0])}${f(p[1])}${f(p[2])}  1.00  0.00           C`;
  });
}

/**
 * The drawn vertices of the molecular surface the representation draws (3 a triangle), GPU (texture mesh) or CPU, or
 * of its wireframe (6 a line: `wireframe`), GPU (lines in the vertex arena) or CPU
 */
async function drawnCount(
  plugin: HeadlessPluginContext,
  structure: Awaited<ReturnType<typeof loadStructure>>,
  tryUseGpu: boolean,
  wireframe = false,
  resolution = 0.5,
) {
  const canvas = plugin.canvas3d!;
  const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
    type: 'molecular-surface',
    typeParams: {
      quality: 'custom',
      resolution,
      probeRadius: 1.4,
      tryUseGpu,
      visuals: [wireframe ? 'molecular-surface-wireframe' : 'molecular-surface-mesh'],
    },
  });
  canvas.commit(true);
  await canvas.graphics.resources.pending.whenReady();
  const objects = canvas.getRenderObjects();
  // none of the expected kind: an empty kind, which the caller's expectations report
  let count = 0;
  let kind = '';
  const surface = objects.find((o) => o.type === (wireframe ? 'lines' : tryUseGpu ? 'texture-mesh' : 'mesh'));
  const values = surface?.values as
    | (NonNullable<typeof surface>['values'] & {
        dIsoArena?: { ref: { value: boolean } };
        sIsoTable?: { ref: { value: StorageBuffer } };
        uIsoTableBase?: { ref: { value: number } };
        drawCount: { ref: { value: number } };
      })
    | undefined;
  if (values?.dIsoArena?.ref.value) {
    kind = `${surface!.type} in the arena`;
    // the drawn vertex count of the page table's header (its range of the arena's table buffer)
    const base = values.uIsoTableBase!.ref.value;
    count = new Uint32Array(await values.sIsoTable!.ref.value.readAsync(base * 4, 16))[3];
  } else if (values) {
    kind = surface!.type;
    count = values.drawCount.ref.value;
  }
  await plugin.build().delete(repr!).commit();
  return { count, kind };
}

async function withPlugin(fn: (plugin: HeadlessPluginContext) => Promise<void>) {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: 16, height: 16 },
    { backend: 'webgpu' },
  );
  try {
    await plugin.init();
    await fn(plugin);
  } finally {
    plugin.dispose();
  }
}

async function loadStructure(plugin: HeadlessPluginContext, lines: string[]) {
  const data = await plugin.builders.data.rawData({ data: `${lines.join('\n')}\nEND\n`, label: 'test' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  return plugin.builders.structure.createStructure(model);
}

describe.skipIf(!WebGPU.module)('molecular surfaces on WebGPU: CPU or GPU', () => {
  it('says why a surface stays on the CPU', async () => {
    await withPlugin(async (plugin) => {
      const graphics = plugin.canvas3d!.graphics;
      const structure = (await loadStructure(plugin, globulePdb(400))).data as Structure;
      const props = PD.getDefaultValues(MolecularSurfaceMeshParams);
      const reason = (p: Partial<typeof props>, s = structure) =>
        getMolecularSurfaceGpuFallbackReason(s, { ...props, ...p }, graphics);
      expect(reason({})).toBeUndefined();
      expect(reason({ tryUseGpu: false })).toMatch(/tryUseGpu/);
      expect(reason({ floodfill: 'outside' })).toMatch(/floodfill/);
      expect(reason({ includeParent: true })).toMatch(/includeParent/);
      // no probe radius limit: a circle's intervals are folded as they come, not held all at once
      expect(reason({ probeRadius: 10 })).toBeUndefined();
      const tiny = (await loadStructure(plugin, globulePdb(5))).data as Structure;
      expect(reason({}, tiny)).toMatch(/small/);
      // the wireframe's alike, by its kernels
      expect(getMolecularSurfaceGpuFallbackReason(structure, props, graphics, 'lines')).toBeUndefined();
      expect(getMolecularSurfaceGpuFallbackReason(tiny, props, graphics, 'lines')).toMatch(/small/);
      // a unit of a structure of many symmetry groups is batched: on the GPU whatever its size, up to 10 k groups
      const unit = tiny.units[0];
      expect(getMolecularSurfaceGpuFallbackReason(unit, props, graphics, 'triangles', 1)).toMatch(/small/);
      expect(getMolecularSurfaceGpuFallbackReason(unit, props, graphics, 'triangles', 1000)).toBeUndefined();
      expect(getMolecularSurfaceGpuFallbackReason(unit, props, graphics, 'triangles', 20_000)).toMatch(/small/);
      // at a coarse resolution no more than at a fine one: the CPU field's cost per atom whatever the grid
      const chain = (await loadStructure(plugin, globulePdb(150))).data as Structure;
      expect(reason({ resolution: 8 }, chain)).toBeUndefined();
      expect(reason({ resolution: 3 }, chain)).toBeUndefined();
    });
  });

  it('draws the GPU wireframe with the lines of the CPU wireframe, its pages returned once removed', {
    tags: ['medium'],
  }, async () => {
    await withPlugin(async (plugin) => {
      const structure = await loadStructure(plugin, globulePdb(1500));
      const gpu = await drawnCount(plugin, structure, true, true);
      expect(gpu.kind).toBe('lines in the arena');
      const cpu = await drawnCount(plugin, structure, false, true);
      expect(cpu.kind).toBe('lines');
      expect(cpu.count).toBeGreaterThan(0);
      // the same field (to fp16 near the surface) and the same cells: the same lines but at ties
      expect(Math.abs(gpu.count - cpu.count) / cpu.count).toBeLessThan(0.01);
      // the GPU wireframe removed (`drawnCount`): its pages back in the arena, none of a surface left
      const graphics = plugin.canvas3d!.graphics;
      const arenas = getVertexArenas(graphics.compute!);
      expect(arenas.length).toBeGreaterThan(0);
      for (const arena of arenas) {
        expect(arena.surfaces).toBe(0);
        expect(arena.reserved).toBe(0);
        expect(new Uint32Array(await arena.free.readAsync(0, 4))[0]).toBe(arena.pageCount);
      }
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    });
  });

  it('draws the wireframe of what the GPU field cannot compute from the CPU field', { tags: ['medium'] }, async () => {
    await withPlugin(async (plugin) => {
      const structure = await loadStructure(plugin, ringPdb());
      const gpu = await drawnCount(plugin, structure, true, true);
      expect(gpu.kind).toBe('lines in the arena');
      expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
      const cpu = await drawnCount(plugin, structure, false, true);
      expect(cpu.kind).toBe('lines');
      expect(cpu.count).toBeGreaterThan(0);
      expect(Math.abs(gpu.count - cpu.count) / cpu.count).toBeLessThan(0.01);
    });
  });

  it('draws the GPU surface with the triangles of the CPU surface and a group for every vertex', {
    tags: ['medium'],
  }, async () => {
    await withPlugin(async (plugin) => {
      const structure = await loadStructure(plugin, globulePdb(1500));
      const canvas = plugin.canvas3d!;
      const counts: Record<string, number> = {};
      for (const tryUseGpu of [true, false]) {
        const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
          type: 'molecular-surface',
          typeParams: { quality: 'custom', resolution: 0.5, tryUseGpu },
        });
        canvas.commit(true);
        await canvas.graphics.resources.pending.whenReady();
        const objects = canvas.getRenderObjects();
        if (tryUseGpu) {
          const surface = objects.find((o) => o.type === 'texture-mesh')!;
          expect(surface).toBeDefined();
          const values = surface.values as typeof surface.values & {
            sIsoTable: { ref: { value: StorageBuffer } };
            sIsoVertices: { ref: { value: StorageBuffer } };
            uGroupCount: { ref: { value: number } };
          };
          const table = values.sIsoTable.ref.value;
          // the surface's range of the arena's table buffer
          const tableBase = (values as unknown as { uIsoTableBase: { ref: { value: number } } }).uIsoTableBase.ref
            .value;
          const count = new Uint32Array(await table.readAsync(tableBase * 4, 16))[3];
          const chunks = {
            table,
            tableBase,
            vertices: () => values.sIsoVertices.ref.value,
            triangles: () => values.isoIndices.ref.value as StorageBuffer,
          };
          const { groups, vertexCount, foreignSlots } = await readArenaVertices(
            canvas.graphics.compute!,
            chunks,
            count,
          );
          expect(foreignSlots).toBe(0);
          let missing = 0;
          for (let i = 0; i < vertexCount; ++i) {
            // packed as group + 1, 0 for none
            const packed = groups[i * 4] * 65536 + groups[i * 4 + 1] * 256 + groups[i * 4 + 2];
            if (packed === 0 || packed > values.uGroupCount.ref.value) missing += 1;
          }
          expect(missing).toBe(0);
          counts.gpu = vertexCount;
        } else {
          const mesh = objects.find((o) => o.type === 'mesh')!;
          expect(mesh).toBeDefined();
          expect(objects.some((o) => o.type === 'texture-mesh')).toBe(false);
          // three indices a triangle, as the GPU's three vertices
          counts.cpu = (
            mesh.values as typeof mesh.values & { drawCount: { ref: { value: number } } }
          ).drawCount.ref.value;
        }
        await plugin.build().delete(repr!).commit();
      }
      // the same field (to fp16 near the surface) and the same cells: the same triangles but at ties
      expect(Math.abs(counts.gpu - counts.cpu) / counts.cpu).toBeLessThan(0.01);
    });
  });

  it('chooses per unit: a large chain on the GPU, small ones on the CPU', { tags: ['medium'] }, async () => {
    await withPlugin(async (plugin) => {
      const lines = [...globulePdb(1500, 'A'), ...globulePdb(20, 'B', 60), ...globulePdb(20, 'C', 120)];
      const structure = await loadStructure(plugin, lines);
      const canvas = plugin.canvas3d!;
      await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'molecular-surface',
        typeParams: { quality: 'custom', resolution: 0.8, tryUseGpu: true },
      });
      canvas.commit(true);
      await canvas.graphics.resources.pending.whenReady();
      const types = canvas
        .getRenderObjects()
        .flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o).map(() => `${o.type} merged`) : [o.type]))
        .sort();
      expect(types).toEqual(['mesh merged', 'mesh merged', 'texture-mesh merged']);
    });
  });

  it('draws what the GPU field cannot compute from the CPU field (a circle of more gaps than the kernel holds)', {
    tags: ['medium'],
  }, async () => {
    await withPlugin(async (plugin) => {
      const structure = await loadStructure(plugin, ringPdb());
      const gpu = await drawnCount(plugin, structure, true);
      expect(gpu.kind).toBe('texture-mesh in the arena');
      expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
      const cpu = await drawnCount(plugin, structure, false);
      expect(cpu.kind).toBe('mesh');
      expect(cpu.count).toBeGreaterThan(0);
      // the CPU's field and cells: the same triangles but at ties
      expect(Math.abs(gpu.count - cpu.count) / cpu.count).toBeLessThan(0.01);
    });
  });
});
