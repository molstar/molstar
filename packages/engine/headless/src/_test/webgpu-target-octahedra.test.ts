/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { openComputeBatch } from '@molstar/graphics/gl/compute/batch';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import {
  createTargetOctahedronTextureMesh,
  OctahedraBatch,
} from '@molstar/graphics/repr/particles/representation/target/surface-levels';
import { getVertexArenas } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { destroyTargetGeometry } from '@molstar/graphics/repr/particles/representation/target/geometry';
import { ParticleTargetRepresentationParams } from '@molstar/graphics/repr/particles/representation/target/params';
import { ParticleTargetRepresentationProvider } from '@molstar/graphics/repr/particles/representation/target/representation';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** `count` points of a cloud of its own by `seed` */
function cloud(seed: number, count = 40) {
  const pcg = new PCG(seed);
  const positions = Array.from(
    { length: count * 3 },
    (_, i) => (pcg.float() - 0.5) * [60, 25, 10][(i + seed) % 3] + seed,
  );
  return {
    count,
    position: (i: number, out: number[]) => {
      for (let k = 0; k < 3; ++k) out[k] = positions[i * 3 + k];
      return out as never;
    },
    radius: () => 1.7,
  };
}

/** `n` targets of a few sites, a copy each */
function targetList(n: number): ParticleList {
  const target = (seed: number): ParticleTarget => {
    const { count, position } = cloud(seed);
    const positions = new Float32Array(count * 3);
    for (let i = 0; i < count; ++i) positions.set(position(i, [0, 0, 0]) as ArrayLike<number>, i * 3);
    return { kind: 'sites', sites: { count, positions, radii: new Float32Array(count).fill(1.7) } };
  };
  return {
    count: n,
    targets: Int32Array.from({ length: n }, (_, i) => i),
    targetInfo: new Map(Array.from({ length: n }, (_, i) => [i, {}])),
    targetMapping: new Map(Array.from({ length: n }, (_, i) => [i, target(i)])),
    coordinates: Float32Array.from({ length: n * 3 }, (_, i) => i * 10),
    radii: new Float32Array(n).fill(1),
    getParticleLabel: (index) => `${index}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

function getProps() {
  const defaults = PD.getDefaultValues(ParticleTargetRepresentationParams);
  return {
    ...defaults,
    structure: { ...defaults.structure, type: 'gaussian-surface', tryUseGpu: true, lodTolerance: 4 },
  } as never;
}

function createRepresentation(graphics: WebGPUContext) {
  const provider = ParticleTargetRepresentationProvider;
  return provider.factory(
    {
      graphics,
      colorThemeRegistry: ColorTheme.createRegistry(),
      sizeThemeRegistry: SizeTheme.createRegistry(),
    } as never,
    provider.getParams,
  );
}

describe.skipIf(!WebGPU.module)("targets' octahedra on WebGPU", () => {
  it('returned where the representation is destroyed while its list is updated', { tags: ['medium'] }, async () => {
    // its own context: the surfaces held counted to none, which files before may leave some of
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 }, { own: true });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as WebGPUContext;
      const n = 2 * OctahedraBatch;
      // the surfaces with pages (not the free pages read back: one read while others are returned counts those)
      const held = () => getVertexArenas(graphics.compute!).reduce((sum, arena) => sum + arena.surfaces, 0);
      const repr = createRepresentation(graphics);
      const update = repr.createOrUpdate(getProps(), targetList(n)).run();
      // as the event loop goes on between two turns (a busy turn first: the targets' work)
      while (held() === 0) await new Promise((r) => setImmediate(r));
      repr.destroy();
      await update;
      expect(held()).toBe(0);
      // whole where it is not
      const kept = createRepresentation(graphics);
      await kept.createOrUpdate(getProps(), targetList(n)).run();
      expect(held()).toBe(n);
      kept.destroy();
      expect(held()).toBe(0);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('made in a batch are those made alone, more than a batch holds in several', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as WebGPUContext;
      const made: TextureMesh[] = [];
      const make = async (seed: number) => {
        const mesh = await createTargetOctahedronTextureMesh(graphics as never, cloud(seed), 1);
        made.push(mesh);
        return mesh;
      };
      const read = async (mesh: TextureMesh) => {
        await mesh.arena.extracted;
        const { vertexCount, vertices } = (await mesh.arena.read(graphics.compute!, mesh.vertexCount))!;
        // 8 triangles' corners, of 6 points
        expect(vertexCount).toBe(24);
        const points = new Map<string, number[]>();
        for (let i = 0; i < vertexCount; ++i) {
          const p = Array.from(vertices.subarray(i * 4, i * 4 + 3));
          points.set(p.join(), p);
        }
        expect(points.size).toBe(6);
        return [...points.values()].sort((a, b) => a[0] - b[0]);
      };
      const n = OctahedraBatch + 3;
      const seeds = [1, 2, OctahedraBatch, n];
      const alone = [];
      for (const seed of seeds) alone.push(await read(await make(seed)));

      const passes = vi.spyOn(graphics.compute!, 'beginComputePass');
      const scope = openComputeBatch(graphics.compute!);
      const making = Array.from({ length: n }, (_, i) => make(i + 1));
      scope.close();
      const meshes = await Promise.all(making);
      // a few passes a batch, not an extraction a target
      expect(passes.mock.calls.length).toBeLessThan(n / 4);
      passes.mockRestore();
      for (let k = 0; k < seeds.length; ++k) {
        const batched = await read(meshes[seeds[k] - 1]);
        for (let i = 0; i < 6; ++i) {
          for (let c = 0; c < 3; ++c) expect(batched[i][c]).toBeCloseTo(alone[k][i][c], 2);
        }
      }
      // the context and its arenas are the next file's too
      for (const mesh of made) destroyTargetGeometry(mesh);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});
