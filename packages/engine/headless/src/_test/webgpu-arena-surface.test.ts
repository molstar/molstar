/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { ArenaSurface } from '@molstar/graphics/geo/geometry/arena-surface';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import {
  extractArenaIsosurface,
  growVertexArena,
  readArenaVertices,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { IsosurfaceInput, IsosurfacePrimitive } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const n = 16;

/** A ball's values, `n`³ (the distance to its surface of radius `r`) */
function ballValues(r: number) {
  const values = new Float32Array(n * n * n);
  const c = (n - 1) / 2 + 0.3;
  for (let z = 0; z < n; ++z) {
    for (let y = 0; y < n; ++y) {
      for (let x = 0; x < n; ++x) values[x + y * n + z * n * n] = r - Math.hypot(x - c, y - c, z - c);
    }
  }
  return values;
}

async function withCompute(fn: (graphics: GraphicsContext & { compute: ComputeContext }) => Promise<void>) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 }, { own: true });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    if (!graphics.compute) throw new Error('no compute');
    await fn(graphics as GraphicsContext & { compute: ComputeContext });
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/** A ball of radius `r` extracted into the pages of `arena` (its surface reused), bound to it; its state read back */
async function extract(
  compute: ComputeContext,
  arena: ArenaSurface,
  input: IsosurfaceInput,
  primitive: IsosurfacePrimitive,
) {
  const r = await extractArenaIsosurface(
    compute,
    input,
    Vec3.create(n, n, n),
    0,
    Mat4.identity(),
    false,
    arena.get({ compute } as GraphicsContext),
    undefined,
    undefined,
    undefined,
    primitive,
  );
  arena.bind(r.surface, compute, n * n * n);
  const state = await r.count;
  expect(state.missingPages).toBe(0);
  return { surface: r.surface, state };
}

describe.skipIf(!WebGPU.module)('ArenaSurface on WebGPU', () => {
  it('binds an extraction as render values, draws the count read back, reads the drawn ends back once', async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const volume = compute.createBuffer(n * n * n * 4, 'test volume');
      const input: IsosurfaceInput = { kind: 'buffer', volume, strides: Vec3.create(1, n, n * n) };
      for (const primitive of ['triangles', 'lines'] as const) {
        volume.write(ballValues(5.2));
        const arena = new ArenaSurface(primitive);
        const meta = ValueCell.create({ arena });
        expect(ArenaSurface.fromValues({ meta })).toBeUndefined();

        const { surface, state } = await extract(compute, arena, input, primitive);
        expect(arena.active.ref.value).toBe(true);
        expect(arena.table.ref.value).toBe(surface.table);
        expect(arena.vertices.ref.value).toBe(surface.arena.vertices.ref.value);
        // indirectly until the count is known; triangles indexed from their range's first index
        const firstIndex = primitive === 'triangles' ? surface.triangleBase * 3 : undefined;
        expect(arena.drawIndirect.ref.value).toEqual({ buffer: surface.drawArgs, byteOffset: 0, firstIndex });
        expect(arena.triangles.ref.value).toBe(surface.arena.triangles.ref.value);
        expect(ArenaSurface.fromValues({ meta })).toBe(arena);
        arena.setDrawnCount(state.drawn, 1234);
        expect(arena.readCount).toBe(state.drawn);
        expect(arena.byteCount).toBe(1234);
        expect(arena.drawIndirect.ref.value?.count).toBe(state.drawn);

        // the ends of the drawn items: 3 a triangle, 2 a line, as read directly
        const upperBound = state.drawn * 2;
        await arena.prepare(graphics, upperBound);
        const ends = primitive === 'lines' ? 2 : 3;
        const perItem = primitive === 'lines' ? 6 : 3;
        expect(arena.positions?.vertexCount).toBe((state.drawn / perItem) * ends);
        expect(arena.positions?.foreignSlots).toBe(0);
        const direct = await readArenaVertices(
          compute,
          {
            table: surface.table,
            tableBase: surface.tableBase,
            vertices: () => surface.arena.vertices.ref.value,
            triangles: () => surface.arena.triangles.ref.value,
          },
          state.drawn,
          primitive,
        );
        expect(arena.positions?.vertices).toEqual(direct.vertices);
        expect(arena.positions?.groups).toEqual(direct.groups);
        // read once
        expect(arena.prepare(graphics, upperBound)).toBeUndefined();

        // extracted again into its surface: the count and the read back dropped
        volume.write(ballValues(4.1));
        const again = await extract(compute, arena, input, primitive);
        expect(again.surface).toBe(surface);
        expect(arena.readCount).toBeUndefined();
        expect(arena.positions).toBeUndefined();
        // a read in flight when the surface is extracted again into its pages: not kept, the handlers called
        const calls: string[] = [];
        arena.setReextractionHandler('color', () => calls.push('color'));
        const inFlight = arena.prepare(graphics, upperBound)!;
        arena.reextracted();
        await inFlight;
        expect(calls).toEqual(['color']);
        expect(arena.positions).toBeUndefined();
        await arena.prepare(graphics, upperBound);
        expect(arena.positions?.vertexCount).toBe((again.state.drawn / perItem) * ends);

        // the arena grown: its new buffer bound
        const before = arena.vertices.ref.value;
        expect(await growVertexArena(compute, surface.arena, 64)).toBe(true);
        expect(arena.vertices.ref.value).not.toBe(before);
        expect(arena.vertices.ref.value).toBe(surface.arena.vertices.ref.value);

        // drawn from the geometry's own data: the cells cleared, the surface kept for reuse until destroyed
        arena.deactivate();
        expect(arena.active.ref.value).toBe(false);
        expect(arena.table.ref.value).toBeUndefined();
        expect(arena.drawIndirect.ref.value).toBeUndefined();
        expect(arena.positions).toBeUndefined();
        expect(ArenaSurface.fromValues({ meta })).toBeUndefined();
        expect(arena.get(graphics)).toBe(surface);
        arena.destroy();
        expect(arena.get(graphics)).toBeUndefined();
      }
      volume.destroy();
    });
  });
});
