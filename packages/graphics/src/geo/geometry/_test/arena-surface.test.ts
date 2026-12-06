/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import type { ComputeContext } from '../../../gl/compute.js';
import type { ArenaAllocation } from '../../../gl/compute/marching-cubes/arena.js';
import { ArenaSurface } from '../arena-surface.js';

/** buffers that do nothing */
const buffer = () => ({ write: () => {}, clear: () => {}, copyTo: () => {}, destroy: () => {} }) as never;

/** a compute context for the arenas' bookkeeping: buffers and kernels that do nothing */
const compute = {
  maxStorageBufferSize: 1 << 30,
  createBuffer: buffer,
  createKernel: () => ({ dispatch: () => {}, destroy: () => {} }),
  beginComputePass: () => {},
  endComputePass: () => {},
} as unknown as ComputeContext;

const fakeArena = () => ({
  pageShift: 12,
  vertices: ValueCell.create(buffer()),
  pageIndex: ValueCell.create(buffer()),
  triangles: ValueCell.create(buffer()),
});

describe('arena surface', () => {
  it('advances its draw arguments where it moves to another arena at the same table base and first index', () => {
    const surface = {
      arena: fakeArena(),
      table: buffer(),
      tableBase: 0,
      dataPages: 1,
      triangleBase: 0,
      triangleCapacity: 100,
      drawArgs: buffer(),
      retired: [],
    } as unknown as ArenaAllocation & { arena: unknown };
    const arena = new ArenaSurface('triangles');
    arena.bind(surface, compute, 1);
    const version = arena.drawIndirect.ref.version;
    // extracted again into the same surface: the same arena, its arguments as they were
    arena.rebind(surface);
    expect(arena.drawIndirect.ref.version).toBe(version);
    // moved (none of its arena's pages left): the first table range and triangles of a new arena, as in its old one;
    // what draws it (a merged object, of one arena's buffers) reads its arena again with its arguments
    surface.arena = fakeArena();
    arena.rebind(surface);
    expect(arena.drawIndirect.ref.version).toBeGreaterThan(version);
    expect(arena.vertexArena).toBe(surface.arena);
  });
});
