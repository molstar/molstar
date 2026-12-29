/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { StorageBuffer } from '../compute.js';
import { readDrawnLevels } from '../drawn-levels.js';
import type { MultiDrawBaseData, MultiDrawIndirect } from '../render-item.js';

const list = (level: number | undefined, counts: number[], indirect?: MultiDrawIndirect) =>
  ({
    instanceCounts: new Int32Array(counts),
    count: indirect?.records?.length ?? counts.length,
    uniforms: level === undefined ? [] : [['uLodIndex', ValueCell.create(level)]],
    indirect,
  }) as unknown as MultiDrawBaseData;

describe('readDrawnLevels', () => {
  it('sums the lists by kind and level, an object without any by its instances', async () => {
    const levels = await readDrawnLevels([
      { kind: 'spheres', lists: [list(0, [2, 3]), list(1, [4])], instanceCount: 9 },
      { kind: 'spheres', lists: [list(1, [5])], instanceCount: 5 },
      { kind: 'mesh', instanceCount: 7 },
      { kind: 'points', lists: [list(-1, [6])], instanceCount: 6 },
    ]);
    expect(levels).toEqual({ spheres: [5, 9], mesh: [7], points: [6] });
  });

  it("takes a merged object's copies by the level each member draws, not the first's", async () => {
    const uniforms = [
      ['uLodIndex', ValueCell.create(3)],
      ['uLodLevel', ValueCell.create(1)],
    ];
    // two members of three and two instances: over the range of level 1 the first draws level 3 in its place
    const segments = {
      getLevel: (s: number, j: number) =>
        [
          [0, 3],
          [0, 1],
        ][s][j],
      ofInstance: (i: number) => (i < 3 ? 0 : 1),
      // the first's instances at slots 10 on, the second's at 4 on
      getOfSlot: () => (slot: number) => (slot >= 10 ? 0 : 1),
      classIndices: (l: MultiDrawBaseData) => (l === classes ? indices : undefined),
    };
    const buffer = (words: number[]) =>
      ({ readAsync: async () => new Uint32Array(words).buffer }) as unknown as StorageBuffer;
    // the second member's, one of them with the flag of another level's region, then the first's
    const indices = buffer([9, 5, 0x80000004, 12]);
    const cpu = { ...list(3, [2, 1]), uniforms, baseInstances: new Uint32Array([1, 3]) };
    const gpu = {
      ...list(3, [0, 0], { buffer: buffer([6, 5, 0, 0, 0, 6, 7, 0, 0, 0]), byteOffset: 0, indexed: true }),
      uniforms,
    };
    const classes = {
      ...list(3, [0, 0], { buffer: buffer([6, 3, 0, 1, 0, 9, 0, 0]), byteOffset: 0, indexed: false }),
      uniforms,
    };
    const read = (l: object) =>
      readDrawnLevels([{ kind: 'mesh', lists: [l as MultiDrawBaseData], segments, instanceCount: 5 }]);
    expect(await read(cpu)).toEqual({ mesh: [0, 1, 0, 2] });
    expect(await read(gpu)).toEqual({ mesh: [0, 7, 0, 5] });
    expect(await read(classes)).toEqual({ mesh: [0, 2, 0, 1] });
  });

  it('takes the copies of a list of classes by the counts of its members where the cull made them', async () => {
    const buffer = (words: number[]) =>
      ({ readAsync: async () => new Uint32Array(words).buffer }) as unknown as StorageBuffer;
    const l = {
      ...list(1, [0], { buffer: buffer([384, 12, 0, 0]), byteOffset: 0, indexed: false }),
      uniforms: [
        ['uLodIndex', ValueCell.create(1)],
        ['uLodLevel', ValueCell.create(1)],
      ],
    } as unknown as MultiDrawBaseData;
    // a record of two members of five: 7 copies of the first, 5 of the last, which draws level 2 in its place
    const segments = {
      getLevel: (s: number) => (s === 4 ? 2 : 1),
      ofInstance: () => 0,
      getOfSlot: () => () => 0,
      classIndices: () => undefined,
      classCounts: () => ({
        counts: buffer([0, 7, 0, 9, 0, 5]),
        of: [
          { segment: 0, word: 1 },
          { segment: 4, word: 5 },
        ],
      }),
    };
    expect(await readDrawnLevels([{ kind: 'textureMesh', lists: [l], segments, instanceCount: 12 }])).toEqual({
      textureMesh: [0, 7, 5],
    });
  });

  it('takes the slots of the members before it returns: the next update moves them', async () => {
    const buffer = (words: number[]) =>
      ({ readAsync: async () => new Uint32Array(words).buffer }) as unknown as StorageBuffer;
    const l = {
      ...list(0, [0], { buffer: buffer([6, 3, 0, 0]), byteOffset: 0, indexed: false }),
      uniforms: [
        ['uLodIndex', ValueCell.create(0)],
        ['uLodLevel', ValueCell.create(0)],
      ],
    } as unknown as MultiDrawBaseData;
    let first = 10;
    const segments = {
      getLevel: (s: number) => s,
      ofInstance: () => 0,
      getOfSlot: () => {
        const of = first;
        return (slot: number) => (slot >= of ? 1 : 0);
      },
      classIndices: () => buffer([9, 10, 11]),
    };
    const read = readDrawnLevels([{ kind: 'mesh', lists: [l], segments, instanceCount: 5 }]);
    first = 0;
    expect(await read).toEqual({ mesh: [1, 2] });
  });

  it('reads the lists before it returns: the next cull writes them', async () => {
    const l = list(0, [2, 3]);
    const read = readDrawnLevels([{ kind: 'mesh', lists: [l], instanceCount: 5 }]);
    l.count = 0;
    expect(await read).toEqual({ mesh: [5] });
  });

  it('reads the records written on the GPU, those drawn, a buffer once', async () => {
    // three indexed records (5 words), then two of vertices (4), the second word the instances
    const words = [3, 10, 0, 0, 0, 3, 20, 0, 0, 0, 3, 40, 0, 0, 0, 6, 100, 0, 0, 6, 200, 0, 0];
    const readAsync = vi.fn(async () => new Uint32Array(words).buffer);
    const buffer = { readAsync } as unknown as StorageBuffer;
    const levels = await readDrawnLevels([
      {
        kind: 'textureMesh',
        lists: [
          list(2, [], { buffer, byteOffset: 0, indexed: true, records: new Uint32Array([0, 2]) }),
          list(0, [0, 0], { buffer, byteOffset: 15 * 4, indexed: false }),
        ],
        instanceCount: 1000,
      },
    ]);
    expect(levels).toEqual({ textureMesh: [300, 0, 50] });
    expect(readAsync).toHaveBeenCalledTimes(1);
  });
});
