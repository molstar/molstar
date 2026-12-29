/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { packPageMembers } from '../compute/page-members.js';
import { openPagedPoses } from '../compute/paged-poses.js';

/** a device's compute context as far as a set of poses asks it, the buffers it makes listed by their labels */
function createCompute(maxStorageBufferSize = 2 ** 31 - 4) {
  const made: string[] = [];
  const createBuffer = (byteLength: number, label: string) => {
    made.push(label);
    return { byteLength, write() {}, copyTo() {}, destroy() {} };
  };
  const compute = { maxStorageBufferSize, createBuffer, createBufferView: (b: unknown) => b, submit() {} };
  return { compute: compute as unknown as Parameters<typeof openPagedPoses>[0], made };
}

const createPages = (counts: number[]) =>
  counts.map((count, k) => ({
    key: k,
    count,
    isPosed: false,
    members: packPageMembers(count, [0, count, k, 1], 0, 1),
  }));

describe("a set's values", () => {
  it('have room for what is to come with the pages held, no more, made once', () => {
    const { compute, made } = createCompute();
    const host = { onMoved() {}, onPlaced() {}, getFrameRoom: () => 1 };
    const set = openPagedPoses(compute, host, { positionWords: 2, rotationWords: 2 });
    const pages = createPages([400, 100, 400, 300, 200, 100, 400, 100]);
    // four words a particle, one of members a page
    const bytes = 4 * (4 * 2000 + pages.length);
    made.length = 0;
    set.hold(pages.slice(0, 3), bytes);
    expect(set.values.byteLength).toBe(bytes);
    set.hold(pages.slice(3));
    expect(set.values.byteLength).toBe(bytes);
    expect(set.valueBytes).toBe(bytes);
    expect(made.filter((label) => label === 'paged cull values')).toHaveLength(1);
  });
});
