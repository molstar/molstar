/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { createSticksChunks, SticksChunkLimits } from '../target/sticks-chunks.js';

describe('the merged objects of sticks', () => {
  it('hold a number of copies at most, a target of more alone', () => {
    const chunks = createSticksChunks();
    const { copies } = SticksChunkLimits;
    expect(chunks.get(1, copies * 3)).toBe(0);
    // none joins it: one made does not write its copies again
    expect(chunks.get(2, 10)).toBe(1);
    expect(chunks.get(3, copies - 10)).toBe(1);
    expect(chunks.get(4, 1)).toBe(2);
    // a target keeps its own
    expect(chunks.get(1, copies * 3)).toBe(0);
    expect(chunks.get(2, 10)).toBe(1);
    // of more copies since: its own still, counted so
    expect(chunks.get(4, copies)).toBe(2);
    expect(chunks.get(5, 1)).toBe(3);
  });

  it('hold a number of targets at most, the place of one let go another one’s', () => {
    const chunks = createSticksChunks();
    const { targets } = SticksChunkLimits;
    for (let t = 0; t < targets; ++t) expect(chunks.get(t, 1)).toBe(0);
    expect(chunks.get(targets, 1)).toBe(1);
    chunks.delete(3);
    chunks.delete(3);
    expect(chunks.get(targets + 1, 1)).toBe(0);
    expect(chunks.get(targets + 2, 1)).toBe(1);
  });
});
