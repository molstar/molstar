/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getPagedRoom, PagedSpareBytes } from '../paged-poses.js';

describe('the room of a buffer of the store as it grows', () => {
  it('half as much again as it had, no more than 128 MB of it to spare', () => {
    expect(getPagedRoom(1000, 1001)).toBe(1500);
    // the yeast cell's poses, a page more
    const poses = 31_461_512 * 32;
    expect(getPagedRoom(poses, poses + 8192 * 32)).toBe(poses + 128 * 1024 * 1024);
    expect(PagedSpareBytes).toBe(128 * 1024 * 1024);
  });

  it('what is needed where that is more', () => {
    expect(getPagedRoom(16, 5000)).toBe(5000);
    expect(getPagedRoom(0, 0)).toBe(0);
  });
});
