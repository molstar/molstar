/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { VisualBands } from '../visual-bands.js';

describe('VisualBands', () => {
  it('writes layers handing over at boundaries, every pixel by one layer at every distance', () => {
    for (const overlap of [0, 4, 20]) {
      const bands = VisualBands.handOver([60, 400], overlap);
      expect(bands).toHaveLength(3);
      expect(VisualBands.check(bands, 0, 1000, 0.5)).toEqual([]);
      // the finer one's max less the overlap the coarser one's min, the same overlap
      expect(bands[0][1] - overlap).toBe(bands[1][0]);
      expect(bands[1][1] - overlap).toBe(bands[2][0]);
      expect(bands[2][1]).toBe(0);
    }
  });

  it('shares a hand-over between its two layers, the finer fading out as the coarser fades in', () => {
    const [near, far] = VisualBands.handOver([100], 20);
    expect(VisualBands.share(near, 80)).toBe(1);
    expect(VisualBands.share(far, 80)).toBe(0);
    const mid = VisualBands.coverage([near, far], 100);
    expect(mid.shares[0] + mid.shares[1]).toBe(1);
    expect(mid.shares[0]).toBeGreaterThan(0.3);
    expect(mid.shares[1]).toBeGreaterThan(0.3);
    expect(VisualBands.share(near, 120)).toBe(0);
    expect(VisualBands.share(far, 120)).toBe(1);
  });

  it('is one layer at every distance with no boundary', () => {
    expect(VisualBands.handOver([], 10)).toEqual([Vec3.create(0, 0, 0)]);
    expect(VisualBands.share(VisualBands.Always, 1e6)).toBe(1);
  });

  it('refuses boundaries closer than the overlap, or at the camera', () => {
    expect(() => VisualBands.handOver([10, 15], 10)).toThrow();
    expect(() => VisualBands.handOver([4], 10)).toThrow();
  });

  it('finds the holes and doubles of bands written by hand that do not meet', () => {
    // the overlaps differ: the fades' shares differ inside the hand-over
    const other = VisualBands.check([Vec3.create(-1, 110, 20), Vec3.create(90, 0, 10)], 0, 200);
    expect(other.length).toBeGreaterThan(0);
    // a gap between the bands: holes
    const gap = VisualBands.check([Vec3.create(-1, 100, 0), Vec3.create(105, 0, 0)], 0, 200);
    expect(gap.some((c) => c.holes === 16)).toBe(true);
    // overlapping bands with no fade: doubles
    const both = VisualBands.check([Vec3.create(-1, 110, 0), Vec3.create(100, 0, 0)], 0, 200);
    expect(both.some((c) => c.doubles === 16)).toBe(true);
  });

  it('ends the last layer at an end of its own, nothing drawn past it', () => {
    const bands = VisualBands.handOver([30], 20, 150);
    expect(bands).toEqual([Vec3.create(VisualBands.BehindCamera, 40, 20), Vec3.create(20, 150, 20)]);
    expect(VisualBands.check(bands, 0, 125)).toEqual([]);
    expect(VisualBands.coverage(bands, 151).holes).toBe(16);
    expect(VisualBands.handOver([], 10, 100)).toEqual([Vec3.create(VisualBands.BehindCamera, 100, 10)]);
    expect(() => VisualBands.handOver([100], 20, 115)).toThrow();
    expect(() => VisualBands.handOver([], 0, 0)).toThrow();
  });

  it("reads Automatic Detail's hand-over from ball & stick to cartoon as exact", () => {
    // its ranges as written (`auto-lod.ts`): ball & stick to 40 Å, the cartoon from 20 Å, both 20 Å of overlap; up to
    // where the cartoon fades out under the surface laid over it (not a hand-over: the surface hides it)
    expect(VisualBands.check([Vec3.create(-20, 40, 20), Vec3.create(20, 150, 20)], 0, 125)).toEqual([]);
  });
});
