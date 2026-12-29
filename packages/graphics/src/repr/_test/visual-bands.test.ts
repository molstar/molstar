/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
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

  it('hands over by size on screen, over a share of each boundary, every pixel by one layer', () => {
    for (const share of [0, 0.1, 0.4, 1]) {
      const bands = VisualBands.handOverScreen([0.08, 0.8], share, 10);
      // up to where the last fades out before its end
      const whole = (10 * (1 - share / 2)) / (1 + share / 2);
      expect(VisualBands.check(bands, 0.001, whole * 0.99, 0.003, 'screen')).toEqual([]);
      const width = (0.8 * share) / 2;
      // both at the boundary, one alone past the overlap on either side
      if (share > 0) {
        const at = VisualBands.coverage(bands, 0.8, 'screen').shares;
        expect(at[1]).toBeGreaterThan(0.3);
        expect(at[2]).toBeGreaterThan(0.3);
      }
      expect(VisualBands.coverage(bands, 0.8 - width - 1e-3, 'screen').shares).toEqual([0, 1, 0]);
      expect(VisualBands.coverage(bands, 0.8 + width + 1e-3, 'screen').shares).toEqual([0, 0, 1]);
      expect(VisualBands.share(bands[2], 10.1, 'screen')).toBe(0);
    }
    // read as distances (the overlap a width) they do not meet
    expect(VisualBands.check(VisualBands.handOverScreen([2], 0.4), 0, 4, 0.01).length).toBeGreaterThan(0);
  });

  it('shares a color between levels as they mix, one without a color the next one', () => {
    const ends = [0.1, 1];
    const at = (size: number, has?: boolean[]) => VisualBands.colorShares(ends, 0.4, size, has);
    expect(at(0.05)).toEqual([1, 0, 0]);
    expect(at(0.5)).toEqual([0, 1, 0]);
    expect(at(2)).toEqual([0, 0, 1]);
    // half through at a level's end, as a hand-over there
    expect(at(0.1)[0]).toBeCloseTo(0.5, 6);
    expect(at(0.1)[1]).toBeCloseTo(0.5, 6);
    expect(at(1)[2]).toBeCloseTo(0.5, 6);
    expect(at(0.05, [false, true])).toEqual([0, 1, 0]);
    expect(at(0.05, [true, false])).toEqual([1, 0, 0]);
    expect(at(0.5, [true, false])).toEqual([0, 0, 1]);
    // ends whose mixes reach each other: still all of it
    for (const size of [0.8, 0.95, 1, 1.05, 1.2]) {
      const shares = VisualBands.colorShares([1, 1.05], 0.4, size);
      expect(shares.reduce((a, b) => a + b)).toBeCloseTo(1, 6);
      expect(Math.min(...shares)).toBeGreaterThanOrEqual(0);
    }
    expect(VisualBands.colorShares([], 0.4, 1)).toEqual([1]);
    expect(VisualBands.colorShares([1], 0, 0.99)).toEqual([1, 0]);
  });

  it('refuses boundaries by size on screen whose shares reach each other', () => {
    expect(() => VisualBands.handOverScreen([1, 1.3], 0.4)).toThrow();
    expect(() => VisualBands.handOverScreen([0], 0.4)).toThrow();
    expect(() => VisualBands.handOverScreen([1], 1.1)).toThrow();
    expect(() => VisualBands.handOverScreen([1], 0.4, 1.3)).toThrow();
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

  describe('without', () => {
    const { Always, BehindCamera, Never } = VisualBands;
    /** no hole nor double of `bands` from the camera to `to` */
    const expectExact = (bands: Vec3[], to: number, step: number, unit: 'screen' | 'distance') =>
      expect(VisualBands.check(bands, step, to, step, unit)).toEqual([]);

    it('leaves what the others do not draw, handing over to them as layers do', () => {
      const [near, far] = VisualBands.handOverScreen([0.36], 0.4);
      const [sticks] = VisualBands.handOverScreen([0.12], 0.4);
      const left = VisualBands.without(near, [far, sticks], 'screen');
      expect(left[0]).toBeCloseTo(0.12 * 0.8, 6);
      expect(left[1]).toBe(near[1]);
      expectExact([sticks, left, far], 5, 0.002, 'screen');
      // in either order, and by width too
      expect(VisualBands.without(near, [sticks, far], 'screen')).toEqual(left);
      const bands = VisualBands.handOver([60, 400], 20);
      const all = VisualBands.without(Always, [bands[0], bands[2]]);
      // a band of no ends takes the others' overlap
      expectExact([bands[0], all, bands[2]], 1000, 1, 'distance');
      expectExact(
        [bands[0], VisualBands.without(Vec3.create(BehindCamera, 0, 20), [bands[0], bands[2]]), bands[2]],
        1000,
        1,
        'distance',
      );
    });

    it('is no distance where the others draw all, the band itself where none does', () => {
      const [near, far] = VisualBands.handOverScreen([0.36], 0.4);
      expect(VisualBands.without(near, [Always], 'screen')).toEqual(Never);
      expect(VisualBands.without(near, [near], 'screen')).toEqual(Never);
      expect(VisualBands.without(Always, [Always])).toEqual(Never);
      // two that meet inside it draw all of it together
      expect(VisualBands.without(Vec3.create(BehindCamera, 0.8, 0.4), [near, far], 'screen')).toEqual(Never);
      expect(VisualBands.without(near, [], 'screen')).toEqual(near);
      expect(VisualBands.without(near, [far], 'screen')).toEqual(near);
      expect(VisualBands.share(Never, 1e9, 'screen')).toBe(0);
      expect(VisualBands.share(Never, 1e9)).toBe(0);
    });

    it('never leaves a hole, whatever the overlaps', () => {
      // a layer that fades over all of the band, or over more than the one before it, does not draw it whole
      expect(VisualBands.without(Vec3.create(10, 100, 2), [Vec3.create(10, 100, 20)])).not.toEqual(Never);
      const sticks = Vec3.create(BehindCamera, 100, 20);
      const surface = Vec3.create(75, 0, 60);
      const left = VisualBands.without(Always, [sticks, surface]);
      expect(VisualBands.check([sticks, left, surface], 1, 200).every((c) => c.holes === 0)).toBe(true);

      // one never drawn, or far ends beside near ones, say nothing of the others
      const far = Vec3.create(0.24, 0, 0.4);
      expect(VisualBands.without(Always, [Never, far], 'screen')).toEqual(VisualBands.without(Always, [far], 'screen'));
      expect(VisualBands.without(Vec3.create(10, 1e6, 0), [Vec3.create(10.9, 1e6, 0)])[0]).toBe(10);
      // an overlap in Å left where the unit alone was changed: the whole of a boundary, as drawn
      const wide = Vec3.create(0.3, 0, 20);
      const before = VisualBands.without(Vec3.create(BehindCamera, 0, 0.4), [wide], 'screen');
      expect(VisualBands.check([before, wide], 0.01, 2, 0.01, 'screen').every((c) => c.holes === 0)).toBe(true);
      // cut at 0: faded in from there, not at every distance
      expectExact(
        [Vec3.create(BehindCamera, 20, 20), VisualBands.without(Always, [Vec3.create(BehindCamera, 20, 20)])],
        50,
        1,
        'distance',
      );

      const pcg = new PCG(7);
      const pick = <T>(of: readonly T[]) => of[Math.floor(pcg.float() * of.length)];
      for (const unit of ['distance', 'screen'] as const) {
        const band = (overlap: number) => {
          if (pcg.float() < 0.05) return Vec3.clone(Never);
          const min = pcg.float() < 0.4 ? BehindCamera : pcg.float() * 60;
          const max = pcg.float() < 0.3 ? 0 : Math.max(min, 0) + 5 + pcg.float() * 60;
          return Vec3.create(min, max, overlap);
        };
        const overlaps = unit === 'screen' ? [0, 0.1, 0.4, 0.9] : [0, 2, 10, 30];
        for (let k = 0; k < 600; ++k) {
          const lod = band(pick(overlaps));
          const others = Array.from({ length: 1 + Math.floor(pcg.float() * 3) }, () => band(pick(overlaps)));
          const own = VisualBands.without(lod, others, unit);
          for (let d = 0.5; d < 130; d += 1.7) {
            const layer = VisualBands.coverage([lod, ...others], d, unit).holes;
            expect(
              VisualBands.coverage([own, ...others], d, unit).holes,
              `${unit} ${lod} | ${others.join(' | ')} at ${d}`,
            ).toBe(layer);
          }
        }
      }
    });

    it('stays whole over a part another draws in the middle, and shows both, never none, by unlike overlaps', () => {
      const near = VisualBands.handOverScreen([1], 0.4)[0];
      expect(VisualBands.without(near, [Vec3.create(0.2, 0.4, 0.4)], 'screen')).toEqual(near);
      const sticks = VisualBands.handOverScreen([0.12], 0.1)[0];
      const left = VisualBands.without(near, [sticks], 'screen');
      expect(left[0]).toBeGreaterThan(0);
      const cells = VisualBands.check([sticks, left], 0.001, 0.7, 0.001, 'screen');
      expect(cells.length).toBeGreaterThan(0);
      expect(cells.every((c) => c.holes === 0)).toBe(true);
    });
  });
});
