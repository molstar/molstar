/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  TubeHidden,
  TubeLevelSegments,
  TubeProfile,
  TubeRoundCaps,
  TubeShortShift,
  TubeShortSpan,
  TubeStraightEnd,
  TubeStraightStart,
  TubeStraightStep,
} from '@molstar/graphics/gl/quad-indices';
import { describe, expect, it } from 'vitest';
import { createTubeMesh } from '../tubes/tube-mesh.js';
import { TubeStride } from '../tubes/tubes.js';

/** A straight chain of `n` points along x, a unit apart, across y, of half the width `w` and half the height `h` */
function chain(n: number, w: number, h: number, profile: number, hidden: number[] = []) {
  const data = new Float32Array(n * TubeStride);
  const words = new Int32Array(data.buffer);
  for (let i = 0; i < n; ++i) {
    const o = i * TubeStride;
    data[o] = i;
    words[o + 3] = i;
    data[o + 5] = 1;
    data[o + 7] = w;
    data[o + 8] = h;
    data[o + 9] =
      Math.min(i, 2) |
      (Math.min(n - 1 - i, 2) << 2) |
      (i === 0 ? 16 : 0) |
      (i === n - 1 ? 32 : 0) |
      (profile << 6) |
      (hidden.includes(i) ? TubeHidden : 0);
    data[o + 11] = 0.5;
  }
  return data;
}

/** The volume a mesh's triangles close in (positive: outward faces counter-clockwise) */
function volume(mesh: { vertices: Float32Array; indices: Uint32Array }) {
  const { vertices: v, indices } = mesh;
  let sum = 0;
  for (let i = 0; i < indices.length; i += 3) {
    const [a, b, c] = [indices[i] * 3, indices[i + 1] * 3, indices[i + 2] * 3];
    sum +=
      v[a] * (v[b + 1] * v[c + 2] - v[b + 2] * v[c + 1]) +
      v[a + 1] * (v[b + 2] * v[c] - v[b] * v[c + 2]) +
      v[a + 2] * (v[b] * v[c + 1] - v[b + 1] * v[c]);
  }
  return sum / 6;
}

describe('tube mesh', () => {
  it('is the closed surface of a chain: its ends out by twice the height, outward faces', () => {
    const mesh = createTubeMesh(chain(4, 1, 1, TubeProfile.elliptical), 4, 0);
    const [l, r] = TubeLevelSegments[0];
    // the points' spans (an end's half folded onto its ring: no triangles) and the two caps' fans
    expect(mesh.triangleCount).toBe(3 * l * r * 2 + 2 * r);
    // a polygon of `r` sides in a unit circle, from 2 before the first point to 2 after the last
    const area = (r / 2) * Math.sin((2 * Math.PI) / r);
    expect(volume(mesh)).toBeCloseTo(area * 7, 3);
    let [min, max] = [Infinity, -Infinity];
    for (let i = 0; i < mesh.vertexCount; ++i) {
      const [x, y, z] = [mesh.vertices[i * 3], mesh.vertices[i * 3 + 1], mesh.vertices[i * 3 + 2]];
      min = Math.min(min, x);
      max = Math.max(max, x);
      expect(Math.hypot(y, z)).toBeLessThan(1 + 1e-5);
      const [nx, ny, nz] = [mesh.normals[i * 3], mesh.normals[i * 3 + 1], mesh.normals[i * 3 + 2]];
      expect(Math.hypot(nx, ny, nz)).toBeCloseTo(1, 5);
      // a side's normal away from the axis, a cap's along it
      if (Math.abs(nx) < 0.5) expect(ny * y + nz * z).toBeGreaterThan(0.99);
      else expect(Math.abs(nx)).toBeCloseTo(1, 5);
      // by vertex its point, of the point's group
      expect(mesh.groups[i]).toBe(mesh.points[i]);
    }
    expect(min).toBeCloseTo(-2, 5);
    expect(max).toBeCloseTo(5, 5);
  });

  it('is a coarser grid of the same surface at a level, a rectangle of its corners at four around', () => {
    const data = chain(4, 2, 0.5, TubeProfile.square);
    const fine = createTubeMesh(data, 4, 0);
    const coarse = createTubeMesh(data, 4, 3);
    const [l, r] = TubeLevelSegments[3];
    expect(r).toBe(4);
    expect(coarse.triangleCount).toBe(3 * l * r * 2 + 2 * r);
    // the box of 4 by 1 over the length (the ends out by twice the height, 1): at either grid
    expect(volume(fine)).toBeCloseTo(4 * 1 * 5, 3);
    expect(volume(coarse)).toBeCloseTo(4 * 1 * 5, 3);
  });

  it('closes round caps as half spheres, their poles at the ends', () => {
    // a chain's own ends are out by twice the height: caps within the chain, at the ends of points' spans
    const data = chain(7, 1, 1, TubeProfile.elliptical);
    data[2 * TubeStride + 9] += 16 + TubeRoundCaps;
    data[4 * TubeStride + 9] += 32 + TubeRoundCaps;
    const round = createTubeMesh(data, 7, 0);
    let max = 0;
    let onCap = 0;
    for (let i = 0; i < round.vertexCount; ++i) {
      if (round.points[i] !== 4) continue;
      const [x, y, z] = [round.vertices[i * 3], round.vertices[i * 3 + 1], round.vertices[i * 3 + 2]];
      max = Math.max(max, x);
      // past the cap's center (the tube's radius before the span's end at 4.5): on the sphere around it, its normal
      // the sphere's
      if (x <= 3.5 + 1e-6 || Math.hypot(y, z) > 0.999) continue;
      onCap += 1;
      expect(Math.hypot(x - 3.5, y, z)).toBeCloseTo(1, 4);
      expect(
        round.normals[i * 3] * (x - 3.5) + round.normals[i * 3 + 1] * y + round.normals[i * 3 + 2] * z,
      ).toBeCloseTo(1, 4);
    }
    // to the pole, at the span's end
    expect(max).toBeCloseTo(4.5, 4);
    expect(onCap).toBeGreaterThan(TubeLevelSegments[0][1]);
  });

  it('continues a trace straight beyond a point, and starts a short span nearer the point before', () => {
    // a corner: along x to the third point, then along y
    const corner = (flags: (i: number) => number) => {
      const data = chain(6, 0.5, 0.5, TubeProfile.elliptical);
      for (let i = 3; i < 6; ++i) {
        data[i * TubeStride] = 2;
        data[i * TubeStride + 1] = i - 2;
      }
      for (let i = 0; i < 6; ++i) data[i * TubeStride + 9] += flags(i);
      return createTubeMesh(data, 6, 0);
    };
    /** the extent of a point's span: its vertices' box */
    const box = (mesh: ReturnType<typeof createTubeMesh>, point: number) => {
      const b = [Infinity, Infinity, -Infinity, -Infinity];
      for (let i = 0; i < mesh.vertexCount; ++i) {
        if (mesh.points[i] !== point) continue;
        b[0] = Math.min(b[0], mesh.vertices[i * 3]);
        b[1] = Math.min(b[1], mesh.vertices[i * 3 + 1]);
        b[2] = Math.max(b[2], mesh.vertices[i * 3]);
        b[3] = Math.max(b[3], mesh.vertices[i * 3 + 1]);
      }
      return b;
    };
    const plain = corner(() => 0);
    // the third point's span turns the corner: no farther along than the tube's side
    expect(box(plain, 2)[2]).toBeLessThan(2.6);
    // its trace ending there, straight: about half a step (0.75) beyond the point (the spline's, its points not
    // evenly apart), no higher than the tube
    const straight = corner((i) => (i === 2 ? 32 + TubeStraightEnd : i === 3 ? 16 : 0));
    const b = box(straight, 2);
    expect(b[2]).toBeCloseTo(2 + 0.5 * TubeStraightStep, 1);
    expect(b[3]).toBeLessThan(0.5 + 1e-4);
    // and starting there: as far before the point
    const from = corner((i) => (i === 2 ? 16 + TubeStraightStart : i === 1 ? 32 : 0));
    expect(box(from, 2)[1]).toBeCloseTo(-0.5 * TubeStraightStep, 1);
    const along = chain(6, 0.5, 0.5, TubeProfile.elliptical);
    along[2 * TubeStride + 9] += 16 + TubeStraightStart;
    expect(box(createTubeMesh(along, 6, 0), 2)[0]).toBeCloseTo(2 - 0.5 * TubeStraightStep, 1);

    // a short span: from 0.3 of the way from the point before to as far to the next
    const short = chain(6, 0.5, 0.5, TubeProfile.elliptical);
    for (let i = 0; i < 6; ++i) short[i * TubeStride + 9] += TubeShortSpan;
    const s = box(createTubeMesh(short, 6, 0), 3);
    expect(s[0]).toBeCloseTo(2 + TubeShortShift, 4);
    expect(s[2]).toBeCloseTo(3 + TubeShortShift, 4);
  });

  it('leaves out the points held for their neighbors alone', () => {
    const whole = createTubeMesh(chain(6, 1, 1, TubeProfile.elliptical), 6, 2);
    const piece = createTubeMesh(chain(6, 1, 1, TubeProfile.elliptical, [0, 1]), 6, 2);
    const [l, r] = TubeLevelSegments[2];
    // two points' spans less the first's folded half, and its cap
    expect(whole.triangleCount - piece.triangleCount).toBe(1.5 * l * r * 2 + r);
    expect(piece.points.includes(0) || piece.points.includes(1)).toBe(false);
  });
});
