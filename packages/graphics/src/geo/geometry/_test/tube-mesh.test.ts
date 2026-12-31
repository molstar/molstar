/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  TubeAxisAfter,
  TubeAxisBefore,
  TubeHidden,
  TubeLevelSegments,
  TubeLevels,
  TubeProfile,
  TubeProfileTurned,
  TubeRoundCaps,
  TubeShortShift,
  TubeShortSpan,
  TubeStraightEnd,
  TubeStraightStart,
  TubeStraightStep,
} from '@molstar/graphics/gl/quad-indices';
import { Vec3 } from '@molstar/core/math/linear-algebra';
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

  it("has a rectangle's sides smooth along the curve at any grid, by the normals of the side alone, a strip flat", () => {
    // turning around its axis: a side is no plane, its triangles' own normals lean along the axis
    const n = 6;
    for (const profile of [TubeProfile.square, TubeProfile.square + TubeProfileTurned]) {
      const data = chain(n, 2, 0.5, profile);
      for (let i = 0; i < n; ++i) {
        data[i * TubeStride + 5] = Math.cos(0.1 * i);
        data[i * TubeStride + 6] = Math.sin(0.1 * i);
      }
      const at = (a: ArrayLike<number>, v: number) => Vec3.create(a[v * 3], a[v * 3 + 1], a[v * 3 + 2]);
      for (const level of [0, 1, 2, 4]) {
        const mesh = createTubeMesh(data, n, level);
        let sides = 0;
        for (let i = 0; i < mesh.indices.length; i += 3) {
          const [a, b, c] = [0, 1, 2].map((k) => at(mesh.vertices, mesh.indices[i + k]));
          const face = Vec3.triangleNormal(Vec3(), a, b, c);
          // a cap's, or of no area
          if (Math.abs(face[0]) > 0.999 || Vec3.magnitude(face) < 0.5) continue;
          for (let k = 0; k < 3; ++k) {
            const normal = at(mesh.normals, mesh.indices[i + k]);
            // a side's own, not the next side's: near the face's; across the axis, not the face's, but a strip's
            expect(Vec3.dot(face, normal)).toBeGreaterThan(level === 4 ? 0.9999 : 0.9);
            if (level !== 4) expect(Math.abs(normal[0])).toBeLessThan(1e-5);
          }
          sides += 1;
        }
        expect(sides).toBeGreaterThan(0);
      }
    }
  });

  it("has a flat ellipse's own normals at a coarse grid, its edges' too: far off its faces there", () => {
    const [w, h] = [1, 0.2];
    const mesh = createTubeMesh(chain(4, w, h, TubeProfile.elliptical), 4, 2);
    let edges = 0;
    for (let i = 0; i < mesh.vertexCount; ++i) {
      const [ny, nz] = [mesh.normals[i * 3 + 1], mesh.normals[i * 3 + 2]];
      // a cap's
      if (Math.hypot(ny, nz) < 0.5) continue;
      const [y, z] = [mesh.vertices[i * 3 + 1], mesh.vertices[i * 3 + 2]];
      const l = Math.hypot(y / w ** 2, z / h ** 2);
      expect((ny * y) / w ** 2 / l + (nz * z) / h ** 2 / l).toBeCloseTo(1, 4);
      if (Math.abs(ny) > 0.99) edges += 1;
    }
    expect(edges).toBeGreaterThan(0);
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

  it('turns its profile evenly through a tight turn whose directions across pass by the curve between them', () => {
    const data = chain(5, 1, 0.2, TubeProfile.elliptical);
    const corner = [0, 0, 1, 0, 2, 0, 2, 1, 2, 2];
    const tilt = 0.15;
    for (let i = 0; i < 5; ++i) {
      const o = i * TubeStride;
      data.set([corner[i * 2], corner[i * 2 + 1], 0], o);
      // across x before the turn and across y after it: halfway from one to the other is along the curve
      if (i <= 2) data.set([0, Math.cos(tilt), Math.sin(tilt)], o + 4);
      else data.set([Math.cos(tilt), 0, Math.sin(tilt)], o + 4);
    }
    const mesh = createTubeMesh(data, 5, 0);
    const [l, r] = TubeLevelSegments[0];
    const base = mesh.points.indexOf(2);
    const across = (ring: number) => {
      const [a, b] = [(base + ring * r) * 3, (base + ring * r + r / 2) * 3];
      const v = [0, 1, 2].map((k) => mesh.vertices[a + k] - mesh.vertices[b + k]);
      const n = Math.hypot(v[0], v[1], v[2]);
      expect(n).toBeCloseTo(2, 4);
      return v.map((x) => x / n);
    };
    for (let ring = 1; ring <= l; ++ring) {
      const [a, b] = [across(ring - 1), across(ring)];
      const angle = Math.acos(Math.min(1, a[0] * b[0] + a[1] * b[1] + a[2] * b[2]));
      // 90 degrees of curve over the rings, no snap
      expect(angle).toBeLessThan((20 / 180) * Math.PI);
    }
  });

  it('closes round caps over a whole span, their poles at its end', () => {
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
      // past the span's start (3.5): on the sphere around it, the span as long as the tube's radius; its normal near the
      // sphere's, a built tube's (`addTube`), at the pole along the axis
      if (x <= 3.5 + 1e-6 || Math.hypot(y, z) > 0.999) continue;
      onCap += 1;
      expect(Math.hypot(x - 3.5, y, z)).toBeCloseTo(1, 4);
      const [nx, ny, nz] = [round.normals[i * 3], round.normals[i * 3 + 1], round.normals[i * 3 + 2]];
      expect(nx * (x - 3.5) + ny * y + nz * z).toBeGreaterThan(x > 4.5 - 1e-6 ? 0.9999 : 0.94);
    }
    // to the pole, at the span's end
    expect(max).toBeCloseTo(4.5, 4);
    expect(onCap).toBeGreaterThan(TubeLevelSegments[0][1]);
  });

  it('keeps the round caps of a tube wider than its span is long within the span, not folded back over it', () => {
    // as a tubular helix's: a radius of 1.5 at spans of 1
    const data = chain(7, 1.5, 1.5, TubeProfile.elliptical);
    data[2 * TubeStride + 9] += 16 + TubeRoundCaps;
    data[4 * TubeStride + 9] += 32 + TubeRoundCaps;
    for (const level of [0, 1, 2]) {
      const mesh = createTubeMesh(data, 7, level);
      const range = (point: number) => {
        let [min, max] = [Infinity, -Infinity];
        for (let i = 0; i < mesh.vertexCount; ++i) {
          if (mesh.points[i] !== point) continue;
          min = Math.min(min, mesh.vertices[i * 3]);
          max = Math.max(max, mesh.vertices[i * 3]);
        }
        return [min, max];
      };
      expect(range(2)[0]).toBeCloseTo(1.5, 4);
      expect(range(2)[1]).toBeCloseTo(2.5, 4);
      expect(range(4)[0]).toBeCloseTo(3.5, 4);
      expect(range(4)[1]).toBeCloseTo(4.5, 4);
      // outward faces all along: a side's normal never into the tube
      for (let i = 0; i < mesh.indices.length; i += 3) {
        const [a, b, c] = [0, 1, 2].map((k) => {
          const v = mesh.indices[i + k] * 3;
          return Vec3.create(mesh.vertices[v], mesh.vertices[v + 1], mesh.vertices[v + 2]);
        });
        if (mesh.points[mesh.indices[i]] !== 2 && mesh.points[mesh.indices[i]] !== 4) continue;
        const face = Vec3.triangleNormal(Vec3(), a, b, c);
        expect(face[1] * (a[1] + b[1] + c[1]) + face[2] * (a[2] + b[2] + c[2])).toBeGreaterThan(-1e-4);
      }
    }
  });

  it('continues a trace straight beyond a point, and starts a short span nearer the point before', () => {
    // a corner: along x to the third point, then along y
    const corner = (flags: (i: number) => number, beyond?: readonly [number, number, number]) => {
      const data = chain(6, 0.5, 0.5, TubeProfile.elliptical);
      for (let i = 3; i < 6; ++i) {
        data[i * TubeStride] = 2;
        data[i * TubeStride + 1] = i - 2;
      }
      for (let i = 0; i < 6; ++i) data[i * TubeStride + 9] += flags(i);
      // where its trace goes on straight the point holds the way to its point beyond
      if (beyond) data.set(beyond, 2 * TubeStride + 4);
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
    const step = TubeStraightStep;
    const straight = corner((i) => (i === 2 ? 32 + TubeStraightEnd : i === 3 ? 16 + TubeAxisBefore : 0), [step, 0, 0]);
    const b = box(straight, 2);
    expect(b[2]).toBeCloseTo(2 + 0.5 * TubeStraightStep, 1);
    expect(b[3]).toBeLessThan(0.5 + 1e-4);
    // and starting there: as far before the point
    const from = corner((i) => (i === 2 ? 16 + TubeStraightStart : i === 1 ? 32 + TubeAxisAfter : 0), [0, -step, 0]);
    expect(box(from, 2)[1]).toBeCloseTo(-0.5 * TubeStraightStep, 1);
    // what is next to it goes on to it, not halfway: no gap between them (the spline's, less than a tenth off)
    expect(box(plain, 3)[1]).toBeGreaterThan(0.3);
    expect(Math.abs(box(straight, 3)[1])).toBeLessThan(0.1);
    expect(box(plain, 1)[2]).toBeLessThan(1.7);
    expect(Math.abs(box(from, 1)[2] - 2)).toBeLessThan(0.1);
    // the point smoothed off its axis' end (a step back from the point beyond): to the end
    const off = corner((i) => (i === 2 ? 32 + TubeStraightEnd : i === 3 ? 16 + TubeAxisBefore : 0), [step, step, 0]);
    const axisEnd = step * (1 - Math.SQRT1_2);
    let nearest = Infinity;
    for (let i = 0; i < off.vertexCount; ++i) {
      if (off.points[i] !== 3) continue;
      const v = off.vertices;
      nearest = Math.min(nearest, Math.hypot(v[i * 3] - 2 - axisEnd, v[i * 3 + 1] - axisEnd, v[i * 3 + 2]));
    }
    // the middle of its cap
    expect(nearest).toBeLessThan(0.1);
    const along = chain(6, 0.5, 0.5, TubeProfile.elliptical);
    along[2 * TubeStride + 9] += 16 + TubeStraightStart;
    along.set([-step, 0, 0], 2 * TubeStride + 4);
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

  it('has no vertex without a triangle, those of its point, at any grid', () => {
    for (let level = 0; level < TubeLevels; ++level) {
      for (const profile of [TubeProfile.elliptical, TubeProfile.rounded, TubeProfile.square]) {
        const mesh = createTubeMesh(chain(5, 2, 0.5, profile), 5, level);
        expect(new Set(mesh.indices).size).toBe(mesh.vertexCount);
        expect(mesh.vertices).toHaveLength(mesh.vertexCount * 3);
        expect(mesh.indices).toHaveLength(mesh.triangleCount * 3);
        for (let t = 0; t < mesh.triangleCount; ++t) {
          const [a, b, c] = mesh.indices.subarray(t * 3, t * 3 + 3);
          expect([mesh.points[b], mesh.points[c]]).toEqual([mesh.points[a], mesh.points[a]]);
        }
      }
    }
  });

  it('shades a chain of one point as the sphere it is, at a grid of four around too', () => {
    const data = chain(1, 1, 1, TubeProfile.elliptical);
    data.set([3, 0, 0], 0);
    for (let level = 0; level < TubeLevels - 1; ++level) {
      const { vertices, normals, vertexCount } = createTubeMesh(data, 1, level);
      expect(vertexCount).toBeGreaterThan(0);
      for (let v = 0; v < vertexCount * 3; v += 3) {
        const at = Vec3.create(vertices[v] - 3, vertices[v + 1], vertices[v + 2]);
        expect(Vec3.magnitude(at)).toBeCloseTo(2, 5);
        expect(Vec3.dot(at, Vec3.create(normals[v], normals[v + 1], normals[v + 2]))).toBeCloseTo(2, 5);
      }
    }
  });
});
