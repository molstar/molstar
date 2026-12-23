/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { pcgHash } from '@molstar/core/data/util/hash-functions';
import { LodView } from '@molstar/graphics/gl/renderable';
import {
  getGhostLevel,
  getItemListLevels,
  getItemListPattern,
  getPatternDrawCount,
  getTubeListLevels,
  getTubePatterns,
  TubeFarItems,
  TubeFarShift,
  TubeFarStride,
  TubeHidden,
  TubeLevels,
  TubeOctahedron,
  TubeOctahedronId,
  TubeOctahedronItems,
} from '@molstar/graphics/gl/quad-indices';
import { octahedronIndices } from '../../primitive/octahedron.js';
import { getTubeOctahedronFrame, writeTubeOctahedron } from '../tubes/tube-octahedron.js';
import { Tubes, TubeStride } from '../tubes/tubes.js';

const random = (i: number) => pcgHash(i) / 0x1_0000_0000;

/** A tube's data of one chain of `points`, half a width of 1 and half a height of 0.2, its first point free */
function createData(points: readonly (readonly number[])[]) {
  const data = new Float32Array((points.length + 1) * TubeStride);
  points.forEach(([x, y, z], i) => {
    const o = (i + 1) * TubeStride;
    data.set([x, y, z], o);
    data[o + 7] = 1;
    data[o + 8] = 0.2;
    const ahead = Math.min(TubeFarStride, points.length - 1 - i);
    data[o + 9] = ((i % TubeFarStride) << TubeFarShift) | (ahead << (TubeFarShift + 2));
  });
  return data;
}

/** The half axes the vertex stage draws from a point's data */
function readAxes(data: Float32Array) {
  const a = Vec3.create(data[4], data[5], data[6]);
  const [u, v] = getTubeOctahedronFrame(a);
  const b = Vec3.scaleAndAdd(Vec3(), Vec3.scale(Vec3(), u, Math.cos(data[11])), v, Math.sin(data[11]));
  const c = Vec3.cross(Vec3(), a, b);
  return [Vec3.scale(Vec3(), a, data[7]), Vec3.scale(Vec3(), b, data[8]), Vec3.scale(Vec3(), c, data[10])];
}

describe('the octahedron of a tube', () => {
  it('lies on the principal axes of its points, the longest first', () => {
    const along = Vec3.normalize(Vec3(), Vec3.create(1, 2, -1));
    const across = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), along, Vec3.create(0, 0, 1)));
    const third = Vec3.cross(Vec3(), along, across);
    const points = Array.from({ length: 400 }, (_, i) => {
      const p = Vec3.create(10, -20, 5);
      Vec3.scaleAndAdd(p, p, along, 60 * (random(i * 3) - 0.5));
      Vec3.scaleAndAdd(p, p, across, 30 * (random(i * 3 + 1) - 0.5));
      return Vec3.scaleAndAdd(p, p, third, 10 * (random(i * 3 + 2) - 0.5));
    });
    const data = createData(points);
    const { center } = writeTubeOctahedron(data, points.length, TubeStride, 7, 1);
    expect(Vec3.distance(center, Vec3.create(10, -20, 5))).toBeLessThan(1);
    expect(new Int32Array(data.buffer)[3]).toBe(7);
    expect(data[9]).toBe(TubeHidden | TubeOctahedron);
    const axes = readAxes(data);
    for (const [i, d] of [along, across, third].entries()) {
      expect(Math.abs(Vec3.dot(Vec3.normalize(Vec3(), axes[i]), d))).toBeGreaterThan(0.98);
    }
    const [a, b, c] = axes.map(Vec3.magnitude);
    expect(a / b).toBeCloseTo(30.6 / 15.6, 0);
    expect(b).toBeGreaterThan(c);
  });

  it('covers what the strips it replaces cover: less of a sparse tube, more where a pixel is wider', () => {
    const points = Array.from({ length: 100 }, (_, i) => [0, 1, 2].map((k) => 50 * random(i * 3 + k)));
    const areas = [0.01, 1, 10].map((pixel) => {
      const data = createData(points);
      // thin strips
      for (let i = 1; i <= points.length; ++i) data[i * TubeStride + 7] = data[i * TubeStride + 8] = 0.05;
      writeTubeOctahedron(data, points.length, TubeStride, 0, pixel);
      return data[7] * data[8];
    });
    expect(areas[0]).toBeLessThan(areas[1] * 0.5);
    expect(areas[1]).toBeLessThan(areas[2]);
  });

  it('has a volume and finite axes of points in a plane, in a line, of two, one and none', () => {
    const sets = {
      plane: Array.from({ length: 30 }, (_, i) => [i % 6, Math.floor(i / 6), 0]),
      line: Array.from({ length: 10 }, (_, i) => [0, i * 3, 0]),
      'line on x': Array.from({ length: 10 }, (_, i) => [i * 3, 0, 0]),
      two: [
        [0, 0, 0],
        [0, 0, 3],
      ],
      one: [[1, 2, 3]],
      none: [],
    };
    for (const [name, points] of Object.entries(sets)) {
      const data = createData(points);
      writeTubeOctahedron(data, points.length, TubeStride, 0, 1);
      const [a, b, c] = readAxes(data);
      const volume = Vec3.dot(Vec3.cross(Vec3(), a, b), c);
      expect(Number.isFinite(volume) && volume > 1e-3, `${name}: ${volume}`).toBe(true);
    }
  });
});

describe("the octahedron's level", () => {
  const limits = { maxQuadItemCount: 1e6, maxBoxItemCount: 1e6, maxLineItemCount: 1e6 };

  it("comes after the tube's other levels, all of them kept, one item a geometry", () => {
    const patterns = getTubePatterns(true);
    expect(patterns.length).toBe(getTubePatterns().length + 1);
    expect(patterns[TubeLevels + 1]).toBe(TubeOctahedronItems);
    for (const finest of [0, 1, 2, 4, 5]) {
      expect(getTubeListLevels(finest, true)).toEqual([...getTubeListLevels(finest), TubeLevels + 1]);
      const lists = getTubeListLevels(finest, true);
      for (let j = 0; j < lists.length; ++j)
        expect(getItemListPattern(limits, patterns, finest, true, j, 300)).toBe(lists[j]);
      expect(getItemListPattern(limits, patterns, finest, false, 0, 300)).toBe(finest);
    }
    expect(getItemListLevels(3, 0)).toEqual([0, 1, 2]);
    expect(TubeOctahedronItems.pattern).toEqual(octahedronIndices.map((i) => TubeOctahedronId + i));
    expect(getPatternDrawCount(TubeOctahedronItems, 300)).toBe(24);
    expect(getPatternDrawCount(TubeFarItems, 300)).toBe(1800);
  });

  it('never stands in near for a grid too many for a buffer', () => {
    const none = { maxQuadItemCount: 1, maxBoxItemCount: 1, maxLineItemCount: 1 };
    expect(getItemListPattern(none, getTubePatterns(true), 0, true, 0, 300)).toBe(TubeLevels);
  });

  it("is no ghost's: what clip objects remove of a near tube drawn by its strips", () => {
    for (const finest of [0, 3]) {
      const lists = getTubeListLevels(finest, true);
      expect(lists[getGhostLevel(getTubePatterns(true), lists.length)]).toBe(TubeLevels);
      const strips = getTubeListLevels(finest);
      expect(getGhostLevel(getTubePatterns(), strips.length)).toBe(strips.length - 1);
    }
    expect(getGhostLevel(undefined, 4)).toBe(3);
    expect(getGhostLevel(getTubePatterns(true), 1)).toBe(0);
  });

  it('leaves a level that starts past it out, its band too', () => {
    const tube = Tubes.create(createData([[0, 0, 0]]), 2, undefined, true);
    Tubes.setLevels(tube, [1, 2, 20], 1, 0.1, undefined, 2);
    const view = { depthScale: 0.01, pixelSize: 0 };
    const ranges = tube.lodLevels.ref.value.map((_, j) => LodView.getRange(tube.lodLevels.ref.value, j, view, []));
    expect(ranges).toEqual([
      [0, 100],
      [90, 200],
      [-2, -1],
      [-2, -1],
      [180, 1e9],
    ]);
  });

  it("ends the others at its start, its starts the tube's own", () => {
    const tube = Tubes.create(createData([[0, 0, 0]]), 2, undefined, true);
    Tubes.setLevels(tube, [1, 2, 20], 2, 0.1, undefined, 4);
    const levels = tube.lodLevels.ref.value;
    expect(levels.map((l) => [l[0], l[1]])).toEqual([
      [0, 0.5],
      [0.5, 1],
      [1, 4],
      [4, 4],
      [4, Infinity],
    ]);
    expect(levels.own).toBe(true);
    Tubes.setLevels(tube, [1, 2, 20], 0, 0.1, undefined, 4);
    expect(tube.lodLevels.ref.value.length).toBe(0);
  });
});
