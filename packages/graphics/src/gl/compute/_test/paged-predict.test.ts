/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { describe, expect, it } from 'vitest';
import type { LodLevelsValue } from '../../renderable.js';
import { isRasterSize, mayReachLevel, type MergedRasterParams } from '../../renderable/merged-culler.js';
import {
  isSameBytes,
  predictStoreRecords,
  type StorePredictObject,
  type StorePredictView,
} from '../../renderable/paged-predict.js';
import { getPredictedRadius, getStoreStageRows, type StageRowsPart } from '../../renderable/paged-stage-rows.js';
import {
  getStageRowClass,
  getStageRowObject,
  isStageAnchor,
  MemberCountMask,
  MemberInfo,
  PagedMemberRowWords,
  PagedStageRowWords,
} from '../paged-stages.js';

// The records predicted by the rows' words read in place, as by the rows' getters a stage

let seed = 11;
const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
const pick = <T>(...of: T[]) => of[Math.floor(random() * of.length)];
const between = (a: number, b: number) => a + (b - a) * random();

type IsMade = (m: number, j: number) => boolean;

/** `predictStoreRecords` a member and stage at a time, by the rows' getters, a stage made by what the rows were told */
function predictPlainly(o: StorePredictObject, v: StorePredictView, blocks: number, made: IsMade | undefined) {
  const out = new Uint8Array(blocks * o.count);
  const { rows, levels } = o;
  const objectScale = Mat4.getMaxScaleOnAxis(v.objectTransform);
  const set = (block: number, m: number) => {
    out[block * o.count + m] = 1;
  };
  for (let m = 0; m < o.count; ++m) {
    if (!(o.spheres[m * 4 + 3] >= 0)) continue;
    const r = getPredictedRadius(o.spheres[m * 4 + 3], o.reaches[m], o.stageReaches[m] ?? 0, o.maxScale) * objectScale;
    const center = Vec3.create(o.spheres[m * 4], o.spheres[m * 4 + 1], o.spheres[m * 4 + 2]);
    Vec3.transformMat4(center, center, v.objectTransform);
    if ([0, 1, 2, 3, 4, 5].some((i) => Plane3D.distanceToPoint(v.frustum[i as 0], center) < -r)) continue;
    const d = Plane3D.distanceToPoint(v.cameraPlane, center);
    if (d + r < v.band[0] || d - r > v.band[1]) continue;
    const isReached = (ranges: ArrayLike<number>, j: number) =>
      mayReachLevel(d, r, ranges[(m * levels + j) * 2] ?? 0, ranges[(m * levels + j) * 2 + 1] ?? Infinity, v.spread);
    if (o.ghostBlock >= 0 && !o.isCompanion) {
      set(o.ghostBlock, m);
      const count = o.levelCount > 0 && rows ? rows.members[m * PagedMemberRowWords + MemberInfo] & MemberCountMask : 0;
      if (count === 0 || isReached(o.ranges, count - 1)) set(o.ghostBlock + 1, m);
    }
    // nothing known of a member in no row yet: its records may draw, none of its stages made
    const isKnown = !!rows && m < rows.members.length / PagedMemberRowWords;
    for (let j = 0; j < (o.isCompanion ? 1 : levels); ++j) {
      if (o.levelCount > 0 && !o.isCompanion && isReached(o.mapped, j)) {
        const isMade = isKnown && (made?.(m, j) ?? true);
        const isSettled = (isKnown && isStageAnchor(rows, m, j)) || (!o.keepsWants && isMade);
        if (!isSettled) o.want(m, j, Math.max(0, d - r));
      }
      if (o.levelCount > 0 && !isReached(o.ranges, j)) continue;
      if (isKnown && getStageRowObject(rows, m, j) !== o.self) continue;
      if (o.cutBlock >= 0 && (!isKnown || getStageRowClass(rows, m, j) < 0)) {
        // cut by the near plane alone: its sphere reaches it, a copy at most twice its reach behind it
        const { normal, constant } = v.frustum[Frustum3D.PlaneIndex.Near];
        const isParallel = Vec3.dot(normal, v.cameraPlane.normal) > 1 - 1e-6;
        const near = o.isClipped || !isParallel ? Infinity : v.cameraPlane.constant - constant;
        const reach = Math.max(o.reaches[m], o.stageReaches[m] ?? 0) * o.maxScale * objectScale * 1.001;
        const lo = o.levelCount > 0 ? (o.ranges[(m * levels + j) * 2] ?? 0) : -Infinity;
        if (d - r <= near && lo <= (near + 2 * reach) * (1 + v.spread / 2)) set(o.cutBlock + j, m);
      }
      if (o.isCompanion && o.hasRaster) set(levels + j, m);
      if (v.raster) {
        set(levels + j, m);
        const lo = o.ranges[(m * levels + j) * 2] ?? 0;
        const nearest = Math.max(d - r, o.levelCount > 0 ? lo / (1 + v.spread / 2) : -Infinity);
        const largest = o.rasterRows[m * 4 + Math.min(j, 3)] * o.maxScale * objectScale * 1.001;
        const own = Plane3D.distanceToPoint(v.raster.plane ?? v.cameraPlane, center) - r;
        if (largest > 0 && own - largest > v.raster.near && isRasterSize(v.raster, largest, nearest)) continue;
      }
      if (!isKnown || getStageRowClass(rows, m, j) < 0) set(j, m);
    }
  }
  return out;
}

/** two objects of a store of `n` members (rows of the first `members`), some of both (each stage one's), some of one, some of none */
function createRows(n: number, members: number, stages: number, made: IsMade | undefined) {
  const levelsOf = Array.from({ length: n }, () => {
    const count = pick(0, 1, 2, stages);
    let start = 0;
    const ends = Array.from({ length: count }, () => (start += pick(0, between(1, 80), between(1, 80))));
    const levels = ends.map((_, j): LodLevelsValue[0] => [
      j === 0 ? 0 : ends[j - 1],
      j === count - 1 ? Infinity : ends[j],
      pick(0, 12, 100, 5000),
      between(0.5, 3),
      1,
      0,
    ]);
    return count > 0 ? (Object.assign(levels, { ranges: true, fade: pick(0, 0.2) }) as LodLevelsValue) : undefined;
  });
  // of a member of both, the first's draw nothing from stage 1 on or before it: the second's
  const part = (hasMember: (m: number) => boolean, draws: (m: number, j: number) => boolean): StageRowsPart => ({
    reaches: Float32Array.from({ length: n }, (_, m) => (hasMember(m) ? between(1, 10) : -1)),
    levelsOf: (m) => {
      const of = levelsOf[m];
      if (!of) return undefined;
      const levels = of.map((l, j): LodLevelsValue[0] => [l[0], l[1], draws(m, j) ? l[2] : 0, l[3], l[4], l[5]]);
      return Object.assign(levels, { ranges: of.ranges, fade: of.fade }) as LodLevelsValue;
    },
    largestOf: (m) => (m % 3) * 0.7,
    raster: true,
    classSizes: pick([], [16, 200]),
  });
  const parts = [
    part(
      (m) => m % 5 > 1,
      (m, j) => (m % 2 === 0 ? j < 1 : j >= 1),
    ),
    part(
      (m) => m % 5 !== 0 && m % 5 !== 2,
      () => true,
    ),
  ];
  const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0 };
  return { parts, rows: getStoreStageRows(parts, members, stages, lod, made) };
}

/** `ranges`, some of them now and then without a number, at every distance, or as an orthographic view's */
function withOddRanges(ranges: Float32Array) {
  if (random() < 0.7) return ranges;
  return ranges.map((v) => (random() < 0.8 ? v : pick(Number.NaN, 0, -1e30, 1e30, Infinity, -Infinity)));
}

describe('paged-predict', () => {
  it('predicts what the rows say of each member and stage, and wants the stages reached that are not made', () => {
    let drawn = 0;
    let left = 0;
    let wanted = 0;
    let cut = 0;
    for (let run = 0; run < 400; ++run) {
      const n = pick(1, 7, 30);
      const stages = pick(1, 3, 6);
      const made = pick<IsMade | undefined>(
        undefined,
        (m, j) => (m + j) % 2 === 0,
        () => false,
      );
      // (at times of fewer members than the store has now, or of none)
      const { parts, rows } = createRows(n, random() < 0.1 ? Math.ceil(n / 2) : n, stages, made);
      const hasRows = random() < 0.9;
      const part = pick(0, 1);
      const hasLevels = random() < 0.85;
      const hasRaster = random() < 0.5;
      const isCompanion = random() < 0.2;
      const ghostBlock = random() < 0.4 ? stages * (hasRaster ? 2 : 1) : -1;
      const cutBlock = run % 2 === 0 ? stages * (hasRaster ? 2 : 1) + (ghostBlock >= 0 ? 2 : 0) : -1;
      const wants: number[][] = [[], []];
      const object: Omit<StorePredictObject, 'want'> = {
        count: n,
        spheres: Float64Array.from({ length: n * 4 }, (_, k) =>
          k % 4 < 3
            ? between(-60, 60)
            : parts[part].reaches[k >> 2] < 0
              ? -1
              : pick(-1, 0, between(1, 15), between(30, 200), between(30, 200)),
        ),
        reaches: parts[part].reaches,
        maxScale: pick(0.5, 1, 2),
        rasterRows: Float32Array.from({ length: n * 4 }, () => pick(0, between(0.1, 4))),
        levelCount: hasLevels ? stages : 0,
        levels: stages,
        hasRaster,
        ghostBlock,
        cutBlock,
        isClipped: run % 3 === 0,
        rows: hasRows ? rows : undefined,
        ranges: hasRows ? withOddRanges(rows.ranges) : [],
        mapped: hasRows ? withOddRanges(rows.mapped) : [],
        stageReaches: hasRows ? rows.reaches : [],
        // (none: a companion whose object is gone)
        self: isCompanion && random() < 0.2 ? -1 : part,
        isCompanion,
        keepsWants: random() < 0.3,
      };
      const eye = Vec3.create(between(-80, 80), between(-80, 80), between(-150, 150));
      const direction = Vec3.normalize(Vec3(), Vec3.create(between(-1, 1), between(-1, 1), between(-1, 1)));
      const plane = (at: Vec3) => Plane3D.create(direction, -Vec3.dot(direction, at));
      const projection = Mat4.perspective(Mat4(), -1, 1, 1, -1, pick(0.5, 1), pick(100, 1000));
      const look = Mat4.lookAt(Mat4(), eye, Vec3.add(Vec3(), eye, direction), Vec3.create(0, 1, 0));
      const raster: MergedRasterParams | undefined = hasRaster
        ? {
            radius: pick(2, 30),
            scale: pick(50, 400),
            near: 1,
            ortho: random() < 0.3,
            plane: random() < 0.3 ? plane(Vec3.create(0, 0, between(-50, 50))) : undefined,
          }
        : undefined;
      const view: StorePredictView = {
        cameraPlane: plane(eye),
        frustum: Frustum3D.fromProjectionMatrix(Frustum3D(), Mat4.mul(Mat4(), projection, look)),
        raster: random() < 0.8 ? raster : undefined,
        objectTransform: pick(
          Mat4.identity(),
          Mat4.mul(
            Mat4(),
            Mat4.fromTranslation(Mat4(), Vec3.create(5, -20, 9)),
            Mat4.fromUniformScaling(Mat4(), pick(0.5, 1.7)),
          ),
        ),
        spread: pick(0, 0.3),
        band: pick([0, Infinity], [0, 50], [40, 90], [Infinity, 0], [0, 0]),
      };
      const blocks = stages * (hasRaster ? 2 : 1) + (ghostBlock >= 0 ? 2 : 0) + (cutBlock >= 0 ? stages : 0);
      const out = new Uint8Array(blocks * n);
      predictStoreRecords(out, { ...object, want: (...w) => wants[0].push(...w) }, view);
      const plain = predictPlainly({ ...object, want: (...w) => wants[1].push(...w) }, view, blocks, made);
      expect(Array.from(out), `run ${run}`).toEqual(Array.from(plain));
      expect(wants[0], `run ${run}`).toEqual(wants[1]);
      for (const v of out) v ? (drawn += 1) : (left += 1);
      if (cutBlock >= 0) for (const v of out.subarray(cutBlock * n)) cut += v;
      wanted += wants[0].length / 3;
    }
    expect(drawn).toBeGreaterThan(1000);
    expect(left).toBeGreaterThan(2000);
    expect(wanted).toBeGreaterThan(200);
    expect(cut).toBeGreaterThan(200);
  });

  it('tells arrays of other bytes or lengths apart, the last ones past a word too', () => {
    for (const n of [0, 3, 4, 11]) {
      const a = Uint8Array.from({ length: n }, (_, i) => i % 2);
      expect(isSameBytes(a, a.slice())).toBe(true);
      expect(isSameBytes(a, new Uint8Array(n + 1))).toBe(false);
      for (let i = 0; i < n; ++i) {
        const b = a.slice();
        b[i] ^= 1;
        expect(isSameBytes(a, b), `${n}: ${i}`).toBe(false);
      }
    }
  });
});
