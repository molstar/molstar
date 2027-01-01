/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BaseGeometry } from './base.js';
import type { LodCover } from './lod-cover.js';
import { type LodFadeBy, type LodFadeMode, LodNominalRadius } from '../../gl/lod-pixels.js';

/**
 * Levels of detail of the geometries of one item per quad (spheres, points), by size on screen (`lodPixelSize`):
 * the levels of a chain of nested strides, level `j` every `stride`-th item (the items in their
 * order, the shaders read item `p * stride` at the level's quad `p`), its items scaled up to make up for the fewer of
 * them, each level from its own distance (`lod-pixels.ts`: where the finer level's spheres are the pixel size across)
 */

/** Levels of detail: a level's stride and scale bias (its distances unused: the levels are by size on screen) */
export type LodLevels = {
  minDistance: number;
  maxDistance: number;
  stride: number;
  scaleBias: number;
}[];

export function areLodLevelsEqual(a: LodLevels, b: LodLevels) {
  if (a.length !== b.length) return false;
  for (let i = 0, il = a.length; i < il; ++i) {
    if (a[i].maxDistance !== b[i].maxDistance) return false;
    if (a[i].minDistance !== b[i].minDistance) return false;
    if (a[i].stride !== b[i].stride) return false;
    if (a[i].scaleBias !== b[i].scaleBias) return false;
  }
  return true;
}

/**
 * Per level its range (distances in Å, or with `pixelSize` above 0 the Å a CSS pixel covers), vertex count (6 an item: the
 * level draws its first `count / 6` quads, quad `p` item `p * stride`), sphere scale and stride (adjusted for the size
 * factor and nested, `getNestedStrides`); `renderable.ts` `LodLevelsValue`
 */
export type LodLevelsValue = [
  min: number,
  max: number,
  count: number,
  scale: number,
  stride: number,
  /** the level's first index or vertex (0 without): its draw's, `count` from there; a mesh's level (`ranges`) */
  first?: number,
  /**
   * the level it is of where not its index here (a geometry that is one level of several, `applySurfaceLevel`): what
   * the levels' debug tint shows (`uLodIndex`)
   */
  level?: number,
  /**
   * the Å a mesh's level is moved along its normals in the vertex stage, outwards above 0 (a coarser surface level's
   * size as its finest's, `levels-of-detail.md` §8); 0 or none: as made
   */
  offset?: number,
][] & {
  readonly pixelSize?: number;
  /**
   * each level a range of the indices of its own (a mesh's, `mesh-levels.ts`: `first` and `count`), not every
   * stride-th item of the same ones: an instance is drawn at one of them or not at all, without a grid too
   */
  readonly ranges?: boolean;
  /**
   * with `ranges`: the share of a boundary's distance before it over which an instance is drawn at both levels, a
   * fragment by one of them (a dither, complementary: every pixel once); 0 or none for a switch at the boundary
   */
  readonly fade?: number;
  /**
   * with `ranges`, where another object's levels take over from or hand over to these (a page store's member's stages
   * of two objects): the share of the boundary's distance before it over which both draw (the larger of the two
   * objects'); `fade` where none
   */
  readonly overlap?: number;
  /** how these levels' draws use a band's share (`LodFadeMode`): a dither (the default), none, or their size */
  readonly fadeMode?: LodFadeMode;
  /** where a band's share is taken (`LodFadeBy`): by a copy (the default), by its parts' or its fragments' distance */
  readonly fadeBy?: LodFadeBy;
  /**
   * with `ranges`, of a surface in the vertex arena whose levels are surfaces of their own (a page store's member): per
   * level its surface's page table's base in the arena's table buffer (`segmentIsoTableBase`: by the list's level),
   * each below 2^24 (a float's exact integers); `first` then its triangles' first index from the member's own
   */
  readonly isoBases?: readonly number[];
  /**
   * with `isoBases`, of copies culled on the GPU: the triangles of the largest surface of these levels drawn together
   * with others of its size (`IsoClasses`), 0 for none, `auto` by the object's members (`getIsoClassTriangles`),
   * `DefaultIsoClassTriangles` where not given
   */
  readonly classTriangles?: number | 'auto';
  readonly radius?: number;
  /** the items every `base`-th of a whole's (`getLodLevelsValue`), 1 without */
  readonly base?: number;
  /** the dimension of the items' layout its strides and scales are by (`getDimensionStrides`), none for the chain's own */
  readonly dimension?: number;
  /** what its items cover by level (`LodCover`), none for the items' volume kept */
  readonly cover?: LodCover;
  /** whether the scales are by `cover`: of items of one size; those of several are none of them as large as the largest */
  readonly covering?: boolean;
  /**
   * the size factor its strides are adjusted for (`getLodLevelsValue`): what a member's levels are compared to, not the
   * size factor uniform (a merged units visual's shared values: written by its first segment's update)
   */
  readonly sizeFactor?: number;
  /** the chain's stride step (`LodChain`), 7 where not given */
  readonly strideStep?: number;
  /** the chain's overcover (`LodChain`), 0 where not given */
  readonly overcover?: number;
  /** a ball & stick's balls (`LodChain.balls`), how far, and whether without their sticks (`LodChain.bare`) */
  readonly balls?: number;
  readonly ballsUntil?: number;
  readonly bare?: LodBare;
  /** the pixels across cylinders are drawn at least at (`uLodOffset`) */
  readonly minPixels?: number;
  /** with `ranges`, each member's starts its own (`renderable.ts` `LodLevelsValue.own`) */
  readonly own?: boolean;
};

/**
 * How the levels by size on screen grow (`getLodPixelLevels`): `strideStep` each level's stride over the finer's (7 by
 * default: 1, 7, 49, 343; 10: 1, 10, 100, 1000), `overcover` how far a level's spheres are scaled past keeping the items' volume (0: the volume
 * kept, `stride^(1/3)`, by default; 1: the chain's own scale biases, past it at the coarser levels); between them in the
 * log of the scale
 */
export type LodChain = {
  readonly strideStep?: number;
  readonly overcover?: number;
  /**
   * the levels of a ball & stick's balls in place of the chain's (`getLodBallsLevelsValue`): the finest's growth while
   * it has no sticks (`LodBallsGrowth`; 1 for none)
   */
  readonly balls?: number;
  /** with `balls`: where they and their sticks end, in Å a pixel covers (`LodBallsUntil`) */
  readonly ballsUntil?: number;
  /** with `balls`: the finest level without its sticks */
  readonly bare?: LodBare;
};

/**
 * A ball & stick's finest level without sticks: `true` till they are made, its balls grown; `whole` where it has none
 * (atoms without a bond, one a residue), its balls spacefill's: small ones apart are a loose cloud
 */
export type LodBare = boolean | 'whole';

/** The chain's defaults (`LodChain`) */
export const LodChainDefaults = { strideStep: 7, overcover: 0 } as const;

export { LodNominalRadius, LodPixelPresets, type LodPixelPreset } from '../../gl/lod-pixels.js';

/**
 * Where the level after `level` starts, in Å a pixel covers: where `level`'s nominal spheres (`LodNominalRadius` times
 * the stride's scale) are `pixelSize` pixels across. The preset's stride: the stride adjusted for `sizeFactor` draws
 * spheres the size of those of the preset's stride at size factor 1
 */
export function getLodPixelBoundary(level: LodLevels[0], pixelSize: number, radius = LodNominalRadius) {
  return (2 * radius * Math.pow(Math.max(1, level.stride), 1 / level.scaleBias)) / pixelSize;
}

/**
 * The levels' value (`LodLevelsValue`) of the levels `prop` for `count` items: level `j` draws the items its nested
 * stride takes (`ceil(count / stride)`). `base` above 1: the items every `base`-th of a whole's (`count` times
 * `base`, a coarse read), each level drawn as its stride of the whole is, a level finer than `base` as the first one
 * that is not (its scale; its items all, its stride 1). Its levels' ranges as the whole's: a coarse member merges with
 * whole ones (`getMergeKey` compares the ranges), its own counts, scales and strides by member. `dimension`: the
 * strides and scales by the items' layout (`getDimensionStrides`, `getDimensionScale`), the ranges as without. `cover`,
 * where `covering`: the scales as measured in place of the layout's, times the levels' overcover (of a whole alone, not
 * of a `base`), and the ranges by them: a level of larger items from farther away. The strides then whatever the size
 * factor, whose items are measured as large as they are: small ones' longer strides, for the size of large ones, would
 * be balls of many pixels
 */
export function getLodLevelsValue(
  prop: LodLevels,
  sizeFactor: number,
  count: number,
  pixelSize: number,
  radius: number,
  base = 1,
  dimension?: number,
  cover?: LodCover,
  covering = true,
): LodLevelsValue {
  const pixel = pixelSize > 0;
  const d = dimension === undefined ? undefined : clampDimension(dimension);
  const measured = covering && base <= 1 ? cover : undefined;
  const strideFactor = measured ? 1 : sizeFactor;
  const strides = d === undefined ? getNestedStrides(prop, strideFactor) : getDimensionStrides(prop, strideFactor, d);
  // a level from where the finer level's spheres of the whole (its stride unclamped, its scale and the size factor) are
  // the pixel size across
  base = Math.max(1, base);
  const scales = measured?.getScales(strides, radius * sizeFactor).map((s, i) => s * getLevelOvercover(prop[i]));
  const ranges = pixel ? getLodPixelRanges(prop, strides, sizeFactor, pixelSize, radius, d, scales) : undefined;
  const whole = count * base;
  // the scale of a level finer than `base`: the first not finer's, else the coarsest's
  let coarse = strides.findIndex((s) => s >= base);
  if (coarse < 0) coarse = prop.length - 1;
  const value = prop.map((l, i): LodLevelsValue[0] => {
    const of = Math.max(strides[i], base);
    const stride = Math.max(1, Math.round(of / base));
    const scaleOf = prop[strides[i] >= base ? i : coarse];
    // by a dimension one sphere for the items the level draws one of (its stride of the coarse ones), not the stride
    // asked for; its overcover by that count among the levels' (`getKeptOvercover`)
    const scale = scales
      ? scales[i]
      : d === undefined
        ? Math.pow(Math.min(whole, of), 1 / scaleOf.scaleBias)
        : getKeptOvercover(prop, strides, stride * base) * Math.pow(Math.min(whole, stride * base), 1 / d);
    return [
      ranges ? ranges[i][0] : l.minDistance,
      ranges ? ranges[i][1] : l.maxDistance,
      Math.ceil(count / stride) * 6,
      scale,
      stride,
    ];
  });
  const extra = {
    ...(base > 1 ? { base } : undefined),
    ...(d === undefined ? undefined : { dimension: d }),
    ...(cover ? { cover, covering } : undefined),
    sizeFactor,
  };
  return pixel ? Object.assign(value, { pixelSize, radius }, extra) : Object.assign(value, extra);
}

/**
 * The levels' ranges (Å a pixel covers): level `i` from where its error, the diameter of the finer level's spheres,
 * `2 r sizeFactor s_{i−1}`, `s` the scale of a level of the whole (its stride unclamped by the count: a target's ranges
 * are its layout's, not its size's, so targets of one layout merge) or as measured (`scales`), is the pixel size, never
 * before a finer level's. A level whose start is the next's draws nothing (a stride the size factor made the finer one's)
 */
function getLodPixelRanges(
  prop: LodLevels,
  strides: readonly number[],
  sizeFactor: number,
  pixelSize: number,
  radius: number,
  d: number | undefined,
  scales?: readonly number[],
) {
  const scale = (i: number) =>
    scales
      ? scales[i]
      : d === undefined
        ? Math.pow(strides[i], 1 / prop[i].scaleBias)
        : getKeptOvercover(prop, strides, strides[i]) * Math.pow(strides[i], 1 / d);
  const errors = prop.map((_, i) => (i === 0 ? 0 : 2 * radius * sizeFactor * scale(i - 1)));
  // each level from its own distance: where the finer level's spheres are `pixelSize` across (`error ≤ pixelSize · y`),
  // never before a finer level's; not snapped to shared boundaries, which would hold a finer level up to a boundary's
  // ratio longer, its spheres shrinking well under the pixel size
  const starts = errors.map((e) => e / pixelSize);
  for (let i = 1; i < starts.length; ++i) starts[i] = Math.max(starts[i], starts[i - 1]);
  return starts.map((s, i): [min: number, max: number] => [s, i === starts.length - 1 ? Infinity : starts[i + 1]]);
}

function getAdjustedStride(lodLevel: LodLevels[0], sizeFactor: number) {
  return Math.max(1, Math.round(lodLevel.stride / Math.pow(sizeFactor, lodLevel.scaleBias)));
}

/** Each stride a multiple of the one before (the finer), rounded to one, at least the finer: in place */
function nestStrides(strides: number[]) {
  for (let k = 1; k < strides.length; ++k) {
    const finer = strides[k - 1];
    strides[k] = Math.max(finer, Math.round(strides[k] / finer) * finer);
  }
  return strides;
}

/**
 * The strides of the levels, finest first, adjusted for `sizeFactor` and nested: each a multiple of the one before (the
 * finer), the adjusted stride rounded to one (at least the finer's). Nested levels are subsets of each other, so the
 * items drawn at a level are every stride-th: a coarser level's items a subset of a finer's
 */
export function getNestedStrides(lodLevels: LodLevels, sizeFactor: number) {
  return nestStrides(lodLevels.map((l) => getAdjustedStride(l, sizeFactor)));
}

/** The dimension of a compact layout (a protein, a blob): the levels' own strides are of it */
export const LodCompactDimension = 3;

/** A layout's dimension as the strides take it: 1 (a fiber) to 3 (compact), 3 where not a number */
export function clampDimension(dimension: number) {
  return Number.isFinite(dimension) ? Math.min(LodCompactDimension, Math.max(1, dimension)) : LodCompactDimension;
}

/**
 * The strides of the levels by the dimension `d` of the items' layout, finest first: a level's spacing of the compact
 * layout's (`σ = stride^(1/3)` of its own stride) kept on screen, `k = round((σ / sizeFactor)^d)`, nested as
 * `getNestedStrides`', from level 1 (level 0 every item). A sheet (`d` 2) drops fewer items a level than a compact target: its spheres' discs, scaled by
 * `getDimensionScale`, cover it as the compact target's spheres do (`levels-of-detail.md` §7)
 */
export function getDimensionStrides(lodLevels: LodLevels, sizeFactor: number, d: number) {
  return nestStrides(
    // `σ^d / sizeFactor^d` as `stride^(d/3)`: exact at d 3 (`(100^(1/3) / 2)^3` rounds to 12, not 13)
    // level 0 every item whatever the size factor: the nearest view shows what the size factor sets
    lodLevels.map((l, i) =>
      i === 0
        ? 1
        : Math.max(1, Math.round(Math.pow(Math.max(1, l.stride), d / LodCompactDimension) / Math.pow(sizeFactor, d))),
    ),
  );
}

/**
 * The radius scale of a level of `kept` items to one by the dimension `d` (`getDimensionStrides`): `o · kept^(1/d)`,
 * `o` the level's overcover, its scale bias' excess over the compact layout's (`stride^(1/bias - 1/3)`), so a compact
 * layout's scales are the levels' own (`stride^(1/bias)`) and a layout's density `s^d / k` is `o^d` at any `d`
 */
export function getDimensionScale(level: LodLevels[0], kept: number, d: number) {
  return getLevelOvercover(level) * Math.pow(Math.max(1, kept), 1 / d);
}

/** A level's overcover over the compact layout's: its scale bias' excess, `stride^(1/bias - 1/3)` */
export function getLevelOvercover(level: LodLevels[0]) {
  return Math.pow(Math.max(1, level.stride), 1 / level.scaleBias - 1 / LodCompactDimension);
}

/**
 * The overcover of one sphere for `kept` items by the levels' strides `strides` (`getDimensionStrides`): a level's own
 * where `kept` is its stride, between two levels interpolated in the log of the stride, the finest's or the coarsest's
 * past them. Why: a level drawn at another stride than its own (a coarse read's `base` rounding it, one finer than the
 * base) is as dense as a level of that stride would be, not as its own
 */
export function getKeptOvercover(lodLevels: LodLevels, strides: readonly number[], kept: number) {
  const last = strides.length - 1;
  if (kept <= strides[0]) return getLevelOvercover(lodLevels[0]);
  for (let i = 0; i < last; ++i) {
    const a = strides[i];
    const b = strides[i + 1];
    if (kept > b) continue;
    const oa = getLevelOvercover(lodLevels[i]);
    const ob = getLevelOvercover(lodLevels[i + 1]);
    if (!(b > a)) return ob;
    const t = Math.log(kept / a) / Math.log(b / a);
    return Math.pow(oa, 1 - t) * Math.pow(ob, t);
  }
  return getLevelOvercover(lodLevels[last]);
}

/**
 * Strides growing by 10 (scale biases 1, 3, 2.7, 2.3): levels by size on screen that reach a whole mesoscale scene with
 * four levels, each from its own distance (`getLodPixelRanges`). Nested (each a multiple of
 * the finer), as the size factor's adjustment keeps them (`getNestedStrides`)
 */
const LodPixelChain = [
  [1, 1],
  [10, 3],
  [100, 2.7],
  [1000, 2.3],
] as const;

/** The levels by size on screen at `pixelSize` (`LodPixelChain`), none at 0 */
export function getLodPixelLevels(pixelSize: number, chain?: LodChain): LodLevels {
  if (!(pixelSize > 0)) return [];
  const step = Math.max(2, chain?.strideStep ?? LodChainDefaults.strideStep);
  const overcover = Math.max(0, chain?.overcover ?? LodChainDefaults.overcover);
  return LodPixelChain.map(([ownStride, ownBias], i) => {
    const stride = Math.round(Math.pow(step, i));
    if (stride <= 1) return { minDistance: 0, maxDistance: 0, stride: 1, scaleBias: ownBias };
    // the chain's own level exactly (its bias not through the logs)
    if (stride === ownStride && overcover === 1) return { minDistance: 0, maxDistance: 0, stride, scaleBias: ownBias };
    // the chain's own overcover at this level (`stride^(1/bias - 1/3)`), raised to `overcover`, as a scale bias
    const ownOver = Math.pow(ownStride, 1 / ownBias - 1 / LodCompactDimension);
    const scale = Math.pow(stride, 1 / LodCompactDimension) * Math.pow(ownOver, overcover);
    return { minDistance: 0, maxDistance: 0, stride, scaleBias: Math.log(stride) / Math.log(scale) };
  });
}

/** The number of levels by size on screen at `pixelSize` (`getLodPixelLevels`), 0 at 0 */
export function getLodPixelLevelCount(pixelSize: number) {
  return pixelSize > 0 ? LodPixelChain.length : 0;
}

/** The `lodPixelSize` param: levels of detail by the size of their spheres on screen, none at 0 */
export function getLodPixelSizeParam(defaultValue = 0) {
  return PD.Numeric(
    defaultValue,
    { min: 0, max: 10, step: 0.5 },
    {
      ...BaseGeometry.CullingLodCategory,
      description:
        'If above zero, the levels of detail: the smallest sphere drawn, in CSS pixels (a level of fewer, larger spheres where its spheres are smaller). Zero for none. Of spheres and points alone.',
    },
  );
}

/**
 * How much larger a ball & stick's balls are drawn until its sticks are made, for the same area:
 * `sqrt(1 + sticks / balls)` of their areas, 1.50 to 1.55 of molecules at the default sizes
 */
export const LodBallsGrowth = 1.5;

/**
 * How far a ball & stick's balls and sticks are drawn by default, in Å a pixel covers: within spacefill's finest level at
 * a pixel size of 3 (1.13), so that every atom is a solid sphere at first, not few large ones
 */
export const LodBallsUntil = 0.7;

/** The least width of a ball & stick's sticks on screen by default, in pixels: thin ones show single chains */
export const LodStickMinPixels = 1;

/**
 * The levels at `pixelSize` of `count` balls of a ball & stick (`levels-of-detail.md` §7): the finest every ball until
 * `until` (Å a pixel covers, where its sticks end), the coarser ones spacefill's: its sizes at size factor 1, whatever
 * the balls'. Why: few balls of the small ones' share are a loose cloud, spacefill's touch. Where `until` is within
 * spacefill's finest level, every sphere at spacefill's size after it, in place of spacefill's second level and as far
 * (the raster takes four levels, `MaxSphereRasterLevels`: finer there than spacefill, the far ones its own). `bare`: the
 * finest without its sticks, grown by `growth`, or spacefill's (`LodBare`); `base` above 1 (a coarse read, without sticks): spacefill's at every
 * level
 */
export function getLodBallsLevelsValue(
  count: number,
  pixelSize: number,
  sizeFactor: number,
  radius: number,
  growth: number,
  until: number,
  bare: LodBare,
  base = 1,
  dimension?: number,
): LodLevelsValue {
  const of = getLodLevelsValue(getLodPixelLevels(pixelSize), 1, count, pixelSize, radius, base, dimension);
  const early = until < of[0][1];
  const value = of.map((l, i): LodLevelsValue[0] => {
    // as many items as at spacefill's level, each its size at size factor 1
    const [, , drawn, scale, stride] = i === 1 && early ? of[0] : l;
    const isBalls = i === 0 && base <= 1 && bare !== 'whole';
    return [
      i === 0 ? 0 : i === 1 ? until : Math.max(l[0], until),
      i === 0 ? until : Math.max(l[1], until),
      drawn,
      isBalls ? (bare ? growth : 1) : scale / sizeFactor,
      stride,
    ];
  });
  return Object.assign(value, {
    pixelSize,
    radius,
    sizeFactor,
    balls: growth,
    ballsUntil: until,
    ...(dimension === undefined ? undefined : { dimension: clampDimension(dimension) }),
    ...(bare ? { bare } : undefined),
    ...(base > 1 ? { base } : undefined),
  });
}

/**
 * The one level of the `count` sticks of a ball & stick at `pixelSize`: till `until` (Å a pixel covers), where their
 * balls' finest ends (`getLodBallsLevelsValue`), at least `minPixels` wide; none where drawn at any distance (`until` infinite, `pixelSize` 0)
 */
export function getLodSticksLevelsValue(
  count: number,
  pixelSize: number,
  minPixels: number,
  until: number,
): LodLevelsValue {
  if (!(pixelSize > 0) || until === Infinity) return [];
  return Object.assign([[0, until, count * 6, 1, 1] as unknown as LodLevelsValue[0]], {
    pixelSize,
    minPixels,
  });
}

/**
 * The levels by size on screen at `pixelSize` (none at 0) of `count` items, their strides adjusted for `sizeFactor`:
 * the levels' value (empty without levels). The items keep their order: a level draws every stride-th. `radius`: the
 * sphere radius the pixel boundaries assume (`getLodPixelBoundary`); `base`: the items every `base`-th of a whole's
 * (`getLodLevelsValue`); `dimension`: their layout's, the strides and scales by it (`getDimensionStrides`), compact
 * by default; `cover`: what they cover, the scales by it where `covering`
 */
export function getLodPixelLevelsValue(
  count: number,
  pixelSize: number,
  sizeFactor: number,
  radius = LodNominalRadius,
  base = 1,
  dimension: number = LodCompactDimension,
  chain?: LodChain,
  cover?: LodCover,
  covering = true,
): LodLevelsValue {
  if (chain?.balls && pixelSize > 0) {
    const { balls, ballsUntil = LodBallsUntil, bare, strideStep, overcover } = chain;
    // the chain's options kept, unused: what an update compares its props with
    return Object.assign(
      getLodBallsLevelsValue(count, pixelSize, sizeFactor, radius, balls, ballsUntil, bare ?? false, base, dimension),
      { strideStep, overcover },
    );
  }
  const lodLevels = getLodPixelLevels(pixelSize, chain);
  if (lodLevels.length > 0) {
    const value = getLodLevelsValue(lodLevels, sizeFactor, count, pixelSize, radius, base, dimension, cover, covering);
    const strideStep = chain?.strideStep ?? LodChainDefaults.strideStep;
    const overcover = chain?.overcover ?? LodChainDefaults.overcover;
    // the chain kept with the value: an update compares it (as the pixel size)
    return strideStep === LodChainDefaults.strideStep && overcover === LodChainDefaults.overcover
      ? value
      : Object.assign(value, { strideStep, overcover });
  }
  // none, its base and dimension kept (coarse sites, every `base`-th of a whole): levels on again are of the whole still
  const d = clampDimension(dimension);
  if (base <= 1 && d === LodCompactDimension && !cover) return [];
  return Object.assign([], {
    ...(base > 1 ? { base } : undefined),
    dimension: d,
    ...(cover ? { cover } : undefined),
  });
}
