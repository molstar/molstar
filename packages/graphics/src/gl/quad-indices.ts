/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * Quad items (sphere and cylinder impostors, points: six vertex ids per item, two triangles, no elements) drawn indexed: four
 * vertex shader invocations per item instead of six (indexed quads). Item `i` is the indices
 * `6i + QuadIndexPattern`, ids of the six-vertex quad whose corners the shaders map (0 (-1, 1), 1 (-1, -1), 2 (1, 1),
 * 4 (1, -1)): its triangles are those of the six vertices, so the shaders, the draw counts (6 per item, indices now)
 * and the draw bases stay, and an indexed draw of a range draws what the unindexed draw of it does
 */
export const QuadIndexPattern = [0, 1, 2, 1, 4, 2] as const;

/** Indices per item, as vertex ids per item unindexed */
export const QuadIndicesPerItem = 6;

/**
 * Line items (wide lines: four vertex ids per item, the corners left and right of the start and the end; text: the
 * corners of a glyph, background or tether): two triangles, item `i` the indices `4i + LineIndexPattern`
 */
export const LineIndexPattern = [0, 1, 2, 1, 3, 2] as const;

/** Items drawn by a shared index pattern: `pattern` the indices of an item, of its `verticesPerItem` vertex ids */
export interface ItemIndexPattern {
  /** 'quad', 'line', or another's key (a tube grid's, `getTubeItems`) */
  readonly name: string;
  readonly pattern: readonly number[];
  readonly verticesPerItem: number;
  /**
   * Where its indices are many an item (a tube grid's hundreds, kilobytes): its shared indices are of the items of
   * the largest draw asked for (one geometry's: an object's, a merged one's largest member's), up to a multiple of
   * this, nothing made ahead by doubling
   */
  readonly exactItems?: number;
  /** The items drawn of a geometry at most, its first, whatever its count (`TubeOctahedronItems`: one); none: all */
  readonly geometryItems?: number;
}

/** The indices a geometry of `itemCount` items is drawn with by `items` */
export function getPatternDrawCount(items: ItemIndexPattern, itemCount: number) {
  return Math.min(itemCount, items.geometryItems ?? Infinity) * items.pattern.length;
}

/**
 * Which of an item kind's `count` patterns (its levels of detail, the finest first: patterns of the same vertex ids,
 * `ItemLevelsSchema.itemPatterns`) the levels by the distance are drawn by (a level's draws by its list) where
 * `finest` is the finest drawn: it and the coarser ones, at most as many as the culls' levels (four: of more the two finest, the
 * coarsest and the one halfway between), then the `far` patterns after them, all of them
 */
export function getItemListLevels(count: number, finest: number, far = 0): readonly number[] {
  const first = Math.max(0, Math.min(count - 1, Math.round(finest)));
  const key = (count * 64 + first) * 4 + far;
  let levels = ItemListLevels.get(key);
  if (!levels) {
    const all: number[] = [];
    for (let l = first; l < count; ++l) all.push(l);
    // of more than the culls' levels: the two finest (most of what is near is drawn by them), the coarsest, and the
    // one halfway between
    levels = all.length > 4 ? [first, first + 1, Math.floor((first + count) / 2), count - 1] : all;
    if (far > 0) levels = [...levels, ...Array.from({ length: far }, (_, l) => count + l)];
    ItemListLevels.set(key, levels);
  }
  return levels;
}
const ItemListLevels = new Map<number, readonly number[]>();

export const QuadItems: ItemIndexPattern = { name: 'quad', pattern: QuadIndexPattern, verticesPerItem: 6 };
export const LineItems: ItemIndexPattern = { name: 'line', pattern: LineIndexPattern, verticesPerItem: 4 };

/** The finest grid of a tube item: its segments along and around */
export const TubeLinear = 16;
export const TubeRadial = 32;
/**
 * The vertex ids around more than the finest grid's: the corners of the rectangle of a profile's whole width and
 * height (from the eighth turn, by the quarter), what four around draw whatever the profile (a plank, as a built
 * trace's of four radial segments: an ellipse's own four vertices were a smaller one's)
 */
export const TubeCorners = 4;
/**
 * The first of four vertex ids around more, after the corners': the vertices where a rectangle's sides meet (an eighth
 * turn, by the quarter) with the normal of the side before, what a grid of every second or fourth vertex ends that side
 * with (`getTubeAround`; the finest has a vertex there for either side). Another profile's are the vertices there
 */
export const TubeSideEnds = TubeRadial + TubeCorners;
/** The vertex ids of a ring */
export const TubeRing = TubeSideEnds + 4;
/** The levels of a tube item, the finest first: the segments along and around, each dividing the finest grid's */
export const TubeLevelSegments: readonly (readonly [linear: number, radial: number])[] = [
  [16, 32],
  [8, 16],
  [4, 8],
  [2, 4],
  [1, 2],
];
export const TubeLevels = TubeLevelSegments.length;
/**
 * The far level of a tube, after its grids (`getTubePatterns`, index `TubeLevels`): a strip across the view from every
 * `TubeFarStride`-th point of a chain to the one as many on (or the chain's last), a point's place in its chain in its
 * code (`TubeFarShift`: the index from the chain's first drawn point, by the stride; 3 bits more: the points on to
 * the strip's end, none for no strip). Vertex ids of its own (`TubeFarIds`, after a point's grid's): either end's two
 */
export const TubeFarStride = 4;
export const TubeFarShift = 14;
export const TubeFarIds = 4;
/** The vertex ids of a point's grid, and of a point */
export const TubeGridIds = (TubeLinear + 3) * TubeRing;
/** The vertex ids of a tube's octahedron (`TubeOctahedronItems`): either end of its three axes */
export const TubeOctahedronIds = 6;
export const TubeOctahedronId = TubeGridIds + TubeFarIds;
export const TubeItemIds = TubeOctahedronId + TubeOctahedronIds;
/**
 * The patterns of a tube drawn by the distance (`Tubes.lodLevels`) where `finest` is the finest grid: of the grids
 * and the far level (`getItemListLevels`), `octahedron` the tube's octahedron after them
 */
export function getTubeListLevels(finest: number, octahedron = false): readonly number[] {
  return getItemListLevels(TubeLevels + 1, finest, octahedron ? 1 : 0);
}

/**
 * A round profile's width scale at grid `pattern` (`getTubeListLevels`') against the grid `finest`'s
 * (`levels-of-detail.md` §8): a polygon of `n` around, its vertices on the profile, is as wide on average as the profile
 * times `n sin(π / n) / π` (its perimeter over π's); a coarser one's scaled by the ratio of the finest's to its own. Four
 * around (the corners: the rectangle about the profile) and two (a strip of the whole width) and the far level's strips
 * as they are. Why: a coarser grid's tube is narrower than the one it replaces on average (8 around 1.9 % narrower than
 * 16), the width stepping where the level changes
 */
export function getTubeWidthScale(pattern: number, finest: number) {
  const around = (p: number) => (p < TubeLevels ? TubeLevelSegments[p][1] : 0);
  const mean = (n: number) => (n > 4 ? (n * Math.sin(Math.PI / n)) / Math.PI : 1);
  return around(pattern) > 4 ? mean(around(finest)) / mean(around(pattern)) : 1;
}

/**
 * The level of a tube item for a quality of `linearSegments` along a residue of a built trace: a grid finer than the
 * one nearest to them, a level of a tube costing no vertices or build (8 and more are 16/32, 3 is 8/16, 1 is 2/4)
 */
export function getTubeLevel(linearSegments: number) {
  const coarsest = TubeLevels - 1;
  return Math.max(0, Math.min(coarsest, coarsest - 1 - Math.round(Math.log2(Math.max(1, linearSegments)))));
}

/**
 * The profile around a tube's control point (`Tubes.pointData`), of half the width `w` along the frame's normal and half
 * the height `h` along its binormal: an ellipse; a circle of `h` cut in two halves `w - h` apart (an ellipse where not
 * wider than high); a rectangle (by the quarter of the vertices around: from a side's middle to its corner, then from
 * the corner again, for the next side, towards that side's middle). `TubeProfileTurned` more: turned a quarter, the width along the binormal
 */
export const TubeProfile = { elliptical: 0, rounded: 1, square: 2 } as const;
export const TubeProfileTurned = 4;
/**
 * A point's code more (over the profile's bits): held for its neighbors alone, not drawn (a piece of a chain cut holds
 * the two points beyond each cut, so its end spans are the chain's)
 */
export const TubeHidden = 512;
/**
 * A point's code more: its span's caps are round, not flat: the whole span closes to a pole at its end, as half an
 * ellipsoid (of caps at both ends each half of it). Not at four around (the corners' ids: a plank)
 */
export const TubeRoundCaps = 1024;
/**
 * In a tube point's code: the trace before the point (`TubeStraightStart`) or after it (`TubeStraightEnd`) continued
 * straight, whatever the chain goes on with (a helix drawn along its axis: its ends). Such a point holds, in place of
 * its direction across (it is round), the offset to the trace's point beyond it, from which on the points are
 * `TubeStraightStep` apart; of both, the one before it, the one after it as far the other way. The axis' own end is
 * that step back from the point beyond (the point itself is smoothed): what a chain next to it goes on to
 */
export const TubeStraightStart = 2048;
export const TubeStraightEnd = 4096;
export const TubeStraightStep = 1.5;

/**
 * How far (its cosine's square) the direction across a tube, blended halfway between two points', may be along the
 * curve there: more, a tight turn, and it is turned along with the curve instead (what is left across it snaps around)
 */
export const TubeTightTurn = 0.5;

/**
 * In a tube point's code: its span from `TubeShortShift` of the way from the point before to as far to the next (a
 * nucleotide's), else from halfway
 */
export const TubeShortSpan = 8192;
export const TubeShortShift = 0.3;
/** In a tube point's code: the tube's octahedron, not a point of a chain (`tube-octahedron.ts`) */
export const TubeOctahedron = 1 << 19;
/**
 * In a tube point's code: the point before it (`TubeAxisBefore`) or after it (`TubeAxisAfter`) is the end of a helix
 * drawn along its axis, and it is not: the trace goes on to the axis' end, not halfway to it. By a point's own code,
 * so that a tube without such helices reads no more points
 */
export const TubeAxisBefore = 1 << 20;
export const TubeAxisAfter = 1 << 21;
/** In a tube point's code: the point after it is the last of its own helix along its axis (`TubeStraightEnd`) */
export const TubeEndAfter = 1 << 22;

/** The patterns of a tube item's levels, the finest first; `octahedron`: of a tube with one (its first point) */
export function getTubePatterns(octahedron = false): readonly ItemIndexPattern[] {
  const patterns: ItemIndexPattern[] = [];
  for (const [l, r] of TubeLevelSegments) patterns.push(getTubeItems(TubeLinear, TubeRadial, l, r));
  patterns.push(TubeFarItems);
  if (octahedron) patterns.push(TubeOctahedronItems);
  return patterns;
}

const TubeItemsByName = new Map<string, ItemIndexPattern>();

/**
 * A tube grid's shared indices are of a multiple of as many items (`ItemIndexPattern.exactItems`): of the largest
 * geometry's points, a geometry one draw of any count (members growing a few points at a time make them again once
 * in as many)
 */
const TubeIndexItems = 256;

/**
 * The vertex id around (of a grid of `radial`, `TubeCorners` and the sides' ends after them) of the `b`-th of `r`
 * around, `end`: as the end of the quad from the one before it, a side's end where it is a rectangle's corner
 */
export function getTubeAround(radial: number, r: number, b: number, end = false) {
  if (r === 4) return radial + (b % r);
  const rs = radial / r;
  const quarter = radial / 4;
  const around = (b % r) * rs;
  if (end && rs > 1 && around % quarter === quarter / 2) return radial + TubeCorners + Math.floor(around / quarter);
  return around;
}

/**
 * Tube items (a span of a tube drawn from its control points: `linear + 1` rings of `radial + TubeCorners + 4` vertex
 * ids, id `ring * (radial + TubeCorners + 4) + r`, the shader making the vertex of an id), of `l` segments along and `r`
 * around: the quads of every `linear / l`-th ring and `radial / r`-th vertex around (so a level's vertices are the
 * finest's: the same ids, the same shader, and a ring two spans share is the same at any level), four around the
 * corners' ids, a rectangle's side ended by its own (`getTubeAround`). Outward faces are front faces
 */
export function getTubeItems(linear: number, radial: number, l: number, r: number): ItemIndexPattern {
  const name = `tube-${linear}-${radial}-${l}-${r}`;
  let items = TubeItemsByName.get(name);
  if (!items) {
    const ls = linear / l;
    const rs = radial / r;
    if (!Number.isInteger(ls) || !Number.isInteger(rs) || l < 1 || r < 2)
      throw new Error(`tube items: ${linear}/${radial} not by ${l}/${r}`);
    // the vertices around of a level: every `rs`-th, from the first (two: a strip across the width), but four the
    // corners (`TubeCorners`)
    const ring = radial + TubeCorners + 4;
    const at = (b: number) => getTubeAround(radial, r, b);
    const end = (b: number) => getTubeAround(radial, r, b, true);
    // the rings: a cap's (its middle, or the first ring again), the span's `linear + 1`, a cap's
    const pattern: number[] = [];
    const last = (linear + 2) * ring;
    for (let b = 0; b < r; ++b) {
      const b0 = at(b);
      const b1 = at(b + 1);
      pattern.push(b1, ring + b1, ring + b0);
    }
    for (let a = 0; a < l; ++a) {
      for (let b = 0; b < r; ++b) {
        const v00 = (1 + a * ls) * ring + at(b);
        const v01 = (1 + a * ls) * ring + end(b + 1);
        const v10 = (1 + (a + 1) * ls) * ring + at(b);
        const v11 = (1 + (a + 1) * ls) * ring + end(b + 1);
        pattern.push(v00, v01, v10, v01, v11, v10);
      }
    }
    for (let b = 0; b < r; ++b) {
      const b0 = at(b);
      const b1 = at(b + 1);
      // a cap's triangle starts with its middle (what is flat by a triangle is its first vertex's)
      pattern.push(last + b0, last - ring + b0, last - ring + b1);
    }
    items = {
      name,
      pattern,
      verticesPerItem: (linear + 3) * ring + TubeFarIds + TubeOctahedronIds,
      exactItems: TubeIndexItems,
    };
    TubeItemsByName.set(name, items);
  }
  return items;
}

/** A tube's far level: a point's strip, its two vertex ids at the point and the two at the strip's end */
export const TubeFarItems: ItemIndexPattern = {
  name: 'tube-far',
  pattern: [0, 1, 2, 1, 3, 2].map((i) => TubeGridIds + i),
  verticesPerItem: TubeItemIds,
  exactItems: TubeIndexItems,
};

/** A whole tube's octahedron: of its first point alone (`tube-octahedron.ts`), its vertices +x, -x, +y, -y, +z, -z */
export const TubeOctahedronItems: ItemIndexPattern = {
  name: 'tube-octahedron',
  // outward faces front (an octahedron mesh's own indices, `geo/primitive/octahedron.ts`)
  pattern: [0, 2, 4, 0, 4, 3, 0, 3, 5, 0, 5, 2, 1, 2, 5, 1, 5, 3, 1, 3, 4, 1, 4, 2].map((i) => TubeOctahedronId + i),
  verticesPerItem: TubeItemIds,
  exactItems: 1,
  geometryItems: 1,
};

/**
 * The pattern a tube's draws are counted by (its shader code's): the coarsest grid's, the fewest indices a point, so
 * a merged object's counts and bases stay small (the finest's are thousands a point); a level drawn is its own
 * pattern's indices of as many points
 */
export const TubeCountItems = getTubeItems(
  TubeLinear,
  TubeRadial,
  TubeLevelSegments[TubeLevels - 1][0],
  TubeLevelSegments[TubeLevels - 1][1],
);

/** Items of the first buffer, so that small scenes do not grow it item by item */
const MinItemCount = 1 << 12;

/**
 * A new array of the indices of the first `itemCount` items of `items`: built for an upload and dropped after it, not
 * kept (the buffer holds them; a kept array was as large as the buffer, 59 MB of heap for 2.4 M spheres)
 */
export function createItemIndexArray(itemCount: number, items: ItemIndexPattern): Uint32Array {
  const { pattern, verticesPerItem } = items;
  const perItem = pattern.length;
  const indices = new Uint32Array(itemCount * perItem);
  for (let i = 0, o = 0; i < itemCount; ++i, o += perItem) {
    const v = i * verticesPerItem;
    for (let k = 0; k < perItem; ++k) indices[o + k] = v + pattern[k];
  }
  return indices;
}

/** The indices of the first `itemCount` quads (`createItemIndexArray`) */
export function createQuadIndexArray(itemCount: number): Uint32Array {
  return createItemIndexArray(itemCount, QuadItems);
}

export interface QuadIndexBuffer<B> {
  readonly buffer: B;
  /** Changes when the buffer is replaced (grown): draws recorded with an older one are not current */
  readonly id: number;
  readonly itemCount: number;
}

/**
 * The shared index buffer of a context's items of one pattern (quads, lines): one for all, grown by doubling to the
 * largest range drawn, never per item (the pattern is the same for every item, merged or not)
 */
export interface QuadIndices<B> {
  /** A buffer of at least `itemCount` items (`first + count` of a draw), undefined beyond the buffer limit */
  get(itemCount: number): QuadIndexBuffer<B> | undefined;
  /** The id of the current buffer (0 for none): recorded draws binding another are not current */
  readonly id: number;
  readonly byteCount: number;
  dispose(): void;
}

let nextId = 1;

let quadIndexing = true;
/**
 * Whether render items created from now on draw their quads indexed (default); off for comparisons (benchmarks): they
 * draw them unindexed, as past the buffer limit
 */
export function setQuadIndexing(enabled: boolean) {
  quadIndexing = enabled;
}
export function isQuadIndexing() {
  return quadIndexing;
}

/**
 * Whether items of `items` draw indexed by the shared indices of their pattern: lines always (they have no
 * unindexed form), quads unless turned off (`setQuadIndexing`)
 */
export function isItemIndexing(items: ItemIndexPattern | undefined): items is ItemIndexPattern {
  return !!items && (items.name !== 'quad' || quadIndexing);
}

/** The shared indices of `items` of a context's resources */
export function getItemIndices<B>(
  resources: {
    readonly quadIndices: QuadIndices<B>;
    readonly lineIndices: QuadIndices<B>;
    /** the indices of another pattern (a tube grid's), made at its first use */
    readonly patternIndices?: (items: ItemIndexPattern) => QuadIndices<B>;
  },
  items: ItemIndexPattern,
): QuadIndices<B> {
  if (items.name === 'line') return resources.lineIndices;
  if (items.name !== 'quad' && resources.patternIndices) return resources.patternIndices(items);
  return resources.quadIndices;
}

/**
 * Which of `patterns` (an item kind's levels, the finest first) list `j` of an object's draws is drawn by, `finest`
 * the finest drawn (`ItemLevelsSchema.itemLevel`): `leveled` (levels by the distance) the list's own
 * (`getItemListLevels`), else `finest`'s. `itemCount`: the items of the largest draw (one geometry's: an object's, a merged
 * one's largest member's); a pattern whose indices of as many no buffer holds gives way to the next
 * coarser one that does. One place: what lays out a list's records and what binds its indices agree by it
 */
export function getItemListPattern(
  limits: Parameters<typeof getMaxItemCount>[0],
  patterns: readonly ItemIndexPattern[],
  finest: number,
  leveled: boolean,
  j: number,
  itemCount: number,
) {
  const first = Math.max(0, Math.min(patterns.length - 1, Math.round(finest)));
  // a geometry's octahedron after the patterns of all its items: never in their place near
  let count = patterns.length;
  while (count > 1 && patterns[count - 1].geometryItems !== undefined) count -= 1;
  const lists = leveled ? getItemListLevels(count, Math.min(first, count - 1), patterns.length - count) : undefined;
  let drawn = lists ? lists[Math.min(j, lists.length - 1)] : first;
  while (drawn < count - 1 && itemCount > getMaxItemCount(limits, patterns[drawn])) drawn += 1;
  return drawn;
}

/**
 * The list of an object's `levels` its ghost is drawn by (`Renderer.renderClipGhost`), but for copies at a far level
 * (`getGhostLevels`): the coarsest, of `patterns` the last of all a geometry's items (its octahedron is not its shape near)
 */
export function getGhostLevel(patterns: readonly ItemIndexPattern[] | undefined, levels: number) {
  let level = levels - 1;
  for (let i = (patterns?.length ?? 0) - 1; level > 0 && i > 0 && patterns![i].geometryItems !== undefined; --i)
    level--;
  return level;
}

/** The most items of `items` a draw of the shared indices reaches (`GraphicsLimits`) */
export function getMaxItemCount(
  limits: { readonly maxQuadItemCount: number; readonly maxLineItemCount: number },
  items: ItemIndexPattern,
) {
  if (items.name === 'line') return limits.maxLineItemCount;
  if (items.geometryItems !== undefined) return Infinity;
  // by the bytes a buffer holds (`getMaxQuadItemCount`: the quads' six indices an item)
  if (items.exactItems) return Math.floor((limits.maxQuadItemCount * QuadIndexPattern.length) / items.pattern.length);
  return limits.maxQuadItemCount;
}

/** The most items of `items` a buffer of `maxBytes` holds (`GraphicsLimits.maxQuadItemCount`, `maxLineItemCount`) */
export function getMaxQuadItemCount(maxBytes: number, items: ItemIndexPattern = QuadItems) {
  return Math.floor(maxBytes / (items.pattern.length * 4));
}

/**
 * `create` makes a buffer of the indices given, `release` drops one (deferred while recorded work may use it);
 * `maxBytes` the largest buffer the backend makes; `items` the pattern (quads by default)
 */
export function createQuadIndices<B>(
  create: (indices: Uint32Array) => B,
  release: (buffer: B) => void,
  maxBytes: number,
  items: ItemIndexPattern = QuadItems,
): QuadIndices<B> {
  const maxItemCount = getMaxQuadItemCount(maxBytes, items);
  const bytesPerItem = items.pattern.length * 4;
  let current: QuadIndexBuffer<B> | undefined;

  return {
    get(itemCount) {
      if (itemCount > maxItemCount) return undefined;
      if (current && current.itemCount >= itemCount) return current;
      // of many indices an item: the items asked for (known before they are drawn), nothing made ahead
      const grown = items.exactItems
        ? Math.ceil(itemCount / items.exactItems) * items.exactItems
        : Math.max(itemCount, MinItemCount, current ? current.itemCount * 2 : 0);
      const next = Math.min(grown, maxItemCount);
      // made before the old one is released: a failed allocation (a RangeError growing to gigabytes) keeps `current`
      const grownCurrent = { buffer: create(createItemIndexArray(next, items)), id: nextId++, itemCount: next };
      if (current) release(current.buffer);
      current = grownCurrent;
      return current;
    },
    get id() {
      return current ? current.id : 0;
    },
    get byteCount() {
      return current ? current.itemCount * bytesPerItem : 0;
    },
    dispose() {
      if (current) release(current.buffer);
      current = undefined;
    },
  };
}
