/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createTubeMesh } from '../../../geo/geometry/tubes/tube-mesh.js';
import { Mesh } from '../../../geo/geometry/mesh/mesh.js';
import { DefaultMeshLodLevels, type MeshLodLevel, setMeshLodLevels } from '../../../geo/geometry/mesh/mesh-levels.js';
import { SortedArray } from '@molstar/core/data/int';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util';
import { lerp } from '@molstar/core/math/interpolate';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry';
import { type Structure, StructureElement, type Unit } from '@molstar/model/model/structure';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Tubes, TubeStride } from '@molstar/graphics/geo/geometry/tubes/tubes';
import { writeTubeOctahedron } from '@molstar/graphics/geo/geometry/tubes/tube-octahedron';
import { calculateInvariantBoundingSphere } from '@molstar/graphics/gl/renderable/util';
import {
  TubeAxisAfter,
  TubeAxisBefore,
  TubeEndAfter,
  TubeHidden,
  TubeFarShift,
  TubeFarStride,
  TubeRoundCaps,
  TubeShortSpan,
  TubeStraightEnd,
  TubeStraightStart,
  TubeLevelSegments,
  TubeLevels,
  getTubeLevel,
  getTubeListLevels,
  getTubeWidthScale,
  TubeProfile,
  TubeProfileTurned,
} from '@molstar/graphics/gl/quad-indices';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import type { VisualContext } from '../../visual.js';
import { getQualityProps, type VisualUpdateState } from '../../util.js';
import { UnitsTubesParams, UnitsTubesVisual, type UnitsVisual } from '../units-visual.js';
import type { StructureGroup } from './util/common.js';
import { eachPolymerElement, getPolymerElementLoci, OverhangFactor, PolymerLocationIterator } from './util/polymer.js';
import {
  getPolymerFrameShift,
  getPolymerFrameTension,
  getPolymerTraceFrames,
  PolymerFrameCap,
  PolymerFrameClosure,
  PolymerFrameKind,
  type PolymerTraceFrames,
} from '@molstar/model/props/computed/polymer-trace/frames';
import {
  createPolymerTraceSphere,
  getPolymerTraceError,
  type PolymerTraceMeshProps,
  PolymerTraceMeshParams,
} from './polymer-trace-mesh.js';

// A polymer's trace drawn from its control points: a residue a control point (its unit's frames, `frames.ts`, with
// the profile and sizes of what it is of), the surface made in the vertex stage (a spline through the points, the
// profile swept along it), so it has no vertices of its own and a level of detail is a coarser grid of the same items
// (`Tubes`), chosen without a build: the finest by the quality, and from it on by the distance, an instance
// of a unit at one level (`lodTolerance`), or the finest for all. Its groups are the unit's polymer elements. Sizes are mixed between neighbors of a
// kind; where the kind changes a span is closed by a cap, a sheet's last an arrow.

export const PolymerTraceTubeParams = {
  ...UnitsTubesParams,
  sizeFactor: PD.Numeric(0.2, { min: 0, max: 10, step: 0.01 }),
  aspectRatio: PD.Numeric(5, { min: 0.1, max: 10, step: 0.1 }),
  arrowFactor: PD.Numeric(1.5, { min: 0, max: 3, step: 0.1 }, { description: 'Size factor for sheet arrows' }),
  tubularHelices: PolymerTraceMeshParams.tubularHelices,
  roundCap: PolymerTraceMeshParams.roundCap,
  helixProfile: PD.Select('elliptical', PD.arrayToOptions(['elliptical', 'rounded', 'square'] as const)),
  nucleicProfile: PD.Select('square', PD.arrayToOptions(['elliptical', 'rounded', 'square'] as const)),
  /**
   * the finest grid drawn with a custom quality (0 the finest, `TubeLevelSegments`; after the grids the far level's
   * strips; else by the quality's segments, `getTubeFinestLevel`): the one drawn, or with levels by the distance the
   * first of them
   */
  tubeLevel: PD.Numeric(
    0,
    { min: 0, max: TubeLevels, step: 1 },
    {
      ...BaseGeometry.CustomQualityParamInfo,
      description: `The finest grid drawn: 0 is 16 along a residue, 32 around; ${TubeLevels} the strips drawn far away.`,
    },
  ),
  linearSegments: PolymerTraceMeshParams.linearSegments,
  lodTolerance: PolymerTraceMeshParams.lodTolerance,
  lodFade: PolymerTraceMeshParams.lodFade,
};
export type PolymerTraceTubeParams = typeof PolymerTraceTubeParams;

/**
 * The finest grid drawn: `tubeLevel` with a custom quality, else by the quality's segments along a residue,
 * finer than a built trace's (`getTubeLevel`: medium and up 16/32, low 8/16, the lowest 2/4)
 */
export function getTubeFinestLevel(props: PD.Values<PolymerTraceTubeParams>) {
  return props.quality === 'custom' ? props.tubeLevel : getTubeLevel(props.linearSegments);
}

/**
 * How far (Å) a far level's strip is off the trace: a chord of `TubeFarStride` residues (a helix's turn: its radius;
 * a strand's or a coil's less), and a profile's width
 */
const TubeFarError = 5;

/**
 * How far (Å) the grids drawn by the distance after the finest are off the trace at most (`getTubeListLevels`),
 * ascending: the built trace's of their segments
 */
function getTubeLevelErrors(props: PD.Values<PolymerTraceTubeParams>) {
  const errors: number[] = [];
  const levels = getTubeListLevels(getTubeFinestLevel(props));
  for (let j = 1; j < levels.length; ++j) {
    // the far level's: a strip in place of its points' curve and profiles
    const error =
      levels[j] >= TubeLevels
        ? TubeFarError
        : getPolymerTraceError(
            props as unknown as PolymerTraceMeshProps,
            TubeLevelSegments[levels[j]][0],
            TubeLevelSegments[levels[j]][1],
          );
    errors.push(Math.max(error, errors[j - 2] ?? 0));
  }
  return errors;
}

/** The width scales of the grids drawn by the distance (`getTubeListLevels`, `getTubeWidthScale`), the finest's 1 */
function getTubeLevelScales(props: PD.Values<PolymerTraceTubeParams>) {
  const levels = getTubeListLevels(getTubeFinestLevel(props));
  return levels.map((p) => getTubeWidthScale(p, levels[0]));
}

/**
 * A chain of more points than a piece and a half is made in pieces (a merged visual's members), of `TubePiecePoints`
 * each: a piece small against the view of a long chain, many times the points held beyond its cuts
 */
export const TubePiecePoints = 256;
const TubePieceMinPoints = 1.5 * TubePiecePoints;
/** The points a piece holds beyond each of its cuts, for its end spans (not drawn, `TubeHidden`) */
const TubePieceOverlap = 2;

function getPolymerTraceTubePieces(unit: Unit, structure: Structure, props: PD.Values<PolymerTraceTubeParams>) {
  const count = getTracePointCount(getPolymerTraceFrames(unit, structure, props.tubularHelices));
  return count > TubePieceMinPoints ? Math.ceil(count / TubePiecePoints) : 1;
}

type TracePoints = Pick<PolymerTraceFrames, 'count' | 'before' | 'after' | 'cuts'>;

/**
 * The order `frames`' points are drawn in, a point's index each, or of one held for its neighbors alone `~index`:
 * a tube's neighbors are the points next to it in its data, so where a cyclic polymer closes its first two points
 * follow its last again, and its last two come before its first; where a unit cuts a chain the two beyond are there.
 * `undefined`: the points as they are
 */
function getTraceOrder(frames: TracePoints): Int32Array | undefined {
  const { before, after, count, cuts = [] } = frames;
  let first = before.indexOf(PolymerFrameClosure);
  if ((first < 0 || first >= count) && cuts.length === 0) return;
  const order: number[] = [];
  // the point after `i`, or before it: beyond a cut there the nearer held one
  const getNext = (i: number, isAfter: boolean) => {
    const cut = cuts.findIndex((d) => d.point === i && d.isAfter === isAfter);
    return cut >= 0 ? count + cut * 2 : isAfter ? i + 1 : i - 1;
  };
  let c = 0;
  for (let i = 0, last = -1; i < count; ++i) {
    if (cuts[c]?.point === i && !cuts[c].isAfter) {
      order.push(~(count + c * 2 + 1), ~(count + c * 2));
      c += 1;
    }
    if (before[i] === PolymerFrameClosure) {
      first = i;
      last = after.indexOf(PolymerFrameClosure, i);
      if (before[last] > 0) order.push(~getNext(last, false));
      order.push(~last);
    }
    order.push(i);
    if (after[i] === PolymerFrameClosure) {
      order.push(~first);
      if (after[first] > 0) order.push(~getNext(first, true));
    }
    if (cuts[c]?.point === i) {
      order.push(~(count + c * 2), ~(count + c * 2 + 1));
      c += 1;
    }
  }
  return Int32Array.from(order);
}

/** The points `frames` are drawn by, those held for a cyclic polymer's ends and beyond cuts among them */
export function getTracePointCount(frames: TracePoints) {
  return getTraceOrder(frames)?.length ?? frames.count;
}

const point = Vec3();

/** Whether the directions of points `a` and `b` are more than a right angle apart */
function isTurned(directions: Float32Array, a: number, b: number) {
  let d = 0;
  for (let j = 0; j < 3; ++j) d += directions[a * 3 + j] * directions[b * 3 + j];
  return d < 0;
}

/** The points of its chain on a side of point `i`, up to 2, by `counts` (`PolymerTraceFrames.before`, `after`) */
function getPointsNext(counts: Uint8Array, i: number, neighbor: number) {
  return counts[i] !== PolymerFrameClosure ? counts[i] : neighbor >= 0 && counts[neighbor] > 0 ? 2 : 1;
}

/** Whether point `i` is a tubular helix's first or last, with its point beyond (none of a polymer of one residue) */
function isTubeEnd(frames: PolymerTraceFrames, i: number) {
  const { beyond, kinds, caps } = frames;
  if (!beyond || kinds[i] !== PolymerFrameKind.HelixTube) return false;
  if ((caps[i] & (PolymerFrameCap.start | PolymerFrameCap.end)) === 0) return false;
  return beyond[i * 3] !== 0 || beyond[i * 3 + 1] !== 0 || beyond[i * 3 + 2] !== 0;
}

/**
 * The control points `from` to `to` of `frames` (in the order drawn, `order`: `getTraceOrder`) into `data` from point `offset` on (`TubeStride` floats each): a
 * point's position, group (its index in the frames, or `group`: one for all, or a point's by its index), direction across, half width and height and
 * profile by what it is of (`getSize(i)` its size), its chain neighbors and caps, hidden outside `first` to `end`
 * (held for its neighbors); the points drawn added to `center`. Returns how far the surface reaches from its points'
 * curve at most
 */
function writeTracePoints(
  data: Float32Array,
  offset: number,
  frames: PolymerTraceFrames,
  order: Int32Array | undefined,
  from: number,
  to: number,
  first: number,
  end: number,
  props: Pick<
    PD.Values<PolymerTraceTubeParams>,
    'sizeFactor' | 'aspectRatio' | 'arrowFactor' | 'helixProfile' | 'nucleicProfile'
  > & { roundCap?: boolean },
  center: Vec3,
  getSize: (i: number) => number,
  group: number | ((i: number) => number) = -1,
) {
  const { sizeFactor, aspectRatio, arrowFactor, helixProfile, nucleicProfile, roundCap } = props;
  const { positions, directions, beyond, kinds, caps, before, after, cuts } = frames;
  const words = new Int32Array(data.buffer, data.byteOffset, data.length);
  let count = 0;
  let reach = 0;
  const total = order?.length ?? frames.count;
  const at = (k: number) => (order ? (order[k] < 0 ? ~order[k] : order[k]) : k);
  const isHeld = (k: number) => !!order && order[k] < 0;
  // a point's index from its chain's first one drawn here (a piece's first: the piece before ends its strip there)
  let chainIndex = 0;
  // the last point a far strip ends at: the first held beyond the points drawn
  const farLast = Math.min(to - 1, end);
  for (let k = from; k < to; ++k) {
    const o = (offset + count) * TubeStride;
    const i = at(k);
    const held = isHeld(k);
    // the points next to it, as drawn (of the outermost held one maybe another chain's: nothing reads what it says)
    const p = before[i] >= 1 && k > 0 ? at(k - 1) : -1;
    const n = after[i] >= 1 && k + 1 < total ? at(k + 1) : -1;
    chainIndex = before[i] === 0 || k === first || (k > 0 && isHeld(k - 1)) ? 0 : chainIndex + 1;
    let farAhead = 0;
    while (farAhead < TubeFarStride && after[at(k + farAhead)] >= 1 && k + farAhead < farLast && !isHeld(k + farAhead))
      farAhead += 1;
    data[o] = positions[i * 3];
    data[o + 1] = positions[i * 3 + 1];
    data[o + 2] = positions[i * 3 + 2];
    // an integer (the group)
    const own = i < frames.count ? i : cuts![(i - frames.count) >> 1].point;
    words[o + 3] = typeof group === 'function' ? group(own) : group < 0 ? own : group;
    // of a tubular helix's first and last point the offset to its point beyond, it goes on straight there
    const straight = isTubeEnd(frames, i);
    const across = straight ? beyond! : directions;
    // (a cyclic polymer's first again after its last: the profile the same turned half around, of the last's side)
    const side = !straight && held && p >= 0 && !isHeld(k - 1) && isTurned(directions, p, i) ? -1 : 1;
    data[o + 4] = side * across[i * 3];
    data[o + 5] = side * across[i * 3 + 1];
    data[o + 6] = side * across[i * 3 + 2];
    // half the width along the direction, half the height across: the built trace's by what the point is of
    const size = getSize(i) * sizeFactor;
    const kind = kinds[i];
    let w = size;
    let h = size;
    let profile: number = TubeProfile.elliptical;
    if (kind === PolymerFrameKind.Helix) {
      w = size * aspectRatio;
      profile = TubeProfile[helixProfile];
    } else if (kind === PolymerFrameKind.HelixTube) {
      // round, along the helix's axis
      w = h = size * aspectRatio * 1.5;
    } else if (kind === PolymerFrameKind.Sheet) {
      w = size * aspectRatio;
      profile = TubeProfile.square;
    } else if (kind === PolymerFrameKind.Nucleic) {
      // wide across the direction
      w = size * aspectRatio;
      profile = TubeProfile[nucleicProfile] + TubeProfileTurned;
    } else if (kind === PolymerFrameKind.Coarse) {
      w = h = (size * aspectRatio) / 2;
    }
    data[o + 7] = w;
    data[o + 8] = h;
    // an arrow is closed at both ends: its start is wider than the ring before it
    const arrow = (caps[i] & PolymerFrameCap.arrow) !== 0 && arrowFactor > 0;
    const startCap = arrow || (caps[i] & PolymerFrameCap.start) !== 0;
    // and so is the span before it: its end ring is not the arrow's first (an open end is no solid's: its inside
    // would be capped as cut, `solidInterior`)
    const beforeArrow = arrowFactor > 0 && n >= 0 && (caps[n] & PolymerFrameCap.arrow) !== 0;
    const endCap = arrow || beforeArrow || (caps[i] & PolymerFrameCap.end) !== 0;
    const hidden = held || k < first || k >= end;
    const tube = kind === PolymerFrameKind.HelixTube;
    data[o + 9] =
      getPointsNext(before, i, p) |
      (getPointsNext(after, i, n) << 2) |
      (startCap ? 16 : 0) |
      (endCap ? 32 : 0) |
      (profile << 6) |
      (hidden ? TubeHidden : 0) |
      // a tubular helix's ends
      (roundCap && kind === PolymerFrameKind.HelixTube ? TubeRoundCaps : 0) |
      // straight along its axis beyond its first and last point, whatever the chain goes on with (as the built
      // trace: the iterator's points of a helix's first and last residues)
      (straight && startCap ? TubeStraightStart : 0) |
      (straight && endCap ? TubeStraightEnd : 0) |
      // and what is next to it on to its axis
      (!tube && p >= 0 && isTubeEnd(frames, p) ? TubeAxisBefore : 0) |
      (!tube && n >= 0 && isTubeEnd(frames, n) ? TubeAxisAfter : 0) |
      (tube && !endCap && n >= 0 && isTubeEnd(frames, n) ? TubeEndAfter : 0) |
      // a nucleotide's span from nearer the one before (the built trace's shift)
      (kind === PolymerFrameKind.Nucleic ? TubeShortSpan : 0) |
      // its place in the chain, for the far level's strips
      ((chainIndex % TubeFarStride) << TubeFarShift) |
      (farAhead << (TubeFarShift + 2));
    if (k >= first && k < end) Vec3.add(center, center, Vec3.set(point, data[o], data[o + 1], data[o + 2]));
    // a chain ends as far past its point as the trace's own size says, a tubular helix is wider than that
    data[o + 10] = arrow ? arrowFactor : tube ? -OverhangFactor * size : 0;
    data[o + 11] = getPolymerFrameTension(kind);
    // (up to a cap its own profile, the size on to the neighbor's)
    let widest = size;
    if (startCap && p >= 0) widest = Math.max(widest, getSize(p) * sizeFactor);
    if (endCap && n >= 0) widest = Math.max(widest, getSize(n) * sizeFactor);
    // to a profile's corner, an arrow's the widest, and past a chain's end
    const corner = size > 0 ? (Math.hypot(arrow ? w * Math.max(1, arrowFactor) : w, h) * widest) / size : 0;
    const past = !held && (before[i] === 0 || after[i] === 0) ? OverhangFactor * (tube ? size : h) : 0;
    reach = Math.max(reach, Math.hypot(corner, past));
    count += 1;
  }
  return reach;
}

/**
 * The traces of all of `structure`'s units as one tube (a particle target's: drawn at its copies, a copy at the level
 * of its distance), every point of `size`, its group its element's index in the structure (its units' elements one
 * after the other: what a pick on a copy names, as a target's spheres and surfaces do); none where it has no polymer
 */
export function createStructurePolymerTraceTube(
  structure: Structure,
  size: number,
  props: PD.Values<PolymerTraceTubeParams>,
  tubes?: Tubes,
  farStart?: (reach: number) => number,
) {
  const frames = structure.units.map((unit) => getPolymerTraceFrames(unit, structure, props.tubularHelices));
  const groups: ((i: number) => number)[] = [];
  let offset = 0;
  for (const unit of structure.units) {
    const { elements, polymerElements } = unit;
    const first = offset;
    groups.push((i) => first + SortedArray.indexOf(elements, polymerElements[i]));
    offset += elements.length;
  }
  return createFramesPolymerTraceTube(frames, size, props, tubes, groups, farStart);
}

/**
 * `frames` (their chains' ends in them: each drawn as it is) as one tube, every point of `size`, its group its index
 * in them all or by `groups` (a frames' points' own); none without points. Nothing of a structure: frames kept apart
 * from one (a particle target's sites') are drawn by it. Never in pieces, of any count of points: a copy of a
 * particle target is small in a view (its pieces culled or at levels apart to no gain), a piece holds the target's
 * instances again, and a page store's member is one geometry. With `farStart` (Å a pixel covers, by how far the tube
 * reaches from its middle) its octahedron the first point and, with levels, the coarsest of them from there on
 */
export function createFramesPolymerTraceTube(
  frames: readonly PolymerTraceFrames[],
  size: number,
  props: PD.Values<PolymerTraceTubeParams>,
  tubes?: Tubes,
  groups?: readonly ((i: number) => number)[],
  farStart?: (reach: number) => number,
) {
  let total = 0;
  const orders = frames.map(getTraceOrder);
  for (let k = 0; k < frames.length; ++k) total += orders[k]?.length ?? frames[k].count;
  if (total === 0) return Tubes.createEmpty(tubes);
  const lead = farStart ? 1 : 0;
  const data = new Float32Array((total + lead) * TubeStride);
  const center = Vec3();
  let extent = 0;
  // the frames' points one after the other: `g` a frames' first, `o` where they are drawn
  let g = 0;
  let o = 0;
  for (let k = 0; k < frames.length; ++k) {
    const f = frames[k];
    const first0 = g;
    const group = groups?.[k] ?? ((i: number) => first0 + i);
    const order = orders[k];
    const n = order?.length ?? f.count;
    if (n > 0)
      extent = Math.max(
        extent,
        writeTracePoints(data, lead + o, f, order, 0, n, 0, n, props, center, () => size, group),
      );
    g += f.count;
    o += n;
  }
  const { center: middle, radius } = calculateInvariantBoundingSphere(
    data.subarray(lead * TubeStride),
    total,
    1,
    TubeStride,
  );
  let reach = radius + extent;
  let start: number | undefined;
  if (farStart) {
    start = farStart(reach);
    const words = new Int32Array(data.buffer, data.byteOffset, data.length);
    const octahedron = writeTubeOctahedron(data, total, TubeStride, words[TubeStride + 3], start);
    reach = Math.max(reach, Vec3.distance(middle, octahedron.center) + octahedron.reach);
  }
  const tube = Tubes.create(data, total + lead, tubes, !!farStart);
  tube.setBoundingSphere(Sphere3D.create(middle, reach));
  return Tubes.setLevels(
    tube,
    getTubeLevelErrors(props),
    props.lodTolerance,
    props.lodFade,
    getTubeLevelScales(props),
    start,
  );
}

/** A grid a tube's surface in a mesh is made at (`getTubeMeshGrids`) */
export interface TubeMeshGrid {
  /** the tube's grid (`TubeLevelSegments`) */
  readonly level: number;
  /** how far (Å) it is off the trace at most, no less than a finer one's; 0 for the finest */
  readonly error: number;
  /** two around: a strip back to back (`MeshLodLevel.flat`) */
  readonly flat: boolean;
}

/**
 * The grids the surface of a tube of `props` is made at in a mesh, finer first: from one coarser than the tube's finest
 * (a tube's grid costs no vertices, a mesh's does: the built trace's quality, `getTubeLevel`), and with `lodTolerance`
 * those after it (`DefaultMeshLodLevels` at most, no far level)
 */
export function getTubeMeshGrids(props: PD.Values<PolymerTraceTubeParams>): TubeMeshGrid[] {
  const first = Math.min(getTubeFinestLevel(props) + 1, TubeLevels - 1);
  const grids: TubeMeshGrid[] = [{ level: first, error: 0, flat: false }];
  if (!(props.lodTolerance > 0)) return grids;
  for (let level = first + 1; level < TubeLevels && grids.length < DefaultMeshLodLevels; ++level) {
    const [linear, radial] = TubeLevelSegments[level];
    const error = getPolymerTraceError(props as unknown as PolymerTraceMeshProps, linear, radial);
    grids.push({ level, error: Math.max(error, grids[grids.length - 1].error), flat: radial === 2 });
  }
  return grids;
}

/**
 * The surface of `tubes` (a tube of `props`) as a mesh, for a backend that draws no tubes: what the vertex stage makes
 * of its points (`createTubeMesh`), at the grids of `getTubeMeshGrids` as the mesh's levels (`setMeshLodLevels`). Its
 * groups are the points'. With `from`: those of its grids from that one on alone, it standing for the finer ones, and
 * with `to` none from that one on, the last before it drawn on: the same ranges as with all of them
 */
export function createPolymerTraceTubeMesh(
  tubes: Tubes,
  props: PD.Values<PolymerTraceTubeParams>,
  mesh?: Mesh,
  from = 0,
  to = Infinity,
) {
  const data = tubes.pointData.ref.value.array;
  const at = ({ level }: TubeMeshGrid, existing?: Mesh) => {
    const m = createTubeMesh(data, tubes.pointCount, level);
    return Mesh.create(m.vertices, m.indices, m.normals, m.groups, m.vertexCount, m.triangleCount, existing);
  };
  const grids = getTubeMeshGrids(props);
  const first = Math.min(from, grids.length - 1);
  const finest = at(grids[first], mesh);
  finest.setBoundingSphere(tubes.boundingSphere);
  const coarser = grids.slice(first + 1).map(
    (grid, i): MeshLodLevel => ({
      mesh: first + 1 + i < to ? at(grid) : undefined,
      error: grid.error,
      flat: grid.flat,
    }),
  );
  return setMeshLodLevels(
    finest,
    coarser,
    props.lodTolerance > 0 ? props.lodTolerance : undefined,
    props.lodFade,
    grids.slice(1, first + 1).map((grid) => grid.error),
    grids[first].flat,
  );
}

/**
 * `props` with the finest grid the visual of a structure draws as a custom quality's: at automatic quality and with
 * levels by the distance a medium structure's, whatever the size. Why: a finer grid costs no build and no memory, and is
 * drawn up close alone (the built trace's likewise, `UnitsMeshLevels.refine`)
 */
function withFinestLevel(props: PD.Values<PolymerTraceTubeParams>): PD.Values<PolymerTraceTubeParams> {
  if (props.quality !== 'auto' || !(props.lodTolerance > 0)) return props;
  const level = getTubeLevel(getQualityProps({ quality: 'medium' }).linearSegments);
  return level < getTubeFinestLevel(props) ? { ...props, quality: 'custom', tubeLevel: level } : props;
}

export function createPolymerTraceTube(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  given: PD.Values<PolymerTraceTubeParams>,
  tubes?: Tubes,
  _finest?: number,
  piece?: number,
) {
  // the vertex stage that makes the surface is WebGPU's
  if (ctx.graphics && ctx.graphics.capabilities.backend !== 'webgpu') return Tubes.createEmpty(tubes);

  const props = withFinestLevel(given);
  const frames = getPolymerTraceFrames(unit, structure, props.tubularHelices);
  if (frames.count === 0) return Tubes.createEmpty(tubes);
  const order = getTraceOrder(frames);
  const total = order?.length ?? frames.count;
  // a piece: its points and those beyond its cuts (held for its end spans, not drawn)
  const first = piece === undefined ? 0 : piece * TubePiecePoints;
  const end = piece === undefined ? total : Math.min(total, first + TubePiecePoints);
  const from = Math.max(0, first - TubePieceOverlap);
  const to = Math.min(total, end + TubePieceOverlap);
  if (to <= from) return Tubes.createEmpty(tubes);
  const data = new Float32Array((to - from) * TubeStride);
  const location = StructureElement.Location.create(structure, unit);
  const center = Vec3();
  const getSize = (i: number) => {
    // (beyond a cut the chain's own, as the built trace's)
    location.element = i < frames.count ? unit.polymerElements[i] : frames.cuts![(i - frames.count) >> 1].element;
    return theme.size.size(location);
  };
  const extent = writeTracePoints(data, 0, frames, order, from, to, first, end, props, center, getSize);
  const count = to - from;

  const tube = Tubes.create(data, count, tubes);
  if (piece === undefined) {
    // the built trace's: a camera fitted to it, and layers handing over by it, alike
    const { sphere, include } = createPolymerTraceSphere(unit, props);
    const { positions, before, after, kinds, cuts = [] } = frames;
    for (let i = 0; i < frames.count; ++i) {
      include(Vec3.fromArray(point, positions, i * 3), getSize(i), before[i] === 0 || after[i] === 0);
    }
    for (let c = 0; c < cuts.length; ++c) {
      const { point: i, isAfter, end: cutEnd } = cuts[c];
      const shift = getPolymerFrameShift(kinds[i]);
      include(cutEnd, lerp(getSize(i), getSize(frames.count + c * 2), isAfter ? shift : 1 - shift), false);
    }
    tube.setBoundingSphere(sphere);
  } else {
    // a piece's: about its own points' middle, to the points beyond its cuts (its end spans reach halfway to them)
    Vec3.scale(center, center, 1 / (end - first));
    let radiusSq = 0;
    const near = Math.max(from, first - 1);
    for (let i = near, il = Math.min(to, end + 1); i < il; ++i) {
      const o = (i - from) * TubeStride;
      radiusSq = Math.max(radiusSq, Vec3.squaredDistance(center, Vec3.set(point, data[o], data[o + 1], data[o + 2])));
    }
    tube.setBoundingSphere(Sphere3D.create(center, Math.sqrt(radiusSq) + extent));
  }
  return Tubes.setLevels(tube, getTubeLevelErrors(props), props.lodTolerance, props.lodFade, getTubeLevelScales(props));
}

export function PolymerTraceTubeVisual(materialId: number): UnitsVisual<PolymerTraceTubeParams> {
  return UnitsTubesVisual<PolymerTraceTubeParams>(
    {
      defaultProps: PD.getDefaultValues(PolymerTraceTubeParams),
      createGeometry: createPolymerTraceTube,
      pieces: getPolymerTraceTubePieces,
      createLocationIterator: (structureGroup: StructureGroup) =>
        PolymerLocationIterator.fromGroup(structureGroup, { asSecondary: true }),
      getLoci: getPolymerElementLoci,
      eachLocation: eachPolymerElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<PolymerTraceTubeParams>,
        currentProps: PD.Values<PolymerTraceTubeParams>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructureGroup: StructureGroup,
      ) => {
        // the sizes and profiles are the control points' data; the levels' ranges by the tolerance and the sizes
        state.createGeometry =
          newProps.sizeFactor !== currentProps.sizeFactor ||
          newProps.aspectRatio !== currentProps.aspectRatio ||
          newProps.arrowFactor !== currentProps.arrowFactor ||
          newProps.tubularHelices !== currentProps.tubularHelices ||
          newProps.roundCap !== currentProps.roundCap ||
          newProps.helixProfile !== currentProps.helixProfile ||
          newProps.nucleicProfile !== currentProps.nucleicProfile ||
          newProps.lodTolerance !== currentProps.lodTolerance ||
          (newProps.lodTolerance > 0 && newProps.lodFade !== currentProps.lodFade) ||
          (newProps.lodTolerance > 0 &&
            getTubeFinestLevel(withFinestLevel(newProps)) !== getTubeFinestLevel(withFinestLevel(currentProps))) ||
          newTheme.size !== currentTheme.size;
        const secondaryStructureHash = SecondaryStructureProvider.get(newStructureGroup.structure).version;
        if ((state.info.secondaryStructureHash as number) !== secondaryStructureHash) {
          if (state.info.secondaryStructureHash !== undefined) state.createGeometry = true;
          state.info.secondaryStructureHash = secondaryStructureHash;
        }
      },
      initUpdateState: (
        state: VisualUpdateState,
        _newProps: PD.Values<PolymerTraceTubeParams>,
        _newTheme: Theme,
        newStructureGroup: StructureGroup,
      ) => {
        state.info.secondaryStructureHash = SecondaryStructureProvider.get(newStructureGroup.structure).version;
      },
      processValues: (values, _geometry, props) => {
        const v = values as unknown as { itemLevel: ValueCell<number>; drawCount: ValueCell<number> };
        const finest = getTubeFinestLevel(withFinestLevel(props));
        if (v.itemLevel.ref.value !== finest) {
          ValueCell.update(v.itemLevel, finest);
          // the draws recorded are of the level before: its count told again (the same)
          ValueCell.update(v.drawCount, v.drawCount.ref.value);
        }
      },
    },
    materialId,
  );
}
