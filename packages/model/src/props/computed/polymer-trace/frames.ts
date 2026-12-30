/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { SortedArray } from '@molstar/core/data/int';
import type { ElementIndex, Structure, Unit } from '../../../model/structure.js';
import { isNucleic, SecondaryStructureType } from '../../../model/structure/model/types.js';
import { SecondaryStructureProvider } from '../secondary-structure.js';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { PolymerTraceIterator } from './trace-iterator.js';

// The frames of a unit's polymer traces: per polymer element (in `unit.polymerElements`' order) the control point the
// trace goes through, the direction across it and what it is of. Made once a unit (and secondary structure), by one
// walk of the trace, and all a trace drawn from control points needs: the curve between the points, the frame along
// it and the profile around it are made where it is drawn.

/** What a control point is of: which profile and sizes its trace has there */
export const enum PolymerFrameKind {
  Coil = 0,
  Helix = 1,
  Sheet = 2,
  Nucleic = 3,
  Coarse = 4,
  /** a helix as a round tube along its axis (the points on the axis) */
  HelixTube = 5,
}

export const PolymerFrameCap = { start: 1, end: 2, arrow: 4 } as const;

/**
 * Where a unit has a part of a chain alone: the chain's next two points beyond its point `point`, after it (`isAfter`)
 * or before it. They follow the frames' `count` points in their arrays, two a cut in the cuts' order, the nearer first
 */
export interface PolymerTraceCut {
  readonly point: number;
  readonly isAfter: boolean;
  /** the nearer one's trace element, not of the unit */
  readonly element: ElementIndex;
  /** where the point's span ends, on the curve to the nearer one (`getPolymerFrameShift` of the way between the two) */
  readonly end: Vec3;
}

export interface PolymerTraceFrames {
  /** the control points: the unit's polymer elements, in their order */
  readonly count: number;
  /** a point's position, 3 each (a sheet's smoothed) */
  readonly positions: Float32Array;
  /**
   * the frame's normal where a point's span starts, halfway from the point before (at a chain's first point), 3 each:
   * the direction across the trace there, unit and orthogonal to the curve (the spline through the points, of
   * `getPolymerFrameTension`), of the same sign along a chain (within a right angle of the one before), so two
   * neighbors' mix is between them
   */
  readonly directions: Float32Array;
  /**
   * With tubular helices, for a helix's first and last point: from it to the trace's point beyond it, 3 each (a helix
   * goes on straight along its axis, whatever the chain goes on with); of a helix of one point the one before it, the
   * one after it as far the other way. Zero for every other point, and for a polymer of one residue
   */
  readonly beyond?: Float32Array;
  readonly kinds: Uint8Array;
  /**
   * where a point's span is closed (`PolymerFrameCap`): at its start or end (the trace's kind changes there, or the
   * chain ends), and whether it is a sheet's last, its arrow
   */
  readonly caps: Uint8Array;
  /**
   * the points of a point's chain before it, up to 2, and those after it, beyond a cut too. A cyclic polymer's first
   * and last point are next to each other: `PolymerFrameClosure` before the one and after the other (the next so
   * marked; the same chain, or with a gap between the last)
   */
  readonly before: Uint8Array;
  readonly after: Uint8Array;
  /** by their points, one before a point first: held for the half span up to there, so two parts of a chain meet */
  readonly cuts?: readonly PolymerTraceCut[];
}

/** In place of a count of points before or after: the trace goes on with its cyclic polymer's other end */
export const PolymerFrameClosure = 3;

/** The tension of the curve at a point (the spline of a segment: its two points' mean) */
export function getPolymerFrameTension(kind: PolymerFrameKind) {
  return kind === PolymerFrameKind.Helix ? 0.9 : 0.5;
}

/** Where on the way from a point to the next the one's span ends and the next one's starts */
export function getPolymerFrameShift(kind: PolymerFrameKind) {
  return kind === PolymerFrameKind.Nucleic ? 0.3 : 0.5;
}

const tangent = Vec3();
const slope = Vec3();
const direction = Vec3();
const normal = Vec3();
const slopesAfter = new Float32Array(9);

const Cache = new WeakMap<Unit, { version: number; tubularHelices: boolean; frames: PolymerTraceFrames }>();

/**
 * The frames of `unit`'s polymer traces, by the secondary structure of `structure`: kept for the unit. With
 * `tubularHelices` a helix's points are on its axis (the model's helix orientation, attached)
 */
export function getPolymerTraceFrames(unit: Unit, structure: Structure, tubularHelices = false): PolymerTraceFrames {
  const version = SecondaryStructureProvider.get(structure).version;
  const cached = Cache.get(unit);
  if (cached && cached.version === version && cached.tubularHelices === tubularHelices) return cached.frames;
  const frames = computePolymerTraceFrames(unit, structure, tubularHelices, true);
  Cache.set(unit, { version, tubularHelices, frames });
  return frames;
}

/**
 * As `getPolymerTraceFrames`, of the unit's points alone: a part of a chain ends at its last point, closed there (no
 * `cuts`), for a trace kept apart from the structure
 */
export function getClosedPolymerTraceFrames(unit: Unit, structure: Structure): PolymerTraceFrames {
  const frames = getPolymerTraceFrames(unit, structure);
  return frames.cuts ? computePolymerTraceFrames(unit, structure, false, false) : frames;
}

/**
 * The parts of the tangent halfway along the segment from `p1` to `p2` (`setTangent`), of the points before and after it
 * and by the tension of `kind`: three floats each, the segment's own, of `p0` and of `p3`
 */
function setSlopes(out: Float32Array, o: number, p0: Vec3, p1: Vec3, p2: Vec3, p3: Vec3, kind: PolymerFrameKind) {
  const tension = getPolymerFrameTension(kind);
  for (let d = 0; d < 3; ++d) {
    out[o + d] = (1.5 - tension / 2) * (p2[d] - p1[d]);
    out[o + 3 + d] = (tension / 4) * (p1[d] - p0[d]);
    out[o + 6 + d] = (tension / 4) * (p3[d] - p2[d]);
  }
}

function setTangent(slopes: Float32Array, o: number, hasBefore: boolean, hasAfter: boolean) {
  Vec3.fromArray(tangent, slopes, o);
  if (hasBefore) Vec3.sub(tangent, tangent, Vec3.fromArray(slope, slopes, o + 3));
  if (hasAfter) Vec3.sub(tangent, tangent, Vec3.fromArray(slope, slopes, o + 6));
}

function computePolymerTraceFrames(
  unit: Unit,
  structure: Structure,
  tubularHelices: boolean,
  holdCuts: boolean,
): PolymerTraceFrames {
  const { polymerElements } = unit;
  const count = polymerElements.length;
  const coarse = unit.kind !== 0;
  const it = PolymerTraceIterator(unit, structure, {
    ignoreSecondaryStructure: false,
    useHelixOrientation: tubularHelices,
  });

  const positions = new Float32Array(count * 3);
  const directions = new Float32Array(count * 3);
  const slopes = new Float32Array(count * 9);
  const beyond = tubularHelices ? new Float32Array(count * 3) : undefined;
  const kinds = new Uint8Array(count);
  const caps = new Uint8Array(count);
  const before = new Uint8Array(count);
  const after = new Uint8Array(count);

  // the points next to a point in its chain, none: -1
  const previous = new Int32Array(count).fill(-1);
  const next = new Int32Array(count).fill(-1);

  // the points beyond the unit's own, two a cut: x, y, z each
  const cuts: PolymerTraceCut[] = [];
  const heldPositions: number[] = [];
  const heldDirections: number[] = [];
  const hold = (cut: PolymerTraceCut, near: Vec3, far: Vec3, across: Vec3) => {
    cuts.push(cut);
    heldPositions.push(near[0], near[1], near[2], far[0], far[1], far[2]);
    for (let k = 0; k < 2; ++k) heldDirections.push(across[0], across[1], across[2]);
    (cut.isAfter ? after : before)[cut.point] = 2;
  };

  for (let i = 0; it.hasNext && i < count; ++i) {
    const v = it.move();
    const { closedStart, closedEnd } = v;
    // next to each other in the unit, a cyclic polymer's first and last too; else the chain ends here, or the unit
    // lacks the residue there (the iterator's `first` and `last` are the ends of the model's polymer)
    if (closedStart) previous[i] = SortedArray.indexOf(polymerElements, v.centerPrev.element);
    else if (!v.first && !v.initial && polymerElements[i - 1] === v.centerPrev.element) previous[i] = i - 1;
    if (closedEnd) next[i] = SortedArray.indexOf(polymerElements, v.centerNext.element);
    else if (!v.last && !v.final && polymerElements[i + 1] === v.centerNext.element) next[i] = i + 1;
    const cutBefore = previous[i] < 0 && !v.initial;
    const cutAfter = next[i] < 0 && !v.final;

    const o = i * 3;
    Vec3.toArray(v.p2, positions, o);
    Vec3.toArray(v.d12, directions, o);
    const kind = coarse
      ? PolymerFrameKind.Coarse
      : isNucleic(v.moleculeType)
        ? PolymerFrameKind.Nucleic
        : SecondaryStructureType.is(v.secStrucType, SecondaryStructureType.Flag.Beta)
          ? PolymerFrameKind.Sheet
          : SecondaryStructureType.is(v.secStrucType, SecondaryStructureType.Flag.Helix)
            ? tubularHelices
              ? PolymerFrameKind.HelixTube
              : PolymerFrameKind.Helix
            : PolymerFrameKind.Coil;
    kinds[i] = kind;
    // (as the built trace's: open where the unit cuts the chain, but at the polymer's own first and last residue)
    const startCap = v.secStrucFirst || v.initial || (v.first && !closedStart) || (cutBefore && !holdCuts);
    const endCap = v.secStrucLast || v.final || (v.last && !closedEnd) || (cutAfter && !holdCuts);
    caps[i] =
      (startCap ? PolymerFrameCap.start : 0) |
      (endCap ? PolymerFrameCap.end : 0) |
      (kind === PolymerFrameKind.Sheet && v.secStrucLast ? PolymerFrameCap.arrow : 0);
    if (beyond && kind === PolymerFrameKind.HelixTube) {
      if (startCap) Vec3.toArray(Vec3.sub(slope, v.p1, v.p2), beyond, o);
      else if (endCap) Vec3.toArray(Vec3.sub(slope, v.p3, v.p2), beyond, o);
    }
    // the curve's tangent where the point's span starts, halfway from the point before (the segment's spline), in
    // parts: by the segment's own points, less that of the point before them and that of the one after. By the points
    // the curve is drawn through (next to a tubular helix not the ones beside it), and the standard tension where the
    // kind changes
    setSlopes(slopes, i * 9, v.p0, v.p1, v.p2, v.p3, v.secStrucFirst ? PolymerFrameKind.Coil : kind);
    if (!holdCuts) continue;
    const shift = getPolymerFrameShift(kind);
    if (cutBefore) {
      const tension = getPolymerFrameTension(v.secStrucFirst ? PolymerFrameKind.Coil : kind);
      const end = Vec3.spline(Vec3(), v.p0, v.p1, v.p2, v.p3, shift, tension);
      hold({ point: i, isAfter: false, element: v.centerPrev.element, end }, v.p1, v.p0, v.d12);
    }
    if (cutAfter) {
      // the frame's normal where the next point's span would start
      setSlopes(slopesAfter, 0, v.p1, v.p2, v.p3, v.p4, v.secStrucLast ? PolymerFrameKind.Coil : kind);
      setTangent(slopesAfter, 0, previous[i] >= 0 || cutBefore || kind === PolymerFrameKind.HelixTube, true);
      Vec3.orthogonalize(normal, tangent, v.d23);
      const tension = getPolymerFrameTension(v.secStrucLast ? PolymerFrameKind.Coil : kind);
      const end = Vec3.spline(Vec3(), v.p1, v.p2, v.p3, v.p4, shift, tension);
      hold({ point: i, isAfter: true, element: v.centerNext.element, end }, v.p3, v.p4, normal);
    }
  }

  for (let i = 0; i < count; ++i) {
    const p = previous[i];
    const n = next[i];
    if (p >= 0) before[i] = p >= i ? PolymerFrameClosure : before[p] > 0 ? 2 : 1;
    if (n >= 0) after[i] = n <= i ? PolymerFrameClosure : next[n] >= 0 || after[n] > 0 ? 2 : 1;
  }

  // the directions, by the curve through all of a chain's points
  for (let i = 0; i < count; ++i) {
    const p = previous[i];
    if (before[i] === 0) {
      // a chain's first: at the point itself, towards the next
      Vec3.fromArray(tangent, slopes, i * 9 + 6);
    } else {
      // where the chain ends the curve is drawn without a point there, but for a tubular helix: with its beyond
      const hasBefore = p < 0 || before[p] > 0 || kinds[p] === PolymerFrameKind.HelixTube;
      setTangent(slopes, i * 9, hasBefore, after[i] > 0 || kinds[i] === PolymerFrameKind.HelixTube);
    }
    if (Vec3.squaredMagnitude(tangent) === 0) Vec3.copy(tangent, Vec3.unitZ);
    // the frame's normal there: the direction, orthogonal to the curve; the profiles are the same turned half
    // around, so of the sign nearest the one before's (as they are drawn: both across the curve)
    const o = i * 3;
    Vec3.orthogonalize(normal, tangent, Vec3.fromArray(direction, directions, o));
    if (p >= 0 && p < i && Vec3.dot(normal, Vec3.fromArray(direction, directions, p * 3)) < 0)
      Vec3.negate(normal, normal);
    Vec3.toArray(normal, directions, o);
  }
  const frames = { count, positions, directions, beyond, kinds, caps, before, after };
  if (cuts.length === 0) return frames;

  const total = count + cuts.length * 2;
  const heldKinds = new Uint8Array(cuts.length * 2);
  for (let c = 0; c < cuts.length; ++c) {
    const { point, isAfter } = cuts[c];
    // of the sizes and profile there up to the cut
    heldKinds.fill(kinds[point], c * 2, c * 2 + 2);
    if (!isAfter) continue;
    Vec3.fromArray(normal, heldDirections, c * 6);
    if (Vec3.dot(normal, Vec3.fromArray(direction, directions, point * 3)) < 0)
      for (let k = 0; k < 6; ++k) heldDirections[c * 6 + k] *= -1;
  }
  const extend = <T extends Float32Array | Uint8Array>(own: T, stride: number, more?: ArrayLike<number>) => {
    const out = new (own.constructor as new (length: number) => T)(total * stride);
    out.set(own);
    if (more) out.set(more, count * stride);
    return out;
  };
  return {
    count,
    positions: extend(positions, 3, heldPositions),
    directions: extend(directions, 3, heldDirections),
    beyond: beyond && extend(beyond, 3),
    kinds: extend(kinds, 1, heldKinds),
    caps: extend(caps, 1),
    before: extend(before, 1),
    after: extend(after, 1),
    cuts,
  };
}
