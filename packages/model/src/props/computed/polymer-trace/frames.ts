/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Structure, Unit } from '../../../model/structure.js';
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
  readonly kinds: Uint8Array;
  /**
   * where a point's span is closed (`PolymerFrameCap`): at its start or end (the trace's kind changes there, or the
   * chain ends), and whether it is a sheet's last, its arrow
   */
  readonly caps: Uint8Array;
  /** the points of a point's chain before it, up to 2, and those after it */
  readonly before: Uint8Array;
  readonly after: Uint8Array;
}

/** The tension of the curve at a point (the spline of a segment: its two points' mean) */
export function getPolymerFrameTension(kind: PolymerFrameKind) {
  return kind === PolymerFrameKind.Helix ? 0.9 : 0.5;
}

const tangent = Vec3();
const direction = Vec3();
const normal = Vec3();

const Cache = new WeakMap<Unit, { version: number; tubularHelices: boolean; frames: PolymerTraceFrames }>();

/**
 * The frames of `unit`'s polymer traces, by the secondary structure of `structure`: kept for the unit. With
 * `tubularHelices` a helix's points are on its axis (the model's helix orientation, attached)
 */
export function getPolymerTraceFrames(unit: Unit, structure: Structure, tubularHelices = false): PolymerTraceFrames {
  const version = SecondaryStructureProvider.get(structure).version;
  const cached = Cache.get(unit);
  if (cached && cached.version === version && cached.tubularHelices === tubularHelices) return cached.frames;
  const frames = computePolymerTraceFrames(unit, structure, tubularHelices);
  Cache.set(unit, { version, tubularHelices, frames });
  return frames;
}

function computePolymerTraceFrames(unit: Unit, structure: Structure, tubularHelices: boolean): PolymerTraceFrames {
  const count = unit.polymerElements.length;
  const positions = new Float32Array(count * 3);
  const directions = new Float32Array(count * 3);
  const kinds = new Uint8Array(count);
  const caps = new Uint8Array(count);
  const before = new Uint8Array(count);
  const after = new Uint8Array(count);
  const coarse = unit.kind !== 0;

  let i = 0;
  let chainStart = 0;
  const endChain = () => {
    const n = i - chainStart;
    for (let k = 0; k < n; ++k) {
      const c = chainStart + k;
      before[c] = Math.min(2, k);
      after[c] = Math.min(2, n - 1 - k);
      // the curve's tangent where the point's span starts: halfway from the point before (the segment's spline, its
      // ends' points again where the chain has none beyond), at the point itself for a chain's first
      if (n === 1) {
        Vec3.set(tangent, 0, 0, 1);
      } else {
        const s = k === 0 ? 0 : 0.5;
        const ia = k === 0 ? c : c - 1;
        const ib = ia + 1;
        const i0 = ia > chainStart ? ia - 1 : ia;
        const i3 = ib < i - 1 ? ib + 1 : ib;
        const tension = 0.5 * (getPolymerFrameTension(kinds[ia]) + getPolymerFrameTension(kinds[ib]));
        for (let d = 0; d < 3; ++d) {
          const p0 = positions[i0 * 3 + d];
          const p1 = positions[ia * 3 + d];
          const p2 = positions[ib * 3 + d];
          const p3 = positions[i3 * 3 + d];
          const v0 = (p2 - p0) * tension;
          const v1 = (p3 - p1) * tension;
          const c3 = 2 * (p1 - p2) + v0 + v1;
          const c2 = 3 * (p2 - p1) - 2 * v0 - v1;
          tangent[d] = v0 + s * (2 * c2 + s * 3 * c3);
        }
      }
      // the frame's normal there: the direction, orthogonal to the curve; the profiles are the same turned half
      // around, so of the sign nearest the one before's (as they are drawn: both across the curve)
      const o = c * 3;
      Vec3.fromArray(direction, directions, o);
      Vec3.orthogonalize(normal, tangent, direction);
      if (k > 0) {
        const d = normal[0] * directions[o - 3] + normal[1] * directions[o - 2] + normal[2] * directions[o - 1];
        if (d < 0) Vec3.negate(normal, normal);
      }
      Vec3.toArray(normal, directions, o);
    }
    chainStart = i;
  };
  const it = PolymerTraceIterator(unit, structure, {
    ignoreSecondaryStructure: false,
    useHelixOrientation: tubularHelices,
  });
  // a residue that is not the one after the point before's (a unit of some of a chain's residues: the iterator's
  // `first` and `last` are the ends of the model's polymer, not of the unit's part of it) starts a chain too, the
  // one before ended with a cap: no curve over the residues between
  const residueIndex = coarse ? undefined : (unit as Unit.Atomic).residueIndex;
  let previous = -2;
  while (it.hasNext && i < count) {
    const v = it.move();
    const residue = residueIndex ? residueIndex[v.center.element] : v.center.element;
    const gap = i > chainStart && !v.first && residue !== previous + 1;
    previous = residue;
    if (gap) caps[i - 1] |= PolymerFrameCap.end;
    if ((v.first || gap) && i > chainStart) endChain();
    const o = i * 3;
    positions[o] = v.p2[0];
    positions[o + 1] = v.p2[1];
    positions[o + 2] = v.p2[2];
    directions[o] = v.d12[0];
    directions[o + 1] = v.d12[1];
    directions[o + 2] = v.d12[2];
    kinds[i] = coarse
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
    caps[i] =
      (v.secStrucFirst || v.coarseBackboneFirst || v.first || gap ? PolymerFrameCap.start : 0) |
      (v.secStrucLast || v.coarseBackboneLast || v.last ? PolymerFrameCap.end : 0) |
      (kinds[i] === PolymerFrameKind.Sheet && v.secStrucLast ? PolymerFrameCap.arrow : 0);
    i += 1;
    if (v.last) endChain();
  }
  if (i > chainStart) endChain();
  return { count: i, positions, directions, kinds, caps, before, after };
}
