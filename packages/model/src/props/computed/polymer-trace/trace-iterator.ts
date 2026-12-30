/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import {
  Unit,
  StructureElement,
  type ElementIndex,
  type ResidueIndex,
  type Structure,
} from '../../../model/structure.js';
import { MoleculeType, SecondaryStructureType } from '../../../model/structure/model/types.js';
import type { Iterator } from '@molstar/core/data/iterator';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { SortedRanges } from '@molstar/core/data/int/sorted-ranges';
import type {
  CoarseSphereConformation,
  CoarseGaussianConformation,
} from '../../../model/structure/model/properties/coarse.js';
import type { AtomicConformation } from '../../../model/structure/model/properties/atomic.js';
import { SecondaryStructureProvider } from '../secondary-structure.js';
import { HelixOrientationProvider } from '../helix-orientation.js';
import type { SecondaryStructure } from '../../../model/structure/model/properties/secondary-structure.js';
import { Segmentation } from '@molstar/core/data/int/segmentation';
import { SortedArray } from '@molstar/core/data/int/sorted-array';

function isHelixSS(ss: SecondaryStructureType.Flag) {
  return SecondaryStructureType.is(ss, SecondaryStructureType.Flag.Helix);
}

function isSheetSS(ss: SecondaryStructureType.Flag) {
  return SecondaryStructureType.is(ss, SecondaryStructureType.Flag.Beta);
}

//

type PolymerTraceIteratorOptions = {
  ignoreSecondaryStructure?: boolean;
  useHelixOrientation?: boolean;
};

export function getPolymerRanges(unit: Unit): SortedRanges<ElementIndex> {
  switch (unit.kind) {
    case Unit.Kind.Atomic:
      return unit.model.atomicRanges.polymerRanges;
    case Unit.Kind.Spheres:
      return unit.model.coarseHierarchy.spheres.polymerRanges;
    case Unit.Kind.Gaussians:
      return unit.model.coarseHierarchy.gaussians.polymerRanges;
  }
}

/**
 * Iterates over individual residues/coarse elements in polymers of a unit while
 * providing information about the neighbourhood in the underlying model for drawing splines
 */
export function PolymerTraceIterator(
  unit: Unit,
  structure: Structure,
  options: PolymerTraceIteratorOptions = {},
): Iterator<PolymerTraceElement> {
  switch (unit.kind) {
    case Unit.Kind.Atomic:
      return new AtomicPolymerTraceIterator(unit, structure, options);
    case Unit.Kind.Spheres:
    case Unit.Kind.Gaussians:
      return new CoarsePolymerTraceIterator(unit, structure);
  }
}

interface PolymerTraceElement {
  center: StructureElement.Location;
  centerPrev: StructureElement.Location;
  centerNext: StructureElement.Location;
  /** of a polymer's first or last residue, cyclic or not */
  first: boolean;
  last: boolean;
  /** where the trace ends: the first or last of a polymer that is not cyclic, or of coarse elements next to each other */
  initial: boolean;
  final: boolean;
  /** the first or last of a cyclic polymer whose other end, next to it, the unit has too: the trace closes there */
  closedStart: boolean;
  closedEnd: boolean;
  secStrucFirst: boolean;
  secStrucLast: boolean;
  secStrucType: SecondaryStructureType;
  moleculeType: MoleculeType;

  p0: Vec3;
  p1: Vec3;
  p2: Vec3;
  p3: Vec3;
  p4: Vec3;
  d12: Vec3;
  d23: Vec3;
}

const SecStrucTypeNA = SecondaryStructureType.create(SecondaryStructureType.Flag.NA);

function createPolymerTraceElement(structure: Structure, unit: Unit): PolymerTraceElement {
  return {
    center: StructureElement.Location.create(structure, unit),
    centerPrev: StructureElement.Location.create(structure, unit),
    centerNext: StructureElement.Location.create(structure, unit),
    first: false,
    last: false,
    initial: false,
    final: false,
    closedStart: false,
    closedEnd: false,
    secStrucFirst: false,
    secStrucLast: false,
    secStrucType: SecStrucTypeNA,
    moleculeType: MoleculeType.Unknown,
    p0: Vec3(),
    p1: Vec3(),
    p2: Vec3(),
    p3: Vec3(),
    p4: Vec3(),
    d12: Vec3(),
    d23: Vec3(),
  };
}

const enum AtomicPolymerTraceIteratorState {
  nextPolymer,
  nextResidue,
}

const tmpDir = Vec3();
const tmpVecA = Vec3();
const tmpVecB = Vec3();

export class AtomicPolymerTraceIterator implements Iterator<PolymerTraceElement> {
  private value: PolymerTraceElement;
  private polymerIt: SortedRanges.Iterator<ElementIndex, number>;
  private residueIt: Segmentation.SegmentIterator<ResidueIndex>;
  private polymerSegment: Segmentation.Segment<number>;
  private cyclicPolymerMap: Map<ResidueIndex, ResidueIndex>;
  private residueSegmentMin: ResidueIndex;
  private residueSegmentMax: ResidueIndex;
  // where the polymer is cyclic its other end, next to its first or last residue, and how far its range goes from there
  private cyclicPrev: ResidueIndex | -1 = -1;
  private cyclicPrevMin: ResidueIndex;
  private cyclicNext: ResidueIndex | -1 = -1;
  private cyclicNextMax: ResidueIndex;
  private prevSecStrucType: SecondaryStructureType;
  private currSecStrucType: SecondaryStructureType;
  private nextSecStrucType: SecondaryStructureType;
  private state: AtomicPolymerTraceIteratorState = AtomicPolymerTraceIteratorState.nextPolymer;
  private polymerRanges: SortedArray<ElementIndex>;
  private residueAtomSegments: Segmentation<ElementIndex, ResidueIndex>;
  private traceElementIndex: ArrayLike<ElementIndex>;
  private directionFromElementIndex: ArrayLike<ElementIndex | -1>;
  private directionToElementIndex: ArrayLike<ElementIndex | -1>;
  private moleculeType: ArrayLike<MoleculeType>;
  private atomicConformation: AtomicConformation;
  private secondaryStructure: SecondaryStructure | undefined;
  private helixOrientationCenters: ArrayLike<number> | undefined;

  private p0 = Vec3();
  private p1 = Vec3();
  private p2 = Vec3();
  private p3 = Vec3();
  private p4 = Vec3();
  private p5 = Vec3();
  private p6 = Vec3();

  private d01 = Vec3();
  private d12 = Vec3();
  private d23 = Vec3();
  private d34 = Vec3();

  hasNext: boolean = false;

  private atomicPos(target: Vec3, index: ElementIndex | -1) {
    if (index !== -1) {
      target[0] = this.atomicConformation.x[index];
      target[1] = this.atomicConformation.y[index];
      target[2] = this.atomicConformation.z[index];
    }
  }

  private pos(target: Vec3, residueIndex: ResidueIndex, ss: SecondaryStructureType.Flag) {
    const index = this.traceElementIndex[residueIndex];
    if (this.helixOrientationCenters && isHelixSS(ss)) {
      Vec3.fromArray(target, this.helixOrientationCenters, residueIndex * 3);
    } else {
      this.atomicPos(target, index);
    }
  }

  /** The index of the polymer range with `residueIndex`, -1 if none has it */
  private getPolymerRangeIndex(residueIndex: ResidueIndex) {
    const element = this.residueAtomSegments.offsets[residueIndex];
    // (the ranges' first and last elements by turns, a residue's first element at or after a range's first)
    const i = SortedArray.findPredecessorIndex(this.polymerRanges, element);
    if (i >= this.polymerRanges.length) return -1;
    return i % 2 === 1 || this.polymerRanges[i] === element ? i >> 1 : -1;
  }

  private updateResidueSegmentRange(polymerSegment: Segmentation.Segment<number>) {
    const { index } = this.residueAtomSegments;
    const min = index[this.polymerRanges[polymerSegment.index * 2]];
    const max = index[this.polymerRanges[polymerSegment.index * 2 + 1]];
    this.residueSegmentMin = min;
    this.residueSegmentMax = max;

    // (a first residue's other end is after it, a last one's before it: a range of the one alone has both beside it)
    const prev = this.cyclicPolymerMap.get(min);
    const prevRange = prev !== undefined && prev > min ? this.getPolymerRangeIndex(prev) : -1;
    this.cyclicPrev = prevRange === -1 ? -1 : prev!;
    if (prevRange !== -1) this.cyclicPrevMin = index[this.polymerRanges[prevRange * 2]];
    const next = this.cyclicPolymerMap.get(max);
    const nextRange = next !== undefined && next < max ? this.getPolymerRangeIndex(next) : -1;
    this.cyclicNext = nextRange === -1 ? -1 : next!;
    if (nextRange !== -1) this.cyclicNextMax = index[this.polymerRanges[nextRange * 2 + 1]];
  }

  /**
   * The residue at `residueIndex`, or beyond an end of the polymer range the last there is: the range's own, or of a
   * cyclic polymer as far on from its other end as the range there goes (the same one: around it, however often)
   */
  private getResidueIndex(residueIndex: number) {
    const { residueSegmentMin: min, residueSegmentMax: max, cyclicPrev, cyclicNext } = this;
    if (residueIndex >= min && residueIndex <= max) return residueIndex as ResidueIndex;
    const isBefore = residueIndex < min;
    if ((isBefore ? cyclicPrev : cyclicNext) === -1) return isBefore ? min : max;
    if (isBefore ? cyclicPrev === max : cyclicNext === min) {
      const count = max - min + 1;
      return (min + ((((residueIndex - min) % count) + count) % count)) as ResidueIndex;
    }
    return (
      isBefore
        ? Math.max(cyclicPrev - (min - residueIndex - 1), this.cyclicPrevMin)
        : Math.min(cyclicNext + (residueIndex - max - 1), this.cyclicNextMax)
    ) as ResidueIndex;
  }

  private getSecStruc(residueIndex: ResidueIndex): SecondaryStructureType.Flag {
    if (this.secondaryStructure) {
      const { type, getIndex } = this.secondaryStructure;
      const ss = type[getIndex(residueIndex)];
      // normalize helix-type
      return isHelixSS(ss) ? SecondaryStructureType.Flag.Helix : ss;
    } else {
      return SecStrucTypeNA;
    }
  }

  private setControlPoint(out: Vec3, p1: Vec3, p2: Vec3, p3: Vec3, ss: SecondaryStructureType.Flag) {
    if (isSheetSS(ss) || (this.helixOrientationCenters && isHelixSS(ss))) {
      Vec3.scale(out, Vec3.add(out, p1, Vec3.add(out, p3, Vec3.add(out, p2, p2))), 1 / 4);
    } else {
      Vec3.copy(out, p2);
    }
  }

  /**
   * A residue's direction across the trace, by its backbone atoms, or lacking one by the trace: across the plane of
   * its point `b` and its neighbors' `a` and `c`. The same whichever residue asks, so the frame goes on from one to the
   * next where the atoms begin or end. A tubular helix is round and has none: `beside`, its neighbor's
   */
  private setAcross(
    out: Vec3,
    residueIndex: ResidueIndex,
    ss: SecondaryStructureType.Flag,
    a: Vec3,
    b: Vec3,
    c: Vec3,
    beside: Vec3,
  ) {
    const from = this.directionFromElementIndex[residueIndex];
    const to = this.directionToElementIndex[residueIndex];
    if (this.helixOrientationCenters && isHelixSS(ss)) {
      Vec3.copy(out, beside);
    } else if (from === -1 || to === -1) {
      Vec3.triangleNormal(out, a, b, c);
    } else {
      this.atomicPos(tmpVecA, from);
      this.atomicPos(tmpVecB, to);
      Vec3.sub(out, tmpVecB, tmpVecA);
    }
  }

  private setDirection(out: Vec3, v1: Vec3, v2: Vec3, v3: Vec3) {
    Vec3.matchDirection(tmpVecA, v1, v2);
    Vec3.matchDirection(tmpVecB, v3, v2);
    Vec3.scale(out, Vec3.add(out, tmpVecA, Vec3.add(out, tmpVecB, Vec3.add(out, v2, v2))), 1 / 4);
  }

  move() {
    const { residueIt, polymerIt, value } = this;

    if (this.state === AtomicPolymerTraceIteratorState.nextPolymer) {
      while (polymerIt.hasNext) {
        this.polymerSegment = polymerIt.move();
        residueIt.setSegment(this.polymerSegment);
        this.updateResidueSegmentRange(this.polymerSegment);
        if (residueIt.hasNext) {
          this.state = AtomicPolymerTraceIteratorState.nextResidue;
          const residueIndexBeg = this.residueAtomSegments.index[this.unit.elements[this.polymerSegment.start]];
          const residueIndexBegPrev = this.getResidueIndex(residueIndexBeg - 1);
          this.currSecStrucType =
            residueIndexBeg === residueIndexBegPrev ? SecStrucTypeNA : this.getSecStruc(residueIndexBegPrev);
          this.nextSecStrucType = this.getSecStruc(residueIndexBeg);
          break;
        }
      }
    }

    if (this.state === AtomicPolymerTraceIteratorState.nextResidue) {
      const { index: residueIndex } = residueIt.move();
      const residueIndexPrev3 = this.getResidueIndex(residueIndex - 3);
      const residueIndexPrev2 = this.getResidueIndex(residueIndex - 2);
      const residueIndexPrev1 = this.getResidueIndex(residueIndex - 1);
      const residueIndexNext1 = this.getResidueIndex(residueIndex + 1);
      const residueIndexNext2 = this.getResidueIndex(residueIndex + 2);
      const residueIndexNext3 = this.getResidueIndex(residueIndex + 3);

      this.prevSecStrucType = this.getSecStruc(residueIndexPrev1);
      this.currSecStrucType = this.getSecStruc(residueIndex);
      this.nextSecStrucType = residueIndex === residueIndexNext1 ? SecStrucTypeNA : this.getSecStruc(residueIndexNext1);

      value.secStrucType = this.currSecStrucType;
      value.secStrucFirst = this.prevSecStrucType !== this.currSecStrucType;
      value.secStrucLast = this.currSecStrucType !== this.nextSecStrucType;
      value.first = residueIndex === this.residueSegmentMin;
      value.last = residueIndex === this.residueSegmentMax;
      value.moleculeType = this.moleculeType[residueIndex];

      value.initial = residueIndex === residueIndexPrev1;
      value.final = residueIndex === residueIndexNext1;

      value.centerPrev.element = this.traceElementIndex[residueIndexPrev1];
      value.center.element = this.traceElementIndex[residueIndex];
      value.centerNext.element = this.traceElementIndex[residueIndexNext1];

      const { polymerElements } = this.unit;
      value.closedStart = value.first && !value.initial && SortedArray.has(polymerElements, value.centerPrev.element);
      value.closedEnd = value.last && !value.final && SortedArray.has(polymerElements, value.centerNext.element);

      const ssPrev3 = this.getSecStruc(residueIndexPrev3);
      const ssPrev2 = this.getSecStruc(residueIndexPrev2);
      const ssPrev1 = this.getSecStruc(residueIndexPrev1);
      const ss = this.getSecStruc(residueIndex);
      const ssNext1 = this.getSecStruc(residueIndexNext1);
      const ssNext2 = this.getSecStruc(residueIndexNext2);
      const ssNext3 = this.getSecStruc(residueIndexNext3);

      this.pos(this.p0, residueIndexPrev3, ssPrev3);
      this.pos(this.p1, residueIndexPrev2, ssPrev2);
      this.pos(this.p2, residueIndexPrev1, ssPrev1);
      this.pos(this.p3, residueIndex, ss);
      this.pos(this.p4, residueIndexNext1, ssNext1);
      this.pos(this.p5, residueIndexNext2, ssNext2);
      this.pos(this.p6, residueIndexNext3, ssNext3);

      const isHelixPrev3 = isHelixSS(ssPrev3);
      const isHelixPrev2 = isHelixSS(ssPrev2);
      const isHelixPrev1 = isHelixSS(ssPrev1);
      const isHelix = isHelixSS(ss);
      const isHelixNext1 = isHelixSS(ssNext1);
      const isHelixNext2 = isHelixSS(ssNext2);
      const isHelixNext3 = isHelixSS(ssNext3);

      // a helix of one residue has no axis of its own: along the chain (`secStrucFirst` is not set of a chain's first)
      const isHelixAlone = isHelix && (value.secStrucFirst || value.initial) && value.secStrucLast;

      // handle positions for tubular helices
      if (this.helixOrientationCenters && !isHelixAlone) {
        if (isHelix !== isHelixPrev1) {
          if (isHelix) {
            Vec3.copy(this.p0, this.p3);
            Vec3.copy(this.p1, this.p3);
            Vec3.copy(this.p2, this.p3);
          } else if (isHelixPrev1) {
            Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.p2, this.p3), 2);
            Vec3.add(this.p2, this.p3, tmpDir);
            Vec3.add(this.p1, this.p2, tmpDir);
            Vec3.add(this.p0, this.p1, tmpDir);
          }
        } else if (isHelix !== isHelixPrev2) {
          if (isHelix) {
            Vec3.copy(this.p0, this.p2);
            Vec3.copy(this.p1, this.p2);
          } else if (isHelixPrev2) {
            Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.p1, this.p2), 2);
            Vec3.add(this.p1, this.p2, tmpDir);
            Vec3.add(this.p0, this.p1, tmpDir);
          }
        } else if (isHelix !== isHelixPrev3) {
          if (isHelix) {
            Vec3.copy(this.p0, this.p1);
          } else if (isHelixPrev3) {
            Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.p0, this.p1), 2);
            Vec3.add(this.p0, this.p1, tmpDir);
          }
        }

        if (isHelix !== isHelixNext1) {
          if (isHelix) {
            Vec3.copy(this.p4, this.p3);
            Vec3.copy(this.p5, this.p3);
            Vec3.copy(this.p6, this.p3);
          } else if (isHelixNext1) {
            Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.p4, this.p3), 2);
            Vec3.add(this.p4, this.p3, tmpDir);
            Vec3.add(this.p5, this.p4, tmpDir);
            Vec3.add(this.p6, this.p5, tmpDir);
          }
        } else if (isHelix !== isHelixNext2) {
          if (isHelix) {
            Vec3.copy(this.p5, this.p4);
            Vec3.copy(this.p6, this.p4);
          } else if (isHelixNext2) {
            Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.p5, this.p4), 2);
            Vec3.add(this.p5, this.p4, tmpDir);
            Vec3.add(this.p6, this.p5, tmpDir);
          }
        } else if (isHelix !== isHelixNext3) {
          if (isHelix) {
            Vec3.copy(this.p6, this.p5);
          } else if (isHelixNext3) {
            Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.p6, this.p5), 2);
            Vec3.add(this.p6, this.p5, tmpDir);
          }
        }
      }

      this.setAcross(this.d12, residueIndex, ss, this.p2, this.p3, this.p4, Vec3.unitX);
      this.setAcross(this.d01, residueIndexPrev1, ssPrev1, this.p1, this.p2, this.p3, this.d12);
      this.setAcross(this.d23, residueIndexNext1, ssNext1, this.p3, this.p4, this.p5, this.d12);
      this.setAcross(this.d34, residueIndexNext2, ssNext2, this.p4, this.p5, this.p6, this.d23);

      const helixFlag = isHelix && this.helixOrientationCenters;

      // extend termini
      const f = 1.5;
      if (residueIndex === residueIndexPrev1 || (ss !== ssPrev1 && helixFlag)) {
        // (alone at a chain's end: from the residue before it)
        if (isHelixAlone && value.final) Vec3.sub(tmpDir, this.p2, this.p3);
        else Vec3.sub(tmpDir, this.p3, this.p4);
        Vec3.setMagnitude(tmpDir, tmpDir, f);
        Vec3.add(this.p2, this.p3, tmpDir);
        Vec3.add(this.p1, this.p2, tmpDir);
        Vec3.add(this.p0, this.p1, tmpDir);
      } else if (residueIndexPrev1 === residueIndexPrev2 || (ss !== ssPrev2 && helixFlag)) {
        Vec3.setMagnitude(tmpDir, Vec3.sub(tmpDir, this.p2, this.p3), f);
        Vec3.add(this.p1, this.p2, tmpDir);
        Vec3.add(this.p0, this.p1, tmpDir);
      } else if (residueIndexPrev2 === residueIndexPrev3 || (ss !== ssPrev3 && helixFlag)) {
        Vec3.setMagnitude(tmpDir, Vec3.sub(tmpDir, this.p1, this.p2), f);
        Vec3.add(this.p0, this.p1, tmpDir);
      }
      if (residueIndex === residueIndexNext1 || (ss !== ssNext1 && helixFlag)) {
        Vec3.setMagnitude(tmpDir, Vec3.sub(tmpDir, this.p3, this.p2), f);
        Vec3.add(this.p4, this.p3, tmpDir);
        Vec3.add(this.p5, this.p4, tmpDir);
        Vec3.add(this.p6, this.p5, tmpDir);
      } else if (residueIndexNext1 === residueIndexNext2 || (ss !== ssNext2 && helixFlag)) {
        Vec3.setMagnitude(tmpDir, Vec3.sub(tmpDir, this.p4, this.p3), f);
        Vec3.add(this.p5, this.p4, tmpDir);
        Vec3.add(this.p6, this.p5, tmpDir);
      } else if (residueIndexNext2 === residueIndexNext3 || (ss !== ssNext3 && helixFlag)) {
        Vec3.setMagnitude(tmpDir, Vec3.sub(tmpDir, this.p5, this.p4), f);
        Vec3.add(this.p6, this.p5, tmpDir);
      }

      this.setControlPoint(value.p0, this.p0, this.p1, this.p2, ssPrev2);
      this.setControlPoint(value.p1, this.p1, this.p2, this.p3, ssPrev1);
      this.setControlPoint(value.p2, this.p2, this.p3, this.p4, ss);
      this.setControlPoint(value.p3, this.p3, this.p4, this.p5, ssNext1);
      this.setControlPoint(value.p4, this.p4, this.p5, this.p6, ssNext2);

      // next to a tubular helix the points go on straight to its axis' end and as far beyond (of a strand from its
      // smoothed point: from the atom it would end beside the axis)
      if (this.helixOrientationCenters && !isHelix) {
        if (isHelixPrev1) {
          Vec3.fromArray(tmpVecA, this.helixOrientationCenters, residueIndexPrev1 * 3);
          Vec3.lerp(value.p1, value.p2, tmpVecA, 2);
          Vec3.lerp(value.p0, value.p2, tmpVecA, 4);
        } else if (isHelixPrev2) {
          Vec3.fromArray(tmpVecA, this.helixOrientationCenters, residueIndexPrev2 * 3);
          Vec3.lerp(value.p0, value.p1, tmpVecA, 2);
        }
        if (isHelixNext1) {
          Vec3.fromArray(tmpVecA, this.helixOrientationCenters, residueIndexNext1 * 3);
          Vec3.lerp(value.p3, value.p2, tmpVecA, 2);
          Vec3.lerp(value.p4, value.p2, tmpVecA, 4);
        } else if (isHelixNext2) {
          Vec3.fromArray(tmpVecA, this.helixOrientationCenters, residueIndexNext2 * 3);
          Vec3.lerp(value.p4, value.p3, tmpVecA, 2);
        }
      }

      this.setDirection(value.d12, this.d01, this.d12, this.d23);
      this.setDirection(value.d23, this.d12, this.d23, this.d34);

      if (!residueIt.hasNext) {
        this.state = AtomicPolymerTraceIteratorState.nextPolymer;
      }
    }

    this.hasNext = residueIt.hasNext || polymerIt.hasNext;

    return this.value;
  }

  constructor(
    private unit: Unit.Atomic,
    structure: Structure,
    options: PolymerTraceIteratorOptions = {},
  ) {
    this.atomicConformation = unit.model.atomicConformation;
    this.residueAtomSegments = unit.model.atomicHierarchy.residueAtomSegments;
    this.polymerRanges = unit.model.atomicRanges.polymerRanges;
    this.traceElementIndex = unit.model.atomicHierarchy.derived.residue.traceElementIndex as ArrayLike<ElementIndex>; // can assume it won't be -1 for polymer residues
    this.directionFromElementIndex = unit.model.atomicHierarchy.derived.residue.directionFromElementIndex;
    this.directionToElementIndex = unit.model.atomicHierarchy.derived.residue.directionToElementIndex;
    this.moleculeType = unit.model.atomicHierarchy.derived.residue.moleculeType;
    this.cyclicPolymerMap = unit.model.atomicRanges.cyclicPolymerMap;
    this.polymerIt = SortedRanges.transientSegments(this.polymerRanges, unit.elements);
    this.residueIt = Segmentation.transientSegments(this.residueAtomSegments, unit.elements);
    this.value = createPolymerTraceElement(structure, unit);
    this.hasNext = this.residueIt.hasNext && this.polymerIt.hasNext;

    if (!options.ignoreSecondaryStructure) {
      this.secondaryStructure = SecondaryStructureProvider.get(structure).value?.get(unit.invariantId);
    }

    if (options.useHelixOrientation) {
      const helixOrientation = HelixOrientationProvider.get(unit.model).value;
      if (!helixOrientation) throw new Error('missing helix-orientation');

      this.helixOrientationCenters = helixOrientation.centers;
    }
  }
}

const enum CoarsePolymerTraceIteratorState {
  nextPolymer,
  nextElement,
}

export class CoarsePolymerTraceIterator implements Iterator<PolymerTraceElement> {
  private value: PolymerTraceElement;
  private polymerIt: SortedRanges.Iterator<ElementIndex, ResidueIndex>;
  private polymerSegment: Segmentation.Segment<ResidueIndex>;
  private state: CoarsePolymerTraceIteratorState = CoarsePolymerTraceIteratorState.nextPolymer;
  private conformation: CoarseSphereConformation | CoarseGaussianConformation;
  private elementIndex: number;
  // the elements next to each other in the model that the current one is of: the trace ends where the unit lacks some
  private runStart = 0;
  private runEnd = 0;
  hasNext: boolean = false;

  private getElementIndex(elementIndex: number) {
    return Math.min(Math.max(this.runStart, elementIndex), this.runEnd - 1) as ElementIndex;
  }

  private updateRun() {
    const { elements } = this.unit;
    this.runStart = this.elementIndex;
    this.runEnd = this.elementIndex + 1;
    while (this.runEnd < this.polymerSegment.end && elements[this.runEnd] === elements[this.runEnd - 1] + 1)
      this.runEnd += 1;
  }

  private pos(target: Vec3, elementIndex: number) {
    const index = this.unit.elements[elementIndex];
    target[0] = this.conformation.x[index];
    target[1] = this.conformation.y[index];
    target[2] = this.conformation.z[index];
  }

  move() {
    if (this.state === CoarsePolymerTraceIteratorState.nextPolymer) {
      while (this.polymerIt.hasNext) {
        this.polymerSegment = this.polymerIt.move();
        this.elementIndex = this.polymerSegment.start;

        if (this.elementIndex < this.polymerSegment.end) {
          this.state = CoarsePolymerTraceIteratorState.nextElement;
          this.updateRun();
          break;
        }
      }
    }

    if (this.state === CoarsePolymerTraceIteratorState.nextElement) {
      if (this.elementIndex === this.runEnd) this.updateRun();
      const elementIndexPrev2 = this.getElementIndex(this.elementIndex - 2);
      const elementIndexPrev1 = this.getElementIndex(this.elementIndex - 1);
      const elementIndexNext1 = this.getElementIndex(this.elementIndex + 1);
      const elementIndexNext2 = this.getElementIndex(this.elementIndex + 2);

      this.value.centerPrev.element = this.value.center.unit.elements[elementIndexPrev1];
      this.value.center.element = this.value.center.unit.elements[this.elementIndex];
      this.value.centerNext.element = this.value.center.unit.elements[elementIndexNext1];

      this.pos(this.value.p0, elementIndexPrev2);
      this.pos(this.value.p1, elementIndexPrev1);
      this.pos(this.value.p2, this.elementIndex);
      this.pos(this.value.p3, elementIndexNext1);
      this.pos(this.value.p4, elementIndexNext2);

      // extend termini
      const f = 0.5;
      if (this.elementIndex === elementIndexPrev1) {
        Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.value.p2, this.value.p3), f);
        Vec3.add(this.value.p1, this.value.p2, tmpDir);
        Vec3.add(this.value.p0, this.value.p1, tmpDir);
      } else if (elementIndexPrev1 === elementIndexPrev2) {
        Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.value.p1, this.value.p2), f);
        Vec3.add(this.value.p0, this.value.p1, tmpDir);
      }
      if (this.elementIndex === elementIndexNext1) {
        Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.value.p2, this.value.p1), f);
        Vec3.add(this.value.p3, this.value.p2, tmpDir);
        Vec3.add(this.value.p4, this.value.p3, tmpDir);
      } else if (elementIndexNext1 === elementIndexNext2) {
        Vec3.scale(tmpDir, Vec3.sub(tmpDir, this.value.p3, this.value.p2), f);
        Vec3.add(this.value.p4, this.value.p3, tmpDir);
      }

      this.value.first = this.elementIndex === this.polymerSegment.start;
      this.value.last = this.elementIndex === this.polymerSegment.end - 1;
      // (never cyclic)
      this.value.initial = this.elementIndex === this.runStart;
      this.value.final = this.elementIndex === this.runEnd - 1;

      if (this.elementIndex + 1 >= this.polymerSegment.end) {
        this.state = CoarsePolymerTraceIteratorState.nextPolymer;
      }
    }

    this.hasNext = this.elementIndex + 1 < this.polymerSegment.end || this.polymerIt.hasNext;
    this.elementIndex += 1;
    return this.value;
  }

  constructor(
    private unit: Unit.Spheres | Unit.Gaussians,
    structure: Structure,
  ) {
    this.polymerIt = SortedRanges.transientSegments(getPolymerRanges(unit), unit.elements);
    this.value = createPolymerTraceElement(structure, unit);
    Vec3.set(this.value.d12, 1, 0, 0);
    Vec3.set(this.value.d23, 1, 0, 0);
    switch (unit.kind) {
      case Unit.Kind.Spheres:
        this.conformation = unit.model.coarseConformation.spheres;
        break;
      case Unit.Kind.Gaussians:
        this.conformation = unit.model.coarseConformation.gaussians;
        break;
    }
    this.hasNext = this.polymerIt.hasNext;
  }
}
