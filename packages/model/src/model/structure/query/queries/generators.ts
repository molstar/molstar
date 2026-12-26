/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { UniqueArray } from '@molstar/core/data/generic';
import { Segmentation, SortedArray } from '@molstar/core/data/int';
import type { ElementIndex } from '../../model.js';
import { type StructureElement, StructureProperties as P, Unit } from '../../structure.js';
import { Structure } from '../../structure/structure.js';
import type { UnitRing } from '../../structure/unit/rings.js';
import type { QueryContextView, QueryFn, QueryPredicate } from '../context.js';
import { StructureQuery } from '../query.js';
import { StructureSelection } from '../selection.js';
import { LinearGroupingBuilder } from '../utils/builders.js';
import type { SchemaItem } from '../../structure/element/schema.js';
import { substructureFromRows } from '../../structure/element/schema-selection/row-structure.js';
import { structureSubtract } from '../utils/structure-set.js';
import type { StructureSubsetBuilder } from '../../structure/util/subset-builder.js';

export const none: StructureQuery = (ctx) => StructureSelection.Sequence(ctx.inputStructure, []);
export const all: StructureQuery = (ctx) => StructureSelection.Singletons(ctx.inputStructure, ctx.inputStructure);

/** The elements which satisfy at least one of `rows` (as a single set), found through the indices of the models. */
export function elementSchema(rows: readonly SchemaItem[]): StructureQuery {
  return function query_elementSchema(ctx) {
    ctx.throwIfTimedOut();
    const structure = substructureFromRows(ctx.inputStructure, rows);
    ctx.throwIfTimedOut();
    return StructureSelection.Sequence(ctx.inputStructure, structure.elementCount === 0 ? [] : [structure]);
  };
}

export interface AtomsQueryParams {
  /** Query to be executed for each unit once */
  unitTest: QueryPredicate;
  /** Query to be executed for each entity once */
  entityTest: QueryPredicate;
  /** Query to be executed for each chain once */
  chainTest: QueryPredicate;
  /** Query to be executed for each residue (or coarse element) once */
  residueTest: QueryPredicate;
  /** Query to be executed for each atom */
  atomTest: QueryPredicate;
  groupBy: QueryFn;
}

export function residues(params?: Partial<AtomsQueryParams>) {
  return atoms({ ...params, groupBy: (ctx) => P.residue.key(ctx.element) });
}
export function chains(params?: Partial<AtomsQueryParams>) {
  return atoms({ ...params, groupBy: (ctx) => P.chain.key(ctx.element) });
}

function _true(ctx: QueryContextView) {
  return true;
}
function _zero(ctx: QueryContextView) {
  return 0;
}

export function atoms(params?: Partial<AtomsQueryParams>): StructureQuery {
  if (
    !params ||
    (!params.atomTest &&
      !params.residueTest &&
      !params.chainTest &&
      !params.entityTest &&
      !params.unitTest &&
      !params.groupBy)
  )
    return all;
  if (
    !!params.atomTest &&
    !params.residueTest &&
    !params.chainTest &&
    !params.entityTest &&
    !params.unitTest &&
    !params.groupBy
  )
    return atomGroupsLinear(params.atomTest);

  const normalized: AtomsQueryParams = {
    unitTest: params.unitTest || _true,
    entityTest: params.entityTest || _true,
    chainTest: params.chainTest || _true,
    residueTest: params.residueTest || _true,
    atomTest: params.atomTest || _true,
    groupBy: params.groupBy || _zero,
  };

  if (!params.groupBy) return atomGroupsSegmented(normalized);
  return atomGroupsGrouped(normalized);
}

/** Finding where the next residue ends, in fourths of a step (`QueryContext.called`). */
const FourthsOfResidue = 32;

function atomGroupsLinear(atomTest: QueryPredicate): StructureQuery {
  return StructureQuery.ofParts(function* query_atomGroupsLinear(ctx) {
    const { inputStructure } = ctx;
    const { over } = atomTest;
    if (atomTest.least && !over) ctx.expectCalls(atomTest.least * inputStructure.elementCount);
    const { units } = inputStructure;
    const { turns } = ctx;
    const l = ctx.pushCurrentElement();
    const builder = inputStructure.subsetBuilder(true);

    l.structure = inputStructure;
    for (const unit of units) {
      l.unit = unit;
      const elements = unit.elements;

      builder.beginUnit(unit.id);
      if (over && unit.kind === Unit.Kind.Atomic) {
        // the same for all atoms of the chain or the residue
        const { chainAtomSegments, residueAtomSegments } = unit.model.atomicHierarchy;
        const it = Segmentation.transientSegments<ElementIndex>(
          over === 'chain' ? chainAtomSegments : residueAtomSegments,
          elements,
        );
        while (it.hasNext) {
          const { start, end } = it.move();
          l.element = elements[start];
          if (atomTest(ctx)) builder.addElementRange(elements, start, end);
          if (turns?.isDue) yield;
        }
      } else {
        for (let j = 0, _j = elements.length; j < _j; j++) {
          l.element = elements[j];
          if (atomTest(ctx)) builder.addElement(l.element);
          if (turns?.isDue) yield;
        }
      }
      builder.commitUnit();

      ctx.throwIfTimedOut();
    }
    ctx.popCurrentElement();
    return StructureSelection.Singletons(inputStructure, builder.getStructure());
  });
}

function atomGroupsSegmented({
  unitTest,
  entityTest,
  chainTest,
  residueTest,
  atomTest,
}: AtomsQueryParams): StructureQuery {
  return StructureQuery.ofParts(function* query_atomGroupsSegmented(ctx) {
    const { inputStructure } = ctx;
    const { units } = inputStructure;
    const { turns } = ctx;
    const l = ctx.pushCurrentElement();
    const builder = inputStructure.subsetBuilder(true);

    const chainLevel = residueTest === _true && atomTest === _true;
    const residueLevel = atomTest === _true;
    const passingChains: number[] = [];

    l.structure = inputStructure;
    for (const unit of units) {
      l.unit = unit;
      if (!unitTest(ctx)) continue;

      const { elements, model } = unit;
      builder.beginUnit(unit.id);

      if (unit.kind === Unit.Kind.Atomic) {
        const chainsIt = Segmentation.transientSegments(unit.model.atomicHierarchy.chainAtomSegments, elements);
        const residuesIt = Segmentation.transientSegments(unit.model.atomicHierarchy.residueAtomSegments, elements);

        while (chainsIt.hasNext) {
          const chainSegment = chainsIt.move();
          l.element = elements[chainSegment.start];
          // test entity and chain
          if (!entityTest(ctx) || !chainTest(ctx)) continue;

          if (chainLevel) {
            passingChains.push(chainSegment.start, chainSegment.end);
            continue;
          }

          residuesIt.setSegment(chainSegment);
          while (residuesIt.hasNext) {
            const residueSegment = residuesIt.move();
            ctx.called(FourthsOfResidue);
            l.element = elements[residueSegment.start];

            // test residue
            const isIn = residueTest(ctx);
            if (turns?.isDue) yield;
            if (!isIn) continue;

            if (residueLevel) {
              builder.addElementRange(elements, residueSegment.start, residueSegment.end);
              continue;
            }

            for (let j = residueSegment.start, _j = residueSegment.end; j < _j; j++) {
              l.element = elements[j];
              // test atom
              if (atomTest(ctx)) {
                builder.addElement(l.element);
              }
              if (turns?.isDue) yield;
            }
          }
        }
      } else {
        const { chainElementSegments } =
          unit.kind === Unit.Kind.Spheres ? model.coarseHierarchy.spheres : model.coarseHierarchy.gaussians;
        const chainsIt = Segmentation.transientSegments(chainElementSegments, elements);

        while (chainsIt.hasNext) {
          const chainSegment = chainsIt.move();
          l.element = elements[chainSegment.start];
          // test entity and chain
          if (!entityTest(ctx) || !chainTest(ctx)) continue;

          if (chainLevel) {
            passingChains.push(chainSegment.start, chainSegment.end);
            continue;
          }

          for (let j = chainSegment.start, _j = chainSegment.end; j < _j; j++) {
            l.element = elements[j];
            // test residue/coarse element
            if (residueTest(ctx)) {
              builder.addElement(l.element);
            }
            if (turns?.isDue) yield;
          }
        }
      }
      if (chainLevel) addChainRanges(builder, unit.id, elements, passingChains);
      builder.commitUnit();

      ctx.throwIfTimedOut();
    }
    ctx.popCurrentElement();
    return StructureSelection.Singletons(inputStructure, builder.getStructure());
  });
}

/**
 * Adds the passing chains' element ranges (start, end pairs) of a unit and clears the list. A unit whose every chain
 * passes is set whole: no copy of its elements, and the subset builder reuses the parent unit (perf-audit-2 05/P19).
 */
function addChainRanges(
  builder: StructureSubsetBuilder,
  unitId: number,
  elements: StructureElement.Set,
  ranges: number[],
) {
  let size = 0;
  for (let i = 0, il = ranges.length; i < il; i += 2) size += ranges[i + 1] - ranges[i];
  if (size === elements.length) {
    builder.setUnit(unitId, elements);
  } else {
    for (let i = 0, il = ranges.length; i < il; i += 2) builder.addElementRange(elements, ranges[i], ranges[i + 1]);
  }
  ranges.length = 0;
}

function atomGroupsGrouped({
  unitTest,
  entityTest,
  chainTest,
  residueTest,
  atomTest,
  groupBy,
}: AtomsQueryParams): StructureQuery {
  return StructureQuery.ofParts(function* query_atomGroupsGrouped(ctx) {
    const { inputStructure } = ctx;
    const { units } = inputStructure;
    const { turns } = ctx;
    const l = ctx.pushCurrentElement();
    const builder = new LinearGroupingBuilder(inputStructure);

    l.structure = inputStructure;
    for (const unit of units) {
      l.unit = unit;
      if (!unitTest(ctx)) continue;

      const { elements, model } = unit;

      if (unit.kind === Unit.Kind.Atomic) {
        const chainsIt = Segmentation.transientSegments(model.atomicHierarchy.chainAtomSegments, elements);
        const residuesIt = Segmentation.transientSegments(model.atomicHierarchy.residueAtomSegments, elements);

        while (chainsIt.hasNext) {
          const chainSegment = chainsIt.move();
          l.element = elements[chainSegment.start];
          // test entity and chain
          if (!entityTest(ctx) || !chainTest(ctx)) continue;

          residuesIt.setSegment(chainSegment);
          while (residuesIt.hasNext) {
            const residueSegment = residuesIt.move();
            ctx.called(FourthsOfResidue);
            l.element = elements[residueSegment.start];

            // test residue
            const isIn = residueTest(ctx);
            if (turns?.isDue) yield;
            if (!isIn) continue;

            for (let j = residueSegment.start, _j = residueSegment.end; j < _j; j++) {
              l.element = elements[j];
              // test atom
              if (atomTest(ctx)) {
                builder.add(groupBy(ctx), unit.id, l.element);
              }
              if (turns?.isDue) yield;
            }
          }
        }
      } else {
        const { chainElementSegments } =
          unit.kind === Unit.Kind.Spheres ? model.coarseHierarchy.spheres : model.coarseHierarchy.gaussians;
        const chainsIt = Segmentation.transientSegments(chainElementSegments, elements);
        while (chainsIt.hasNext) {
          const chainSegment = chainsIt.move();
          l.element = elements[chainSegment.start];
          // test entity and chain
          if (!entityTest(ctx) || !chainTest(ctx)) continue;

          for (let j = chainSegment.start, _j = chainSegment.end; j < _j; j++) {
            l.element = elements[j];
            // test residue/coarse element
            if (residueTest(ctx)) {
              builder.add(groupBy(ctx), unit.id, l.element);
            }
            if (turns?.isDue) yield;
          }
        }
      }

      ctx.throwIfTimedOut();
    }
    ctx.popCurrentElement();
    return builder.getSelection();
  });
}

function getRingStructure(unit: Unit.Atomic, ring: UnitRing, inputStructure: Structure) {
  const elements = new Int32Array(ring.length) as any as ElementIndex[];
  for (let i = 0, _i = ring.length; i < _i; i++) elements[i] = unit.elements[ring[i]];
  return Structure.create([unit.getChild(SortedArray.ofSortedArray(elements))], { parent: inputStructure });
}

export function rings(fingerprints?: ArrayLike<UnitRing.Fingerprint>, onlyAromatic?: boolean): StructureQuery {
  return StructureQuery.ofParts(function* query_rings(ctx) {
    const { units } = ctx.inputStructure;
    const ret = StructureSelection.LinearBuilder(ctx.inputStructure);

    if (!fingerprints || fingerprints.length === 0) {
      for (const u of units) {
        if (!Unit.isAtomic(u)) continue;
        if (ctx.isDue(u.elements.length)) yield;

        if (onlyAromatic) {
          for (const r of u.rings.aromaticRings) {
            ret.add(getRingStructure(u, u.rings.all[r], ctx.inputStructure));
          }
        } else {
          for (const r of u.rings.all) {
            ret.add(getRingStructure(u, r, ctx.inputStructure));
          }
        }
      }
    } else {
      const uniqueFps = UniqueArray.create<UnitRing.Fingerprint, UnitRing.Fingerprint>();
      for (let i = 0; i < fingerprints.length; i++) UniqueArray.add(uniqueFps, fingerprints[i], fingerprints[i]);

      for (const u of units) {
        if (!Unit.isAtomic(u)) continue;
        if (ctx.isDue(u.elements.length)) yield;

        const rings = u.rings;
        for (const fp of uniqueFps.array) {
          if (!rings.byFingerprint.has(fp)) continue;
          for (const r of rings.byFingerprint.get(fp)!) {
            if (onlyAromatic && !rings.aromaticRings.includes(r)) continue;
            ret.add(getRingStructure(u, rings.all[r], ctx.inputStructure));
          }
        }
      }
    }

    return ret.getSelection();
  });
}

export function querySelection(
  selection: StructureQuery,
  query: StructureQuery,
  inComplement: boolean = false,
): StructureQuery {
  return StructureQuery.ofParts(function* query_querySelection(ctx) {
    const targetSel = yield* StructureQuery.parts(selection, ctx);
    const none = StructureSelection.structureCount(targetSel) === 0;
    // Nothing selected: nothing to query in, except in the complement, which is then everything (`not hydro` in a
    // structure without hydrogens is every atom).
    if (none && !inComplement) return targetSel;

    const target = inComplement
      ? none
        ? ctx.inputStructure
        : structureSubtract(ctx.inputStructure, StructureSelection.unionStructure(targetSel))
      : StructureSelection.unionStructure(targetSel);

    if (target.elementCount === 0) return StructureSelection.Empty(ctx.inputStructure);
    ctx.throwIfTimedOut();

    ctx.pushInputStructure(target);
    const result = yield* StructureQuery.parts(query, ctx);
    ctx.popInputStructure();
    return StructureSelection.withInputStructure(result, ctx.inputStructure);
  });
}

export function bondedAtomicPairs(bondTest?: QueryPredicate): StructureQuery {
  return StructureQuery.ofParts(function* query_bondedAtomicPairs(ctx) {
    const structure = ctx.inputStructure;

    const interBonds = structure.interUnitBonds;
    // Note: each bond is called twice, that's why we need the unique builder.
    const ret = StructureSelection.UniqueBuilder(ctx.inputStructure);

    ctx.pushCurrentBond();
    const atomicBond = ctx.atomicBond;
    atomicBond.setTestFn(bondTest);

    atomicBond.setStructure(structure);

    // Process intra unit bonds
    for (const unit of structure.units) {
      if (unit.kind !== Unit.Kind.Atomic) continue;

      const {
        offset: intraBondOffset,
        b: intraBondB,
        edgeProps: { flags, order, key },
      } = unit.bonds;
      atomicBond.a.unit = unit;
      atomicBond.b.unit = unit;
      for (let i = 0 as StructureElement.UnitIndex, _i = unit.elements.length; i < _i; i++) {
        atomicBond.aIndex = i as StructureElement.UnitIndex;
        atomicBond.a.element = unit.elements[i];
        if (ctx.isDue(20)) yield;

        // check intra unit bonds
        for (let lI = intraBondOffset[i], _lI = intraBondOffset[i + 1]; lI < _lI; lI++) {
          atomicBond.bIndex = intraBondB[lI] as StructureElement.UnitIndex;
          atomicBond.b.element = unit.elements[intraBondB[lI]];
          atomicBond.type = flags[lI];
          atomicBond.order = order[lI];
          atomicBond.key = key[lI];
          // No need to "swap test" because each bond direction will be visited eventually.
          if (atomicBond.test(ctx, false)) {
            const b = structure.subsetBuilder(false);
            b.beginUnit(unit.id);
            b.addElement(atomicBond.a.element);
            b.addElement(atomicBond.b.element);
            b.commitUnit();
            ret.add(b.getStructure());
          }
        }
      }
    }

    // Process inter unit bonds
    for (const bond of interBonds.edges) {
      atomicBond.a.unit = structure.unitMap.get(bond.unitA) as Unit.Atomic;
      atomicBond.a.element = atomicBond.a.unit.elements[bond.indexA];
      atomicBond.aIndex = bond.indexA;
      atomicBond.b.unit = structure.unitMap.get(bond.unitB) as Unit.Atomic;
      atomicBond.b.element = atomicBond.b.unit.elements[bond.indexB];
      atomicBond.bIndex = bond.indexB;
      atomicBond.order = bond.props.order;
      atomicBond.type = bond.props.flag;
      atomicBond.key = bond.props.key;

      // No need to "swap test" because each bond direction will be visited eventually.
      if (atomicBond.test(ctx, false)) {
        const b = structure.subsetBuilder(false);
        b.addToUnit(atomicBond.a.unit.id, atomicBond.a.element);
        b.addToUnit(atomicBond.b.unit.id, atomicBond.b.element);
        ret.add(b.getStructure());
      }
      if (ctx.isDue(20)) yield;
    }

    ctx.popCurrentBond();
    return ret.getSelection();
  });
}
