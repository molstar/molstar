/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureQuery } from '../query.js';
import { StructureSelection } from '../selection.js';
import { none } from './generators.js';
import { HashSet } from '@molstar/core/data/generic';
import { Structure } from '../../structure.js';
import { structureUnion } from '../utils/structure-set.js';

export function merge(queries: ArrayLike<StructureQuery>): StructureQuery {
  if (queries.length === 0) {
    return none;
  } else if (queries.length === 1) {
    return queries[0];
  }
  return StructureQuery.ofParts(function* (ctx) {
    const selections: StructureSelection[] = [];
    for (let i = 0; i < queries.length; i++) selections.push(yield* StructureQuery.parts(queries[i], ctx));
    // atoms, each a set of its own: their union, with no set made for each
    if (selections.every(StructureSelection.isSingleton)) {
      const parts = selections.filter((s) => !StructureSelection.isEmpty(s)).map((s) => s.structure);
      if (!parts.length) return StructureSelection.Empty(ctx.inputStructure);
      return StructureSelection.Singletons(ctx.inputStructure, structureUnion(ctx.inputStructure, parts));
    }
    const ret = StructureSelection.UniqueBuilder(ctx.inputStructure);
    for (const selection of selections) {
      for (const s of StructureSelection.sets(selection)) {
        ret.add(s);
        if (ctx.isDue(100)) yield;
      }
    }
    return ret.getSelection();
  });
}

export function intersect(queries: ArrayLike<StructureQuery>): StructureQuery {
  if (queries.length === 0) {
    return none;
  } else if (queries.length === 1) {
    return queries[0];
  }
  return StructureQuery.ofParts(function* (ctx) {
    const selections: StructureSelection[] = [];
    for (let i = 0; i < queries.length; i++) selections.push(yield* StructureQuery.parts(queries[i], ctx));
    let pivotIndex = 0,
      pivotLength = StructureSelection.structureCount(selections[0]);
    for (let i = 1; i < selections.length; i++) {
      const len = StructureSelection.structureCount(selections[i]);
      if (len < pivotLength) {
        pivotIndex = i;
        pivotLength = len;
      }
    }

    ctx.throwIfTimedOut();
    const pivotSet = HashSet<Structure>((s) => s.hashCode, Structure.areUnitIdsAndIndicesEqual);
    StructureSelection.forEach(selections[pivotIndex], (s) => pivotSet.add(s));

    const ret = StructureSelection.UniqueBuilder(ctx.inputStructure);

    for (let pI = 0; pI < selections.length; pI++) {
      if (pI === pivotIndex) continue;
      StructureSelection.forEach(selections[pI], (s) => {
        if (pivotSet.has(s)) ret.add(s);
      });
      ctx.throwIfTimedOut();
    }

    return ret.getSelection();
  });
}

// TODO: distanceCluster
