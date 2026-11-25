/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A pick made a target (plugin › Interaction › Granularity): the engine's atoms normalized to a gesture's level, the
// structure's scene ref, exact atoms as a `Target`; and the hover path's comparison of two picks at a level, which
// reads indices only and makes nothing (plugin › Performance).

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { PluginContext } from '@molstar/plugin/context';
import { structureHash } from './reader.js';
import type { Granularity, Ref, Target } from './types.js';

const EngineGranularity: Record<Granularity, Loci.Granularity> = {
  element: 'element',
  residue: 'residue',
  // the engine has no secondary-structure level yet: a residue
  'secondary-structure': 'residue',
  chain: 'chain',
  entity: 'entity',
  model: 'model',
  structure: 'structure',
  operator: 'operator',
};

/** The engine's level for a gesture's (secondary structure: a residue). */
export function engineGranularity(g: Granularity): Loci.Granularity {
  return EngineGranularity[g];
}

export function applyGranularity(loci: StructureElement.Loci, g: Granularity): StructureElement.Loci {
  if (g === 'element') return loci;
  const out = Loci.applyGranularity(loci, EngineGranularity[g]);
  return StructureElement.Loci.is(out) ? out : loci;
}

/** Exact atoms of one structure version as a target. */
export function bundleTarget(ref: Ref, loci: StructureElement.Loci): Target {
  return {
    structures: [ref],
    select: { bundle: StructureElement.Bundle.fromLoci(loci), structureHash: structureHash(loci.structure) },
  };
}

/** The structure's scene ref (the engine cell holding it), read when a target is made, never on the hover path. */
export function structureRef(engine: PluginContext, structure: Structure): Ref | undefined {
  for (const [ref, cell] of engine.state.data.cells) if (cell.obj?.data === structure) return ref;
  // a pick of a structure the scene derived from another (a representation's own): its root's cell
  const root = structure.root;
  if (root !== structure) for (const [ref, cell] of engine.state.data.cells) if (cell.obj?.data === root) return ref;
  return undefined;
}

/** The pick's atoms as a target at `g`, or none (a pick outside the scene's structures). */
export function pickTarget(engine: PluginContext, loci: StructureElement.Loci, g: Granularity): Target | undefined {
  const ref = structureRef(engine, loci.structure);
  return ref === undefined ? undefined : bundleTarget(ref, applyGranularity(loci, g));
}

/**
 * What a pick is at a level, by identity and index: two picks with equal keys are the same target. Written in place
 * (the hover path's): the structure, an owner at the level (a unit, a model) and an index in it.
 */
export interface PickKey {
  structure: Structure | undefined;
  owner: object | undefined;
  index: number;
}

export const NoPick = (): PickKey => ({ structure: undefined, owner: undefined, index: -1 });

/**
 * Writes the key of `loci`'s first atom at `g` into `key`; reads indices only. A coarse level (entity, operator) keys
 * by its unit: a move within the level compares as a new target, which costs a label, never a wrong one.
 */
export function writePickKey(key: PickKey, loci: StructureElement.Loci | undefined, g: Granularity): void {
  const first = loci?.elements[0];
  if (!loci || !first || OrderedSet.size(first.indices) === 0) {
    key.structure = undefined;
    key.owner = undefined;
    key.index = -1;
    return;
  }
  const unit = first.unit;
  // the first atom: `min` (an ordered set's first), never `getAt`: its sum is a heap number in the optimized code
  const element = unit.elements[OrderedSet.min(first.indices)];
  key.structure = loci.structure;
  switch (g) {
    case 'element':
      key.owner = unit;
      key.index = element;
      return;
    case 'residue':
    case 'secondary-structure':
      key.owner = unit;
      key.index = Unit.isAtomic(unit) ? unit.residueIndex[element] : element;
      return;
    case 'chain':
      key.owner = unit;
      key.index = Unit.isAtomic(unit) ? unit.chainIndex[element] : -1;
      return;
    case 'model':
      key.owner = unit.model;
      key.index = -1;
      return;
    case 'structure':
      key.owner = loci.structure;
      key.index = -1;
      return;
    default:
      key.owner = unit;
      key.index = -1;
  }
}

export function samePick(a: PickKey, b: PickKey): boolean {
  return a.structure === b.structure && a.owner === b.owner && a.index === b.index;
}
