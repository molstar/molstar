/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A pick made a target (plugin › Interaction › Granularity): the engine's atoms normalized to a gesture's level, the
// structure's scene ref, exact atoms as a `Target`; and the hover path's comparison of two picks at a level, which
// reads indices only and makes nothing (plugin › Performance).

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { StateObjectCell } from '@molstar/core/state';
import { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { Bond } from '@molstar/model/model/structure/structure/unit/bonds';
import type { PluginContext } from '@molstar/engine/context';
import { structureHash } from './reader.js';
import { isOfResidues, ofResidues } from './places.js';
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
  'element-instances': 'elementInstances',
  'residue-instances': 'residueInstances',
  'chain-instances': 'chainInstances',
};

/** An instance level's own (its key: a move to another instance of the same is a new target, a label more). */
const InstanceBase: Partial<Record<Granularity, Granularity>> = {
  'element-instances': 'element',
  'residue-instances': 'residue',
  'chain-instances': 'chain',
};

/**
 * The picking level (plugin › Interaction › Granularity): the selection's (the toolbar's) when composed, else
 * `config.interaction.granularity.hover`; one for the hover, the canvas's clicks and the context menu's pick. A field
 * read: the hover path calls it a move.
 */
export function pickingLevel(models: object, hover: Granularity): Granularity {
  return (models as { selection?: { granularity: { value: Granularity } } }).selection?.granularity.value ?? hover;
}

/** The engine's level for a gesture's (secondary structure: a residue). */
export function engineGranularity(g: Granularity): Loci.Granularity {
  return EngineGranularity[g];
}

export function applyGranularity(loci: StructureElement.Loci, g: Granularity): StructureElement.Loci {
  if (g === 'element') return loci;
  const out = Loci.applyGranularity(loci, EngineGranularity[g]);
  return StructureElement.Loci.is(out) ? out : loci;
}

/** A level that takes whole residues. */
export const isResidueLevel = (g: Granularity): boolean => g !== 'element' && g !== 'element-instances';

/** Exact atoms of one structure version as a target; picked as residues, it stays so (`ofResidues`). */
export function bundleTarget(ref: Ref, loci: StructureElement.Loci): Target {
  return {
    structures: [ref],
    select: {
      bundle: ofResidues(StructureElement.Bundle.fromLoci(loci), isOfResidues(loci)),
      structureHash: structureHash(loci.structure),
    },
  };
}

/**
 * The scene structure a pick's structure belongs to (plugin › Interaction › Granularity): a representation draws a
 * component's substructure, or the structure under its conformation transform; the engine keeps each one's topmost
 * structure cell (its substructure-parent helper, a map read). Read when a target is made, never on the hover path.
 */
export function sceneStructure(engine: PluginContext, structure: Structure): StateObjectCell | undefined {
  const cell = engine.helpers.substructureParent.get(structure, true);
  return cell?.obj ? cell : undefined;
}

/** The structure's scene ref: the topmost structure cell holding it or its parent. */
export function structureRef(engine: PluginContext, structure: Structure): Ref | undefined {
  return sceneStructure(engine, structure)?.transform.ref;
}

/**
 * The pick's atoms on its scene structure (plugin › Interaction › Granularity): remapped from a component's
 * substructure, the same loci when it is the scene's or outside the scene. Its level is applied after, as the engine
 * normalizes.
 */
export function onScene(engine: PluginContext, loci: StructureElement.Loci): StructureElement.Loci {
  const root = sceneStructure(engine, loci.structure)?.obj?.data as Structure | undefined;
  return root === undefined || root === loci.structure ? loci : StructureElement.Loci.remap(loci, root);
}

/**
 * The pick's atoms as a target at `g`, or none (a pick outside the scene's structures): remapped onto the scene
 * structure first (a component's atoms are the structure's), its level applied after, as the engine normalizes.
 */
export function pickTarget(engine: PluginContext, loci: StructureElement.Loci, g: Granularity): Target | undefined {
  const ref = structureRef(engine, loci.structure);
  if (ref === undefined) return undefined;
  const at = applyGranularity(onScene(engine, loci), g);
  return bundleTarget(ref, ofResidues(at, isResidueLevel(g)));
}

/**
 * What a pick is at a level, by identity and index: two picks with equal keys are the same target. Written in place
 * (the hover path's): the structure, an owner at the level (a unit, a model) and an index in it.
 */
export interface PickKey {
  structure: Structure | undefined;
  owner: object | undefined;
  index: number;
  /** A bond's other atom at the level (its index there), -1 for atoms: an atom and its bond differ. */
  other: number;
}

export const NoPick = (): PickKey => ({ structure: undefined, owner: undefined, index: -1, other: -1 });

/** The index of `element` of `unit` at `g`, -1 where the level keys by its owner alone. */
function levelIndex(unit: Unit, element: number, g: Granularity): number {
  switch (InstanceBase[g] ?? g) {
    case 'element':
      return element;
    case 'residue':
    case 'secondary-structure':
      return Unit.isAtomic(unit) ? unit.residueIndex[element] : element;
    case 'chain':
      return Unit.isAtomic(unit) ? unit.chainIndex[element] : -1;
    default:
      return -1;
  }
}

function writeAt(key: PickKey, structure: Structure, unit: Unit, element: number, g: Granularity): void {
  key.structure = structure;
  key.owner = g === 'model' ? unit.model : g === 'structure' ? structure : unit;
  key.index = levelIndex(unit, element, g);
}

function clearKey(key: PickKey): void {
  key.structure = undefined;
  key.owner = undefined;
  key.index = -1;
  key.other = -1;
}

/**
 * Writes the key of `loci`'s first atom at `g` into `key`; reads indices only. A coarse level (entity, operator) keys
 * by its unit: a move within the level compares as a new target, which costs a label, never a wrong one.
 */
export function writePickKey(key: PickKey, loci: StructureElement.Loci | undefined, g: Granularity): void {
  const first = loci?.elements[0];
  if (!loci || !first || OrderedSet.size(first.indices) === 0) return clearKey(key);
  const unit = first.unit;
  // the first atom: `min` (an ordered set's first), never `getAt`: its sum is a heap number in the optimized code
  writeAt(key, loci.structure, unit, unit.elements[OrderedSet.min(first.indices)], g);
  key.other = -1;
}

/** Writes the key of a bond pick (its first bond's two atoms at `g`) into `key`; reads indices only. */
export function writeBondKey(key: PickKey, loci: Bond.Loci, g: Granularity): void {
  const b = loci.bonds[0];
  if (!b) return clearKey(key);
  writeAt(key, loci.structure, b.aUnit, b.aUnit.elements[b.aIndex], g);
  key.other = levelIndex(b.bUnit, b.bUnit.elements[b.bIndex], g);
}

export function samePick(a: PickKey, b: PickKey): boolean {
  return a.structure === b.structure && a.owner === b.owner && a.index === b.index && a.other === b.other;
}

/**
 * The engine's pick as atoms (plugin › Interaction › Granularity): an element pick as is, a bond's as its two atoms
 * (v5's conversion), else none (a shape, a volume). Makes the atoms of a bond: called when the pick changed.
 */
export function pickAtoms(loci: Loci): StructureElement.Loci | undefined {
  if (StructureElement.Loci.is(loci)) return StructureElement.Loci.isEmpty(loci) ? undefined : loci;
  if (Bond.isLoci(loci) && loci.bonds.length > 0) return Bond.toStructureElementLoci(loci);
  return undefined;
}
