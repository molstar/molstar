/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParticleSites, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { Unit } from '@molstar/model/model/structure';

// What a target has for a type of representation to draw: atoms for ball & stick, a trace for a cartoon.

/** A target drawn by its elements: a structure or sites */
type ElementTarget = Extract<ParticleTarget, { kind: 'structure' | 'sites' }>;

/** Whether `target` has atoms, not beads alone (sites without elements, a structure of coarse units) */
export function hasTargetAtoms(target: ElementTarget) {
  if (target.kind === 'sites') {
    const { sites } = target;
    if (!ParticleSites.hasElements(sites)) return false;
    // a pack's types are its every target's: by the target's own sites, the first of a known element
    for (let i = 0; i < sites.count; ++i) if (ParticleSites.getElement(sites, i) > 0) return true;
    return false;
  }
  return target.structure.units.some(Unit.isAtomic);
}

/** Whether `target` has a trace to draw as a cartoon: a polymer's residues, or the one kept with its sites */
export function hasTargetTrace(target: ElementTarget) {
  return target.kind === 'sites' ? !!target.sites.trace : target.structure.polymerResidueCount > 0;
}
