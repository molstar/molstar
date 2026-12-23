/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { Particle } from '@molstar/model/model/particles/particle-list';
import { type GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { type Loci as ModelLoci, isEveryLoci } from '@molstar/model/model/loci';
import { Visual } from '../../../visual.js';
import type { Representation } from '../../../representation.js';
import { Interval, OrderedSet } from '@molstar/core/data/int';

/** the layers a target's visual takes (`Representation.State`'s), a loci of each by the list's particles */
export type TargetLayers = Partial<
  Pick<Representation.State, 'overpaint' | 'transparency' | 'emissive' | 'substance' | 'clipping' | 'wiggle'>
>;

export const TargetLayerKeys = ['overpaint', 'transparency', 'emissive', 'substance', 'clipping', 'wiggle'] as const;

/** `layers` with each layer's loci `map`ped (a layer whose loci maps to none left out) */
export function mapTargetLayers(layers: TargetLayers, map: (loci: ModelLoci) => ModelLoci | undefined): TargetLayers {
  const mapped: TargetLayers = {};
  for (const k of TargetLayerKeys) {
    const value = layers[k] as { layers: ReadonlyArray<{ loci: ModelLoci }> } | undefined;
    if (!value) continue;
    const out: { loci: ModelLoci }[] = [];
    for (const layer of value.layers) {
      const loci = map(layer.loci);
      if (loci) out.push({ ...layer, loci });
    }
    (mapped as any)[k] = { ...value, layers: out };
  }
  return mapped;
}

/** `layers`' each by `lociApply` on `renderObject` (`Visual.setOverpaint` and the others: each cleared first) */
export function setTargetLayers(renderObject: GraphicsRenderObject, layers: TargetLayers, lociApply: Visual.LociApply) {
  if (layers.overpaint) Visual.setOverpaint(renderObject, layers.overpaint, lociApply, true);
  if (layers.transparency) Visual.setTransparency(renderObject, layers.transparency, lociApply, true);
  if (layers.emissive) Visual.setEmissive(renderObject, layers.emissive, lociApply, true);
  if (layers.substance) Visual.setSubstance(renderObject, layers.substance, lociApply, true);
  if (layers.clipping) Visual.setClipping(renderObject, layers.clipping, lociApply, true);
  if (layers.wiggle) Visual.setWiggle(renderObject, layers.wiggle, lociApply, true);
}

/**
 * A loci of the list on a target's instances `particleIndices` (an instance a particle of them): their runs applied,
 * every loci all of them
 */
export function createTargetLociApply(particleIndices: OrderedSet<number>): Visual.LociApply {
  const instanceCount = OrderedSet.size(particleIndices);
  return (loci, apply) => {
    // Fast path: whole visual selected
    if (isEveryLoci(loci)) {
      return apply(Interval.ofBounds(0, instanceCount));
    }
    if (!Particle.isLoci(loci) || Particle.isLociEmpty(loci)) return false;
    // Intersect loci indices with this visual's particle indices
    const intersection = OrderedSet.intersect(loci.indices, particleIndices);
    const intersectionSize = OrderedSet.size(intersection);
    if (intersectionSize === 0) return false;
    // Fast path: all instances in this target are covered
    if (intersectionSize === instanceCount) {
      return apply(Interval.ofBounds(0, instanceCount));
    }
    // Iterate intersection in order; indexOf gives monotonically increasing instance indices → merge runs
    let changed = false;
    let start = -1,
      end = -1;
    OrderedSet.forEach(intersection, (particleIdx) => {
      const instanceIdx = OrderedSet.indexOf(particleIndices, particleIdx);
      if (start === -1) {
        start = end = instanceIdx;
      } else if (instanceIdx === end + 1) {
        end = instanceIdx;
      } else {
        if (apply(Interval.ofBounds(start, end + 1))) changed = true;
        start = end = instanceIdx;
      }
    });
    if (start !== -1 && apply(Interval.ofBounds(start, end + 1))) changed = true;
    return changed;
  };
}
