/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Around from a part of another kind (plugin › Selection › A selection of any kind): the atoms of a structure within a
// radius of the part's bounding sphere. By unit: a unit the grown sphere misses is skipped, one it covers whole is taken
// whole (no per-atom search), else the unit's own lookup in its frame; each unit's atoms one ordered set.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { Interval } from '@molstar/core/data/int/interval';
import type { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Unit } from '@molstar/model/model/structure/structure/unit';

type UnitIndex = StructureElement.UnitIndex;

/** A sphere a part gives that bounds something: finite, of a positive radius (an empty part's is none). */
export function isBounding(s: Sphere3D | undefined): s is Sphere3D {
  return !!s && s.radius > 0 && Number.isFinite(s.radius) && s.center.every(Number.isFinite);
}

/** How many units were searched atom by atom (for the tests: a sphere over a whole unit searches none). */
/** The parts' bounding spheres; an empty part's (radius 0 at the origin) bounds nothing: skipped. */
export function spheresOf(parts: Iterable<{ readonly loci: Loci }>): Sphere3D[] {
  const out: Sphere3D[] = [];
  for (const p of parts) {
    const s = Loci.getBoundingSphere(p.loci);
    if (isBounding(s)) out.push(s);
  }
  return out;
}

export interface AroundCounts {
  searched: number;
}

const pivot = Vec3();
const centerOf = Vec3();

/** The atoms of `structure` within `radius` of any of `spheres` (from their surface), each unit's as one ordered set. */
export function atomsNear(
  structure: Structure,
  spheres: readonly Sphere3D[],
  radius: number,
  counts?: AroundCounts,
): StructureElement.Loci {
  const reach = spheres.filter(isBounding);
  const elements: { unit: Unit; indices: OrderedSet<UnitIndex> }[] = [];
  if (!reach.length) return StructureElement.Loci(structure, elements);
  for (const unit of structure.units) {
    // the unit's own frame: its boundary and lookup are of its model's coordinates
    const operator = unit.conformation.operator;
    const bounds = unit.boundary.sphere;
    let set: OrderedSet<UnitIndex> | undefined;
    for (const s of reach) {
      const r = s.radius + radius;
      Vec3.copy(pivot, s.center);
      if (!operator.isIdentity) Vec3.transformMat4(pivot, pivot, operator.inverse);
      const d = Vec3.distance(pivot, Vec3.copy(centerOf, bounds.center));
      if (d > r + bounds.radius) continue;
      if (d + bounds.radius <= r) {
        set = Interval.ofLength(unit.elements.length) as OrderedSet<UnitIndex>;
        break;
      }
      if (counts) counts.searched++;
      const found = unit.lookup3d.find(pivot[0], pivot[1], pivot[2], r);
      if (!found.count) continue;
      const near = OrderedSet.ofSortedArray(
        SortedArray.ofUnsortedArray<UnitIndex>(found.indices.slice(0, found.count)),
      );
      set = set ? OrderedSet.union(set, near) : near;
    }
    if (set && OrderedSet.size(set)) elements.push({ unit, indices: set });
  }
  return StructureElement.Loci(structure, elements);
}
