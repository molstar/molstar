/**
 * Copyright (c) 2019-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.bittrich@rcsb.org>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task, type RuntimeContext } from '@molstar/core/task';
// import { BitFlags } from '../../../mol-util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import {
  type ElementIndex,
  type Structure,
  type StructureElement,
  StructureProperties,
  type Unit,
} from '@molstar/model/model/structure';
import { assignRadiusForHeavyAtoms } from './shrake-rupley/radii.js';
import { type ShrakeRupleyContext, VdWLookup, MaxAsa, DefaultMaxAsa } from './shrake-rupley/common.js';
import { computeArea } from './shrake-rupley/area.js';
import { SortedArray } from '@molstar/core/data/int';

export const ShrakeRupleyComputationParams = {
  numberOfSpherePoints: PD.Numeric(
    92,
    { min: 12, max: 360, step: 1 },
    {
      description:
        'Number of sphere points to sample per atom: 92 (original paper), 960 (BioJava), 3000 (EPPIC) - see Shrake A, Rupley JA: Environment and exposure to solvent of protein atoms. Lysozyme and insulin. J Mol Biol 1973.',
    },
  ),
  probeSize: PD.Numeric(
    1.4,
    { min: 0.1, max: 4, step: 0.01 },
    { description: 'Corresponds to the size of a water molecule: 1.4 (original paper), 1.5 (occassionally used)' },
  ),
  // buriedRasaThreshold: PD.Numeric(0.16, { min: 0.0, max: 1.0 }, { description: 'below this cutoff of relative accessible surface area a residue will be considered buried - see: Rost B, Sander C: Conservation and prediction of solvent accessibility in protein families. Proteins 1994.' }),
  nonPolymer: PD.Boolean(false, { description: 'Include non-polymer atoms as occluders.' }),
  traceOnly: PD.Boolean(false, {
    description:
      'Compute only using alpha-carbons, if true increase probeSize accordingly (e.g., 4 A). Considers only canonical amino acids.',
  }),
};
export type ShrakeRupleyComputationParams = typeof ShrakeRupleyComputationParams;
export type ShrakeRupleyComputationProps = PD.Values<ShrakeRupleyComputationParams>;

// TODO
// - add back buried and relative asa

export { AccessibleSurfaceArea };

interface AccessibleSurfaceArea {
  readonly serialResidueIndex: ArrayLike<number>;
  readonly area: ArrayLike<number>;
}

namespace AccessibleSurfaceArea {
  /**
   * Adapts the BioJava implementation by Jose Duarte. That implementation is based on the publication by Shrake, A., and
   * J. A. Rupley. "Environment and Exposure to Solvent of Protein Atoms. Lysozyme and Insulin." JMB (1973).
   */
  export function compute(structure: Structure, props: Partial<ShrakeRupleyComputationProps> = {}) {
    const p = { ...PD.getDefaultValues(ShrakeRupleyComputationParams), ...props };
    return Task.create('Compute Accessible Surface Area', async (runtime) => {
      return await calculate(runtime, structure, p);
    });
  }

  async function calculate(
    runtime: RuntimeContext,
    structure: Structure,
    props: ShrakeRupleyComputationProps,
  ): Promise<AccessibleSurfaceArea> {
    const ctx = initialize(structure, props);

    assignRadiusForHeavyAtoms(ctx);
    ctx.maxLookupRadius = getMaxLookupRadius(ctx);
    await computeArea(runtime, ctx);

    const { area, serialResidueIndex } = ctx;
    return { area, serialResidueIndex };
  }

  function initialize(structure: Structure, props: ShrakeRupleyComputationProps): ShrakeRupleyContext {
    const { elementCount, atomicResidueCount } = structure;
    const { probeSize, nonPolymer, traceOnly, numberOfSpherePoints } = props;

    return {
      structure,
      probeSize,
      nonPolymer,
      traceOnly,
      spherePoints: generateSpherePoints(numberOfSpherePoints),
      scalingConstant: (4.0 * Math.PI) / numberOfSpherePoints,
      maxLookupRadius: 0, // set once the radii are assigned (getMaxLookupRadius)
      atomRadiusType: new Int8Array(elementCount),
      serialResidueIndex: new Int32Array(elementCount),
      area: new Float32Array(atomicResidueCount),
    };
  }

  /**
   * 2x probe size + 2x the largest radius assigned. Radii above the standard ones (Se, metal ions) are appended to
   * `VdWLookup` while the radii are assigned, so this is known only after (perf-audit-2 06/B6).
   */
  function getMaxLookupRadius(ctx: ShrakeRupleyContext) {
    const { atomRadiusType, probeSize } = ctx;
    let maxRadius = VdWLookup[2]; // the largest standard one
    for (let i = 0, il = atomRadiusType.length; i < il; ++i) {
      const r = VdWLookup[atomRadiusType[i]];
      if (r > maxRadius) maxRadius = r;
    }
    return 2 * probeSize + 2 * maxRadius;
  }

  /** Creates a collection of points on a sphere by the Golden Section Spiral algorithm. */
  function generateSpherePoints(numberOfSpherePoints: number): Vec3[] {
    const points: Vec3[] = [];
    const inc = Math.PI * (3.0 - Math.sqrt(5.0));
    const offset = 2.0 / numberOfSpherePoints;
    for (let k = 0; k < numberOfSpherePoints; ++k) {
      const y = k * offset - 1.0 + offset / 2.0;
      const r = Math.sqrt(1.0 - y * y);
      const phi = k * inc;
      points[points.length] = Vec3.create(Math.cos(phi) * r, y, Math.sin(phi) * r);
    }
    return points;
  }

  export const enum Flags {
    NA = 0x0,
    Buried = 0x1,
    Accessible = 0x2,
  }

  export const Flag = {
    NA: Flags.NA,
    Buried: Flags.Buried,
    Accessible: Flags.Accessible,
  } as const;
  export type Flag = (typeof Flag)[keyof typeof Flag];

  /** Get relative area for a given component id */
  export function normalize(compId: string, asa: number) {
    const maxAsa = MaxAsa[compId] || DefaultMaxAsa;
    return asa / maxAsa;
  }

  const NoElements: SortedArray<ElementIndex> = SortedArray.ofSortedArray([]);

  function getElementValue(
    element: ElementIndex,
    rootElements: SortedArray<ElementIndex>,
    rootOffset: number,
    accessibleSurfaceArea: AccessibleSurfaceArea,
  ) {
    const { area, serialResidueIndex } = accessibleSurfaceArea;
    // where the element is if the unit's are consecutive (a chain mostly), else searched for: asked for every atom
    let index: number = element - rootElements[0];
    if (rootElements[index] !== element) index = SortedArray.indexOf(rootElements, element);
    if (index < 0) return -1;
    const rSI = serialResidueIndex[rootOffset + index];
    if (rSI === -1) return -1;
    return area[rSI];
  }

  /**
   * The value is computed on the root structure: find the element in the root's unit with the location's unit id (an
   * element repeats across the units of an assembly, so the element index alone does not identify it).
   */
  export function getValue(location: StructureElement.Location, accessibleSurfaceArea: AccessibleSurfaceArea) {
    const { root } = location.structure;
    const unitIndex = root.unitIndexMap.get(location.unit.id);
    if (unitIndex === undefined) return -1;
    const offset = root.serialMapping.cumulativeUnitElementCount[unitIndex];
    return getElementValue(location.element, root.units[unitIndex].elements, offset, accessibleSurfaceArea);
  }

  /** `getValue` for many locations (a theme's): the root's unit is looked up when theirs changes, not for each */
  export function createGetValue(
    accessibleSurfaceArea: AccessibleSurfaceArea,
  ): (location: StructureElement.Location) => number {
    let lastStructure: Structure | undefined;
    let lastUnit: Unit | undefined;
    let elements = NoElements;
    let offset = 0;

    return (location) => {
      const { structure, unit } = location;
      if (unit !== lastUnit || structure !== lastStructure) {
        const { root } = structure;
        const unitIndex = root.unitIndexMap.get(unit.id);
        elements = unitIndex === undefined ? NoElements : root.units[unitIndex].elements;
        offset = unitIndex === undefined ? 0 : root.serialMapping.cumulativeUnitElementCount[unitIndex];
        lastStructure = structure;
        lastUnit = unit;
      }
      return getElementValue(location.element, elements, offset, accessibleSurfaceArea);
    };
  }

  export function getNormalizedValue(
    location: StructureElement.Location,
    accessibleSurfaceArea: AccessibleSurfaceArea,
  ) {
    const value = getValue(location, accessibleSurfaceArea);
    return value === -1 ? -1 : normalize(StructureProperties.atom.label_comp_id(location), value);
  }

  export function getFlag(location: StructureElement.Location, accessibleSurfaceArea: AccessibleSurfaceArea) {
    const value = getNormalizedValue(location, accessibleSurfaceArea);
    return value === -1 ? Flags.NA : value < 0.16 ? Flags.Buried : Flags.Accessible;
  }
}
