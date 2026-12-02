/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureElement } from './structure.js';
import { Bond } from './structure/structure/unit/bonds.js';
import { Shape, ShapeGroup } from './shape.js';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Structure } from './structure/structure.js';
import type { PrincipalAxes } from '@molstar/core/math/linear-algebra/matrix/principal-axes';
import { ParamDefinition } from '@molstar/core/util/param-definition';
import { shallowEqual } from '@molstar/core/util';
import type { FiniteArray } from '@molstar/core/util/type-helpers';
import { BoundaryHelper } from '@molstar/core/math/geometry/boundary-helper';
import { stringToWords } from '@molstar/core/util/string';
import { Volume } from './volume/volume.js';
import { Particle } from './particles/particle-list.js';
import { Interval, OrderedSet, SortedArray } from '@molstar/core/data/int';

/** A Loci that includes every loci */
export const EveryLoci = { kind: 'every-loci' as 'every-loci' };
export type EveryLoci = typeof EveryLoci;
export function isEveryLoci(x?: Loci): x is EveryLoci {
  return !!x && x.kind === 'every-loci';
}

/** A Loci that is empty */
export const EmptyLoci = { kind: 'empty-loci' as 'empty-loci' };
export type EmptyLoci = typeof EmptyLoci;
export function isEmptyLoci(x?: Loci): x is EmptyLoci {
  return !!x && x.kind === 'empty-loci';
}

/** A generic data loci */
export interface DataLoci<T = unknown, E = unknown> {
  readonly kind: 'data-loci';
  readonly tag: string;
  readonly data: T;
  readonly elements: ReadonlyArray<E>;

  /** if undefined, won't zoom */
  getBoundingSphere?(boundingSphere: Sphere3D): Sphere3D;
  getLabel(): string;
}
export function isDataLoci(x?: Loci): x is DataLoci {
  return !!x && x.kind === 'data-loci';
}
export function areDataLociEqual(a: DataLoci, b: DataLoci) {
  // use shallowEqual to allow simple data objects that are contructed on-the-fly
  if (!shallowEqual(a.data, b.data) || a.tag !== b.tag) return false;
  if (a.elements.length !== b.elements.length) return false;
  for (let i = 0, il = a.elements.length; i < il; ++i) {
    if (!shallowEqual(a.elements[i], b.elements[i])) return false;
  }
  return true;
}
export function isDataLociEmpty(loci: DataLoci) {
  return loci.elements.length === 0 ? true : false;
}
export function DataLoci<T = unknown, E = unknown>(
  tag: string,
  data: T,
  elements: ReadonlyArray<E>,
  getBoundingSphere: DataLoci<T, E>['getBoundingSphere'],
  getLabel: DataLoci<T, E>['getLabel'],
): DataLoci<T, E> {
  return { kind: 'data-loci', tag, data, elements, getBoundingSphere, getLabel };
}

export { Loci };

type Loci =
  | StructureElement.Loci
  | Structure.Loci
  | Bond.Loci
  | EveryLoci
  | EmptyLoci
  | DataLoci
  | Shape.Loci
  | ShapeGroup.Loci
  | Volume.Loci
  | Volume.Isosurface.Loci
  | Volume.Cell.Loci
  | Volume.Segment.Loci
  | Particle.Loci;

namespace Loci {
  export interface Bundle<L extends number> {
    loci: FiniteArray<Loci, L>;
  }

  const boundaryHelper = new BoundaryHelper('98');
  export function getBundleBoundingSphere(bundle: Bundle<any>): Sphere3D {
    const spheres = bundle.loci.map((l) => getBoundingSphere(l)).filter((s) => !!s) as Sphere3D[];
    boundaryHelper.reset();
    for (const s of spheres) boundaryHelper.includePositionRadius(s.center, s.radius);
    boundaryHelper.finishedIncludeStep();
    for (const s of spheres) boundaryHelper.radiusPositionRadius(s.center, s.radius);
    return boundaryHelper.getSphere();
  }

  export function areEqual(lociA: Loci, lociB: Loci) {
    if (isEveryLoci(lociA) && isEveryLoci(lociB)) return true;
    if (isEmptyLoci(lociA) && isEmptyLoci(lociB)) return true;
    if (isDataLoci(lociA) && isDataLoci(lociB)) {
      return areDataLociEqual(lociA, lociB);
    }
    if (Structure.isLoci(lociA) && Structure.isLoci(lociB)) {
      return Structure.areLociEqual(lociA, lociB);
    }
    if (StructureElement.Loci.is(lociA) && StructureElement.Loci.is(lociB)) {
      return StructureElement.Loci.areEqual(lociA, lociB);
    }
    if (Bond.isLoci(lociA) && Bond.isLoci(lociB)) {
      return Bond.areLociEqual(lociA, lociB);
    }
    if (Shape.isLoci(lociA) && Shape.isLoci(lociB)) {
      return Shape.areLociEqual(lociA, lociB);
    }
    if (ShapeGroup.isLoci(lociA) && ShapeGroup.isLoci(lociB)) {
      return ShapeGroup.areLociEqual(lociA, lociB);
    }
    if (Volume.isLoci(lociA) && Volume.isLoci(lociB)) {
      return Volume.areLociEqual(lociA, lociB);
    }
    if (Volume.Isosurface.isLoci(lociA) && Volume.Isosurface.isLoci(lociB)) {
      return Volume.Isosurface.areLociEqual(lociA, lociB);
    }
    if (Volume.Cell.isLoci(lociA) && Volume.Cell.isLoci(lociB)) {
      return Volume.Cell.areLociEqual(lociA, lociB);
    }
    if (Volume.Segment.isLoci(lociA) && Volume.Segment.isLoci(lociB)) {
      return Volume.Segment.areLociEqual(lociA, lociB);
    }
    if (Particle.isLoci(lociA) && Particle.isLoci(lociB)) {
      return Particle.areLociEqual(lociA, lociB);
    }
    return false;
  }

  export function isEvery(loci?: Loci): loci is EveryLoci {
    return !!loci && loci.kind === 'every-loci';
  }

  export function isEmpty(loci: Loci) {
    if (isEveryLoci(loci)) return false;
    if (isEmptyLoci(loci)) return true;
    if (isDataLoci(loci)) return isDataLociEmpty(loci);
    if (Structure.isLoci(loci)) return Structure.isLociEmpty(loci);
    if (StructureElement.Loci.is(loci)) return StructureElement.Loci.isEmpty(loci);
    if (Bond.isLoci(loci)) return Bond.isLociEmpty(loci);
    if (Shape.isLoci(loci)) return Shape.isLociEmpty(loci);
    if (ShapeGroup.isLoci(loci)) return ShapeGroup.isLociEmpty(loci);
    if (Volume.isLoci(loci)) return Volume.isLociEmpty(loci);
    if (Volume.Isosurface.isLoci(loci)) return Volume.Isosurface.isLociEmpty(loci);
    if (Volume.Cell.isLoci(loci)) return Volume.Cell.isLociEmpty(loci);
    if (Volume.Segment.isLoci(loci)) return Volume.Segment.isLociEmpty(loci);
    if (Particle.isLoci(loci)) return Particle.isLociEmpty(loci);
    return false;
  }

  export function remap<T>(loci: Loci, data: T) {
    if (data instanceof Structure) {
      if (StructureElement.Loci.is(loci)) {
        loci = StructureElement.Loci.remap(loci, data);
      } else if (Structure.isLoci(loci)) {
        loci = Structure.remapLoci(loci, data);
      } else if (Bond.isLoci(loci)) {
        loci = Bond.remapLoci(loci, data);
      }
    } else if (Particle.isLoci(loci) && Particle.is(data)) {
      loci = Particle.remapLoci(loci, data as any);
    }
    return loci;
  }

  export function getBoundingSphere(loci: Loci, boundingSphere?: Sphere3D): Sphere3D | undefined {
    if (loci.kind === 'every-loci' || loci.kind === 'empty-loci') return void 0;

    if (!boundingSphere) boundingSphere = Sphere3D();

    if (loci.kind === 'structure-loci') {
      return Sphere3D.copy(boundingSphere, loci.structure.boundary.sphere);
    } else if (loci.kind === 'element-loci') {
      return StructureElement.Loci.getBoundingSphere(loci, boundingSphere);
    } else if (loci.kind === 'bond-loci') {
      return Bond.getBoundingSphere(loci, boundingSphere);
    } else if (loci.kind === 'shape-loci') {
      return Sphere3D.copy(boundingSphere, loci.shape.geometry.boundingSphere);
    } else if (loci.kind === 'group-loci') {
      return loci.shape.getGroupBoundingSphere?.(loci.groups, boundingSphere);
    } else if (loci.kind === 'data-loci') {
      return loci.getBoundingSphere?.(boundingSphere);
    } else if (loci.kind === 'volume-loci') {
      return Volume.getBoundingSphere(loci.volume, loci.instances, boundingSphere);
    } else if (loci.kind === 'isosurface-loci') {
      return Volume.Isosurface.getBoundingSphere(loci.volume, loci.isoValue, loci.instances, boundingSphere);
    } else if (loci.kind === 'cell-loci') {
      return Volume.Cell.getBoundingSphere(loci.volume, loci.elements, boundingSphere);
    } else if (loci.kind === 'segment-loci') {
      return Volume.Segment.getBoundingSphere(loci.volume, loci.elements, boundingSphere);
    } else if (loci.kind === 'particle-loci') {
      return Particle.getBoundingSphere(loci, boundingSphere);
    }
  }

  const tmpSphere3D = Sphere3D.zero();
  export function getCenter(loci: Loci, center?: Vec3): Vec3 | undefined {
    const boundingSphere = getBoundingSphere(loci, tmpSphere3D);
    return boundingSphere ? Vec3.copy(center || Vec3(), boundingSphere.center) : undefined;
  }

  export function getPrincipalAxes(loci: Loci): PrincipalAxes | undefined {
    if (loci.kind === 'every-loci' || loci.kind === 'empty-loci') return void 0;

    if (loci.kind === 'structure-loci') {
      return StructureElement.Loci.getPrincipalAxes(Structure.toStructureElementLoci(loci.structure));
    } else if (loci.kind === 'element-loci') {
      return StructureElement.Loci.getPrincipalAxes(loci);
    } else if (loci.kind === 'bond-loci') {
      // TODO
      return void 0;
    } else if (loci.kind === 'shape-loci') {
      // TODO
      return void 0;
    } else if (loci.kind === 'group-loci') {
      // TODO
      return void 0;
    } else if (loci.kind === 'data-loci') {
      // TODO maybe add loci.getPrincipalAxes()???
      return void 0;
    } else if (loci.kind === 'volume-loci') {
      // TODO
      return void 0;
    } else if (loci.kind === 'isosurface-loci') {
      // TODO
      return void 0;
    } else if (loci.kind === 'cell-loci') {
      // TODO
      return void 0;
    } else if (loci.kind === 'segment-loci') {
      // TODO
      return void 0;
    }
  }

  //

  const StructureGranularity = {
    element: (loci: Loci) => loci,
    residue: (loci: Loci) => {
      return StructureElement.Loci.is(loci) ? StructureElement.Loci.extendToWholeResidues(loci, true) : loci;
    },
    chain: (loci: Loci) => {
      return StructureElement.Loci.is(loci) ? StructureElement.Loci.extendToWholeChains(loci) : loci;
    },
    entity: (loci: Loci) => {
      return StructureElement.Loci.is(loci) ? StructureElement.Loci.extendToWholeEntities(loci) : loci;
    },
    model: (loci: Loci) => {
      return StructureElement.Loci.is(loci) ? StructureElement.Loci.extendToWholeModels(loci) : loci;
    },
    operator: (loci: Loci) => {
      return StructureElement.Loci.is(loci) ? StructureElement.Loci.extendToWholeOperators(loci) : loci;
    },
    structure: (loci: Loci) => {
      return StructureElement.Loci.is(loci)
        ? Structure.toStructureElementLoci(loci.structure)
        : ShapeGroup.isLoci(loci)
          ? Shape.Loci(loci.shape)
          : Volume.Cell.isLoci(loci)
            ? Volume.Loci(loci.volume, Interval.ofLength(loci.volume.instances.length))
            : Volume.Isosurface.isLoci(loci)
              ? Volume.Loci(loci.volume, Interval.ofLength(loci.volume.instances.length))
              : loci;
    },
    elementInstances: (loci: Loci) => {
      return StructureElement.Loci.is(loci) ? StructureElement.Loci.extendToAllInstances(loci) : loci;
    },
    residueInstances: (loci: Loci) => {
      return StructureElement.Loci.is(loci)
        ? StructureElement.Loci.extendToAllInstances(StructureElement.Loci.extendToWholeResidues(loci, true))
        : loci;
    },
    chainInstances: (loci: Loci) => {
      return StructureElement.Loci.is(loci)
        ? StructureElement.Loci.extendToAllInstances(StructureElement.Loci.extendToWholeChains(loci))
        : loci;
    },
  };

  /**
   * The levels of the other kinds (a volume's, a shape's, a particle list's): each acts on its kind only and returns
   * any other loci as it is, as the structure levels do. Not in `GranularityOptions` (v5's picking menu lists the
   * structure levels).
   */
  const KindGranularity = {
    /** A volume's cells, as picked */
    cell: (loci: Loci) => loci,
    /** The segments of a segmentation holding the cells (a volume without one: as it is) */
    segment: (loci: Loci) => (Volume.Cell.isLoci(loci) ? cellsToSegments(loci) : loci),
    /** The whole volume, every instance */
    volume: (loci: Loci) => {
      if (Volume.Cell.isLoci(loci) || Volume.Segment.isLoci(loci) || Volume.Isosurface.isLoci(loci))
        return Volume.Loci(loci.volume, Interval.ofLength(loci.volume.instances.length as Volume.InstanceIndex));
      return loci;
    },
    /** A shape's groups, as picked */
    group: (loci: Loci) => loci,
    /** Every group of the picked instances of a shape */
    instance: (loci: Loci) => {
      if (!ShapeGroup.isLoci(loci)) return loci;
      const ids = Interval.ofLength(loci.shape.groupCount);
      const instances = [...new Set(loci.groups.map((g) => g.instance))].sort((a, b) => a - b);
      return ShapeGroup.Loci(
        loci.shape,
        instances.map((instance) => ({ ids, instance })),
      );
    },
    /** The whole shape */
    shape: (loci: Loci) => (ShapeGroup.isLoci(loci) ? Shape.Loci(loci.shape) : loci),
    /** A list's particles, as picked */
    particle: (loci: Loci) => loci,
    /** Every particle of the list */
    particleList: (loci: Loci) =>
      Particle.isLoci(loci) ? Particle.Loci(loci.particles, Interval.ofLength(loci.particles.count)) : loci,
  };

  /** The segments holding a cell loci's cells (a cell's value names its segment set) */
  function cellsToSegments(loci: Volume.Cell.Loci): Loci {
    const segmentation = Volume.Segmentation.get(loci.volume);
    if (!segmentation) return loci;
    const { data } = loci.volume.grid.cells;
    const elements = loci.elements.map(({ indices, instances }) => {
      const segments = new Set<number>();
      OrderedSet.forEach(indices, (i) => {
        const set = segmentation.sets.get(data[i]);
        if (set) for (const s of set) segments.add(s);
      });
      const sorted = SortedArray.ofUnsortedArray([...segments]) as SortedArray<Volume.SegmentIndex>;
      return { segments: sorted as OrderedSet<Volume.SegmentIndex>, instances };
    });
    return Volume.Segment.Loci(loci.volume, elements);
  }

  const Granularity = { ...StructureGranularity, ...KindGranularity };
  export type Granularity = keyof typeof Granularity;
  export type StructureGranularity = keyof typeof StructureGranularity;
  /** The levels of a volume, a shape and a particle list (engine-granularity) */
  export type KindGranularity = keyof typeof KindGranularity;
  // typed by every level (a picking param holds any), listing the structure levels only
  export const GranularityOptions = ParamDefinition.objectToOptions(StructureGranularity as typeof Granularity, (k) => {
    switch (k) {
      case 'element':
        return 'Atom/Coarse Element';
      case 'elementInstances':
        return ['Atom/Coarse Element Instances', 'With Symmetry'];
      case 'structure':
        return 'Structure/Shape';
      default:
        // `includes`, not `indexOf` (-1 is truthy): plain granularities were listed under 'With Symmetry' (perf-audit-2 04/B6)
        return k.includes('Instances') ? [stringToWords(k), 'With Symmetry'] : stringToWords(k);
    }
  });

  /** Exclude `Instances` granularity kinds */
  export function simpleGranularity(granularity: Granularity) {
    return granularity.replace('Instances', '') as Granularity;
  }

  export function applyGranularity(loci: Loci, granularity: Granularity) {
    return Granularity[granularity](loci);
  }

  /**
   * Converts structure related loci to StructureElement.Loci and applies
   * granularity if given
   */
  export function normalize(loci: Loci, granularity?: Granularity, alwaysConvertBonds = false) {
    if ((granularity !== 'element' || alwaysConvertBonds) && Bond.isLoci(loci)) {
      // convert Bond.Loci to a StructureElement.Loci so granularity can be applied
      loci = Bond.toStructureElementLoci(loci);
    }
    if (Structure.isLoci(loci)) {
      // convert to StructureElement.Loci
      loci = Structure.toStructureElementLoci(loci.structure);
    }
    if (StructureElement.Loci.is(loci)) {
      // ensure the root structure is used
      loci = StructureElement.Loci.remap(loci, loci.structure.root);
    }
    if (granularity) {
      // needs to be applied AFTER remapping to root
      loci = applyGranularity(loci, granularity);
    }
    return loci;
  }
}
