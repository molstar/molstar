/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Unit, StructureElement, Structure, type ElementIndex } from '@molstar/model/model/structure';
import { type Loci, EmptyLoci } from '@molstar/model/model/loci';
import { Interval, OrderedSet, SortedArray } from '@molstar/core/data/int';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { sphereVertexCount } from '@molstar/graphics/geo/primitive/sphere';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { PickingId } from '@molstar/graphics/geo/geometry/picking';
import { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import type { VisualContext } from '../../../visual.js';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { SpheresBuilder } from '@molstar/graphics/geo/geometry/spheres/spheres-builder';
import { isTrace, type StructureGroup, isHydrogen } from './common.js';
import { Sphere3D } from '@molstar/core/math/geometry';

// avoiding namespace lookup improved performance in Chrome (Aug 2020)
const v3add = Vec3.add;

type ElementProps = {
  ignoreHydrogens: boolean;
  ignoreHydrogensVariant: 'all' | 'non-polar';
  traceOnly: boolean;
  stride?: number;
};

export type ElementSphereMeshProps = {
  detail: number;
  sizeFactor: number;
} & ElementProps;

export type ElementSphereImpostorProps = {
  sizeFactor: number;
  lodPixelSize?: number;
} & ElementProps &
  Spheres.LodBallsProps;

export function makeElementIgnoreTest(
  structure: Structure,
  unit: Unit,
  props: ElementProps,
): undefined | ((i: ElementIndex) => boolean) {
  const { ignoreHydrogens, ignoreHydrogensVariant, traceOnly } = props;

  const isCoarse = Unit.isCoarse(unit);

  const { child } = structure;
  const childUnit = child?.unitMap.get(unit.id);
  if (child && !childUnit) throw new Error('expected childUnit to exist if child exists');

  if (!child && !ignoreHydrogens && !traceOnly) return;

  return (element: ElementIndex) => {
    return (
      (!!childUnit && !SortedArray.has(childUnit.elements, element)) ||
      (!isCoarse && ignoreHydrogens && isHydrogen(structure, unit, element, ignoreHydrogensVariant)) ||
      (traceOnly && !isTrace(unit, element))
    );
  };
}

export function createElementSphereMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: ElementSphereMeshProps,
  mesh?: Mesh,
): Mesh {
  const { child } = structure;
  const childUnit = child?.unitMap.get(unit.id);
  if (child && !childUnit) return Mesh.createEmpty(mesh);

  const { detail, sizeFactor, stride } = props;

  const oldBoundingSphere = mesh?.hasBoundingSphere() ? Sphere3D.clone(mesh.boundingSphere) : undefined;

  const { elements, conformation: c } = unit;
  const elementCount = elements.length;
  const vertexCount = elementCount * sphereVertexCount(detail);
  const builderState = MeshBuilder.createState(vertexCount, vertexCount / 2, mesh);

  const v = Vec3();
  const ignore = makeElementIgnoreTest(structure, unit, props);
  const l = StructureElement.Location.create(structure, unit);
  const themeSize = theme.size.size;
  const center = Vec3();
  let maxSize = 0;
  let count = 0;

  for (let i = 0; i < elementCount; i++) {
    if (stride && i % stride !== 0) continue;
    if (ignore && ignore(elements[i])) continue;

    c.invariantPosition(elements[i], v);
    v3add(center, center, v);
    count += 1;

    l.element = elements[i];
    const size = themeSize(l);
    if (size > maxSize) maxSize = size;

    builderState.currentGroup = i;
    addSphere(builderState, v, size * sizeFactor, detail);
  }

  const m = MeshBuilder.getMesh(builderState);
  if (count === 0) return m;

  // re-use boundingSphere if it has not changed much
  let boundingSphere: Sphere3D;
  Vec3.scale(center, center, 1 / count);
  const boundsProps = getSphereBoundsProps(sizeFactor, theme, props);
  if (keepsSphereBounds(mesh, oldBoundingSphere, boundsProps, center, 0.1)) {
    boundingSphere = oldBoundingSphere;
  } else {
    boundingSphere = Sphere3D.expand(Sphere3D(), (childUnit ?? unit).boundary.sphere, maxSize * sizeFactor + 0.05);
  }
  setSphereBounds(m, boundingSphere, boundsProps);

  return m;
}

/**
 * The size factor the bounds of the spheres of `props`, and by them the instance grid, hold: that of every atom drawn
 * solid (1) for the balls of a ball & stick with levels, whose spheres past their sticks' end are spacefill's. Not the
 * larger ones of the levels of fewer atoms, as spacefill's bounds do not
 */
export function getBoundsSizeFactor(props: { sizeFactor: number; lodPixelSize?: number } & Spheres.LodBallsProps) {
  const { sizeFactor, lodPixelSize = 0, lodBalls } = props;
  return lodBalls && lodPixelSize > 0 ? Math.max(1, sizeFactor) : sizeFactor;
}

/** What the bounds of spheres are made by besides their places: their sizes, and which there are (the largest of them) */
type SphereBoundsProps = {
  sizeFactor: number;
  size: Theme['size'];
  filter: string;
};

function getSphereBoundsProps(
  sizeFactor: number,
  theme: Theme,
  props: { ignoreHydrogens: boolean; ignoreHydrogensVariant: string; traceOnly: boolean; stride?: number },
): SphereBoundsProps {
  const { ignoreHydrogens, ignoreHydrogensVariant, traceOnly, stride } = props;
  return {
    sizeFactor,
    size: theme.size,
    filter: `${ignoreHydrogens}|${ignoreHydrogensVariant}|${traceOnly}|${stride}`,
  };
}

/** what the bounds of a geometry were made by (`setSphereBounds`) */
const boundsOf = new WeakMap<Spheres | Mesh, SphereBoundsProps>();

/** Whether the bounds `old` of `geometry` hold spheres about `center` by `props`: made by the same, near it */
function keepsSphereBounds(
  geometry: Spheres | Mesh | undefined,
  old: Sphere3D | undefined,
  props: SphereBoundsProps,
  center: Vec3,
  near: number,
): old is Sphere3D {
  const by = geometry && boundsOf.get(geometry);
  return (
    !!old &&
    by?.sizeFactor === props.sizeFactor &&
    by.filter === props.filter &&
    SizeTheme.areEqual(by.size, props.size) &&
    Vec3.distance(center, old.center) / old.radius < near
  );
}

function setSphereBounds(geometry: Spheres | Mesh, bounds: Sphere3D, props: SphereBoundsProps) {
  geometry.setBoundingSphere(bounds);
  boundsOf.set(geometry, props);
}

export function createElementSphereImpostor(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: ElementSphereImpostorProps,
  spheres?: Spheres,
): Spheres {
  const { child } = structure;
  const childUnit = child?.unitMap.get(unit.id);
  if (child && !childUnit) return Spheres.createEmpty(spheres);

  const { stride } = props;
  const sizeFactor = getBoundsSizeFactor(props);

  const oldBoundingSphere = spheres?.hasBoundingSphere() ? Sphere3D.clone(spheres.boundingSphere) : undefined;

  const { elements, conformation: c } = unit;
  const elementCount = elements.length;
  const builder = SpheresBuilder.create(elementCount, elementCount / 2, spheres);

  const v = Vec3();
  const ignore = makeElementIgnoreTest(structure, unit, props);

  const l = StructureElement.Location.create(structure, unit);
  const themeSize = theme.size.size;
  const center = Vec3();
  let maxSize = 0;
  let count = 0;

  const filtered = (stride && stride > 1) || ignore || theme.size.granularity !== 'uniform';
  if (filtered) {
    for (let i = 0; i < elementCount; i++) {
      if (stride && i % stride !== 0) continue;
      if (ignore && ignore(elements[i])) continue;

      c.invariantPosition(elements[i], v);
      builder.add(v[0], v[1], v[2], i);
      v3add(center, center, v);
      count += 1;
    }
  } else {
    for (let i = 0; i < elementCount; i++) {
      c.invariantPosition(elements[i], v);
      builder.add(v[0], v[1], v[2], i);
      v3add(center, center, v);
    }
    count = elementCount;
  }

  const s = builder.getSpheres();
  if (count === 0) return s;

  // re-use boundingSphere if it has not changed much
  let boundingSphere: Sphere3D;
  Vec3.scale(center, center, 1 / count);
  const boundsProps = getSphereBoundsProps(sizeFactor, theme, props);
  if (keepsSphereBounds(spheres, oldBoundingSphere, boundsProps, center, 0.1)) {
    boundingSphere = oldBoundingSphere;
  } else {
    // the largest size only for a new sphere: a reused one needs no size per atom (perf-audit-2 07/P18)
    if (filtered) {
      for (let i = 0; i < elementCount; i++) {
        if (stride && i % stride !== 0) continue;
        if (ignore && ignore(elements[i])) continue;
        l.element = elements[i];
        const size = themeSize(l);
        if (size > maxSize) maxSize = size;
      }
    } else {
      maxSize = themeSize(l);
    }
    boundingSphere = Sphere3D.expand(Sphere3D(), (childUnit ?? unit).boundary.sphere, maxSize * sizeFactor + 0.05);
  }
  setSphereBounds(s, boundingSphere, boundsProps);

  return s;
}

/** Applies the runs of consecutive `indices`, shifted by `offset`, one interval each */
export function applyIndexRuns(indices: SortedArray<number>, offset: number, apply: (interval: Interval) => boolean) {
  let changed = false;
  for (let i = 0, il = indices.length; i < il; ++i) {
    const start = indices[i];
    let end = start + 1;
    while (i + 1 < il && indices[i + 1] === end) {
      ++end;
      ++i;
    }
    if (apply(Interval.ofBounds(offset + start, offset + end))) changed = true;
  }
  return changed;
}

export function eachElement(loci: Loci, structureGroup: StructureGroup, apply: (interval: Interval) => boolean) {
  let changed = false;
  if (!StructureElement.Loci.is(loci)) return false;
  const { structure, group } = structureGroup;
  if (!Structure.areEquivalent(loci.structure, structure)) return false;
  const elementCount = group.elements.length;
  const { unitIndexMap } = group;
  for (const e of loci.elements) {
    const unitIdx = unitIndexMap.get(e.unit.id);
    if (unitIdx !== undefined) {
      const offset = unitIdx * elementCount; // to target unit instance
      if (Interval.is(e.indices)) {
        const start = offset + Interval.start(e.indices);
        const end = offset + Interval.end(e.indices);
        if (apply(Interval.ofBounds(start, end))) changed = true;
      } else {
        changed = applyIndexRuns(e.indices, offset, apply) || changed;
      }
    }
  }
  return changed;
}

export function getElementLoci(pickingId: PickingId, structureGroup: StructureGroup, id: number) {
  const { objectId, instanceId, groupId } = pickingId;
  if (id === objectId) {
    const { structure, group } = structureGroup;
    const unit = group.units[instanceId];
    const indices =
      groupId === PickingId.Null
        ? (OrderedSet.ofBounds(0, unit.elements.length) as OrderedSet<StructureElement.UnitIndex>)
        : OrderedSet.ofSingleton(groupId as StructureElement.UnitIndex);
    return StructureElement.Loci(structure.target, [{ unit, indices }]);
  }
  return EmptyLoci;
}

//

export function createStructureElementSphereMesh(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: ElementSphereMeshProps,
  mesh?: Mesh,
): Mesh {
  const { child } = structure;
  const { detail, sizeFactor, stride } = props;

  const oldBoundingSphere = mesh?.hasBoundingSphere() ? Sphere3D.clone(mesh.boundingSphere) : undefined;

  const structureElementCount = structure.elementCount;
  const vertexCount = structureElementCount * sphereVertexCount(detail);
  const builderState = MeshBuilder.createState(vertexCount, vertexCount / 2, mesh);

  const themeSize = theme.size.size;
  const center = Vec3();
  let maxSize = 0;
  let count = 0;
  // the serial index of a unit's element i (`getSerialIndex`): the elements of the units before it, plus i
  let serialBase = 0;

  for (const unit of structure.units) {
    const base = serialBase;
    serialBase += unit.elements.length;
    const childUnit = child?.unitMap.get(unit.id);
    if (child && !childUnit) continue;

    const { elements, conformation: c } = unit;
    const elementCount = elements.length;
    const v = Vec3();
    const ignore = makeElementIgnoreTest(structure, unit, props);
    const l = StructureElement.Location.create(structure, unit);

    for (let i = 0; i < elementCount; i++) {
      const eI = elements[i];
      if (stride && i % stride !== 0) continue;
      if (ignore && ignore(eI)) continue;

      c.position(eI, v);
      v3add(center, center, v);
      count += 1;

      l.element = eI;
      const size = themeSize(l);
      if (size > maxSize) maxSize = size;

      builderState.currentGroup = base + i;
      addSphere(builderState, v, size * sizeFactor, detail);
    }
  }

  const m = MeshBuilder.getMesh(builderState);
  if (count === 0) return m;

  // re-use boundingSphere if it has not changed much
  let boundingSphere: Sphere3D;
  Vec3.scale(center, center, 1 / count);
  const boundsProps = getSphereBoundsProps(sizeFactor, theme, props);
  if (keepsSphereBounds(mesh, oldBoundingSphere, boundsProps, center, 1)) {
    boundingSphere = oldBoundingSphere;
  } else {
    boundingSphere = Sphere3D.expand(Sphere3D(), (child ?? structure).boundary.sphere, maxSize * sizeFactor + 0.05);
  }
  setSphereBounds(m, boundingSphere, boundsProps);

  return m;
}

export function createStructureElementSphereImpostor(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: ElementSphereImpostorProps,
  spheres?: Spheres,
): Spheres {
  const { child } = structure;
  const { sizeFactor, stride } = props;

  const oldBoundingSphere = spheres?.hasBoundingSphere() ? Sphere3D.clone(spheres.boundingSphere) : undefined;

  const structureElementCount = structure.elementCount;
  const builder = SpheresBuilder.create(structureElementCount, structureElementCount / 2, spheres);

  const themeSize = theme.size.size;
  const center = Vec3();
  let maxSize = 0;
  let count = 0;
  // the serial index of a unit's element i (`getSerialIndex`): the elements of the units before it, plus i (not a
  // binary search an element, millions of them in a mesoscale model's targets)
  let serialBase = 0;

  for (const unit of structure.units) {
    const base = serialBase;
    serialBase += unit.elements.length;
    const childUnit = child?.unitMap.get(unit.id);
    if (child && !childUnit) continue;

    const { elements, conformation: c } = unit;
    const elementCount = elements.length;

    const v = Vec3();
    const ignore = makeElementIgnoreTest(structure, unit, props);

    if ((stride && stride > 1) || ignore || theme.size.granularity !== 'uniform') {
      for (let i = 0; i < elementCount; i++) {
        const eI = elements[i];
        if (stride && i % stride !== 0) continue;
        if (ignore && ignore(eI)) continue;

        c.position(eI, v);
        builder.add(v[0], v[1], v[2], base + i);
        v3add(center, center, v);
        count += 1;
      }
    } else {
      for (let i = 0; i < elementCount; i++) {
        const eI = elements[i];
        c.position(eI, v);
        builder.add(v[0], v[1], v[2], base + i);
        v3add(center, center, v);
      }
      count += elementCount;
    }
  }

  const s = builder.getSpheres();
  if (count === 0) return s;

  // re-use boundingSphere if it has not changed much
  let boundingSphere: Sphere3D;
  Vec3.scale(center, center, 1 / count);
  const boundsProps = getSphereBoundsProps(sizeFactor, theme, props);
  if (keepsSphereBounds(spheres, oldBoundingSphere, boundsProps, center, 1)) {
    boundingSphere = oldBoundingSphere;
  } else {
    // the largest size only for a new sphere: a reused one needs no size per atom (perf-audit-2 07/P18)
    for (const unit of structure.units) {
      if (child && !child.unitMap.get(unit.id)) continue;
      const { elements } = unit;
      const ignore = makeElementIgnoreTest(structure, unit, props);
      const l = StructureElement.Location.create(structure, unit);
      if ((stride && stride > 1) || ignore || theme.size.granularity !== 'uniform') {
        for (let i = 0, il = elements.length; i < il; i++) {
          if (stride && i % stride !== 0) continue;
          if (ignore && ignore(elements[i])) continue;
          l.element = elements[i];
          const size = themeSize(l);
          if (size > maxSize) maxSize = size;
        }
      } else {
        maxSize = themeSize(l);
      }
    }
    boundingSphere = Sphere3D.expand(Sphere3D(), (child ?? structure).boundary.sphere, maxSize * sizeFactor + 0.05);
  }
  setSphereBounds(s, boundingSphere, boundsProps);

  return s;
}

export function eachSerialElement(loci: Loci, structure: Structure, apply: (interval: Interval) => boolean) {
  let changed = false;
  if (!StructureElement.Loci.is(loci)) return false;
  if (!Structure.areEquivalent(loci.structure, structure)) return false;
  const { cumulativeUnitElementCount } = structure.serialMapping;
  for (const e of loci.elements) {
    const unitIdx = structure.unitIndexMap.get(e.unit.id);
    if (unitIdx !== undefined) {
      if (Interval.is(e.indices)) {
        const start = cumulativeUnitElementCount[unitIdx] + Interval.start(e.indices);
        const end = cumulativeUnitElementCount[unitIdx] + Interval.end(e.indices);
        if (apply(Interval.ofBounds(start, end))) changed = true;
      } else {
        changed = applyIndexRuns(e.indices, cumulativeUnitElementCount[unitIdx], apply) || changed;
      }
    }
  }
  return changed;
}

export function getSerialElementLoci(pickingId: PickingId, structure: Structure, id: number) {
  const { objectId, groupId } = pickingId;
  if (id === objectId) {
    if (groupId === PickingId.Null) {
      return Structure.Loci(structure);
    } else {
      const { unitIndices, cumulativeUnitElementCount } = structure.serialMapping;
      const unitIdx = unitIndices[groupId];
      const unit = structure.units[unitIdx];
      const idx = groupId - cumulativeUnitElementCount[unitIdx];
      const indices = OrderedSet.ofSingleton(idx as StructureElement.UnitIndex);
      return StructureElement.Loci(structure, [{ unit, indices }]);
    }
  }
  return EmptyLoci;
}

//

export namespace ElementIterator {
  export function fromGroup(structureGroup: StructureGroup): LocationIterator {
    const { group, structure } = structureGroup;
    const groupCount = group.elements.length;
    const instanceCount = group.units.length;
    const location = StructureElement.Location.create(structure);
    const getLocation = (groupIndex: number, instanceIndex: number) => {
      const unit = group.units[instanceIndex];
      location.unit = unit;
      location.element = unit.elements[groupIndex];
      return location;
    };
    return LocationIterator(groupCount, instanceCount, 1, getLocation);
  }

  export function fromStructure(structure: Structure): LocationIterator {
    const { units, elementCount } = structure;
    const groupCount = elementCount;
    const instanceCount = 1;
    const { unitIndices, elementIndices } = structure.serialMapping;
    const location = StructureElement.Location.create(structure);
    const getLocation = (groupIndex: number) => {
      location.unit = units[unitIndices[groupIndex]];
      location.element = elementIndices[groupIndex];
      return location;
    };
    return LocationIterator(groupCount, instanceCount, 1, getLocation, true);
  }
}
