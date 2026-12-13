/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import {
  Unit,
  type Structure,
  type ElementIndex,
  StructureElement,
  type ResidueIndex,
} from '@molstar/model/model/structure';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { type TransformData, createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { OrderedSet, SortedArray } from '@molstar/core/data/int';
import { EmptyLoci, type Loci } from '@molstar/model/model/loci';
import { AtomicNumbers } from '@molstar/model/model/structure/model/properties/atomic';
import { fillSerial } from '@molstar/core/util/array';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { AssignableArrayLike } from '@molstar/core/util/type-helpers';
import { getBoundary } from '@molstar/core/math/geometry/boundary';
import { Box3D, type Sphere3D } from '@molstar/core/math/geometry';
import type { SizeTheme } from '@molstar/graphics/theme/size';
import { hasPolarNeighbour } from '@molstar/model/props/computed/chemistry/functional-group';
import { isDebugMode } from '@molstar/core/util/debug';
import type { GraphicsContext } from '@molstar/graphics/gl/context';

// avoiding namespace lookup improved performance in Chrome (Aug 2020)
const m4toArray = Mat4.toArray;

let SphereImpostorWarningShown = false;

export function checkSphereImpostorSupport(graphics?: GraphicsContext) {
  if (!graphics) {
    if (isDebugMode && !SphereImpostorWarningShown) {
      console.warn('Graphics context required for "sphere impostors". Falling back to "sphere mesh".');
      SphereImpostorWarningShown = true;
    }
  } else if (!graphics.capabilities.fragDepth) {
    if (isDebugMode && !SphereImpostorWarningShown) {
      console.warn('Missing "fragDepth" capability required for "sphere impostors". Falling back to "sphere mesh".');
      SphereImpostorWarningShown = true;
    }
  } else {
    return true;
  }
  return false;
}

let CylinderImpostorWarningShown = false;

export function checkCylinderImpostorSupport(graphics?: GraphicsContext) {
  if (!graphics) {
    if (isDebugMode && !CylinderImpostorWarningShown) {
      console.warn('Graphics context required for "cylinder impostors". Falling back to "cylinder mesh".');
      CylinderImpostorWarningShown = true;
    }
  } else if (!graphics.capabilities.fragDepth) {
    if (isDebugMode && !CylinderImpostorWarningShown) {
      console.warn(
        'Missing "fragDepth" capability required for "cylinder impostors". Falling back to "cylinder mesh".',
      );
      CylinderImpostorWarningShown = true;
    }
  } else {
    return true;
  }
  return false;
}

//

/**
 * Return a Loci for the elements of a whole residue the elementIndex
 * belongs to. Accounts for whole the residue, not limited to the unit.
 */
export function getResidueLoci(structure: Structure, unit: Unit.Atomic, elementIndex: ElementIndex): Loci {
  const { elements, model } = unit;
  const { index, offsets } = model.atomicHierarchy.residueAtomSegments;
  const rI = index[elementIndex];
  const start = offsets[rI];
  const end = offsets[rI + 1];
  if (!SortedArray.hasRange(elements, start, end - 1)) return EmptyLoci;

  const _indices: number[] = [];
  for (let i = start, il = end; i < il; ++i) {
    const unitIndex = OrderedSet.indexOf(elements, i);
    if (unitIndex !== -1) _indices.push(unitIndex);
  }
  const indices = OrderedSet.ofSortedArray<StructureElement.UnitIndex>(SortedArray.ofSortedArray(_indices));
  return StructureElement.Loci(structure, [{ unit, indices }]);
}

/**
 * Return a Loci for the elements of a whole residue the elementIndex belongs to but
 * restrict to elements that have the same label_alt_id or none
 */
export function getAltResidueLoci(structure: Structure, unit: Unit.Atomic, elementIndex: ElementIndex) {
  const { elements, model } = unit;
  const { label_alt_id } = model.atomicHierarchy.atoms;
  const elementAltId = label_alt_id.value(elementIndex);
  if (OrderedSet.indexOf(elements, elementIndex) !== -1) {
    const { index } = model.atomicHierarchy.residueAtomSegments;
    const rI = index[elementIndex];
    return getAltResidueLociFromId(structure, unit, rI, elementAltId);
  }
  return StructureElement.Loci(structure, []);
}

export function getAltResidueLociFromId(
  structure: Structure,
  unit: Unit.Atomic,
  residueIndex: ResidueIndex,
  elementAltId: string,
) {
  const { elements, model } = unit;
  const { label_alt_id } = model.atomicHierarchy.atoms;
  const { offsets } = model.atomicHierarchy.residueAtomSegments;

  const _indices: number[] = [];
  for (let i = offsets[residueIndex], il = offsets[residueIndex + 1]; i < il; ++i) {
    const unitIndex = OrderedSet.indexOf(elements, i);
    if (unitIndex !== -1) {
      const altId = label_alt_id.value(i);
      if (elementAltId === altId || altId === '') {
        _indices.push(unitIndex);
      }
    }
  }
  const indices = OrderedSet.ofSortedArray<StructureElement.UnitIndex>(SortedArray.ofSortedArray(_indices));
  return StructureElement.Loci(structure, [{ unit, indices }]);
}

//

export type StructureGroup = { structure: Structure; group: Unit.SymmetryGroup };

export function createUnitsTransform(
  structureGroup: StructureGroup,
  includeParent: boolean,
  invariantBoundingSphere: Sphere3D,
  cellSize: number,
  batchSize: number,
  transformData?: TransformData,
) {
  const { child } = structureGroup.structure;
  const units: ReadonlyArray<Unit> =
    includeParent && child
      ? structureGroup.group.units.filter((u) => child.unitMap.has(u.id))
      : structureGroup.group.units;
  const unitCount = units.length;
  const n = unitCount * 16;
  const array =
    transformData && transformData.aTransform.ref.value.length >= n
      ? transformData.aTransform.ref.value
      : new Float32Array(n);
  for (let i = 0; i < unitCount; i++) {
    m4toArray(units[i].conformation.operator.matrix, array, i * 16);
  }
  return createTransform(array, unitCount, invariantBoundingSphere, cellSize, batchSize, transformData);
}

export const UnitKindInfo = {
  atomic: {},
  spheres: {},
  gaussians: {},
};
export type UnitKind = keyof typeof UnitKindInfo;
export const UnitKindOptions = PD.objectToOptions(UnitKindInfo);

export function includesUnitKind(unitKinds: UnitKind[], unit: Unit) {
  for (let i = 0, il = unitKinds.length; i < il; ++i) {
    if (Unit.isAtomic(unit) && unitKinds[i] === 'atomic') return true;
    if (Unit.isSpheres(unit) && unitKinds[i] === 'spheres') return true;
    if (Unit.isGaussians(unit) && unitKinds[i] === 'gaussians') return true;
  }
  return false;
}

//

const DefaultMaxCells = 500_000_000;

export function getVolumeSliceInfo(box: Box3D, resolution: number, maxCells = DefaultMaxCells) {
  const size = Box3D.size(Vec3(), box);
  Vec3.ceil(size, size);
  size.sort((a, b) => b - a); // descending
  const maxAreaCells = Math.floor(Math.cbrt(maxCells) * Math.cbrt(maxCells));
  const area = size[0] * size[1];
  const areaCells = Math.ceil(area / (resolution * resolution));
  return { area, areaCells, maxAreaCells };
}

/**
 * Guard against overly high resolution for the given box size.
 * Internally it uses the largest 2d slice of the box to determine the
 * maximum resolution to account for the 2d texture layout on the GPU.
 */
export function ensureReasonableResolution<T>(
  box: Box3D,
  props: { resolution: number } & T,
  maxCells = DefaultMaxCells,
) {
  return { ...props, resolution: getReasonableResolution(box, props.resolution, maxCells) };
}

/** The resolution `ensureReasonableResolution` sets, without a copy of the props (asked per unit and frame) */
export function getReasonableResolution(box: Box3D, resolution: number, maxCells = DefaultMaxCells) {
  const { area, areaCells, maxAreaCells } = getVolumeSliceInfo(box, resolution, maxCells);
  return areaCells > maxAreaCells ? Math.sqrt(area / maxAreaCells) : resolution;
}

/**
 * The most cells of a field kept whole on the CPU (the Gaussian density, a floodfilled molecular surface): about
 * 0.4 GB a f32 array. Auto quality's resolution follows the volume a structure's elements fill, not its box: a sparse
 * structure's whole box at that resolution would take GBs. At any quality: an explicit fine resolution of such a box
 * takes them too.
 */
const DenseFieldMaxCells = 100_000_000;

/** The cells of the field of `box` at `resolution`, its grid padded by `pad` and a cell on each side */
function getDenseFieldCells(box: Box3D, resolution: number, pad: number) {
  const p = 2 * (pad + resolution);
  const { min, max } = box;
  let cells = 1;
  for (let i = 0; i < 3; ++i) cells *= Math.ceil((max[i] - min[i] + p) / resolution);
  return cells;
}

const loggedDenseFieldResolutions = new Set<number>();

/**
 * `getReasonableResolution`, coarsened until the field of `box` holds at most `DenseFieldMaxCells` cells: for a field
 * kept whole. `pad`: how far the field's grid reaches beyond `box`, apart from a cell (the Gaussian density's twice
 * its largest radius, the molecular surface's its largest radius), counted with the cells. A coarsened resolution is
 * logged in debug mode, once per resolution asked for: the GPU's fields are not capped (bounded by the device)
 */
export function getDenseFieldResolution(box: Box3D, resolution: number, pad = 0) {
  const reasonable = getReasonableResolution(box, resolution);
  let r = reasonable;
  // a cell a side at any resolution: the cells fall slower than the cube of the scale, so a few steps
  for (let i = 0; i < 64; ++i) {
    const cells = getDenseFieldCells(box, r, pad);
    if (cells <= DenseFieldMaxCells) break;
    r *= Math.max(1.001, Math.cbrt(cells / DenseFieldMaxCells));
  }
  if (r > reasonable && isDebugMode && !loggedDenseFieldResolutions.has(resolution)) {
    loggedDenseFieldResolutions.add(resolution);
    console.log(
      `A field kept whole on the CPU: resolution ${resolution} coarsened to ${r.toFixed(2)} ` +
        `(its box past ${DenseFieldMaxCells} cells)`,
    );
  }
  return r;
}

export function getConformation(unit: Unit) {
  switch (unit.kind) {
    case Unit.Kind.Atomic:
      return unit.model.atomicConformation;
    case Unit.Kind.Spheres:
      return unit.model.coarseConformation.spheres;
    case Unit.Kind.Gaussians:
      return unit.model.coarseConformation.gaussians;
  }
}

export const CommonSurfaceParams = {
  ignoreHydrogens: PD.Boolean(false, {
    description: 'Whether or not to include hydrogen atoms in the surface calculation.',
  }),
  ignoreHydrogensVariant: PD.Select('all', PD.arrayToOptions(['all', 'non-polar'] as const)),
  traceOnly: PD.Boolean(false, { description: 'Whether or not to only use trace atoms in the surface calculation.' }),
  includeParent: PD.Boolean(false, {
    description:
      'Include elements of the parent structure in surface calculation to get a surface patch of the current structure. Note that this disables GPU support.',
  }),
};
export const DefaultCommonSurfaceProps = PD.getDefaultValues(CommonSurfaceParams);
export type CommonSurfaceProps = typeof DefaultCommonSurfaceProps;

const v = Vec3();
function squaredDistance(x: number, y: number, z: number, center: Vec3) {
  return Vec3.squaredDistance(Vec3.set(v, x, y, z), center);
}

/** marks `indices` for filtering/ignoring in `id` when not in `elements` */
function filterUnitId(id: AssignableArrayLike<number>, elements: SortedArray, indices: SortedArray) {
  let start = 0;
  const end = elements.length;
  for (let i = 0, il = indices.length; i < il; ++i) {
    const idx = SortedArray.indexOfInRange(elements, indices[i], start, end);
    if (idx === -1) {
      id[i] = -2;
    } else {
      id[i] = idx;
      start = idx;
    }
  }
}

export function getUnitConformationAndRadius(
  structure: Structure,
  unit: Unit,
  sizeTheme: SizeTheme<any>,
  props: CommonSurfaceProps,
) {
  const { ignoreHydrogens, ignoreHydrogensVariant, traceOnly, includeParent } = props;
  const rootUnit = includeParent ? structure.root.unitMap.get(unit.id) : unit;
  const differentRoot = includeParent && rootUnit !== unit;

  const { x, y, z } = getConformation(rootUnit);
  const { elements } = rootUnit;
  const { center, radius: sphereRadius } = unit.boundary.sphere;
  const extraRadius = (4 + 1.5) * 2; // TODO should be twice (the max vdW/sphere radius plus the probe radius)
  const radiusSq = (sphereRadius + extraRadius) * (sphereRadius + extraRadius);

  let indices: SortedArray<ElementIndex>;
  let id: AssignableArrayLike<number>;

  if (ignoreHydrogens || traceOnly || differentRoot) {
    const _indices: number[] = [];
    const _id: number[] = [];
    for (let i = 0, il = elements.length; i < il; ++i) {
      const eI = elements[i];
      if (ignoreHydrogens && isHydrogen(structure, rootUnit, eI, ignoreHydrogensVariant)) continue;
      if (traceOnly && !isTrace(rootUnit, eI)) continue;
      if (differentRoot && squaredDistance(x[eI], y[eI], z[eI], center) > radiusSq) continue;

      _indices.push(eI);
      _id.push(i);
    }
    indices = SortedArray.ofSortedArray(_indices);
    id = _id;
  } else {
    indices = elements;
    id = fillSerial(new Int32Array(indices.length));
  }

  if (includeParent && rootUnit !== unit) {
    filterUnitId(id, unit.elements, indices);
  }

  const position = { indices, x, y, z, id };
  const boundary = differentRoot ? getBoundary(position) : unit.boundary;

  const l = StructureElement.Location.create(structure, rootUnit);
  const radius = (index: number) => {
    l.element = index as ElementIndex;
    return sizeTheme.size(l);
  };

  return { position, boundary, radius };
}

export function getStructureConformationAndRadius(
  structure: Structure,
  sizeTheme: SizeTheme<any>,
  props: CommonSurfaceProps,
) {
  const { ignoreHydrogens, ignoreHydrogensVariant, traceOnly, includeParent } = props;
  const differentRoot = includeParent && !!structure.parent;
  const l = StructureElement.Location.create(structure.root);

  const { center, radius: sphereRadius } = structure.boundary.sphere;
  const extraRadius = (4 + 1.5) * 2; // TODO should be twice (the max vdW/sphere radius plus the probe radius)
  const radiusSq = (sphereRadius + extraRadius) * (sphereRadius + extraRadius);

  let xs: ArrayLike<number>;
  let ys: ArrayLike<number>;
  let zs: ArrayLike<number>;
  let rs: ArrayLike<number>;
  let id: AssignableArrayLike<number>;
  let indices: OrderedSet<number>;

  if (ignoreHydrogens || traceOnly || differentRoot) {
    const { getSerialIndex } = structure.serialMapping;
    const units = differentRoot ? structure.root.units : structure.units;

    const _xs: number[] = [];
    const _ys: number[] = [];
    const _zs: number[] = [];
    const _rs: number[] = [];
    const _id: number[] = [];
    for (let i = 0, il = units.length; i < il; ++i) {
      const unit = units[i];
      const { elements, conformation: c } = unit;
      const childUnit = structure.unitMap.get(unit.id);

      l.unit = unit;
      for (let j = 0, jl = elements.length; j < jl; ++j) {
        const eI = elements[j];
        if (ignoreHydrogens && isHydrogen(structure, unit, eI, ignoreHydrogensVariant)) continue;
        if (traceOnly && !isTrace(unit, eI)) continue;

        const _x = c.x(eI),
          _y = c.y(eI),
          _z = c.z(eI);
        if (differentRoot && squaredDistance(_x, _y, _z, center) > radiusSq) continue;

        _xs.push(_x);
        _ys.push(_y);
        _zs.push(_z);
        l.element = eI;
        _rs.push(sizeTheme.size(l));

        if (differentRoot) {
          const idx = childUnit ? SortedArray.indexOf(childUnit.elements, eI) : -1;
          if (idx === -1) {
            _id.push(-2); // mark for filtering/ignoring when not in `elements`
          } else {
            _id.push(getSerialIndex(childUnit, eI));
          }
        } else {
          _id.push(getSerialIndex(unit, eI));
        }
      }
    }
    (xs = _xs), (ys = _ys), (zs = _zs), (rs = _rs);
    id = _id;
    indices = OrderedSet.ofBounds(0, id.length);
  } else {
    const { elementCount } = structure;
    const _xs = new Float32Array(elementCount);
    const _ys = new Float32Array(elementCount);
    const _zs = new Float32Array(elementCount);
    const _rs = new Float32Array(elementCount);
    for (let i = 0, m = 0, il = structure.units.length; i < il; ++i) {
      const unit = structure.units[i];
      const { elements, conformation: c } = unit;
      l.unit = unit;
      // the coordinates read directly where the operator is the identity (most units): the mappings differ by operator,
      // so their methods are slow to call per element
      if (c.operator.isIdentity) {
        const { x, y, z } = c.coordinates;
        for (let j = 0, jl = elements.length; j < jl; ++j) {
          const eI = elements[j];
          const mj = m + j;
          _xs[mj] = x[eI];
          _ys[mj] = y[eI];
          _zs[mj] = z[eI];
        }
      } else {
        for (let j = 0, jl = elements.length; j < jl; ++j) {
          const eI = elements[j];
          const mj = m + j;
          _xs[mj] = c.x(eI);
          _ys[mj] = c.y(eI);
          _zs[mj] = c.z(eI);
        }
      }
      for (let j = 0, jl = elements.length; j < jl; ++j) {
        l.element = elements[j];
        _rs[m + j] = sizeTheme.size(l);
      }
      m += elements.length;
    }
    (xs = _xs), (ys = _ys), (zs = _zs), (rs = _rs);
    id = fillSerial(new Uint32Array(elementCount));
    indices = OrderedSet.ofBounds(0, id.length);
  }

  const position = { indices, x: xs, y: ys, z: zs, id };
  const boundary = differentRoot ? getBoundary(position) : structure.boundary;
  const radius = (index: number) => rs[index];

  return { position, boundary, radius };
}

const _H = AtomicNumbers['H'];
export function isHydrogen(
  structure: Structure,
  unit: Unit,
  element: ElementIndex,
  variant: 'all' | 'non-polar' | 'polar',
) {
  if (Unit.isCoarse(unit)) return false;
  if (unit.model.atomicHierarchy.derived.atom.atomicNumber[element] !== _H) return false;
  if (variant === 'all') return true;
  const polar = hasPolarNeighbour(
    structure,
    unit,
    SortedArray.indexOf(unit.elements, element) as StructureElement.UnitIndex,
  );
  if (polar && variant === 'polar') return true;
  if (!polar && variant === 'non-polar') return true;
  return false;
}
export function isH(atomicNumber: ArrayLike<number>, element: ElementIndex) {
  return atomicNumber[element] === _H;
}

export function isTrace(unit: Unit, element: ElementIndex) {
  if (Unit.isCoarse(unit)) return true;
  const atomId = unit.model.atomicHierarchy.atoms.label_atom_id.value(element);
  if (atomId === 'CA' || atomId === 'BB' || atomId === 'P') return true;
  return false;
}
