/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Unit, Structure } from '@molstar/model/model/structure';
import { Task, type RuntimeContext } from '@molstar/core/task';
import {
  getUnitConformationAndRadius,
  type CommonSurfaceProps,
  getDenseFieldResolution,
  getReasonableResolution,
  getStructureConformationAndRadius,
} from './common.js';
import { type PositionData, Box3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type {
  MolecularSurfaceAtoms,
  MolecularSurfaceGrid,
  PackedMolecularSurfaceAtoms,
} from '@molstar/graphics/gl/compute/molecular-surface';
import type { PackedAtoms, PackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
import {
  MolecularSurfaceCalculationParams,
  type MolecularSurfaceCalculationProps,
  type MolecularSurfaceData,
  calcMolecularSurface,
} from '@molstar/core/math/geometry/molecular-surface';
import { Interval, OrderedSet } from '@molstar/core/data/int';
import type { Boundary } from '@molstar/core/math/geometry/boundary';
import type { SizeTheme } from '@molstar/graphics/theme/size';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

export const CommonMolecularSurfaceCalculationParams = {
  ...MolecularSurfaceCalculationParams,
  resolution: { ...MolecularSurfaceCalculationParams.resolution, ...BaseGeometry.CustomQualityParamInfo },
  floodfill: PD.Select('off', PD.arrayToOptions(['off', 'inside', 'outside']), {
    description: 'If and how to floodfill the molecular surface.',
  }),
};

export type MolecularSurfaceProps = MolecularSurfaceCalculationProps & CommonSurfaceProps;

function getUnitPositionDataAndMaxRadius(
  structure: Structure,
  unit: Unit,
  sizeTheme: SizeTheme<any>,
  props: MolecularSurfaceProps,
) {
  const { probeRadius } = props;
  const { position, boundary, radius } = getUnitConformationAndRadius(structure, unit, sizeTheme, props);
  const { indices, x, y, z, id } = position;
  const n = OrderedSet.size(indices);
  // compact per unit: the indices are the model's element indices, so arrays indexed by them would be sized to the
  // model, per unit (perf-audit-2 07/P6). Float64 keeps the coordinates exact whatever their array.
  const cx = new Float64Array(n);
  const cy = new Float64Array(n);
  const cz = new Float64Array(n);
  const radii = new Float32Array(n);

  let maxRadius = 0;
  for (let i = 0; i < n; ++i) {
    const j = OrderedSet.getAt(indices, i);
    const r = radius(j);
    if (maxRadius < r) maxRadius = r;
    cx[i] = x[j];
    cy[i] = y[j];
    cz[i] = z[j];
    radii[i] = r + probeRadius;
  }

  const compact = { indices: Interval.ofLength(n), x: cx, y: cy, z: cz, id, radius: radii };
  return { position: compact, boundary, maxRadius };
}

/** Banded (`bricks`): only the bricks the marching cubes read, for them alone (`calcMolecularSurface`) */
export type MolecularSurfaceOptions = { bricks?: boolean };

export function computeUnitMolecularSurface(
  structure: Structure,
  unit: Unit,
  sizeTheme: SizeTheme<any>,
  props: MolecularSurfaceProps,
  options?: MolecularSurfaceOptions,
) {
  const { position, boundary, maxRadius } = getUnitPositionDataAndMaxRadius(structure, unit, sizeTheme, props);
  const p = getCalculationProps(boundary.box, maxRadius, props, options);
  return Task.create('Molecular Surface', async (ctx) => {
    return await MolecularSurface(ctx, position, boundary, maxRadius, boundary.box, p, options);
  });
}

//

function getStructurePositionDataAndMaxRadius(
  structure: Structure,
  sizeTheme: SizeTheme<any>,
  props: MolecularSurfaceProps,
) {
  const { probeRadius } = props;
  const { position, boundary, radius } = getStructureConformationAndRadius(structure, sizeTheme, props);
  const { indices } = position;
  const n = OrderedSet.size(indices);
  const radii = new Float32Array(OrderedSet.end(indices));

  let maxRadius = 0;
  for (let i = 0; i < n; ++i) {
    const j = OrderedSet.getAt(indices, i);
    const r = radius(j);
    if (maxRadius < r) maxRadius = r;
    radii[j] = r + probeRadius;
  }

  return { position: { ...position, radius: radii }, boundary, maxRadius };
}

export function computeStructureMolecularSurface(
  structure: Structure,
  sizeTheme: SizeTheme<any>,
  props: MolecularSurfaceProps,
  options?: MolecularSurfaceOptions,
) {
  const { position, boundary, maxRadius } = getStructurePositionDataAndMaxRadius(structure, sizeTheme, props);
  const p = getCalculationProps(boundary.box, maxRadius, props, options);
  return Task.create('Molecular Surface', async (ctx) => {
    return await MolecularSurface(ctx, position, boundary, maxRadius, boundary.box, p, options);
  });
}

//

/**
 * What the field reads of `props`, the resolution made reasonable for `box`: not a copy of all the props (per unit: the
 * NPC's 92 k small units copied about 100 keys each, 0.8 s of its build)
 */
function getCalculationProps(
  box: Box3D,
  /** the largest radius: the CPU field's grid padded by it (`calcMolecularSurface`) */
  maxRadius: number,
  props: MolecularSurfaceCalculationProps,
  options?: MolecularSurfaceOptions,
): MolecularSurfaceCalculationProps {
  // a field not banded is kept whole: bounded by its cells
  const resolution = options?.bricks
    ? getReasonableResolution(box, props.resolution)
    : getDenseFieldResolution(box, props.resolution, maxRadius);
  return { probeRadius: props.probeRadius, resolution };
}

async function MolecularSurface(
  ctx: RuntimeContext,
  position: Required<PositionData>,
  boundary: Boundary,
  maxRadius: number,
  box: Box3D | null,
  props: MolecularSurfaceCalculationProps,
  options?: MolecularSurfaceOptions,
): Promise<MolecularSurfaceData> {
  return calcMolecularSurface(ctx, position, boundary, maxRadius, box, props, options);
}

//

/** The atoms and grid of the compute path's field: those of the CPU's (`calcMolecularSurface`), the same cells */
export interface MolecularSurfaceComputeInput {
  atoms: MolecularSurfaceAtoms | PackedMolecularSurfaceAtoms;
  grid: MolecularSurfaceGrid;
  /** grid to model space */
  transform: Mat4;
  resolution: number;
  /** the largest van der Waals radius */
  maxRadius: number;
}

/**
 * The atoms of `position` (their van der Waals radii by `radius`, an element index's) and their grid, in one pass into
 * the arrays of the compute path (not the CPU's compact copy first: per unit and frame)
 */
export function getMolecularSurfaceComputeInput(
  position: Pick<PositionData, 'indices' | 'x' | 'y' | 'z'> & { id: ArrayLike<number> },
  radius: (index: number) => number,
  probeRadius: number,
  box: Box3D,
  props: { resolution: number },
): MolecularSurfaceComputeInput {
  const { indices, x, y, z, id } = position;
  const n = OrderedSet.size(indices);
  const positions = new Float32Array(n * 3);
  const radii = new Float32Array(n);
  const groups = new Float32Array(n);
  let maxRadius = 0;
  for (let i = 0; i < n; ++i) {
    const j = OrderedSet.getAt(indices, i);
    const r = radius(j);
    if (maxRadius < r) maxRadius = r;
    positions[3 * i] = x[j];
    positions[3 * i + 1] = y[j];
    positions[3 * i + 2] = z[j];
    radii[i] = r + probeRadius;
    groups[i] = id[i];
  }
  return { atoms: { count: n, positions, radii, groups }, ...getComputeGrid(box, maxRadius, props) };
}

/** As `getMolecularSurfaceComputeInput`, of packed `atoms` (their radii the van der Waals ones) within `box` */
export function getPackedMolecularSurfaceComputeInput(
  atoms: PackedAtoms,
  radii: { readonly max: number; readonly mean: number },
  probeRadius: number,
  box: Box3D,
  props: { resolution: number },
  /** where the atoms are kept on the GPU */
  store: PackedAtomStore | undefined,
): MolecularSurfaceComputeInput {
  const unit = {
    atoms: { ...atoms, radii: atoms.radii.map((r) => r + probeRadius) },
    min: Vec3(),
    z: 0,
    box,
    maxRadius: radii.max + probeRadius,
    meanRadius: radii.mean + probeRadius,
  };
  return { atoms: { count: atoms.count, units: [unit], store }, ...getComputeGrid(box, radii.max, props) };
}

function getComputeGrid(box: Box3D, maxRadius: number, props: { resolution: number }) {
  const resolution = getReasonableResolution(box, props.resolution);
  // as `calcMolecularSurface` lays out its grid
  const pad = maxRadius + resolution;
  const expandedBox = Box3D.expand(Box3D(), box, Vec3.create(pad, pad, pad));
  const scaledBox = Box3D.scale(Box3D(), expandedBox, 1 / resolution);
  const dim = Box3D.size(Vec3(), scaledBox);
  Vec3.ceil(dim, dim);
  const transform = Mat4.identity();
  Mat4.fromScaling(transform, Vec3.create(resolution, resolution, resolution));
  Mat4.setTranslation(transform, expandedBox.min);
  return {
    grid: { min: Vec3.clone(expandedBox.min), dim, resolution },
    transform,
    resolution,
    maxRadius,
  };
}

export function getUnitMolecularSurfaceComputeInput(
  structure: Structure,
  unit: Unit,
  sizeTheme: SizeTheme<any>,
  props: MolecularSurfaceProps,
) {
  const { position, boundary, radius } = getUnitConformationAndRadius(structure, unit, sizeTheme, props);
  return getMolecularSurfaceComputeInput(position, radius, props.probeRadius, boundary.box, props);
}

export function getStructureMolecularSurfaceComputeInput(
  structure: Structure,
  sizeTheme: SizeTheme<any>,
  props: MolecularSurfaceProps,
) {
  const { position, boundary, radius } = getStructureConformationAndRadius(structure, sizeTheme, props);
  return getMolecularSurfaceComputeInput(position, radius, props.probeRadius, boundary.box, props);
}
