/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import type { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import {
  type SizeData,
  createTextureSize,
  createValueSize,
  sizeDataFactor,
} from '@molstar/graphics/geo/geometry/size-data';
import { createDataArray } from '@molstar/graphics/gl/renderable/util';
import { packIntToRGBArray } from '@molstar/core/util/number-packing';
import { NullLocation } from '@molstar/model/model/location';
import type { Structure } from '@molstar/model/model/structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { SizeTheme } from '@molstar/graphics/theme/size';
import { PhysicalSizeTheme, getPhysicalRadius } from '@molstar/graphics/theme/size/physical';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { VisualContext } from '../../../visual.js';
import { checkSphereImpostorSupport } from '../../../structure/visual/util/common.js';
import {
  createStructureElementSphereImpostor,
  createStructureElementSphereMesh,
} from '../../../structure/visual/util/element.js';

/** The subset of representation props needed to build a structure target geometry. */
export interface StructureTargetProps {
  type: string;
  sizeFactor: number;
  detail: number;
  tryUseImpostor: boolean;
}

export function structureTargetUseImpostor(props: StructureTargetProps, graphics?: GraphicsContext): boolean {
  // a cartoon where it is not drawn as one (sites, a backend without tubes): as spacefill
  return (
    (props.type === 'spacefill' || props.type === 'ball-and-stick' || props.type === 'cartoon') &&
    props.tryUseImpostor &&
    checkSphereImpostorSupport(graphics)
  );
}

/** The scale a size theme contributes to the target's own radii. */
export function getSizeScale(theme: Pick<Theme, 'size'>): number {
  const scale = (theme.size.props as { scale?: number }).scale;
  return typeof scale === 'number' ? scale : 1;
}

/**
 * The size theme applied to the elements of a target structure. The representation's size theme
 * assigns sizes to particles, not to the elements of their targets, so only its scale is used;
 * a uniform size theme however overrides the physical radii. `offset`: added to each size (Å)
 */
export function getStructureTargetSizeTheme(theme: Theme, offset = 0): SizeTheme<any> {
  const size =
    theme.size.granularity === 'uniform' ? theme.size : PhysicalSizeTheme({}, { scale: getSizeScale(theme) });
  return offset === 0 ? size : { ...size, size: (location) => size.size(location) + offset };
}

/** Elements of a target structure are never filtered, the target is rendered as given. */
const ElementProps = {
  ignoreHydrogens: false,
  ignoreHydrogensVariant: 'all' as const,
  traceOnly: false,
};

/** Build the geometry for a structure target: impostor spheres or a sphere mesh. */
export function createStructureTargetGeometry(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: StructureTargetProps,
  graphics?: GraphicsContext,
  existing?: Spheres | Mesh,
): Spheres | Mesh {
  const elementTheme = { color: theme.color, size: getStructureTargetSizeTheme(theme) };
  if (structureTargetUseImpostor(props, graphics)) {
    // Radii are supplied as size data (see `createStructureTargetSizes`), the geometry only holds centers.
    return createStructureElementSphereImpostor(
      ctx,
      structure,
      elementTheme,
      {
        ...ElementProps,
        sizeFactor: props.sizeFactor,
      },
      existing?.kind === 'spheres' ? existing : undefined,
    );
  } else {
    // Meshes carry no size data, so the effective radius has to be baked into the vertices.
    return createStructureElementSphereMesh(
      ctx,
      structure,
      elementTheme,
      {
        ...ElementProps,
        sizeFactor: props.sizeFactor,
        detail: props.detail,
      },
      existing?.kind === 'mesh' ? existing : undefined,
    );
  }
}

/**
 * Per-element sizes of a structure target come from the physical (vdW/coarse) radii of its
 * elements; a uniform size theme overrides them, any other theme only contributes its scale.
 */
export function createStructureTargetSizes(structure: Structure, theme: Theme, sizeData?: SizeData): SizeData {
  if (theme.size.granularity === 'uniform') {
    return createValueSize(theme.size.size(NullLocation), sizeData);
  }
  const scale = getSizeScale(theme);
  // a size per element in the structure's serial order (`createGroupSize` over `ElementIterator.fromStructure`), unit
  // by unit: not a location an element through the serial mapping (millions of atoms in a mesoscale model's targets)
  const sizes = createDataArray(Math.max(1, structure.elementCount), 4, Uint8Array, sizeData?.tSize.ref.value.array);
  let g = 0;
  for (const unit of structure.units) {
    const { elements } = unit;
    for (let i = 0, il = elements.length; i < il; ++i, ++g) {
      packIntToRGBArray(getPhysicalRadius(unit, elements[i]) * scale * sizeDataFactor, sizes.array, g * 4);
    }
  }
  return createTextureSize(sizes, 'group', sizeData);
}

/** Whether the sphere geometry must be rebuilt because relevant props changed. */
export function structureTargetGeometryPropsChanged(
  oldProps: StructureTargetProps,
  newProps: StructureTargetProps,
  graphics?: GraphicsContext,
): boolean {
  if (structureTargetUseImpostor(newProps, graphics)) return false;
  return newProps.sizeFactor !== oldProps.sizeFactor || newProps.detail !== oldProps.detail;
}

/** Whether toggling impostor usage requires recreating the render object (geometry kind changes). */
export function structureTargetMustRecreate(oldProps: StructureTargetProps, newProps: StructureTargetProps): boolean {
  return oldProps.type !== newProps.type || oldProps.tryUseImpostor !== newProps.tryUseImpostor;
}

/** Whether the impostor sphere size factor changed (impostor spheres carry size as a uniform). */
export function structureTargetSizeFactorChanged(
  oldProps: StructureTargetProps,
  newProps: StructureTargetProps,
  graphics?: GraphicsContext,
): boolean {
  return structureTargetUseImpostor(newProps, graphics) && newProps.sizeFactor !== oldProps.sizeFactor;
}
