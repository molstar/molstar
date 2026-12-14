/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Sphere3D } from '@molstar/core/math/geometry';
import type { MolecularSurfaceData } from '@molstar/core/math/geometry/molecular-surface';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { Structure } from '@molstar/model/model/structure';
import { CommonSurfaceParams } from '../../../structure/visual/util/common.js';
import {
  computeStructureMolecularSurface,
  getStructureMolecularSurfaceComputeInput,
  type MolecularSurfaceComputeInput,
} from '../../../structure/visual/util/molecular-surface.js';
import {
  createPositionMolecularSurfaceTextureMesh,
  isMolecularSurfaceComputeSupported,
} from '../../../structure/visual/molecular-surface-mesh.js';
import { applySurfaceLevel } from '../../../structure/visual/util/surface-levels.js';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { VisualContext } from '../../../visual.js';
import { getStructureTargetSizeTheme } from './structure.js';
import { getStructureSurfaceMaxGrid, setTargetSurfaceLevels } from './surface-levels.js';

/** The subset of representation props needed to build a molecular surface target geometry. */
export interface MolecularSurfaceTargetProps {
  resolution: number;
  probeRadius: number;
  /** the pixels a coarser level of the surface is off it at most where drawn; 0: no levels */
  lodTolerance: number;
  /** extracted on the GPU where it can be (`molecularSurfaceTargetUseGpu`): a level a surface of its own */
  tryUseGpu?: boolean;
  /** a level's of a surface extracted on the GPU: the Å a pixel covers it is drawn from and to */
  lodRange?: readonly [min: number, max: number];
  quality?: string;
}

/**
 * The grids (Å) of a target's coarser levels, the same for every target (`setTargetSurfaceLevels`): a level a grid
 * does not hold the target's surface at any more is left out there (a probe's surface thins out before a Gaussian's)
 */
export const MolecularSurfaceTargetLevelGrids: readonly number[] = [2, 4, 8];

const DefaultSurfaceProps = PD.getDefaultValues(CommonSurfaceParams);

/**
 * Whether a molecular surface target of `count` elements is extracted on the GPU (`tryUseGpu`, where the compute
 * kernels are): not a single element's (the field's lists want two)
 */
export function molecularSurfaceTargetUseGpu(
  props: MolecularSurfaceTargetProps,
  graphics: GraphicsContext | undefined,
  count: number,
) {
  return !!props.tryUseGpu && count > 1 && !!graphics && isMolecularSurfaceComputeSupported(graphics);
}

/**
 * The molecular surface of `input` (a target's elements, within `sphere`) extracted on the GPU into the vertex arena,
 * at the grid of `props` alone: a level's drawn over its range (`lodRange`). `cpuField` the field where the GPU can't
 * compute it
 */
export function createMolecularSurfaceTargetTextureMesh(
  ctx: VisualContext,
  input: MolecularSurfaceComputeInput,
  sphere: Sphere3D,
  count: number,
  cpuField: (own: boolean) => Promise<MolecularSurfaceData>,
  props: MolecularSurfaceTargetProps,
  existing?: TextureMesh,
): Promise<TextureMesh> {
  const surface = createPositionMolecularSurfaceTextureMesh(
    ctx.graphics,
    input,
    {
      ...DefaultSurfaceProps,
      probeRadius: props.probeRadius,
      resolution: props.resolution,
      floodfill: 'off',
      tryUseGpu: true,
    },
    sphere,
    count,
    cpuField,
    existing,
  );
  if (!surface) throw new Error('expected compute kernels to extract a molecular surface target');
  return surface.then((mesh) => applySurfaceLevel(mesh, props));
}

/** As `createMolecularSurfaceTargetTextureMesh`, of a structure's elements */
export function createStructureMolecularSurfaceTargetTextureMesh(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: MolecularSurfaceTargetProps,
  existing?: TextureMesh,
) {
  const size = getStructureTargetSizeTheme(theme);
  const surfaceProps = { ...DefaultSurfaceProps, probeRadius: props.probeRadius, resolution: props.resolution };
  return createMolecularSurfaceTargetTextureMesh(
    ctx,
    getStructureMolecularSurfaceComputeInput(target, size, surfaceProps),
    target.boundary.sphere,
    target.elementCount,
    (own) => {
      const task = computeStructureMolecularSurface(target, size, surfaceProps, { bricks: true });
      return own ? task.run() : task.runInContext(ctx.runtime);
    },
    props,
    existing,
  );
}

/** A structure target's molecular surface: extracted on the GPU (`gpu`), else the mesh of its levels */
export function createStructureMolecularSurfaceTarget(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: MolecularSurfaceTargetProps,
  gpu: boolean,
  existing?: Mesh | TextureMesh,
): Promise<Mesh | TextureMesh> {
  return gpu
    ? createStructureMolecularSurfaceTargetTextureMesh(
        ctx,
        target,
        theme,
        props,
        existing?.kind === 'texture-mesh' ? existing : undefined,
      )
    : createMolecularSurfaceTargetGeometry(ctx, target, theme, props, existing?.kind === 'mesh' ? existing : undefined);
}

/**
 * The geometry for a molecular surface target: the molecular surface of all the target's elements as one mesh (on the
 * CPU: a target's geometry is a mesh its instances share), with its levels of detail
 */
export async function createMolecularSurfaceTargetGeometry(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: MolecularSurfaceTargetProps,
  existing?: Mesh,
): Promise<Mesh> {
  const level = async (resolution: number, mesh?: Mesh) => {
    const data = await computeStructureMolecularSurface(
      target,
      getStructureTargetSizeTheme(theme),
      { ...DefaultSurfaceProps, probeRadius: props.probeRadius, resolution },
      { bricks: true },
    ).runInContext(ctx.runtime);
    return createMolecularSurfaceTargetLevel(ctx, data, target.boundary.sphere, props.probeRadius, mesh);
  };
  const { surface, resolution } = await level(props.resolution, existing);
  return setTargetSurfaceLevels(
    surface,
    resolution,
    props.lodTolerance,
    MolecularSurfaceTargetLevelGrids,
    async (grid) => (await level(grid)).surface,
    getStructureSurfaceMaxGrid(target),
  );
}

/** The surface of a target's molecular surface `data` (its elements within `sphere`), and the grid it is at */
export async function createMolecularSurfaceTargetLevel(
  ctx: VisualContext,
  data: MolecularSurfaceData,
  sphere: Sphere3D,
  probeRadius: number,
  existing?: Mesh,
) {
  const { transform, field, idField, resolution, maxRadius, bricks } = data;
  const surface = await computeMarchingCubesMesh(
    { isoLevel: probeRadius, scalarField: field, idField, bricks },
    existing,
  ).runAsChild(ctx.runtime);

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }
  surface.setBoundingSphere(Sphere3D.expand(Sphere3D(), sphere, maxRadius));
  return { surface, resolution };
}

/** Whether the molecular surface geometry must be rebuilt because relevant props changed. */
export function molecularSurfaceTargetGeometryPropsChanged(
  oldProps: MolecularSurfaceTargetProps,
  newProps: MolecularSurfaceTargetProps,
): boolean {
  return (
    newProps.resolution !== oldProps.resolution ||
    newProps.probeRadius !== oldProps.probeRadius ||
    newProps.lodTolerance !== oldProps.lodTolerance ||
    newProps.lodRange?.[0] !== oldProps.lodRange?.[0] ||
    newProps.lodRange?.[1] !== oldProps.lodRange?.[1] ||
    !!newProps.tryUseGpu !== !!oldProps.tryUseGpu
  );
}
