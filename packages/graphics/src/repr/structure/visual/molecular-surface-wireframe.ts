/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type UnitsVisual, UnitsLinesVisual, UnitsLinesParams } from '../units-visual.js';
import type { VisualContext } from '../../visual.js';
import type { Unit, Structure } from '@molstar/model/model/structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Lines } from '@molstar/graphics/geo/geometry/lines/lines';
import {
  CommonMolecularSurfaceCalculationParams,
  computeUnitMolecularSurface,
  computeStructureMolecularSurface,
  getStructureMolecularSurfaceComputeInput,
  getUnitMolecularSurfaceComputeInput,
  type MolecularSurfaceComputeInput,
} from './util/molecular-surface.js';
import { computeMarchingCubesLines } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import {
  ElementIterator,
  getElementLoci,
  eachElement,
  getSerialElementLoci,
  eachSerialElement,
} from './util/element.js';
import type { VisualUpdateState } from '../../util.js';
import { CommonSurfaceParams, type StructureGroup } from './util/common.js';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Tensor } from '@molstar/core/math/linear-algebra/tensor';
import { ComplexLinesParams, ComplexLinesVisual, type ComplexVisual } from '../complex-visual.js';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { MolecularSurfaceData } from '@molstar/core/math/geometry/molecular-surface';
import { computeLinesIsosurface } from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import { selectVisual } from '../../visual-factory.js';
import {
  computeArenaMolecularSurface,
  estimateMolecularSurfaceVertexCount,
  getMolecularSurfaceCandidates,
  isMolecularSurfaceComputeSupported,
  useMolecularSurfaceGpu,
} from './molecular-surface-mesh.js';

const SharedParams = {
  ...CommonMolecularSurfaceCalculationParams,
  ...CommonSurfaceParams,
  sizeFactor: PD.Numeric(1.5, { min: 0, max: 10, step: 0.1 }),
  tryUseGpu: PD.Boolean(true, {
    description: 'The exact field and the lines of its isosurface with compute kernels (WebGPU).',
  }),
};
type SharedParams = typeof SharedParams;

export const MolecularSurfaceWireframeParams = {
  ...UnitsLinesParams,
  ...SharedParams,
};
export type MolecularSurfaceWireframeParams = typeof MolecularSurfaceWireframeParams;
export type MolecularSurfaceWireframeProps = PD.Values<MolecularSurfaceWireframeParams>;

export const StructureMolecularSurfaceWireframeParams = {
  ...ComplexLinesParams,
  ...SharedParams,
};
export type StructureMolecularSurfaceWireframeParams = typeof StructureMolecularSurfaceWireframeParams;
export type StructureMolecularSurfaceWireframeProps = PD.Values<StructureMolecularSurfaceWireframeParams>;

function setUpdateState(
  state: VisualUpdateState,
  newProps: PD.Values<SharedParams>,
  currentProps: PD.Values<SharedParams>,
) {
  state.createGeometry =
    newProps.resolution !== currentProps.resolution ||
    newProps.probeRadius !== currentProps.probeRadius ||
    newProps.ignoreHydrogens !== currentProps.ignoreHydrogens ||
    newProps.ignoreHydrogensVariant !== currentProps.ignoreHydrogensVariant ||
    newProps.traceOnly !== currentProps.traceOnly ||
    newProps.includeParent !== currentProps.includeParent ||
    newProps.floodfill !== currentProps.floodfill;
}

//

async function createMolecularSurfaceWireframe(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: MolecularSurfaceWireframeProps,
  lines?: Lines,
): Promise<Lines> {
  const { transform, field, idField, maxRadius, bricks } = await computeUnitMolecularSurface(
    structure,
    unit,
    theme.size,
    props, // banded where not floodfilled (floodfill walks the whole field)
    { bricks: props.floodfill === 'off' },
  ).runInContext(ctx.runtime);

  const params = {
    isoLevel: props.probeRadius,
    scalarField:
      props.floodfill !== 'off' ? Tensor.createFloodfilled(field, props.probeRadius, props.floodfill) : field,
    idField,
    bricks,
  };
  const wireframe = await computeMarchingCubesLines(params, lines).runAsChild(ctx.runtime);

  Lines.transform(wireframe, transform);

  const sphere = Sphere3D.expand(Sphere3D(), unit.boundary.sphere, maxRadius);
  wireframe.setBoundingSphere(sphere);

  return wireframe;
}

export function MolecularSurfaceCpuWireframeVisual(materialId: number): UnitsVisual<MolecularSurfaceWireframeParams> {
  return UnitsLinesVisual<MolecularSurfaceWireframeParams>(
    {
      defaultProps: PD.getDefaultValues(MolecularSurfaceWireframeParams),
      createGeometry: createMolecularSurfaceWireframe,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState,
    },
    materialId,
  );
}

//

async function createStructureMolecularSurfaceWireframe(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: StructureMolecularSurfaceWireframeProps,
  lines?: Lines,
): Promise<Lines> {
  const { transform, field, idField, maxRadius, bricks } = await computeStructureMolecularSurface(
    structure,
    theme.size,
    props, // banded where not floodfilled (floodfill walks the whole field)
    { bricks: props.floodfill === 'off' },
  ).runInContext(ctx.runtime);

  const params = {
    isoLevel: props.probeRadius,
    scalarField:
      props.floodfill !== 'off' ? Tensor.createFloodfilled(field, props.probeRadius, props.floodfill) : field,
    idField,
    bricks,
  };
  const wireframe = await computeMarchingCubesLines(params, lines).runAsChild(ctx.runtime);

  Lines.transform(wireframe, transform);

  const sphere = Sphere3D.expand(Sphere3D(), structure.boundary.sphere, maxRadius);
  wireframe.setBoundingSphere(sphere);

  return wireframe;
}

export function StructureMolecularSurfaceCpuWireframeVisual(
  materialId: number,
): ComplexVisual<StructureMolecularSurfaceWireframeParams> {
  return ComplexLinesVisual<StructureMolecularSurfaceWireframeParams>(
    {
      defaultProps: PD.getDefaultValues(StructureMolecularSurfaceWireframeParams),
      createGeometry: createStructureMolecularSurfaceWireframe,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState,
    },
    materialId,
  );
}

//

// GPU: the field of the surface's GPU path in bricks (`computeArenaMolecularSurface`), the lines of its isosurface by
// the compute marching cubes into the vertex arena (`computeLinesIsosurface`); WebGL keeps the CPU lines

/**
 * Drawn vertex count estimate of the wireframe of `atomCount` atoms: twice the surface's
 * (`estimateMolecularSurfaceVertexCount`), about a line a triangle and 6 vertices a line (7qpd at resolution 0.5:
 * 924,900 lines, 925,124 triangles); extracted again where short
 */
function estimateLinesVertexCount(compute: ComputeContext, atomCount: number, resolution: number) {
  return 2 * estimateMolecularSurfaceVertexCount(compute, atomCount, resolution);
}

function createComputeWireframe(
  graphics: GraphicsContext & { compute: ComputeContext },
  input: MolecularSurfaceComputeInput,
  props: PD.Values<SharedParams>,
  sphere: Sphere3D,
  groupCount: number,
  cpuField: (own: boolean) => Promise<MolecularSurfaceData>,
  target: Structure | Unit,
  lines?: Lines,
) {
  return computeArenaMolecularSurface(
    graphics,
    'lines',
    computeLinesIsosurface,
    input,
    props,
    sphere,
    groupCount,
    cpuField,
    target,
    [],
    estimateLinesVertexCount(graphics.compute, input.atoms.count, input.resolution),
    lines,
  );
}

function getComputeGraphics(ctx: VisualContext) {
  const graphics = ctx.graphics;
  if (!graphics || !isMolecularSurfaceComputeSupported(graphics, 'lines')) {
    throw new Error('compute kernels required to create molecular surface wireframe lines in the vertex arena');
  }
  return graphics;
}

function createMolecularSurfaceComputeWireframe(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: MolecularSurfaceWireframeProps,
  lines?: Lines,
): Promise<Lines> {
  const graphics = getComputeGraphics(ctx);
  return createComputeWireframe(
    graphics,
    getUnitMolecularSurfaceComputeInput(structure, unit, theme.size, props),
    props,
    unit.boundary.sphere,
    unit.elements.length,
    (own) => {
      const task = computeUnitMolecularSurface(structure, unit, theme.size, props, { bricks: true });
      return own ? task.run() : task.runInContext(ctx.runtime);
    },
    unit,
    lines,
  );
}

function createStructureMolecularSurfaceComputeWireframe(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: StructureMolecularSurfaceWireframeProps,
  lines?: Lines,
): Promise<Lines> {
  const graphics = getComputeGraphics(ctx);
  return createComputeWireframe(
    graphics,
    getStructureMolecularSurfaceComputeInput(structure, theme.size, props),
    props,
    structure.boundary.sphere,
    structure.elementCount,
    (own) => {
      const task = computeStructureMolecularSurface(structure, theme.size, props, { bricks: true });
      return own ? task.run() : task.runInContext(ctx.runtime);
    },
    structure,
    lines,
  );
}

/** The pages of the lines in the vertex arena returned (none where the first geometry failed) */
function disposeComputeWireframe(lines: Lines | undefined) {
  if (lines) Lines.destroy(lines);
}

export function MolecularSurfaceComputeWireframeVisual(
  materialId: number,
): UnitsVisual<MolecularSurfaceWireframeParams> {
  return UnitsLinesVisual<MolecularSurfaceWireframeParams>(
    {
      defaultProps: PD.getDefaultValues(MolecularSurfaceWireframeParams),
      // lines in the vertex arena (`Lines.createFromArena`), their fields batched (`computeArenaMolecularSurface`)
      arena: true,
      batched: true,
      createGeometry: createMolecularSurfaceComputeWireframe,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState,
      dispose: disposeComputeWireframe,
    },
    materialId,
  );
}

export function StructureMolecularSurfaceComputeWireframeVisual(
  materialId: number,
): ComplexVisual<StructureMolecularSurfaceWireframeParams> {
  return ComplexLinesVisual<StructureMolecularSurfaceWireframeParams>(
    {
      defaultProps: PD.getDefaultValues(StructureMolecularSurfaceWireframeParams),
      arena: true,
      createGeometry: createStructureMolecularSurfaceComputeWireframe,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState,
      dispose: disposeComputeWireframe,
    },
    materialId,
  );
}

/** The unit visual: the lines of the compute path where the unit's field suits it (as the surface's), the CPU's else */
export const MolecularSurfaceWireframeVisual = selectVisual(
  { gpu: MolecularSurfaceComputeWireframeVisual, cpu: MolecularSurfaceCpuWireframeVisual },
  // by the unit the geometry is created of, each unit having its own field
  ({ group, structure }: StructureGroup, props, graphics) =>
    useMolecularSurfaceGpu(group.units[0], props, graphics, 'lines', structure.unitSymmetryGroups.length)
      ? 'gpu'
      : 'cpu',
  (props, graphics) => getMolecularSurfaceCandidates(props, graphics, 'lines'),
);

export const StructureMolecularSurfaceWireframeVisual = selectVisual(
  { gpu: StructureMolecularSurfaceComputeWireframeVisual, cpu: StructureMolecularSurfaceCpuWireframeVisual },
  (structure: Structure, props, graphics) =>
    useMolecularSurfaceGpu(structure, props, graphics, 'lines') ? 'gpu' : 'cpu',
  (props, graphics) => getMolecularSurfaceCandidates(props, graphics, 'lines'),
);
