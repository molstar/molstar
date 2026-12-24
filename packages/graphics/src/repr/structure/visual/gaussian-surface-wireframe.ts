/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { VisualContext } from '../../visual.js';
import type { Unit, Structure } from '@molstar/model/model/structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Lines } from '@molstar/graphics/geo/geometry/lines/lines';
import {
  computeStructureGaussianDensity,
  computeStructureGaussianDensityTexture,
  computeUnitGaussianDensity,
  computeUnitGaussianDensityTexture,
  GaussianDensityParams,
  type GaussianDensityProps,
  prepareUnitGaussianDensity,
} from './util/gaussian.js';
import { computeMarchingCubesLines } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import { UnitsLinesParams, type UnitsVisual, UnitsLinesVisual } from '../units-visual.js';
import {
  ElementIterator,
  getElementLoci,
  eachElement,
  getSerialElementLoci,
  eachSerialElement,
} from './util/element.js';
import type { VisualUpdateState } from '../../util.js';
import { Sphere3D } from '@molstar/core/math/geometry';
import { ComplexLinesParams, ComplexLinesVisual, type ComplexVisual } from '../complex-visual.js';
import { Tensor } from '@molstar/core/math/linear-algebra/tensor';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { GaussianDensityTextureData } from '@molstar/graphics/geo/gaussian-density';
import type { GaussianDensityGridData } from '@molstar/graphics/geo/gaussian-density/gpu';
import { computeLinesIsosurface } from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import type { StructureGroup } from './util/common.js';
import { selectVisual } from '../../visual-factory.js';
import {
  computeArenaGaussianSurface,
  getComputeDensityTexture,
  getGaussianSurfaceCandidates,
  useGaussianSurfaceGpu,
  estimateGaussianSurfaceVertexCount,
} from './gaussian-surface-mesh.js';

const SharedParams = {
  ...GaussianDensityParams,
  sizeFactor: PD.Numeric(3, { min: 0, max: 10, step: 0.1 }),
  tryUseGpu: PD.Boolean(true, {
    description: 'The density and the lines of its isosurface with compute kernels (WebGPU).',
  }),
};
type SharedParams = typeof SharedParams;

function setUpdateState(
  state: VisualUpdateState,
  newProps: PD.Values<SharedParams>,
  currentProps: PD.Values<SharedParams>,
) {
  state.createGeometry =
    newProps.resolution !== currentProps.resolution ||
    newProps.radiusOffset !== currentProps.radiusOffset ||
    newProps.smoothness !== currentProps.smoothness ||
    newProps.ignoreHydrogens !== currentProps.ignoreHydrogens ||
    newProps.ignoreHydrogensVariant !== currentProps.ignoreHydrogensVariant ||
    newProps.traceOnly !== currentProps.traceOnly ||
    newProps.includeParent !== currentProps.includeParent ||
    newProps.floodfill !== currentProps.floodfill;
}

export const GaussianWireframeParams = {
  ...UnitsLinesParams,
  ...SharedParams,
};
export type GaussianWireframeParams = typeof GaussianWireframeParams;

export const StructureGaussianWireframeParams = {
  ...ComplexLinesParams,
  ...SharedParams,
};
export type StructureGaussianWireframeParams = typeof StructureGaussianWireframeParams;

async function createGaussianWireframe(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: GaussianDensityProps,
  lines?: Lines,
): Promise<Lines> {
  const { smoothness, floodfill, radiusOffset } = props;
  const { transform, field, idField, maxRadius, radiusFactor } = await computeUnitGaussianDensity(
    structure,
    unit,
    theme.size,
    props,
  ).runInContext(ctx.runtime);

  const isoLevel = Math.exp(-smoothness) / radiusFactor;
  const params = {
    isoLevel,
    scalarField: floodfill !== 'off' ? Tensor.createFloodfilled(field, isoLevel, floodfill) : field,
    idField,
  };
  const wireframe = await computeMarchingCubesLines(params, lines).runAsChild(ctx.runtime);

  Lines.transform(wireframe, transform);

  const extraRadius = radiusOffset * (1 + Math.exp(-smoothness));
  const sphere = Sphere3D.expand(Sphere3D(), unit.boundary.sphere, maxRadius + extraRadius);
  wireframe.setBoundingSphere(sphere);

  return wireframe;
}

export function GaussianCpuWireframeVisual(materialId: number): UnitsVisual<GaussianWireframeParams> {
  return UnitsLinesVisual<GaussianWireframeParams>(
    {
      defaultProps: PD.getDefaultValues(GaussianWireframeParams),
      createGeometry: createGaussianWireframe,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState,
    },
    materialId,
  );
}

//

async function createStructureGaussianWireframe(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: GaussianDensityProps,
  lines?: Lines,
): Promise<Lines> {
  const { smoothness, floodfill, radiusOffset } = props;
  const { transform, field, idField, maxRadius, radiusFactor } = await computeStructureGaussianDensity(
    structure,
    theme.size,
    props,
  ).runInContext(ctx.runtime);

  const isoLevel = Math.exp(-smoothness) / radiusFactor;
  const params = {
    isoLevel,
    scalarField: floodfill !== 'off' ? Tensor.createFloodfilled(field, isoLevel, floodfill) : field,
    idField,
  };
  const wireframe = await computeMarchingCubesLines(params, lines).runAsChild(ctx.runtime);

  Lines.transform(wireframe, transform);

  const extraRadius = radiusOffset * (1 + Math.exp(-smoothness));
  const sphere = Sphere3D.expand(Sphere3D(), structure.boundary.sphere, maxRadius + extraRadius);
  wireframe.setBoundingSphere(sphere);

  return wireframe;
}

export function StructureGaussianCpuWireframeVisual(
  materialId: number,
): ComplexVisual<StructureGaussianWireframeParams> {
  return ComplexLinesVisual<StructureGaussianWireframeParams>(
    {
      defaultProps: PD.getDefaultValues(StructureGaussianWireframeParams),
      createGeometry: createStructureGaussianWireframe,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState,
    },
    materialId,
  );
}

//

// GPU: the 3d density of the surface's compute path, the lines of its isosurface by the compute marching cubes into
// the vertex arena (`computeArenaGaussianSurface`, `computeLinesIsosurface`); WebGL keeps the CPU lines

/**
 * Drawn vertex count estimate of the wireframe of `atomCount` atoms: twice the surface's
 * (`estimateGaussianSurfaceVertexCount`), about a line a triangle and 6 vertices a line (7qpd at resolution 0.5:
 * 924,900 lines, 925,124 triangles); extracted again where short
 */
function estimateLinesVertexCount(compute: ComputeContext, atomCount: number, resolution: number) {
  return 2 * estimateGaussianSurfaceVertexCount(compute, atomCount, resolution);
}

async function createComputeWireframe(
  ctx: VisualContext,
  computeDensity: (graphics: GraphicsContext & { compute: ComputeContext }) => GaussianDensityTextureData,
  props: GaussianDensityProps,
  sphere: Sphere3D,
  groupCount: number,
  lines?: Lines,
  layout?: (compute: ComputeContext) => GaussianDensityGridData,
) {
  const graphics = ctx.graphics;
  if (!graphics?.compute) throw new Error('compute kernels required to create gaussian wireframe lines');
  const compute = graphics as GraphicsContext & { compute: ComputeContext };
  const { surface } = await computeArenaGaussianSurface(
    compute,
    'lines',
    computeLinesIsosurface,
    () => computeDensity(compute),
    props,
    sphere,
    groupCount,
    [],
    estimateLinesVertexCount(compute.compute, groupCount, props.resolution),
    lines,
    layout && (() => layout(compute.compute)),
  );
  return surface;
}

function createGaussianComputeWireframe(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: GaussianDensityProps,
  lines?: Lines,
): Promise<Lines> {
  return createComputeWireframe(
    ctx,
    (graphics) =>
      computeUnitGaussianDensityTexture(
        structure,
        unit,
        theme.size,
        props,
        graphics,
        getComputeDensityTexture(graphics),
        true,
      ),
    props,
    unit.boundary.sphere,
    unit.elements.length,
    lines,
    (compute) => prepareUnitGaussianDensity(structure, unit, theme.size, props, compute),
  );
}

function createStructureGaussianComputeWireframe(
  ctx: VisualContext,
  structure: Structure,
  theme: Theme,
  props: GaussianDensityProps,
  lines?: Lines,
): Promise<Lines> {
  return createComputeWireframe(
    ctx,
    (graphics) =>
      computeStructureGaussianDensityTexture(
        structure,
        theme.size,
        props,
        graphics,
        getComputeDensityTexture(graphics),
        true,
      ),
    props,
    structure.boundary.sphere,
    structure.elementCount,
    lines,
  );
}

/** The pages of the lines in the vertex arena returned (none where the first geometry failed) */
function disposeComputeWireframe(lines: Lines | undefined) {
  if (lines) Lines.destroy(lines);
}

export function GaussianComputeWireframeVisual(materialId: number): UnitsVisual<GaussianWireframeParams> {
  return UnitsLinesVisual<GaussianWireframeParams>(
    {
      defaultProps: PD.getDefaultValues(GaussianWireframeParams),
      // lines in the vertex arena (`Lines.createFromArena`)
      arena: true,
      // its densities batched (`computeArenaGaussianSurface`)
      batched: true,
      createGeometry: createGaussianComputeWireframe,
      createLocationIterator: ElementIterator.fromGroup,
      getLoci: getElementLoci,
      eachLocation: eachElement,
      setUpdateState,
      dispose: disposeComputeWireframe,
    },
    materialId,
  );
}

export function StructureGaussianComputeWireframeVisual(
  materialId: number,
): ComplexVisual<StructureGaussianWireframeParams> {
  return ComplexLinesVisual<StructureGaussianWireframeParams>(
    {
      defaultProps: PD.getDefaultValues(StructureGaussianWireframeParams),
      arena: true,
      createGeometry: createStructureGaussianComputeWireframe,
      createLocationIterator: ElementIterator.fromStructure,
      getLoci: getSerialElementLoci,
      eachLocation: eachSerialElement,
      setUpdateState,
      dispose: disposeComputeWireframe,
    },
    materialId,
  );
}

/** The unit visual: the lines of the compute path where the unit's density suits it (as the surface's), the CPU's else */
export const GaussianWireframeVisual = selectVisual(
  { gpu: GaussianComputeWireframeVisual, cpu: GaussianCpuWireframeVisual },
  // by the unit the geometry is created of, each unit having its own density
  ({ group, structure }: StructureGroup, props, graphics) =>
    useGaussianSurfaceGpu(group.units[0], props, graphics, 'lines', structure.unitSymmetryGroups.length)
      ? 'gpu'
      : 'cpu',
  (props, graphics) => getGaussianSurfaceCandidates(props, graphics, 'lines'),
);

export const StructureGaussianWireframeVisual = selectVisual(
  { gpu: StructureGaussianComputeWireframeVisual, cpu: StructureGaussianCpuWireframeVisual },
  (structure: Structure, props, graphics) =>
    useGaussianSurfaceGpu(structure, props, graphics, 'lines') ? 'gpu' : 'cpu',
  (props, graphics) => getGaussianSurfaceCandidates(props, graphics, 'lines'),
);
