/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { releaseGpuMeshVertices } from '@molstar/graphics/geo/geometry/mesh/gpu-vertices';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Visual, type VisualContext } from '../visual.js';
import { Bond, Structure, StructureElement } from '@molstar/model/model/structure';
import { Geometry, type GeometryUtils } from '@molstar/graphics/geo/geometry/geometry';
import type { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import { Theme } from '@molstar/graphics/theme/theme';
import { createIdentityTransform, updateTransformData } from '@molstar/graphics/geo/geometry/transform-data';
import {
  createRenderObject,
  type GraphicsRenderObject,
  type RenderObjectValues,
} from '@molstar/graphics/gl/render-object';
import { PickingId } from '@molstar/graphics/geo/geometry/picking';
import { type Loci, isEveryLoci, EmptyLoci } from '@molstar/model/model/loci';
import { Interval } from '@molstar/core/data/int';
import { type LocationCallback, VisualUpdateState } from '../util.js';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { ValueCell, deepEqual } from '@molstar/core/util';
import { shallowMerge2 } from '@molstar/core/util/object';
import { createSizes, type SizeData } from '@molstar/graphics/geo/geometry/size-data';
import { createColors } from '@molstar/graphics/geo/geometry/color-data';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { Mat4 } from '@molstar/core/math/linear-algebra';
import type { Overpaint } from '@molstar/graphics/theme/overpaint';
import type { Transparency } from '@molstar/graphics/theme/transparency';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { Cylinders } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { Lines } from '@molstar/graphics/geo/geometry/lines/lines';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { DirectVolume } from '@molstar/graphics/geo/geometry/direct-volume/direct-volume';
import { createMarkers } from '@molstar/graphics/geo/geometry/marker-data';
import { resolveInstanceGranularity } from '@molstar/graphics/geo/geometry/base';
import {
  StructureParams,
  StructureMeshParams,
  StructureTextParams,
  StructureDirectVolumeParams,
  StructureLinesParams,
  StructureCylindersParams,
  StructureTextureMeshParams,
  StructureSpheresParams,
  StructurePointsParams,
  StructureImageParams,
} from './params.js';
import type { Clipping } from '@molstar/graphics/theme/clipping';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Substance } from '@molstar/graphics/theme/substance';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import type { Emissive } from '@molstar/graphics/theme/emissive';
import type { Wiggle } from '@molstar/graphics/theme/wiggle';
import { Points } from '@molstar/graphics/geo/geometry/points/points';
import { Image } from '@molstar/graphics/geo/geometry/image/image';
import {
  getGeometrySignatures,
  getVisualSignatureDefines,
  type SignatureContext,
  type SignatureDefines,
} from '@molstar/graphics/repr/signatures';
import { isWholeStructureLoci } from './visual/util/loci-index.js';

export interface ComplexVisual<P extends StructureParams> extends Visual<Structure, P> {}

function createComplexRenderObject<G extends Geometry>(
  structure: Structure,
  geometry: G,
  locationIt: LocationIterator,
  theme: Theme,
  props: PD.Values<Geometry.Params<G>>,
  materialId: number,
) {
  const { createValues, createRenderableState } = Geometry.getUtils(geometry);
  const transform = createIdentityTransform();
  const values = createValues(geometry, transform, locationIt, theme, props);
  const state = createRenderableState(props);
  return createRenderObject(geometry.kind, values, state, materialId);
}

interface ComplexVisualBuilder<P extends StructureParams, G extends Geometry> {
  /** define values the visual decides (e.g. varying groups), for its signatures, see `getGeometrySignatures` */
  signatureDefines?: (props: PD.Values<P>, graphics?: GraphicsContext) => SignatureDefines;
  /** true: its geometries are always drawn from the vertex arena (`ArenaSurface`, WebGPU): `dIsoArena` set */
  arena?: true;
  defaultProps: PD.Values<P>;
  createGeometry(
    ctx: VisualContext,
    structure: Structure,
    theme: Theme,
    props: PD.Values<P>,
    geometry?: G,
  ): Promise<G> | G;
  createLocationIterator(structure: Structure, props: PD.Values<P>): LocationIterator;
  getLoci(pickingId: PickingId, structure: Structure, id: number): Loci;
  eachLocation(loci: Loci, structure: Structure, apply: (interval: Interval) => boolean, isMarking: boolean): boolean;
  setUpdateState(
    state: VisualUpdateState,
    newProps: PD.Values<P>,
    currentProps: PD.Values<P>,
    newTheme: Theme,
    currentTheme: Theme,
    newStructure: Structure,
    currentStructure: Structure,
  ): void;
  /** on creation: the state `setUpdateState` compares against later (as the units visual's) */
  initUpdateState?: (
    state: VisualUpdateState,
    newProps: PD.Values<P>,
    newTheme: Theme,
    newStructure: Structure,
  ) => void;
  mustRecreate?: (structure: Structure, props: PD.Values<P>) => boolean;
  processValues?: (
    values: RenderObjectValues<G['kind']>,
    geometry: G,
    props: PD.Values<P>,
    theme: Theme,
    graphics?: GraphicsContext,
  ) => void;
  /**
   * Releases what a geometry owns on the GPU. Must be idempotent: a geometry made after the visual's destroy is
   * disposed, and `createGeometry` may have refilled the one the destroy already disposed (its arena, textures)
   */
  dispose?: (geometry: G) => void;
}

interface ComplexVisualGeometryBuilder<P extends StructureParams, G extends Geometry>
  extends ComplexVisualBuilder<P, G> {
  geometryUtils: GeometryUtils<G>;
}

export function ComplexVisual<G extends Geometry, P extends StructureParams & Geometry.Params<G>>(
  builder: ComplexVisualGeometryBuilder<P, G>,
  materialId: number,
): ComplexVisual<P> {
  const {
    defaultProps,
    createGeometry,
    createLocationIterator,
    getLoci,
    eachLocation,
    setUpdateState,
    initUpdateState,
    mustRecreate,
    processValues,
    dispose,
  } = builder;
  const { updateValues, updateBoundingSphere, updateRenderableState, createPositionIterator } = builder.geometryUtils;
  const updateState = VisualUpdateState.create();
  const foreignResources = Visual.foreignResourcesCheck();
  let newGraphics: GraphicsContext | undefined;
  /** the context `geometry` was made with: a new render object over geometry of another context is not known clean */
  let geometryGraphics: GraphicsContext | undefined;
  const previousMark: Visual.PreviousMark = { loci: EmptyLoci, action: MarkerAction.None, status: -1 };

  let renderObject: GraphicsRenderObject<G['kind']> | undefined;

  let newProps: PD.Values<P>;
  let newTheme: Theme;
  let newStructure: Structure;

  let currentProps: PD.Values<P> = Object.assign({}, defaultProps);
  let currentTheme: Theme = Theme.createEmpty();
  let currentStructure: Structure;

  let geometry: G;
  let geometryVersion = -1;
  /** destroyed: a geometry made after it (an update pending then) disposed, not taken */
  let destroyed = false;
  let locationIt: LocationIterator;
  let positionIt: LocationIterator;

  function prepareUpdate(theme: Theme, props: Partial<PD.Values<P>>, structure: Structure, graphics?: GraphicsContext) {
    if (!structure && !currentStructure) {
      throw new Error('missing structure');
    }

    // the same object while no prop changes (compared with the visual's own: callers may change theirs in place)
    newProps = currentProps ? shallowMerge2(currentProps, props) : Object.assign({}, currentProps, props);
    newTheme = theme;
    newStructure = structure;

    VisualUpdateState.reset(updateState);
    newGraphics = graphics;

    if (!renderObject || !currentStructure) {
      initUpdateState?.(updateState, newProps, newTheme, newStructure);
      updateState.createNew = true;
      updateState.createGeometry = true;
      return;
    }

    setUpdateState(updateState, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);

    // after a backend switch or restore: textures and buffers of the previous context are rendered or computed again,
    // geometry relying on what the new context lacks (`GeometryUtils.isCompatible`) is created again, for the new context
    if (graphics && renderObject && foreignResources.hasForeign(renderObject, graphics))
      updateState.createGeometry = true;
    if (graphics && geometry && builder.geometryUtils.isCompatible?.(geometry, graphics) === false) {
      updateState.createGeometry = true;
    }

    if (!Structure.areEquivalent(newStructure, currentStructure)) {
      updateState.createGeometry = true;
    }

    if (!Structure.areHierarchiesEqual(newStructure, currentStructure)) {
      updateState.updateTransform = true;
      updateState.createGeometry = true;
    }

    if (!ColorTheme.areEqual(theme.color, currentTheme.color)) {
      updateState.updateColor = true;
    }

    if (!SizeTheme.areEqual(theme.size, currentTheme.size)) {
      updateState.updateSize = true;
    }

    // the representation keeps its props object while no prop changes (`shallowMerge2`): the same props, no prop changed
    const propsChanged = newProps !== currentProps;
    if (propsChanged && !deepEqual(newProps.unitKinds, currentProps.unitKinds)) {
      updateState.createGeometry = true;
    }

    if (currentStructure.child !== newStructure.child) {
      // console.log('new child');
      updateState.createGeometry = true;
      updateState.updateTransform = true;
    }

    if (propsChanged && newProps.instanceGranularity !== currentProps.instanceGranularity) {
      updateState.updateTransform = true;
    }

    if (updateState.updateSize && !('uSize' in renderObject.values)) {
      updateState.createGeometry = true;
    }

    if (updateState.createGeometry) {
      updateState.updateColor = true;
      updateState.updateSize = true;
    }
  }

  function update(newGeometry?: G) {
    if (updateState.createNew) {
      locationIt = createLocationIterator(newStructure, newProps);
      if (newGeometry) {
        // the old object's mesh vertices on the GPU (the smoothing's splat), kept by its position cell
        if (renderObject) releaseGpuMeshVertices(renderObject.values);
        renderObject = createComplexRenderObject(newStructure, newGeometry, locationIt, newTheme, newProps, materialId);
        if (geometry === undefined || geometryGraphics === newGraphics)
          foreignResources.created(renderObject, newGraphics);
        positionIt = createPositionIterator(newGeometry, renderObject.values);
      } else {
        throw new Error('expected geometry to be given');
      }
    } else {
      if (!renderObject) {
        throw new Error('expected renderObject to be available');
      }

      // a new iterator where what it iterates may differ: the transform, the structure or the props (the color and size
      // writers reset it); a recolor keeps it
      if (
        updateState.updateTransform ||
        ((updateState.updateColor || updateState.updateSize) &&
          (newProps !== currentProps || newStructure !== currentStructure))
      ) {
        locationIt = createLocationIterator(newStructure, newProps);
      }

      if (updateState.updateTransform) {
        // console.log('update transform')
        const { instanceCount, groupCount } = locationIt;
        if (resolveInstanceGranularity(newProps.instanceGranularity, groupCount, instanceCount)) {
          createMarkers(instanceCount, 'instance', renderObject.values);
        } else {
          createMarkers(instanceCount * groupCount, 'groupInstance', renderObject.values);
        }
      }

      if (updateState.createGeometry) {
        if (newGeometry) {
          ValueCell.updateIfChanged(renderObject.values.drawCount, Geometry.getDrawCount(newGeometry));
          ValueCell.updateIfChanged(renderObject.values.uVertexCount, Geometry.getVertexCount(newGeometry));
          ValueCell.updateIfChanged(renderObject.values.uGroupCount, locationIt.groupCount);
        } else {
          throw new Error('expected geometry to be given');
        }
      }

      if (updateState.updateTransform || updateState.createGeometry) {
        updateBoundingSphere(renderObject.values, newGeometry || geometry);
        // the new geometry's positions: a vertex theme reads them below (perf-audit-2 07/B7)
        positionIt = createPositionIterator(newGeometry || geometry, renderObject.values);
      }

      if (updateState.updateSize) {
        // not all geometries have size data, so check here
        if ('uSize' in renderObject.values) {
          createSizes(locationIt, positionIt, newTheme.size, renderObject.values as SizeData);
        }
      }

      if (updateState.updateColor) {
        createColors(locationIt, positionIt, newTheme.color, renderObject.values);
      }

      // the values from the props: again where the props or what the values derive from besides them changed (counts,
      // bounds, sizes)
      if (
        newProps !== currentProps ||
        updateState.createGeometry ||
        updateState.updateTransform ||
        updateState.updateMatrix ||
        updateState.updateGrid ||
        updateState.updateSize
      ) {
        updateValues(renderObject.values, newProps);
        // the bounds' padding by the size factor and the sizes, both written after the bounds of a geometry made again
        if (
          (newProps as { sizeFactor?: number }).sizeFactor !== (currentProps as { sizeFactor?: number }).sizeFactor ||
          (updateState.updateSize && 'uSize' in renderObject.values)
        ) {
          updateBoundingSphere(renderObject.values, newGeometry || geometry);
        }
        // by the bounds as padded, as when made
        if (updateState.updateGrid) {
          const { values } = renderObject;
          updateTransformData(
            values,
            values.invariantBoundingSphere.ref.value,
            values.instanceCellSize.ref.value,
            values.instanceBatchSize.ref.value,
          );
        }
        updateRenderableState(renderObject.state, newProps);
      }
    }

    currentProps = newProps;
    currentTheme = newTheme;
    currentStructure = newStructure;
    if (newGeometry) {
      geometry = newGeometry;
      geometryGraphics = newGraphics;
      geometryVersion += 1;
    }
  }

  function lociIsSuperset(loci: Loci) {
    if (isEveryLoci(loci)) return true;
    if (Structure.isLoci(loci) && Structure.areRootsEquivalent(loci.structure, currentStructure)) return true;
    if (StructureElement.Loci.is(loci) && Structure.areRootsEquivalent(loci.structure, currentStructure)) {
      if (isWholeStructureLoci(loci)) return true;
    }
    return false;
  }

  function eachInstance(loci: Loci, structure: Structure, apply: (interval: Interval) => boolean) {
    let changed = false;
    if (!StructureElement.Loci.is(loci) && !Bond.isLoci(loci)) return false;
    if (!Structure.areEquivalent(loci.structure, structure)) return false;
    if (apply(Interval.ofSingleton(0))) changed = true;
    return changed;
  }

  /** the markers' entries of `loci`, or the layers' where `byInstance` is theirs (`Visual.isLayerByInstance`) */
  function lociApply(loci: Loci, apply: (interval: Interval) => boolean, isMarking: boolean, byInstance?: boolean) {
    const instanceGranularity =
      byInstance ??
      resolveInstanceGranularity(currentProps.instanceGranularity, locationIt.groupCount, locationIt.instanceCount);
    if (lociIsSuperset(loci)) {
      if (instanceGranularity) {
        return apply(Interval.ofBounds(0, locationIt.instanceCount));
      } else {
        return apply(Interval.ofBounds(0, locationIt.groupCount * locationIt.instanceCount));
      }
    } else {
      if (instanceGranularity) {
        return eachInstance(loci, currentStructure, apply);
      } else {
        return eachLocation(loci, currentStructure, apply, isMarking);
      }
    }
  }

  const layerLociApply: Visual.LociApply = (loci, apply, isMarking) =>
    lociApply(loci, apply, isMarking, renderObject ? Visual.isLayerByInstance(renderObject.values) : undefined);

  function finalize(ctx: VisualContext) {
    if (renderObject) {
      processValues?.(renderObject.values, geometry, currentProps, currentTheme, ctx.graphics);
    }
  }

  return {
    get groupCount() {
      return locationIt ? locationIt.count : 0;
    },
    get renderObject() {
      return locationIt && locationIt.count ? renderObject : undefined;
    },
    get geometryVersion() {
      return geometryVersion;
    },
    createOrUpdate(ctx: VisualContext, theme: Theme, props: Partial<PD.Values<P>> = {}, structure?: Structure) {
      prepareUpdate(theme, props, structure || currentStructure, ctx.graphics);
      if (updateState.createGeometry) {
        const newGeometry = createGeometry(ctx, newStructure, newTheme, newProps, geometry);
        return Visual.withPreparedGeometry(newGeometry, builder.geometryUtils, newTheme, ctx.graphics, (g) => {
          // its pages (a GPU surface's) returned, also where made into the geometry `destroy` disposed
          if (destroyed) return dispose?.(g);
          update(g);
          finalize(ctx);
        });
      }
      return Visual.withPreparedGeometry(geometry, builder.geometryUtils, newTheme, ctx.graphics, () => {
        if (destroyed) return;
        update();
        finalize(ctx);
      });
    },
    getLoci(pickingId: PickingId) {
      if (!renderObject) return EmptyLoci;
      if (
        resolveInstanceGranularity(currentProps.instanceGranularity, locationIt.groupCount, locationIt.instanceCount)
      ) {
        pickingId = { ...pickingId, groupId: PickingId.Null };
      }
      return getLoci(pickingId, currentStructure, renderObject.id);
    },
    eachLocation(cb: LocationCallback) {
      locationIt.reset();
      while (locationIt.hasNext) {
        const { location, isSecondary } = locationIt.move();
        cb(location, isSecondary);
      }
    },
    mark(loci: Loci, action: MarkerAction) {
      return Visual.mark(renderObject, loci, action, lociApply, previousMark);
    },
    setVisibility(visible: boolean) {
      Visual.setVisibility(renderObject, visible);
    },
    setPickable(pickable: boolean) {
      Visual.setPickable(renderObject, pickable);
    },
    setColorOnly(colorOnly: boolean) {
      Visual.setColorOnly(renderObject, colorOnly);
    },
    setTransform(matrix?: Mat4, instanceMatrices?: Float32Array | null) {
      Visual.setTransform(renderObject, matrix, instanceMatrices);
    },
    setOverpaint(overpaint: Overpaint, graphics?: GraphicsContext) {
      const smoothing = { geometry, props: currentProps, graphics };
      Visual.setOverpaint(renderObject, overpaint, layerLociApply, true, smoothing);
    },
    setTransparency(transparency: Transparency, graphics?: GraphicsContext) {
      const smoothing = { geometry, props: currentProps, graphics };
      Visual.setTransparency(renderObject, transparency, layerLociApply, true, smoothing);
    },
    setEmissive(emissive: Emissive, graphics?: GraphicsContext) {
      const smoothing = { geometry, props: currentProps, graphics };
      Visual.setEmissive(renderObject, emissive, layerLociApply, true, smoothing);
    },
    setSubstance(substance: Substance, graphics?: GraphicsContext) {
      const smoothing = { geometry, props: currentProps, graphics };
      Visual.setSubstance(renderObject, substance, layerLociApply, true, smoothing);
    },
    setClipping(clipping: Clipping) {
      Visual.setClipping(renderObject, clipping, layerLociApply, true);
    },
    setWiggle(wiggle: Wiggle, graphics?: GraphicsContext) {
      Visual.setWiggle(renderObject, wiggle, layerLociApply, true);
    },
    setThemeStrength(strength: {
      overpaint: number;
      transparency: number;
      emissive: number;
      substance: number;
      wiggle: number;
    }) {
      Visual.setThemeStrength(renderObject, strength);
    },
    destroy() {
      destroyed = true;
      dispose?.(geometry);
      if (renderObject) {
        releaseGpuMeshVertices(renderObject.values);
        renderObject.state.disposed = true;
        renderObject = undefined;
      }
    },
    getSignatures: (props: PD.Values<P>, ctx: SignatureContext) => {
      const p = { ...defaultProps, ...props };
      return getGeometrySignatures(builder.geometryUtils, p, ctx, getVisualSignatureDefines(builder, p, ctx.graphics));
    },
    mustRecreate,
  };
}

// mesh

export const ComplexMeshParams = { ...StructureMeshParams, ...StructureParams };
export type ComplexMeshParams = typeof ComplexMeshParams;

export interface ComplexMeshVisualBuilder<P extends ComplexMeshParams> extends ComplexVisualBuilder<P, Mesh> {}

export function ComplexMeshVisual<P extends ComplexMeshParams>(
  builder: ComplexMeshVisualBuilder<P>,
  materialId: number,
): ComplexVisual<P> {
  return ComplexVisual<Mesh, P>(
    {
      ...builder,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<P>,
        currentProps: PD.Values<P>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructure: Structure,
        currentStructure: Structure,
      ) => {
        builder.setUpdateState(state, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);
        if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) state.createGeometry = true;
      },
      geometryUtils: Mesh.Utils,
    },
    materialId,
  );
}

// spheres

export const ComplexSpheresParams = { ...StructureSpheresParams, ...StructureParams };
export type ComplexSpheresParams = typeof ComplexSpheresParams;

export interface ComplexSpheresVisualBuilder<P extends ComplexSpheresParams> extends ComplexVisualBuilder<P, Spheres> {}

export function ComplexSpheresVisual<P extends ComplexSpheresParams>(
  builder: ComplexSpheresVisualBuilder<P>,
  materialId: number,
): ComplexVisual<P> {
  return ComplexVisual<Spheres, P>(
    {
      ...builder,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<P>,
        currentProps: PD.Values<P>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructure: Structure,
        currentStructure: Structure,
      ) => {
        builder.setUpdateState(state, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);
        if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) state.updateSize = true;
      },
      geometryUtils: Spheres.Utils,
    },
    materialId,
  );
}

// cylinders

export const ComplexCylindersParams = { ...StructureCylindersParams, ...StructureParams };
export type ComplexCylindersParams = typeof ComplexCylindersParams;

export interface ComplexCylindersVisualBuilder<P extends ComplexCylindersParams>
  extends ComplexVisualBuilder<P, Cylinders> {}

export function ComplexCylindersVisual<P extends ComplexCylindersParams>(
  builder: ComplexCylindersVisualBuilder<P>,
  materialId: number,
): ComplexVisual<P> {
  return ComplexVisual<Cylinders, P>(
    {
      ...builder,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<P>,
        currentProps: PD.Values<P>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructure: Structure,
        currentStructure: Structure,
      ) => {
        builder.setUpdateState(state, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);
        if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) state.updateSize = true;
      },
      geometryUtils: Cylinders.Utils,
    },
    materialId,
  );
}

// points

export const ComplexPointsParams = { ...StructurePointsParams, ...StructureParams };
export type ComplexPointsParams = typeof ComplexPointsParams;

export interface ComplexPointsVisualBuilder<P extends ComplexPointsParams> extends ComplexVisualBuilder<P, Points> {}

export function ComplexPointsVisual<P extends ComplexPointsParams>(
  builder: ComplexPointsVisualBuilder<P>,
  materialId: number,
): ComplexVisual<P> {
  return ComplexVisual<Points, P>(
    {
      ...builder,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<P>,
        currentProps: PD.Values<P>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructure: Structure,
        currentStructure: Structure,
      ) => {
        builder.setUpdateState(state, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);
        if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) state.updateSize = true;
      },
      geometryUtils: Points.Utils,
    },
    materialId,
  );
}

// lines

export const ComplexLinesParams = { ...StructureLinesParams, ...StructureParams };
export type ComplexLinesParams = typeof ComplexLinesParams;

export interface ComplexLinesVisualBuilder<P extends ComplexLinesParams> extends ComplexVisualBuilder<P, Lines> {}

export function ComplexLinesVisual<P extends ComplexLinesParams>(
  builder: ComplexLinesVisualBuilder<P>,
  materialId: number,
): ComplexVisual<P> {
  return ComplexVisual<Lines, P>(
    {
      ...builder,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<P>,
        currentProps: PD.Values<P>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructure: Structure,
        currentStructure: Structure,
      ) => {
        builder.setUpdateState(state, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);
        if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) state.updateSize = true;
      },
      geometryUtils: Lines.Utils,
    },
    materialId,
  );
}

// text

export const ComplexTextParams = { ...StructureTextParams, ...StructureParams };
export type ComplexTextParams = typeof ComplexTextParams;

export interface ComplexTextVisualBuilder<P extends ComplexTextParams> extends ComplexVisualBuilder<P, Text> {}

export function ComplexTextVisual<P extends ComplexTextParams>(
  builder: ComplexTextVisualBuilder<P>,
  materialId: number,
): ComplexVisual<P> {
  return ComplexVisual<Text, P>(
    {
      ...builder,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<P>,
        currentProps: PD.Values<P>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructure: Structure,
        currentStructure: Structure,
      ) => {
        builder.setUpdateState(state, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);
        if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) state.updateSize = true;
        if (newProps.background !== currentProps.background) state.createGeometry = true;
        if (newProps.backgroundMargin !== currentProps.backgroundMargin) state.createGeometry = true;
        if (newProps.tether !== currentProps.tether) state.createGeometry = true;
        if (newProps.tetherLength !== currentProps.tetherLength) state.createGeometry = true;
        if (newProps.tetherBaseWidth !== currentProps.tetherBaseWidth) state.createGeometry = true;
        if (newProps.attachment !== currentProps.attachment) state.createGeometry = true;

        if (newProps.fontFamily !== currentProps.fontFamily) state.createGeometry = true;
        if (newProps.fontQuality !== currentProps.fontQuality) state.createGeometry = true;
        if (newProps.fontStyle !== currentProps.fontStyle) state.createGeometry = true;
        if (newProps.fontVariant !== currentProps.fontVariant) state.createGeometry = true;
        if (newProps.fontWeight !== currentProps.fontWeight) state.createGeometry = true;
      },
      geometryUtils: Text.Utils,
    },
    materialId,
  );
}

// direct-volume

export const ComplexDirectVolumeParams = { ...StructureDirectVolumeParams, ...StructureParams };
export type ComplexDirectVolumeParams = typeof ComplexDirectVolumeParams;

export interface ComplexDirectVolumeVisualBuilder<P extends ComplexDirectVolumeParams>
  extends ComplexVisualBuilder<P, DirectVolume> {}

export function ComplexDirectVolumeVisual<P extends ComplexDirectVolumeParams>(
  builder: ComplexDirectVolumeVisualBuilder<P>,
  materialId: number,
): ComplexVisual<P> {
  return ComplexVisual<DirectVolume, P>(
    {
      ...builder,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<P>,
        currentProps: PD.Values<P>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructure: Structure,
        currentStructure: Structure,
      ) => {
        builder.setUpdateState(state, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);
        if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) state.createGeometry = true;
      },
      geometryUtils: DirectVolume.Utils,
    },
    materialId,
  );
}

// texture-mesh

export const ComplexTextureMeshParams = { ...StructureTextureMeshParams, ...StructureParams };
export type ComplexTextureMeshParams = typeof ComplexTextureMeshParams;

export interface ComplexTextureMeshVisualBuilder<P extends ComplexTextureMeshParams>
  extends ComplexVisualBuilder<P, TextureMesh> {}

export function ComplexTextureMeshVisual<P extends ComplexTextureMeshParams>(
  builder: ComplexTextureMeshVisualBuilder<P>,
  materialId: number,
): ComplexVisual<P> {
  return ComplexVisual<TextureMesh, P>(
    {
      ...builder,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<P>,
        currentProps: PD.Values<P>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructure: Structure,
        currentStructure: Structure,
      ) => {
        builder.setUpdateState(state, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);
        if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) state.createGeometry = true;
      },
      geometryUtils: TextureMesh.Utils,
    },
    materialId,
  );
}

// image

export const ComplexImageParams = { ...StructureImageParams, ...StructureParams };
export type ComplexImageParams = typeof ComplexImageParams;

export interface ComplexImageVisualBuilder<P extends ComplexImageParams> extends ComplexVisualBuilder<P, Image> {}

export function ComplexImageVisual<P extends ComplexImageParams>(
  builder: ComplexImageVisualBuilder<P>,
  materialId: number,
): ComplexVisual<P> {
  return ComplexVisual<Image, P>(
    {
      ...builder,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<P>,
        currentProps: PD.Values<P>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructure: Structure,
        currentStructure: Structure,
      ) => {
        builder.setUpdateState(state, newProps, currentProps, newTheme, currentTheme, newStructure, currentStructure);
        if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) state.createGeometry = true;
      },
      geometryUtils: Image.Utils,
    },
    materialId,
  );
}
