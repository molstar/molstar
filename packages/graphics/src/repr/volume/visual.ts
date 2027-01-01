/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Visual, type VisualContext } from '../visual.js';
import { Grid, Volume } from '@molstar/model/model/volume';
import { Geometry, type GeometryUtils } from '@molstar/graphics/geo/geometry/geometry';
import type { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import { Theme } from '@molstar/graphics/theme/theme';
import {
  createIdentityTransform,
  createTransform,
  type TransformData,
  updateTransformData,
} from '@molstar/graphics/geo/geometry/transform-data';
import { createRenderObject, type GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { PickingId } from '@molstar/graphics/geo/geometry/picking';
import { type Loci, isEveryLoci, EmptyLoci } from '@molstar/model/model/loci';
import { Interval, OrderedSet } from '@molstar/core/data/int';
import { type LocationCallback, VisualUpdateState } from '../util.js';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { ValueCell } from '@molstar/core/util';
import { createSizes } from '@molstar/graphics/geo/geometry/size-data';
import { createColors } from '@molstar/graphics/geo/geometry/color-data';
import type { MarkerAction } from '@molstar/core/util/marker-action';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import type { Overpaint } from '@molstar/graphics/theme/overpaint';
import type { Transparency } from '@molstar/graphics/theme/transparency';
import type { SizeValues } from '@molstar/graphics/gl/renderable/schema';
import type { Clipping } from '@molstar/graphics/theme/clipping';
import type { Substance } from '@molstar/graphics/theme/substance';
import { createMarkers } from '@molstar/graphics/geo/geometry/marker-data';
import type { Emissive } from '@molstar/graphics/theme/emissive';
import type { Wiggle } from '@molstar/graphics/theme/wiggle';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { BaseGeometry, resolveInstanceGranularity } from '@molstar/graphics/geo/geometry/base';
import {
  getGeometrySignatures,
  getVisualSignatureDefines,
  type SignatureContext,
  type SignatureDefines,
} from '@molstar/graphics/repr/signatures';

export const VolumeParams = {
  ...BaseGeometry.Params,
};
export type VolumeParams = typeof VolumeParams;

export type VolumeKey = { volume: Volume; key: number };
export interface VolumeVisual<P extends VolumeParams> extends Visual<VolumeKey, P> {}

function createVolumeInstancesTransform(
  volume: Volume,
  invariantBoundingSphere: Sphere3D,
  cellSize: number,
  batchSize: number,
  transformData?: TransformData,
) {
  const instanceCount = volume.instances.length;
  const transformArray = new Float32Array(instanceCount * 16);
  for (let i = 0; i < instanceCount; ++i) {
    Mat4.toArray(volume.instances[i].transform, transformArray, i * 16);
  }
  return createTransform(transformArray, instanceCount, invariantBoundingSphere, cellSize, batchSize, transformData);
}

function createVolumeRenderObject<G extends Geometry>(
  volume: Volume,
  geometry: G,
  locationIt: LocationIterator,
  theme: Theme,
  props: PD.Values<Geometry.Params<G>>,
  materialId: number,
  utils: GeometryUtils<G>,
) {
  // the builder's, which may differ from the geometry kind's
  const { createValues, createRenderableState } = utils;
  const transform = locationIt.nonInstanceable
    ? createIdentityTransform()
    : createVolumeInstancesTransform(volume, geometry.boundingSphere, props.cellSize, props.batchSize);
  const values = createValues(geometry, transform, locationIt, theme, props);
  const state = createRenderableState(props);
  return createRenderObject(geometry.kind, values, state, materialId);
}

interface VolumeVisualBuilder<P extends VolumeParams, G extends Geometry> {
  /** define values the visual decides (e.g. varying groups), for its signatures, see `getGeometrySignatures` */
  signatureDefines?: (props: PD.Values<P>, graphics?: GraphicsContext) => SignatureDefines;
  /** true: its geometries are always drawn from the vertex arena (`ArenaSurface`, WebGPU): `dIsoArena` set */
  arena?: true;
  defaultProps: PD.Values<P>;
  createGeometry(
    ctx: VisualContext,
    volume: Volume,
    key: number,
    theme: Theme,
    props: PD.Values<P>,
    geometry?: G,
  ): Promise<G> | G;
  createLocationIterator(volume: Volume, key: number, geometry: G, props: PD.Values<P>): LocationIterator;
  /** the props as they are of `key`, where they depend on the other keys' objects; the props themselves without */
  getKeyProps?: (props: PD.Values<P>, volume: Volume, key: number) => PD.Values<P>;
  /** the theme the object is colored and sized by, where it is drawn beside what it stands for; the theme itself without */
  getDrawnTheme?: (theme: Theme, volume: Volume, key: number, props: PD.Values<P>) => Theme;
  getLoci(pickingId: PickingId, volume: Volume, key: number, props: PD.Values<P>, id: number, geometry: G): Loci;
  eachLocation(
    loci: Loci,
    volume: Volume,
    key: number,
    props: PD.Values<P>,
    apply: (interval: Interval) => boolean,
    geometry: G,
  ): boolean;
  setUpdateState(
    state: VisualUpdateState,
    newVolume: Volume,
    currentVolume: Volume,
    newProps: PD.Values<P>,
    currentProps: PD.Values<P>,
    newTheme: Theme,
    currentTheme: Theme,
  ): void;
  /**
   * Writes what `setUpdateState` asked by `updateGeometry` into the geometry's cells, its colours, locations and marks
   * kept; false where it cannot, the geometry then made again
   */
  updateGeometry?: (volume: Volume, key: number, theme: Theme, props: PD.Values<P>, geometry: G) => boolean;
  /** the group picked is kept under instance granularity: the pick answers its cell, the marking the instance's */
  picksGroupOfInstance?: true;
  /**
   * The count of marked entries kept (`markedCount`, `marking.md §1`): a mark and its clearing read the entries they
   * change alone, never a marker a cell
   */
  keepsMarkedCount?: true;
  initUpdateState?: (state: VisualUpdateState, volume: Volume, newProps: PD.Values<P>, newTheme: Theme) => void;
  mustRecreate?: (volumeKey: VolumeKey, props: PD.Values<P>) => boolean;
  /**
   * Releases what `geometry` holds; idempotent, as a geometry made (or made again) while the visual was destroyed is
   * disposed on arrival
   */
  dispose?: (geometry: G) => void;
  /**
   * The rest of a geometry made as a placeholder, done in the background: whether its cells were written anew (not where
   * it is let go or made again meanwhile), the values of its render object then are. Undefined where there is none
   */
  whenComplete?: (geometry: G) => Promise<boolean> | undefined;
}

interface VolumeVisualGeometryBuilder<P extends VolumeParams, G extends Geometry> extends VolumeVisualBuilder<P, G> {
  geometryUtils: GeometryUtils<G>;
}

export function VolumeVisual<G extends Geometry, P extends VolumeParams & Geometry.Params<G>>(
  builder: VolumeVisualGeometryBuilder<P, G>,
  materialId: number,
): VolumeVisual<P> {
  const {
    defaultProps,
    createGeometry,
    createLocationIterator,
    getDrawnTheme,
    getKeyProps,
    getLoci,
    eachLocation,
    setUpdateState,
    initUpdateState,
    mustRecreate,
    dispose,
  } = builder;
  const { updateValues, updateBoundingSphere, updateRenderableState, createPositionIterator } = builder.geometryUtils;
  const updateState = VisualUpdateState.create();
  const foreignResources = Visual.foreignResourcesCheck();
  let newGraphics: GraphicsContext | undefined;
  /** the context `geometry` was made with: a new render object over geometry of another context is not known clean */
  let geometryGraphics: GraphicsContext | undefined;

  let renderObject: GraphicsRenderObject<G['kind']> | undefined;

  let newProps: PD.Values<P>;
  let newTheme: Theme;
  let newVolume: Volume;
  let newKey: number;

  let currentProps: PD.Values<P> = Object.assign({}, defaultProps);
  let currentTheme: Theme = Theme.createEmpty();
  let currentVolume: Volume;
  let currentKey: number;

  let geometry: G;
  let geometryVersion = -1;
  /** a geometry made after it (an update pending then) is disposed, not taken */
  let destroyed = false;
  let locationIt: LocationIterator;
  let positionIt: LocationIterator;
  /** the bounds of the geometry the instance grid is by (a geometry made again may be the same object) */
  const gridBoundingSphere = Sphere3D();

  function prepareUpdate(
    theme: Theme,
    props: Partial<PD.Values<P>>,
    volume: Volume,
    key: number,
    graphics?: GraphicsContext,
  ) {
    if (!volume && !currentVolume) {
      throw new Error('missing volume');
    }

    newProps = Object.assign({}, currentProps, props);
    if (getKeyProps) newProps = getKeyProps(newProps, volume, key);
    newTheme = theme;
    newVolume = volume;
    newKey = key;

    VisualUpdateState.reset(updateState);
    newGraphics = graphics;

    if (!renderObject) {
      updateState.createNew = true;
    } else if (
      Grid.areEquivalent(newVolume.grid, currentVolume.grid) &&
      !Volume.areInstanceTransformsEqual(newVolume, currentVolume)
    ) {
      updateState.updateTransform = true;
    } else if (!Volume.areEquivalent(newVolume, currentVolume) || newKey !== currentKey) {
      updateState.createNew = true;
    }

    if (updateState.createNew) {
      initUpdateState?.(updateState, newVolume, newProps, newTheme);
      updateState.createGeometry = true;
      return;
    }

    setUpdateState(updateState, newVolume, currentVolume, newProps, currentProps, newTheme, currentTheme);

    // after a backend switch or restore: textures and buffers of the previous context are rendered or computed again,
    // geometry relying on what the new context lacks (`GeometryUtils.isCompatible`) is created again, for the new context
    if (graphics && renderObject && foreignResources.hasForeign(renderObject, graphics))
      updateState.createGeometry = true;
    if (graphics && geometry && builder.geometryUtils.isCompatible?.(geometry, graphics) === false) {
      updateState.createGeometry = true;
    }

    if (!ColorTheme.areEqual(newTheme.color, currentTheme.color)) {
      updateState.updateColor = true;
    }

    // they order the items, which what is computed per vertex follows
    const levels = (p: Partial<PD.Values<P>>) => (p as { lodPixelSize?: unknown }).lodPixelSize;
    if (levels(newProps) !== levels(currentProps)) {
      updateState.updateColor = true;
      updateState.updateSize = true;
    }

    if (!SizeTheme.areEqual(newTheme.size, currentTheme.size)) {
      updateState.updateSize = true;
    }

    if (locationIt.nonInstanceable) {
      if (newProps.instanceGranularity !== currentProps.instanceGranularity) {
        updateState.updateTransform = true;
      }
    } else {
      if (
        newProps.instanceGranularity !== currentProps.instanceGranularity ||
        newProps.cellSize !== currentProps.cellSize ||
        newProps.batchSize !== currentProps.batchSize
      ) {
        updateState.updateTransform = true;
      }

      if (updateState.updateTransform) {
        updateState.updateMatrix = true;
      }
    }

    if (updateState.updateSize && !('uSize' in renderObject!.values)) {
      updateState.createGeometry = true;
    }

    if (updateState.createGeometry) {
      updateState.updateColor = true;
      updateState.updateSize = true;
      updateState.updateLocation = true;
    }
  }

  function update(newGeometry?: G) {
    const drawnTheme = getDrawnTheme?.(newTheme, newVolume, newKey, newProps) ?? newTheme;
    if (updateState.createNew) {
      if (newGeometry) {
        locationIt = createLocationIterator(newVolume, newKey, newGeometry, newProps);
        renderObject = createVolumeRenderObject(
          newVolume,
          newGeometry,
          locationIt,
          drawnTheme,
          newProps,
          materialId,
          builder.geometryUtils,
        );
        // its markers new, none marked
        if (builder.keepsMarkedCount) Object.assign(renderObject.values, { markedCount: ValueCell.create(0) });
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

      if (
        updateState.updateColor ||
        updateState.updateSize ||
        updateState.updateTransform ||
        updateState.updateLocation
      ) {
        // console.log('update locationIterator');
        locationIt = createLocationIterator(newVolume, newKey, newGeometry || geometry, newProps);
      }

      if (updateState.updateTransform || updateState.updateLocation) {
        // console.log('update transform');
        const { instanceCount, groupCount } = locationIt;
        if (resolveInstanceGranularity(newProps.instanceGranularity, groupCount, instanceCount)) {
          createMarkers(instanceCount, 'instance', renderObject.values);
        } else {
          createMarkers(instanceCount * groupCount, 'groupInstance', renderObject.values);
        }
        const { markedCount } = renderObject.values as { markedCount?: ValueCell<number> };
        if (markedCount) ValueCell.updateIfChanged(markedCount, 0);
      }

      if (updateState.updateMatrix) {
        // console.log('update matrix');
        createVolumeInstancesTransform(
          newVolume,
          (newGeometry || geometry).boundingSphere,
          newProps.cellSize,
          newProps.batchSize,
          renderObject.values,
        );
      } else if (newGeometry && !locationIt.nonInstanceable) {
        // the instance grid by the bounds of the geometry made again (an iso value's): culls and levels are by it
        const { boundingSphere } = newGeometry;
        if (!Sphere3D.equals(boundingSphere, gridBoundingSphere)) {
          updateTransformData(renderObject.values, boundingSphere, newProps.cellSize, newProps.batchSize);
          // to trigger `uLod` update in `renderable.cull`
          const { lodLevels } = renderObject.values as { lodLevels?: ValueCell<unknown> };
          if (lodLevels) ValueCell.update(lodLevels, lodLevels.ref.value);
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

      if (updateState.updateTransform || updateState.createGeometry || updateState.updateGeometry) {
        updateBoundingSphere(renderObject.values, newGeometry || geometry);
        positionIt = createPositionIterator(newGeometry || geometry, renderObject.values);
      }

      // not all geometries have size data, so check here
      const isSized = updateState.updateSize && 'uSize' in renderObject.values;
      const isOneSize = drawnTheme.size.granularity === 'uniform';
      if (isSized && isOneSize) {
        createSizes(locationIt, positionIt, drawnTheme.size, renderObject.values as SizeValues);
      }

      // before the sizes by item and the colors: it may order the items (`lodLevels`), which they follow; and after the
      // sizes, which the levels are by
      updateValues(renderObject.values, newProps);
      if (isSized && !isOneSize) {
        // console.log('update size');
        createSizes(locationIt, positionIt, drawnTheme.size, renderObject.values as SizeValues);
        updateValues(renderObject.values, newProps);
      }

      if (updateState.updateColor) {
        // console.log('update color');
        createColors(locationIt, positionIt, drawnTheme.color, renderObject.values);
      }

      updateRenderableState(renderObject.state, newProps);
    }

    currentProps = newProps;
    currentTheme = newTheme;
    currentVolume = newVolume;
    currentKey = newKey;
    if (newGeometry) {
      Sphere3D.copy(gridBoundingSphere, newGeometry.boundingSphere);
      geometry = newGeometry;
      geometryGraphics = newGraphics;
      geometryVersion += 1;
    }
  }

  /** the render object follows `geometry` once that is complete (`whenComplete`), frames drawn meanwhile */
  function updateWhenComplete(ctx: VisualContext) {
    const complete = builder.whenComplete?.(geometry);
    if (!complete || !ctx.graphics) return;
    const updated = complete.then((isChanged) => {
      if (!isChanged || destroyed || !renderObject) return;
      updateValues(renderObject.values, currentProps);
      ctx.changed?.();
    });
    ctx.graphics.resources.pending.track(updated, 'volume geometry', { holdsFrames: false });
  }

  function eachInstance(loci: Loci, volume: Volume, key: number, apply: (interval: Interval) => boolean) {
    let changed = false;
    if (Volume.Cell.isLoci(loci)) {
      if (Volume.Cell.isLociEmpty(loci)) return false;
      if (!Volume.areEquivalent(loci.volume, volume)) return false;
      for (const { instances } of loci.elements) {
        OrderedSet.forEach(instances, (j) => {
          if (apply(Interval.ofSingleton(j))) changed = true;
        });
      }
    } else if (Volume.Segment.isLoci(loci)) {
      if (Volume.Segment.isLociEmpty(loci)) return false;
      if (!Volume.areEquivalent(loci.volume, volume)) return false;
      for (const { segments, instances } of loci.elements) {
        if (OrderedSet.has(segments, key)) {
          OrderedSet.forEach(instances, (j) => {
            if (apply(Interval.ofSingleton(j))) changed = true;
          });
        }
      }
    } else if (Volume.Isosurface.isLoci(loci)) {
      if (Volume.Isosurface.isLociEmpty(loci)) return false;
      if (Interval.is(loci.instances)) {
        if (apply(loci.instances)) changed = true;
      } else {
        for (let i = 0, il = loci.instances.length; i < il; ++i) {
          if (apply(Interval.ofSingleton(loci.instances[i]))) changed = true;
        }
      }
    } else if (Volume.isLoci(loci)) {
      if (Volume.isLociEmpty(loci)) return false;
      if (Interval.is(loci.instances)) {
        if (apply(loci.instances)) changed = true;
      } else {
        for (let i = 0, il = loci.instances.length; i < il; ++i) {
          if (apply(Interval.ofSingleton(loci.instances[i]))) changed = true;
        }
      }
    }
    return changed;
  }

  /** the markers' entries of `loci`, or the layers' where `byInstance` is theirs (`Visual.isLayerByInstance`) */
  function lociApply(loci: Loci, apply: (interval: Interval) => boolean, byInstance?: boolean) {
    const instanceGranularity =
      byInstance ??
      resolveInstanceGranularity(currentProps.instanceGranularity, locationIt.groupCount, locationIt.instanceCount);
    if (isEveryLoci(loci)) {
      if (instanceGranularity) {
        return apply(Interval.ofBounds(0, locationIt.instanceCount));
      } else {
        return apply(Interval.ofBounds(0, locationIt.groupCount * locationIt.instanceCount));
      }
    } else {
      if (instanceGranularity) {
        return eachInstance(loci, currentVolume, currentKey, apply);
      } else {
        return eachLocation(loci, currentVolume, currentKey, currentProps, apply, geometry);
      }
    }
  }

  const layerLociApply = (loci: Loci, apply: (interval: Interval) => boolean) =>
    lociApply(loci, apply, renderObject ? Visual.isLayerByInstance(renderObject.values) : undefined);

  return {
    get groupCount() {
      return locationIt ? locationIt.count : 0;
    },
    get renderObject() {
      return renderObject;
    },
    get geometryVersion() {
      return geometryVersion;
    },
    async createOrUpdate(ctx: VisualContext, theme: Theme, props: Partial<PD.Values<P>> = {}, volumeKey?: VolumeKey) {
      prepareUpdate(theme, props, volumeKey?.volume || currentVolume, volumeKey?.key ?? currentKey, ctx.graphics);
      if (
        updateState.updateGeometry &&
        !updateState.createGeometry &&
        !builder.updateGeometry?.(newVolume, newKey, newTheme, newProps, geometry)
      ) {
        updateState.createGeometry = true;
        updateState.updateColor = true;
        updateState.updateSize = true;
        updateState.updateLocation = true;
      }
      if (updateState.createGeometry) {
        const newGeometry = createGeometry(ctx, newVolume, newKey, newTheme, newProps, geometry);
        return Visual.withPreparedGeometry(newGeometry, builder.geometryUtils, newTheme, ctx.graphics, (g) => {
          if (destroyed) {
            dispose?.(g);
            return;
          }
          update(g);
          updateWhenComplete(ctx);
        });
      }
      return Visual.withPreparedGeometry(geometry, builder.geometryUtils, newTheme, ctx.graphics, () => {
        if (!destroyed) update();
      });
    },
    getLoci(pickingId: PickingId) {
      if (!renderObject) return EmptyLoci;
      if (
        !builder.picksGroupOfInstance &&
        resolveInstanceGranularity(currentProps.instanceGranularity, locationIt.groupCount, locationIt.instanceCount)
      ) {
        pickingId = { ...pickingId, groupId: PickingId.Null };
      }
      return getLoci(pickingId, currentVolume, currentKey, currentProps, renderObject.id, geometry);
    },
    eachLocation(cb: LocationCallback) {
      locationIt.reset();
      while (locationIt.hasNext) {
        const { location, isSecondary } = locationIt.move();
        cb(location, isSecondary);
      }
    },
    mark(loci: Loci, action: MarkerAction) {
      return Visual.mark(renderObject, loci, action, (loci, apply) => lociApply(loci, apply));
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
    setOverpaint(overpaint: Overpaint) {
      return Visual.setOverpaint(renderObject, overpaint, layerLociApply, true);
    },
    setTransparency(transparency: Transparency) {
      return Visual.setTransparency(renderObject, transparency, layerLociApply, true);
    },
    setEmissive(emissive: Emissive) {
      return Visual.setEmissive(renderObject, emissive, layerLociApply, true);
    },
    setSubstance(substance: Substance) {
      return Visual.setSubstance(renderObject, substance, layerLociApply, true);
    },
    setClipping(clipping: Clipping) {
      return Visual.setClipping(renderObject, clipping, layerLociApply, true);
    },
    setWiggle(wiggle: Wiggle) {
      return Visual.setWiggle(renderObject, wiggle, layerLociApply, true);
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
      if (geometry) dispose?.(geometry);
      if (renderObject) {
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
