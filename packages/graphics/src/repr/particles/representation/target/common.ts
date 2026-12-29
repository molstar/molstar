/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import { type ParticleList, Particle, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ParticleTileView } from '@molstar/model/model/particles/particle-tile-view';
import type { Theme } from '@molstar/graphics/theme/theme';
import { type GraphicsRenderObject, createRenderObject } from '@molstar/graphics/gl/render-object';
import { type Loci as ModelLoci } from '@molstar/model/model/loci';
import type { MarkerAction } from '@molstar/core/util/marker-action';
import { VisualUpdateState } from '../../../util.js';
import { Visual, type VisualContext } from '../../../visual.js';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import { type CartoonTargetProps, setCartoonTargetLevel } from './cartoon.js';
import {
  createIdentityTransform,
  moveTransformData,
  type TransformData,
} from '@molstar/graphics/geo/geometry/transform-data';
import { createSizes, getMaxSize } from '@molstar/graphics/geo/geometry/size-data';
import { createMarkers, type MarkerData } from '@molstar/graphics/geo/geometry/marker-data';
import { Interval, OrderedSet, type SortedArray } from '@molstar/core/data/int';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { calculateTransformDataBoundingSphere } from '@molstar/graphics/gl/renderable/util';
import { isPromiseLike } from '@molstar/core/util/type-helpers';
import type { SizeValues } from '@molstar/graphics/gl/renderable/schema';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { UniformSizeTheme } from '@molstar/graphics/theme/size/uniform';
import { type VolumeTargetProps } from './volume.js';

import { getTargetMaterialId, type ParticleTargetRepresentationProps, type ParticleTargetProps } from './params.js';
import { createTargetParticleTransform, isPosesGeometry, isTargetCulledOnGpu } from './particle-transform.js';
import {
  createTargetGeometry,
  destroyTargetGeometry,
  isElementTarget,
  targetGeometryPropsChanged,
  targetMustRecreate,
  targetSizeFactorChanged,
  targetSizeThemeAffectsGeometry,
} from './geometry.js';
import {
  fitTargetInvariantSphere,
  createElementSizes,
  hasElementSizes,
  createElementTargetSizes,
  createTargetColors,
  getTargetDrawProps,
  getTargetTheme,
  setTargetSiteColor,
  siteColorPropsChanged,
} from './values.js';
import { isTargetColorConstant } from '@molstar/graphics/theme/color/particle-pages';
import { attachColorLevels, type ColorLevelsProps } from './color-levels.js';
import { createTargetLociApply, setTargetLayers, type TargetLayers } from './layers.js';

export {
  ParticleTargetCommonParams,
  ParticleTargetStructureParams,
  ParticleTargetShapeParams,
  ParticleTargetVolumeParams,
  ParticleTargetRepresentationParams,
  type ParticleTargetRepresentationProps,
  type ParticleTargetProps,
  type ParticleTargetPropsProvider,
  createParticleTargetPropsProvider,
  getTargetLodFirst,
} from './params.js';

/** Whether targets drawn by `props` hide what their atoms' densities do: not a cartoon or ball & stick, mostly gaps */
export function isTargetOccluder(props: { readonly structure: { readonly type: string } }) {
  return props.structure.type !== 'cartoon' && props.structure.type !== 'ball-and-stick';
}

/**
 * Whether the occluder grid (the GPU's occlusion primed from the particles' densities, `occluder`) is off: as asked,
 * and of what does not hide by them (`isTargetOccluder`: copies seen through a cartoon would be culled). With clip
 * objects it is on: the grid's rays skip what they cut away (the object's clip objects, `HiZPass.setOccluder`)
 */
export function isTargetOccluderOff(
  props: Pick<ParticleTargetRepresentationProps, 'occluder'> & Parameters<typeof isTargetOccluder>[0],
) {
  return props.occluder === 'off' || !isTargetOccluder(props);
}

/** whether colors or sizes of this granularity are read at positions (per vertex, from a volume): a move changes them */
function isPositional(granularity: string) {
  return granularity === 'vertex' || granularity === 'vertexInstance' || granularity.startsWith('volume');
}

/** The reference data backing a target, used for change detection. */
function targetData(target: ParticleTarget): unknown {
  return ParticleTarget.data(target);
}

/** Whether the target geometry is scaled by the per-particle radius. */
function targetScaleByRadius(target: ParticleTarget, props: ParticleTargetProps): boolean {
  return isElementTarget(target) ? false : !!props.scaleByRadius;
}

/** Whether a volume target is rendered as dots rather than as an isosurface. */
function isVolumeDot(target: ParticleTarget, props: ParticleTargetProps): boolean {
  return target.kind === 'volume' && (props as VolumeTargetProps).type === 'dot';
}

let _dotSizeTheme: SizeTheme<any> | undefined;
function getDotSizeTheme(): SizeTheme<any> {
  if (!_dotSizeTheme) _dotSizeTheme = UniformSizeTheme({} as any, { value: 1 });
  return _dotSizeTheme;
}

// ---- Per-target visual -----------------------------------------------------

/**
 * A single visual for one target (structure or shape), managing one renderObject.
 * Geometry = the reference geometry in its invariant frame.
 * Instances = the particles of this target, given as indices into the unfiltered `ParticleList`.
 */
export interface TargetVisual {
  renderObject: GraphicsRenderObject | undefined;
  geometryVersion: number;
  /** Maps local instance index → global particle index in the unfiltered ParticleList. */
  particleIndices: OrderedSet<number> | undefined;
  createOrUpdate(
    ctx: VisualContext,
    theme: Theme,
    props: ParticleTargetProps,
    particles: ParticleList,
    particleIndices: OrderedSet<number>,
    target: ParticleTarget,
    /** awaited where its geometry is made, before its object is (its copies' transforms): `TargetBatches.turn` */
    turn?: () => Promise<void>,
  ): Promise<void>;
  /** the representation's transform, on top of the particles' */
  setTransform(matrix: Mat4): void;
  mark(loci: ModelLoci, action: MarkerAction): boolean;
  /** the layers given (each all of its own: cleared, then its layers' loci applied), the others kept */
  setLayers(layers: TargetLayers): void;
  /** `retire`: takes its geometry where it is still drawn (`createRetired`), else it is returned at once */
  destroy(retire?: (geometry: Geometry) => void): void;
}

/**
 * Whether `target`'s instances in `b` are those of `a`: both views of one tile set at one frame
 * (`ParticleTileView`), its part of them the same tiles with the same counts. The same particles in the same order,
 * at other indices of the list where the tiles before them changed: what is built of them kept, their indices taken
 */
function isSameTilePart(a: ParticleList, b: ParticleList, target: number) {
  const va = ParticleTileView.of(a);
  const vb = ParticleTileView.of(b);
  return !!va && !!vb && va.set === vb.set && va.frame === vb.frame && ParticleTileView.isSamePart(va, vb, target);
}

export function createTargetVisual(
  targetId: number,
  materialId: number,
  graphics?: GraphicsContext,
  /** takes a geometry replaced by one of another kind, drawn until the list is (`createRetired`) */
  retire: (geometry: Geometry) => void = destroyTargetGeometry,
): TargetVisual {
  const updateState = VisualUpdateState.create();

  let renderObject: GraphicsRenderObject | undefined;
  let geometry: Geometry | undefined;
  let geometryVersion = -1;
  /** how often it was destroyed: an update awaiting its geometry meanwhile returns that */
  let destroys = 0;
  let locationIt: LocationIterator;
  let positionIt: LocationIterator;

  let currentTargetData: unknown;
  let currentTargetKind: ParticleTarget['kind'] | undefined;
  let currentProps: ParticleTargetProps | undefined;
  let currentTheme: Theme | undefined;
  let currentParticles: ParticleList | undefined;
  let currentParticleIndices: OrderedSet<number> | undefined;
  let currentTarget: ParticleTarget | undefined;

  /** the particles' transforms into the render object in place (its matrix kept), and the bounds they give */
  function updateTransform(
    particles: ParticleList,
    particleIndices: OrderedSet<number>,
    target: ParticleTarget,
    props: ParticleTargetProps,
    scaleByRadius: boolean,
    posed = false,
  ) {
    const values = renderObject!.values;
    const gridVersion = values.instanceGrid.ref.version;
    createTargetParticleTransform(
      particles,
      particleIndices,
      geometry!.boundingSphere,
      props.cellSize,
      props.batchSize,
      scaleByRadius,
      values as unknown as TransformData,
      ParticleTarget.getCenter(target),
      isTargetCulledOnGpu(particles, props, graphics, geometry!.kind),
      isPosesGeometry(geometry!.kind),
      posed,
    );
    // from the transforms as drawn, as `Visual.setTransform` does: stale bounds cull a moved list where it was
    const boundingSphere = calculateTransformDataBoundingSphere(
      values.invariantBoundingSphere.ref.value,
      values as unknown as TransformData,
    );
    ValueCell.update(values.boundingSphere, boundingSphere);
    if ('lodLevels' in values && values.instanceGrid.ref.version !== gridVersion) {
      // instanceGrid (and its cellCount) was just rebuilt above; bump the `lodLevels`
      // version to force `renderable.cull` to resize/refresh its per-level multidraw
      // data (`mdbDataList`) instead of reusing stale, potentially undersized arrays -
      // otherwise cells beyond the old cellCount are silently dropped from culling,
      // which can leave the wrong (smaller) LOD level's spheres rendered.
      ValueCell.update(values.lodLevels, values.lodLevels.ref.value);
    }
  }

  /**
   * The instances moved as a whole by `move` (the list moved by it, `Particle.getMove`): the transforms and their grid
   * moved, not built again (`moveTransformData`), so the GPU culling keeps its split of them; the bounds moved. False
   * where the transforms can't be moved (a representation transform around them)
   */
  function moveTransform(move: Mat4) {
    const values = renderObject!.values;
    if (!moveTransformData(values as unknown as TransformData, move)) return false;
    const b = values.boundingSphere.ref.value;
    const moved = Sphere3D.create(Vec3.transformMat4(Vec3(), b.center, move), b.radius * Mat4.getMaxScaleOnAxis(move));
    ValueCell.update(values.boundingSphere, moved);
    return true;
  }

  /** Location iterator: groupCount = 1 (particle-granularity), instanceCount = particle count for this target.
   *  Uses the original (unfiltered) `ParticleList` so that themes receive the correct particle index. */
  function createLocIt(particles: ParticleList, indices: OrderedSet<number>): LocationIterator {
    const loc = Particle.Location(particles, 0);
    // the set's kind resolved once, not per instance (`OrderedSet.getAt`): a theme reads every particle's location
    let getLocation: (groupIndex: number, instanceIndex: number) => Particle.Location;
    if (OrderedSet.isInterval(indices)) {
      const start = Interval.start(indices);
      getLocation = (_groupIndex, instanceIndex) => {
        loc.index = start + instanceIndex;
        return loc;
      };
    } else {
      const array = indices as SortedArray<number>;
      getLocation = (_groupIndex, instanceIndex) => {
        loc.index = array[instanceIndex];
        return loc;
      };
    }
    return LocationIterator(1, OrderedSet.size(indices), 1, getLocation, false);
  }

  /** Create a renderObject from scratch for a geometry + the target's particles. */
  function createRO(
    geom: Geometry,
    particles: ParticleList,
    particleIndices: OrderedSet<number>,
    theme: Theme,
    props: ParticleTargetProps,
    target: ParticleTarget,
    scaleByRadius: boolean,
  ): GraphicsRenderObject {
    const { createValues, createRenderableState } = Geometry.getUtils(geom);
    const instanceCount = OrderedSet.size(particleIndices);
    const transform =
      instanceCount > 0
        ? createTargetParticleTransform(
            particles,
            particleIndices,
            geom.boundingSphere,
            props.cellSize,
            props.batchSize,
            scaleByRadius,
            undefined,
            ParticleTarget.getCenter(target),
            isTargetCulledOnGpu(particles, props, graphics, geom.kind),
            isPosesGeometry(geom.kind),
          )
        : createIdentityTransform();
    locationIt = createLocIt(particles, particleIndices);
    // Sizes of a structure target are per-element, unlike the per-particle colors and picking: an impostors' target's
    // made first, the values with one uniform size, their largest (the bounds' padding as the final one, no bounds
    // computed twice), not the representation's size a particle (31.5 M of a pack) made and overwritten
    const elementSizes =
      isElementTarget(target) && hasElementSizes(geom) ? createElementSizes(target, theme, geom) : undefined;
    let valuesTheme = getTargetTheme(theme, particleIndices);
    if (elementSizes)
      valuesTheme = { ...valuesTheme, size: UniformSizeTheme({} as any, { value: getMaxSize(elementSizes) }) };
    const drawProps = getTargetDrawProps(geom, props);
    const values = createValues(geom, transform, locationIt, valuesTheme, drawProps as any);
    const state = createRenderableState(drawProps as any);
    positionIt = Geometry.getUtils(geom).createPositionIterator(geom, values as any);
    // a color constant over the particles: filled per instance (the values' first one uniform, `getTargetTheme`)
    if (isTargetColorConstant(theme.color, particleIndices)) {
      createTargetColors(locationIt, positionIt, theme, particleIndices, values as any);
    }
    if (elementSizes && 'uSize' in values) {
      const v = values as unknown as { [k: string]: ValueCell<unknown> };
      for (const [k, cell] of Object.entries(elementSizes))
        if (v[k]) ValueCell.update(v[k], (cell as ValueCell<unknown>).ref.value);
      // the padding by the sizes as they are (the same largest: the bounds kept, `calculateTransformDataBoundingSphere`)
      Geometry.getUtils(geom).updateBoundingSphere(values as any, geom as any);
    } else if (isElementTarget(target) && 'uSize' in values) {
      createElementTargetSizes(target, theme, values as unknown as SizeValues);
      // the padding and bounds `createValues` took from the representation's (per-particle) size theme
      Geometry.getUtils(geom).updateBoundingSphere(values as any, geom as any);
    }
    // one center for every kind of a copy (its fade by the copy's distance), the bounds of the instances by it
    fitTargetInvariantSphere(values as any, target);
    setTargetSiteColor(target, geom, props, values, theme.color, locationIt);
    setCartoonTargetLevel(geom, props as unknown as CartoonTargetProps, values);
    return createRenderObject(geom.kind, values, state, getTargetMaterialId(props, materialId));
  }

  async function createOrUpdate(
    ctx: VisualContext,
    representationTheme: Theme,
    inputProps: ParticleTargetProps,
    particles: ParticleList,
    particleIndices: OrderedSet<number>,
    target: ParticleTarget,
    turn?: () => Promise<void>,
  ): Promise<void> {
    VisualUpdateState.reset(updateState);

    // another device since (`ParticleTargetRepresentation.setGraphics`: a fallback from WebGPU): what the last one
    // made is not this one's (its arena, its buffers; a tube where this one draws a mesh), and that device is gone
    if (ctx.graphics && ctx.graphics !== graphics) {
      graphics = ctx.graphics;
      geometry = undefined;
      renderObject = undefined;
    }

    // Marking is per particle, and this visual's location iterator is per particle too
    // (groupCount 1). A structure target's geometry groups are its elements though, so
    // `groupInstance` granularity would index marker data by particle id + element id.
    const props = { ...inputProps, instanceGranularity: true };

    // Dots are sized uniformly and scaled by `sizeFactor`; the representation's per-particle
    // size theme would make every dot as large as the particle it belongs to.
    const theme = isVolumeDot(target, props)
      ? { color: representationTheme.color, size: getDotSizeTheme() }
      : representationTheme;

    const data = targetData(target);
    const targetKindChanged = currentTargetKind !== undefined && target.kind !== currentTargetKind;
    const targetChanged = data !== currentTargetData;
    // `particleIndices` is usually an `Interval`, which is packed into a plain number, so two
    // particle lists with the same target layout (e.g. two frames of a trajectory) compare `===`.
    // The instance data therefore has to be keyed on the `ParticleList` itself as well.
    // the list moved as a whole (a placement's release): its instances moved, not built again, where its particles are
    // the same (the groups computed again give equal index sets)
    const move =
      currentParticles && particles !== currentParticles ? Particle.getMove(currentParticles, particles) : undefined;
    const moved =
      !!move &&
      !!currentParticleIndices &&
      (particleIndices === currentParticleIndices || OrderedSet.areEqual(particleIndices, currentParticleIndices));
    // the same particles posed otherwise (`Particle.withPoses`: a trajectory's frame, a drag): their transforms built
    // again, what their identity gives kept (colors and sizes by particle, as a move keeps them)
    const posed =
      !moved &&
      !!currentParticles &&
      particles !== currentParticles &&
      Particle.isSamePoses(currentParticles, particles) &&
      !!currentParticleIndices &&
      (particleIndices === currentParticleIndices || OrderedSet.areEqual(particleIndices, currentParticleIndices));
    // a view of other tiles where this target's are the same (a tile of other targets loaded or let go): its instances
    // the same particles, only their indices in the list others
    const kept =
      !moved &&
      !posed &&
      !!currentParticles &&
      particles !== currentParticles &&
      !!currentParticleIndices &&
      OrderedSet.size(particleIndices) === OrderedSet.size(currentParticleIndices) &&
      isSameTilePart(currentParticles, particles, targetId);
    const indicesChanged = !moved && !posed && !kept && particleIndices !== currentParticleIndices;
    const particlesChanged = indicesChanged || (!moved && !posed && !kept && particles !== currentParticles);
    const scaleByRadius = targetScaleByRadius(target, props);

    const geometryPropsChanged =
      currentProps && !targetKindChanged ? targetGeometryPropsChanged(target, currentProps, props, graphics) : false;
    const colorThemeChanged = !currentTheme || !ColorTheme.areEqual(theme.color, currentTheme.color);
    const sizeThemeChanged = !currentTheme || !SizeTheme.areEqual(theme.size, currentTheme.size);
    const sizeFactorChanged =
      !!currentProps && !targetKindChanged && targetSizeFactorChanged(target, currentProps, props, graphics);

    if (
      !renderObject ||
      targetKindChanged ||
      targetChanged ||
      (currentProps && targetMustRecreate(target, currentProps, props))
    ) {
      updateState.createNew = true;
    } else {
      updateState.createGeometry =
        targetChanged ||
        geometryPropsChanged ||
        (sizeThemeChanged && targetSizeThemeAffectsGeometry(target, props, graphics));
      updateState.updateMatrix =
        particlesChanged ||
        posed ||
        targetChanged ||
        targetScaleByRadius(target, currentProps!) !== scaleByRadius ||
        // culled by the other: its grid's cells, coarse for the GPU, are what the CPU draws whole (`getTargetCellSize`)
        (currentProps!.gpuCulling !== props.gpuCulling &&
          isTargetCulledOnGpu(particles, currentProps!, graphics, geometry!.kind) !==
            isTargetCulledOnGpu(particles, props, graphics, geometry!.kind));
      // colors/sizes are keyed by instance (via `locationIt`/`positionIt`, built from `particleIndices`),
      // so a changed particle set requires rebuilding them even if the theme itself is unchanged; a moved one only
      // where they read positions
      updateState.updateColor =
        colorThemeChanged ||
        particlesChanged ||
        updateState.createGeometry ||
        ((moved || posed) && isPositional(theme.color.granularity));
      updateState.updateSize =
        sizeThemeChanged ||
        sizeFactorChanged ||
        updateState.createGeometry ||
        (particlesChanged && !isElementTarget(target)) ||
        ((moved || posed) && !isElementTarget(target) && isPositional(theme.size.granularity));
    }

    if (updateState.createNew) {
      updateState.createGeometry = true;
      updateState.updateColor = true;
      updateState.updateSize = true;
      updateState.updateMatrix = true;
    }

    const before = destroys;
    const attached = attachColorLevels(ctx.runtime, target, props as unknown as Partial<ColorLevelsProps>);
    if (attached) {
      await attached;
      if (before !== destroys) return;
    }

    let newGeom: Geometry | undefined;
    if (updateState.createGeometry) {
      const built = createTargetGeometry(ctx, target, theme, props, graphics, geometry);
      newGeom = isPromiseLike(built) ? await built : built;
      if (turn) await turn();
      // destroyed meanwhile: what was made for it too
      if (before !== destroys) {
        if (newGeom) destroyTargetGeometry(newGeom);
        return;
      }
    }

    if (updateState.createNew || newGeom) {
      const g = (newGeom ?? geometry)!;
      // one of another kind in its place (the type changed): its surface in the vertex arena returned
      if (geometry && geometry !== g) retire(geometry);
      geometry = g;
      geometryVersion++;
      renderObject = createRO(g, particles, particleIndices, theme, props, target, scaleByRadius);
    } else if (renderObject) {
      if (indicesChanged) {
        // Markers are per-instance; a new particle set changes the instance count and the
        // meaning of each index. Stale markers make `getMarkersAverage` read out of bounds
        // (NaN `markerAverage`), which silently drops the visual from the marking pass.
        const instanceCount = OrderedSet.size(particleIndices);
        const type = renderObject.values.markerType.ref.value as 'instance' | 'groupInstance';
        createMarkers(instanceCount, type, renderObject.values as unknown as MarkerData);
      }

      if (moved && !updateState.updateMatrix && OrderedSet.size(particleIndices) > 0) {
        if (!moveTransform(move!)) updateTransform(particles, particleIndices, target, props, scaleByRadius);
        positionIt = Geometry.getUtils(geometry!).createPositionIterator(geometry!, renderObject.values as any);
      }
      if (updateState.updateMatrix && OrderedSet.size(particleIndices) > 0) {
        updateTransform(particles, particleIndices, target, props, scaleByRadius, posed);
        positionIt = Geometry.getUtils(geometry!).createPositionIterator(geometry!, renderObject.values as any);
      }

      // kept: the location iterator of the new indices (marking, a later color update), nothing built again
      if (kept) locationIt = createLocIt(particles, particleIndices);

      if (updateState.updateColor) {
        locationIt = createLocIt(particles, particleIndices);
        createTargetColors(locationIt, positionIt, theme, particleIndices, renderObject.values as any);
      }

      if (updateState.updateSize && 'uSize' in renderObject.values) {
        if (isElementTarget(target)) {
          createElementTargetSizes(target, theme, renderObject.values as SizeValues);
          Geometry.getUtils(geometry!).updateBoundingSphere(renderObject.values as any, geometry! as any);
          fitTargetInvariantSphere(renderObject.values as any, target);
        } else {
          locationIt = createLocIt(particles, particleIndices);
          createSizes(locationIt, positionIt, theme.size, renderObject.values as SizeValues);
        }
      }
      const geomUtils = Geometry.getUtils(geometry!);
      const drawProps = getTargetDrawProps(geometry!, props);
      geomUtils.updateValues(renderObject.values as any, drawProps as any);
      geomUtils.updateRenderableState(renderObject.state, drawProps as any);
      // a color update may have made the colors uniform again
      if (!currentProps || siteColorPropsChanged(currentProps, props) || updateState.updateColor) {
        setTargetSiteColor(target, geometry!, props, renderObject.values, theme.color, locationIt);
      }
      // the grid drawn is its quality's: another by a change of that alone (nothing made again, no level ranges)
      setCartoonTargetLevel(geometry!, props as unknown as CartoonTargetProps, renderObject.values);
    }

    currentTargetData = data;
    currentTargetKind = target.kind;
    // the instances' order and markers are the old set's: an equal one moved keeps it
    if (moved) particleIndices = currentParticleIndices!;
    currentProps = { ...props };
    currentTheme = theme;
    currentParticles = particles;
    currentParticleIndices = particleIndices;
    currentTarget = target;
  }

  function setTransform(matrix: Mat4) {
    if (!renderObject || !currentParticles || !currentParticleIndices || !currentTarget || !currentProps) return;
    if (OrderedSet.size(currentParticleIndices) === 0) return;
    const m = renderObject.values.matrix;
    if (Mat4.areEqual(m.ref.value, matrix, 0)) return;
    ValueCell.update(m, Mat4.copy(m.ref.value, matrix));
    // rebuilt from the particles: the grid needs the sphere `createTargetParticleTransform` inflates by the radii
    updateTransform(
      currentParticles,
      currentParticleIndices,
      currentTarget,
      currentProps,
      targetScaleByRadius(currentTarget, currentProps),
    );
  }

  function mark(loci: ModelLoci, action: MarkerAction): boolean {
    if (!renderObject || !currentParticleIndices) return false;
    return Visual.mark(renderObject, loci, action, createTargetLociApply(currentParticleIndices));
  }

  function setLayers(layers: TargetLayers) {
    if (!renderObject || !currentParticleIndices) return;
    setTargetLayers(renderObject, layers, createTargetLociApply(currentParticleIndices));
  }

  function destroy(retire = destroyTargetGeometry) {
    destroys += 1;
    renderObject = undefined;
    if (geometry) retire(geometry);
    geometry = undefined;
    currentTargetData = undefined;
    currentTargetKind = undefined;
    currentProps = undefined;
    currentTheme = undefined;
    currentParticles = undefined;
    currentParticleIndices = undefined;
    currentTarget = undefined;
  }

  return {
    get renderObject() {
      return renderObject;
    },
    get geometryVersion() {
      return geometryVersion;
    },
    get particleIndices() {
      return currentParticleIndices;
    },
    createOrUpdate,
    setTransform,
    mark,
    setLayers,
    destroy,
  };
}
