/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { getDataWords } from '../center-group.js';
import { ValueCell } from '@molstar/core/util';
import { type Mat4, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { transformPositionArray, type GroupMapping, createGroupMapping } from '../../util.js';
import type { GeometryUtils } from '../geometry.js';
import { createColors } from '../color-data.js';
import { createMarkers } from '../marker-data.js';
import { type TransformData, getInstanceRows, getInstanceTransforms } from '../transform-data.js';
import { InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import { LocationIterator, PositionLocation } from '../../util/location-iterator.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  calculateInvariantBoundingSphere,
  calculateTransformDataBoundingSphere,
  createDataArray,
  type DataArray,
} from '@molstar/graphics/gl/renderable/util';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { Color } from '@molstar/core/util/color';
import { BaseGeometry, resolveInstanceGranularity } from '../base.js';
import { createEmptyLayersMember, createEmptyLayersShared } from '../empty-layers.js';
import { hashFnv32a } from '@molstar/core/data/util';
import type { TubesValues } from '@molstar/graphics/gl/renderable/tubes';
import type { RenderableState } from '@molstar/graphics/gl/renderable';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { getInteriorParam, updateInteriorValues, createInteriorValues } from '../interior.js';
import { getAnimationParam, createAnimationValues, updateAnimationValues } from '../animation.js';
import { createSiteColorMemberValues, createSiteColorPropValues } from '@molstar/graphics/gl/renderable/site-color';
import { TubeCountItems, getTubePatterns } from '@molstar/graphics/gl/quad-indices';

/** Floats per control point of `Tubes.pointData` (3 texels of `tTube`) */
export const TubeStride = 12;

/**
 * Tubes drawn from control points: a surface with no vertices of its own, a span of it a point (from halfway to the
 * point before to halfway to the next), a grid of vertex ids the vertex stage makes (a spline through the points, a
 * profile swept along it). A level of detail is a coarser grid of the same ids (`getTubePatterns`), chosen without a
 * build
 */
export interface Tubes {
  readonly kind: 'tubes';

  /** Number of control points */
  pointCount: number;
  /** Whether the first point is the whole tube's octahedron (`tube-octahedron.ts`), its coarsest level */
  octahedron: boolean;
  /**
   * Per point (`TubeStride` floats, the only copy; the shaders read it as `tTube`): its position and group; the
   * direction across the tube halfway from the point before (the frame's normal there) and half the width along it;
   * half the height (across both); the points of its chain before it (up to 2, 2 bits) and after (2 bits), whether
   * its span has a cap at its start (16) and end (32), the profile (`TubeProfile`, from 64) and whether it is held
   * for its neighbors alone (`TubeHidden`); a sheet arrow's factor of the width (0: none; negative: how far the tube
   * goes past the point at its chain's end, else twice the height); the tension of the curve there. A point where the
   * trace goes on straight (`TubeStraightStart`, `TubeStraightEnd`) holds the offset to its point beyond in place of
   * the direction. Consecutive points are a chain's consecutive points
   */
  readonly pointData: ValueCell<DataArray<Float32Array>>;
  /**
   * The levels of detail by the distance (`setLevels`): each all of its points (by a coarser grid, a level's list of
   * draws by its pattern), an instance drawn at one of them; none: drawn at one level (`TubesSchema.itemLevel`)
   */
  readonly lodLevels: ValueCell<LodLevelsValue>;

  /** Bounding sphere of the control points, or the one set (out by the profiles) */
  readonly boundingSphere: Sphere3D;
  /** Maps group ids to point indices times `TubeStride` (offsets into `pointData`'s array) */
  readonly groupMapping: GroupMapping;

  setBoundingSphere(boundingSphere: Sphere3D): void;
  hasBoundingSphere(): boolean;
}

export namespace Tubes {
  /** From the data of `pointCount` control points (`TubeStride` floats each), kept as the geometry's array */
  export function create(pointData: Float32Array, pointCount: number, tubes?: Tubes, octahedron = false): Tubes {
    const data = createDataArray(pointCount * 3, 4, Float32Array, pointData);
    if (tubes) {
      tubes.pointCount = pointCount;
      tubes.octahedron = octahedron;
      if (tubes.lodLevels.ref.value.length > 0) ValueCell.update(tubes.lodLevels, [] as LodLevelsValue);
      ValueCell.update(tubes.pointData, data);
      return tubes;
    }
    return fromData(data, pointCount, octahedron);
  }

  /**
   * The indices of its draw: a point's of the pattern it is counted by (`TubeCountItems`, the coarsest grid's: a
   * merged object's bases and counts stay small); a level drawn is its own pattern's of as many points
   */
  export function getDrawCount(tubes: Tubes) {
    return tubes.pointCount * TubeCountItems.pattern.length;
  }

  /**
   * The levels of detail by the distance: level `j` (of `errors.length + 1`, the finest first) drawn from where a
   * pixel covers `errors[j - 1]` over `tolerance` in Å, fading over `fade` of a boundary's distance before it, its round
   * profiles' width times `scales[j]` (1 without: `getTubeWidthScale`); none with `errors` empty or `tolerance` 0.
   * `octahedronStart` (Å a pixel covers): the tube's octahedron (`octahedron`) one more level from there on, the
   * others ended there, its starts its own (`LodLevelsValue.own`)
   */
  export function setLevels(
    tubes: Tubes,
    errors: readonly number[],
    tolerance: number,
    fade = 0,
    scales?: readonly number[],
    octahedronStart?: number,
  ) {
    const own = octahedronStart !== undefined;
    if ((errors.length === 0 && !own) || !(tolerance > 0)) {
      if (tubes.lodLevels.ref.value.length > 0) ValueCell.update(tubes.lodLevels, [] as LodLevelsValue);
      return tubes;
    }
    const count = getDrawCount(tubes);
    const value: LodLevelsValue[0][] = [];
    const end = octahedronStart ?? Infinity;
    for (let j = 0; j <= errors.length; ++j) {
      value.push([
        j === 0 ? 0 : Math.min(errors[j - 1] / tolerance, end),
        j === errors.length ? end : Math.min(errors[j] / tolerance, end),
        count,
        scales?.[j] ?? 1,
        1,
        0,
      ]);
    }
    if (own) value.push([end, Infinity, count, 1, 1, 0]);
    ValueCell.update(
      tubes.lodLevels,
      Object.assign(value, {
        pixelSize: tolerance,
        ranges: true,
        fade,
        ...(own ? { own } : {}),
      }) as LodLevelsValue,
    );
    return tubes;
  }

  export function createEmpty(tubes?: Tubes): Tubes {
    return create(tubes ? tubes.pointData.ref.value.array : new Float32Array(0), 0, tubes);
  }

  function hashCode(tubes: Tubes) {
    return hashFnv32a([tubes.pointCount, tubes.pointData.ref.version]);
  }

  function fromData(data: DataArray<Float32Array>, pointCount: number, octahedron: boolean): Tubes {
    const boundingSphere = Sphere3D();
    let groupMapping: GroupMapping;

    let currentHash = -1;
    let currentGroup = -1;

    const tubes = {
      kind: 'tubes' as const,
      pointCount,
      octahedron,
      pointData: ValueCell.create(data),
      lodLevels: ValueCell.create([] as LodLevelsValue),
      get boundingSphere() {
        const newHash = hashCode(tubes);
        if (newHash !== currentHash) {
          const { array } = tubes.pointData.ref.value;
          Sphere3D.copy(boundingSphere, calculateInvariantBoundingSphere(array, tubes.pointCount, 1, TubeStride));
          currentHash = newHash;
        }
        return boundingSphere;
      },
      get groupMapping() {
        if (tubes.pointData.ref.version !== currentGroup) {
          const { array } = tubes.pointData.ref.value;
          groupMapping = createGroupMapping(getDataWords(array), tubes.pointCount, TubeStride, 3);
          currentGroup = tubes.pointData.ref.version;
        }
        return groupMapping;
      },
      setBoundingSphere(sphere: Sphere3D) {
        Sphere3D.copy(boundingSphere, sphere);
        currentHash = hashCode(tubes);
      },
      hasBoundingSphere() {
        return currentHash === hashCode(tubes);
      },
    };
    return tubes;
  }

  /** The points moved by `t` (their directions across with it: a rigid motion's); of a tube without an octahedron */
  export function transform(tubes: Tubes, t: Mat4) {
    // its second axis' angle is from a direction that does not turn with the first (`getTubeOctahedronFrame`)
    if (tubes.octahedron) throw new Error('a tube with an octahedron is not transformed');
    const data = tubes.pointData.ref.value;
    transformPositionArray(t, data.array, 0, tubes.pointCount, TubeStride);
    const d = Vec3();
    for (let i = 0; i < tubes.pointCount; ++i) {
      const o = i * TubeStride + 4;
      Vec3.fromArray(d, data.array, o);
      // as long as it was: an offset to a point beyond is no unit vector (`TubeStraightStart`)
      const length = Vec3.magnitude(d);
      Vec3.scale(d, Vec3.transformDirection(d, d, t), length);
      Vec3.toArray(d, data.array, o);
    }
    ValueCell.update(tubes.pointData, data);
  }

  //

  // a surface's, as a mesh's (its sizes are the points' data)
  export const Params = {
    ...BaseGeometry.Params,
    doubleSided: PD.Boolean(false, BaseGeometry.CustomQualityParamInfo),
    flipSided: PD.Boolean(false, BaseGeometry.ShadingCategory),
    flatShaded: PD.Boolean(false, BaseGeometry.ShadingCategory),
    ignoreLight: PD.Boolean(false, BaseGeometry.ShadingCategory),
    celShaded: PD.Boolean(false, BaseGeometry.ShadingCategory),
    xrayShaded: PD.Select<boolean | 'inverted'>(
      false,
      [
        [false, 'Off'],
        [true, 'On'],
        ['inverted', 'Inverted'],
      ],
      BaseGeometry.ShadingCategory,
    ),
    transparentBackfaces: PD.Select(
      'off',
      PD.arrayToOptions(['off', 'on', 'opaque'] as const),
      BaseGeometry.ShadingCategory,
    ),
    solidInterior: PD.Boolean(false, BaseGeometry.ShadingCategory),
    bumpFrequency: PD.Numeric(0, { min: 0, max: 10, step: 0.1 }, BaseGeometry.ShadingCategory),
    bumpAmplitude: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }, BaseGeometry.ShadingCategory),
    interior: getInteriorParam(),
    animation: getAnimationParam(),
  };
  export type Params = typeof Params;

  /** The member cells that read props too (`createMemberValues`): by the instance granularity */
  const MemberPropKeys = ['uInstanceGranularity', 'markerType', 'tMarker'];

  export const Utils: GeometryUtils<Tubes, Params> = {
    Params,
    createEmpty,
    createValues,
    createMemberValues,
    MemberPropKeys,
    createTemplateValues: (props) => ({ ...createPropValues(props), ...createEmptyLayersShared() }),
    createValuesSimple,
    updateValues,
    updateBoundingSphere,
    createRenderableState,
    updateRenderableState,
    createPositionIterator,
  };

  /** per data vertex (a point, see `Geometry.getVertexCount`) */
  function createPositionIterator(tubes: Tubes, transform: TransformData): LocationIterator {
    const groupCount = tubes.pointCount;
    const instanceCount = transform.instanceCount.ref.value;
    const location = PositionLocation();
    const p = location.position;
    const d = tubes.pointData.ref.value.array;
    const t = getInstanceTransforms(transform);
    const local = Vec3();
    // the instance's row: the grid stores them in its order (`getInstanceRows`)
    const rows = getInstanceRows(transform);
    const getLocation = (groupIndex: number, instanceIndex: number) => {
      const o = groupIndex * TubeStride;
      if (instanceIndex < 0) {
        Vec3.fromArray(p, d, o);
      } else {
        InstanceTransforms.getPoint(t, rows ? rows[instanceIndex] : instanceIndex, Vec3.fromArray(local, d, o), p);
      }
      return location;
    };
    return LocationIterator(groupCount, instanceCount, 1, getLocation);
  }

  function createValues(
    tubes: Tubes,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<Params>,
  ): TubesValues {
    return {
      ...createMemberValues(tubes, transform, locationIt, theme, props),
      ...createPropValues(props),
      ...createEmptyLayersShared(),
    } as TubesValues;
  }

  /**
   * The cells of `createValues` from the tubes, their transform, locations and theme: a merged member's own (the
   * rest its visual's template's, `createPropValues` and the empty layers' shared cells); those reading props too in
   * `MemberPropKeys`
   */
  function createMemberValues(
    tubes: Tubes,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<Params>,
  ) {
    const { instanceCount, groupCount } = locationIt;
    const positionIt = createPositionIterator(tubes, transform);

    const color = createColors(locationIt, positionIt, theme.color);
    const marker = resolveInstanceGranularity(props.instanceGranularity, groupCount, instanceCount)
      ? createMarkers(instanceCount, 'instance')
      : createMarkers(instanceCount * groupCount, 'groupInstance');

    const counts = {
      drawCount: getDrawCount(tubes),
      vertexCount: tubes.pointCount,
      groupCount,
      instanceCount,
    };

    const invariantBoundingSphere = Sphere3D.clone(tubes.boundingSphere);
    const boundingSphere = calculateTransformDataBoundingSphere(invariantBoundingSphere, transform);
    return {
      tTube: tubes.pointData,
      boundingSphere: ValueCell.create(boundingSphere),
      invariantBoundingSphere: ValueCell.create(invariantBoundingSphere),
      uInvariantBoundingSphere: ValueCell.create(Vec4.ofSphere(invariantBoundingSphere)),
      ...color,
      ...marker,
      ...createEmptyLayersMember(),
      // set by a particle target (`setTargetSiteColor`)
      ...createSiteColorMemberValues(),
      ...transform,

      itemPatterns: ValueCell.create(getTubePatterns(tubes.octahedron)),
      itemLevel: ValueCell.create(0),
      lodLevels: tubes.lodLevels,

      ...BaseGeometry.createCountValues(props, counts),
    };
  }

  /** The cells of `createValues` from the props alone: a merged visual's template for its members */
  function createPropValues(props: PD.Values<Params>) {
    return {
      dGeometryType: ValueCell.create('tubes'),
      ...BaseGeometry.createPropValues(props),
      uDoubleSided: ValueCell.create(props.doubleSided),
      dIgnoreLight: ValueCell.create(props.ignoreLight),
      dCelShaded: ValueCell.create(props.celShaded),
      dFlatShaded: ValueCell.create(props.flatShaded),
      dFlipSided: ValueCell.create(props.flipSided),
      dXrayShaded: ValueCell.create(
        props.xrayShaded === 'inverted' ? 'inverted' : props.xrayShaded === true ? 'on' : 'off',
      ),
      dTransparentBackfaces: ValueCell.create(props.transparentBackfaces),
      dSolidInterior: ValueCell.create(props.solidInterior),
      dBump: ValueCell.create(BaseGeometry.hasBump(props)),
      uBumpFrequency: ValueCell.create(props.bumpFrequency),
      uBumpAmplitude: ValueCell.create(props.bumpAmplitude),
      ...createInteriorValues(props.interior),
      ...createAnimationValues(props.animation),
      ...createSiteColorPropValues(),
    };
  }

  function createValuesSimple(
    tubes: Tubes,
    props: Partial<PD.Values<Params>>,
    colorValue: Color,
    sizeValue: number,
    transform?: TransformData,
  ) {
    const s = BaseGeometry.createSimple(colorValue, sizeValue, transform);
    const p = { ...PD.getDefaultValues(Params), ...props };
    return createValues(tubes, s.transform, s.locationIterator, s.theme, p);
  }

  function updateValues(values: TubesValues, props: PD.Values<Params>) {
    BaseGeometry.updateValues(values, props);
    ValueCell.updateIfChanged(values.uDoubleSided, props.doubleSided);
    ValueCell.updateIfChanged(values.dIgnoreLight, props.ignoreLight);
    ValueCell.updateIfChanged(values.dCelShaded, props.celShaded);
    ValueCell.updateIfChanged(values.dFlatShaded, props.flatShaded);
    ValueCell.updateIfChanged(values.dFlipSided, props.flipSided);
    ValueCell.updateIfChanged(
      values.dXrayShaded,
      props.xrayShaded === 'inverted' ? 'inverted' : props.xrayShaded === true ? 'on' : 'off',
    );
    ValueCell.updateIfChanged(values.dTransparentBackfaces, props.transparentBackfaces);
    ValueCell.updateIfChanged(values.dSolidInterior, props.solidInterior);
    ValueCell.updateIfChanged(values.dBump, BaseGeometry.hasBump(props));
    ValueCell.updateIfChanged(values.uBumpFrequency, props.bumpFrequency);
    ValueCell.updateIfChanged(values.uBumpAmplitude, props.bumpAmplitude);
    updateInteriorValues(values, props.interior);
    updateAnimationValues(values, props.animation);
  }

  function updateBoundingSphere(values: TubesValues, tubes: Tubes) {
    const invariantBoundingSphere = Sphere3D.clone(tubes.boundingSphere);
    const boundingSphere = calculateTransformDataBoundingSphere(invariantBoundingSphere, values);

    if (!Sphere3D.equals(boundingSphere, values.boundingSphere.ref.value)) {
      ValueCell.update(values.boundingSphere, boundingSphere);
    }
    if (!Sphere3D.equals(invariantBoundingSphere, values.invariantBoundingSphere.ref.value)) {
      ValueCell.update(values.invariantBoundingSphere, invariantBoundingSphere);
      ValueCell.update(
        values.uInvariantBoundingSphere,
        Vec4.fromSphere(values.uInvariantBoundingSphere.ref.value, invariantBoundingSphere),
      );
    }
  }

  function createRenderableState(props: PD.Values<Params>): RenderableState {
    const state = BaseGeometry.createRenderableState(props);
    updateRenderableState(state, props);
    return state;
  }

  function updateRenderableState(state: RenderableState, props: PD.Values<Params>) {
    BaseGeometry.updateRenderableState(state, props);
    state.opaque = state.opaque && !props.xrayShaded;
    state.writeDepth = state.opaque;
  }
}
