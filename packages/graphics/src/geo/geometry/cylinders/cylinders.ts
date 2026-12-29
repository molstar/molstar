/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { getDataWords } from '../center-group.js';
import { ValueCell } from '@molstar/core/util';
import { type Mat4, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { transformPositionArray, type GroupMapping, createGroupMapping } from '../../util.js';
import type { GeometryUtils } from '../geometry.js';
import { createColors } from '../color-data.js';
import { createMarkers } from '../marker-data.js';
import { createSizes, getMaxSize } from '../size-data.js';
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
import { unpackRGBToInt } from '@molstar/core/util/number-packing';
import type { CylindersValues } from '@molstar/graphics/gl/renderable/cylinders';
import { createSiteColorValues, packSiteTypes } from '@molstar/graphics/gl/renderable/site-color';
import { getLodSticksLevelsValue, type LodLevelsValue, LodStickMinPixels } from '../lod-levels.js';
import { getSitesDataArray, type SphereSites } from '../spheres/sphere-sites.js';
import type { RenderableState } from '@molstar/graphics/gl/renderable';
import { getInteriorParam, updateInteriorValues, createInteriorValues } from '../interior.js';
import { getAnimationParam, createAnimationValues, updateAnimationValues } from '../animation.js';

/**
 * Floats per cylinder of `Cylinders.cylinderData` (3 texels of `tCylinder`): start xyz and group, end xyz and radius
 * scale, cap, color mode and the end's group (`Cylinders.secondGroup`), the types of the two ends
 * (`Cylinders.siteTypes`)
 */
export const CylinderStride = 12;

/** Cylinders between quantized centers (`Cylinders.fromSites`) */
export interface CylinderSites {
  /** per cylinder its two centers, a `u32` each, written on the GPU (`DataArray.gpu`) */
  readonly cylinders: DataArray<Int16Array>;
  readonly sites: SphereSites;
  readonly siteCount: number;
  /**
   * the cylinders as `Cylinders.cylinderData`, in the order and from the centers of `cylinders`: made where something
   * reads them on the CPU (colors by position)
   */
  getData(): Float32Array;
}

export interface Cylinders {
  readonly kind: 'cylinders';

  /** Number of cylinders */
  cylinderCount: number;

  /**
   * Per cylinder (`CylinderStride` floats, the only copy; the shaders read it as `tCylinder`): start xyz and group, end
   * xyz and radius scale, cap (1 top, 2 bottom, 3 both) and color mode:
   * - for colorMode between 0 and 1 use colorMode to interpolate
   * - for colorMode == 2 do nothing, i.e., use given theme color
   * - for colorMode == 3 use position on cylinder axis to interpolate
   */
  readonly cylinderData: ValueCell<DataArray<Float32Array>>;

  /**
   * Whether the end of each is of a group of its own (the float after its color mode), a stick between two items: each
   * half of its group's color (`SiteColorSchema`)
   */
  readonly secondGroup: ValueCell<boolean>;
  /**
   * Whether the last float of each is the types of its two ends (`packSiteTypes`): sizes and colors by type
   * (`siteType`), the tables of the quantized spheres they are between, not an entry a group
   */
  readonly siteTypes: ValueCell<boolean>;
  /**
   * The quantized centers they are between (`fromSites`), undefined where they are `cylinderData`'s; for the shaders:
   * the centers by cylinder, the centers by group (placeholders without), origin and scale, whether drawn from them
   */
  readonly sites: CylinderSites | undefined;
  readonly shaderData: {
    readonly cylinders: ValueCell<DataArray<Int16Array>>;
    readonly sites: ValueCell<DataArray<Int16Array>>;
    readonly uSiteOrigin: ValueCell<Vec3>;
    readonly uSiteScale: ValueCell<number>;
    readonly dCylinderSites: ValueCell<boolean>;
  };
  /** The distances they are drawn over, one level, each cylinder by its middle's; empty: at any */
  readonly lodLevels: ValueCell<LodLevelsValue>;

  /** Bounding sphere of the cylinders */
  readonly boundingSphere: Sphere3D;
  /** Maps group ids to cylinder indices times `CylinderStride` (offsets into `cylinderData`'s array) */
  readonly groupMapping: GroupMapping;

  setBoundingSphere(boundingSphere: Sphere3D): void;
  hasBoundingSphere(): boolean;
}

export namespace Cylinders {
  /** From the data of `cylinderCount` cylinders (`CylinderStride` floats each), kept as the geometry's array */
  export function create(cylinderData: Float32Array, cylinderCount: number, cylinders?: Cylinders): Cylinders {
    const data = createDataArray(cylinderCount * 3, 4, Float32Array, cylinderData);
    if (cylinders) {
      cylinders.cylinderCount = cylinderCount;
      ValueCell.update(cylinders.cylinderData, data);
      if (cylinders.sites) setSites(cylinders, undefined);
      return cylinders;
    }
    return fromData(data, cylinderCount);
  }

  /**
   * Between quantized centers (`SphereSites`), 8 bytes a cylinder in place of `CylinderStride` floats: each from its
   * first center's group to its second's (`secondGroup`), sizes and colors by the centers' types (`siteTypes`), as thick
   * as the thinner; WebGPU alone. Their bounding sphere the producer's (`setBoundingSphere`)
   */
  export function fromSites(sites: CylinderSites, cylinders?: Cylinders): Cylinders {
    if (cylinders?.sites === sites) return cylinders;
    cylinders = create(cylinders ? cylinders.cylinderData.ref.value.array : new Float32Array(0), 0, cylinders);
    cylinders.cylinderCount = sites.cylinders.count;
    setSites(cylinders, sites);
    ValueCell.updateIfChanged(cylinders.secondGroup, true);
    ValueCell.updateIfChanged(cylinders.siteTypes, true);
    return cylinders;
  }

  function setSites(cylinders: Cylinders, sites: CylinderSites | undefined) {
    (cylinders as { sites: CylinderSites | undefined }).sites = sites;
    const { shaderData } = cylinders;
    ValueCell.update(shaderData.cylinders, sites ? sites.cylinders : createDataArray(1, 4, Int16Array));
    ValueCell.update(
      shaderData.sites,
      sites ? getSitesDataArray(sites.sites, sites.siteCount) : createDataArray(1, 4, Int16Array),
    );
    if (sites) {
      ValueCell.update(shaderData.uSiteOrigin, Vec3.copy(shaderData.uSiteOrigin.ref.value, sites.sites.origin));
      ValueCell.updateIfChanged(shaderData.uSiteScale, sites.sites.scale);
    }
    ValueCell.updateIfChanged(shaderData.dCylinderSites, !!sites);
  }

  /** The cylinders' floats (`CylinderStride` each): `cylinderData`'s, or made of the sites they are between */
  function getData(cylinders: Cylinders) {
    return cylinders.sites ? cylinders.sites.getData() : cylinders.cylinderData.ref.value.array;
  }

  export function createEmpty(cylinders?: Cylinders): Cylinders {
    return create(cylinders ? cylinders.cylinderData.ref.value.array : new Float32Array(0), 0, cylinders);
  }

  /**
   * `values` read back of the GPU (`readGpuDataArrays`) with their cylinders as floats (`tCylinder`) where they are
   * between quantized centers, for readers on the CPU (the exporters); else as they are
   */
  export function expandSites<V extends object>(values: V): V {
    const v = values as unknown as CylindersValues;
    if (!v.dCylinderSites?.ref.value) return values;
    const { array, count } = v.tCylinderSites.ref.value;
    const ends = new Uint32Array(array.buffer, array.byteOffset, count * 2);
    const { array: sites } = v.tSite.ref.value;
    const origin = v.uSiteOrigin.ref.value;
    const scale = v.uSiteScale.ref.value;
    const size = v.tSize.ref.value.array;
    const byType = v.sizeType.ref.value === 'siteType';
    const sizeOf = (site: number) => {
      const t = (sites[site * 4 + 3] & 0xffff) * 4;
      return byType ? unpackRGBToInt(size[t], size[t + 1], size[t + 2]) : 1;
    };
    const data = new Float32Array(count * CylinderStride);
    const words = new Int32Array(data.buffer);
    for (let i = 0, o = 0; i < count; ++i, o += CylinderStride) {
      for (let k = 0; k < 2; ++k) {
        for (let c = 0; c < 3; ++c) data[o + k * 4 + c] = origin[c] + sites[ends[i * 2 + k] * 4 + c] * scale;
      }
      const [s, e] = [ends[i * 2], ends[i * 2 + 1]];
      words[o + 3] = s;
      data[o + 7] = sizeOf(s) > 0 ? Math.min(1, sizeOf(e) / sizeOf(s)) : 1;
      data[o + 8] = 3;
      data[o + 9] = 2;
      data[o + 10] = e;
      data[o + 11] = packSiteTypes(sites[s * 4 + 3] & 0xffff, sites[e * 4 + 3] & 0xffff);
    }
    return Object.assign(Object.create(values), {
      tCylinder: ValueCell.create({ array: data, count: count * 3 }),
      dCylinderSites: ValueCell.create(false),
    });
  }

  function hashCode(cylinders: Cylinders) {
    return hashFnv32a([cylinders.cylinderCount, cylinders.cylinderData.ref.version]);
  }

  function fromData(data: DataArray<Float32Array>, cylinderCount: number): Cylinders {
    const boundingSphere = Sphere3D();
    let groupMapping: GroupMapping;

    let currentHash = -1;
    let currentGroup = -1;

    const cylinders = {
      kind: 'cylinders' as const,
      cylinderCount,
      cylinderData: ValueCell.create(data),
      secondGroup: ValueCell.create(false),
      siteTypes: ValueCell.create(false),
      sites: undefined as CylinderSites | undefined,
      shaderData: {
        cylinders: ValueCell.create(createDataArray(1, 4, Int16Array)),
        sites: ValueCell.create(createDataArray(1, 4, Int16Array)),
        uSiteOrigin: ValueCell.create(Vec3()),
        uSiteScale: ValueCell.create(1),
        dCylinderSites: ValueCell.create(false),
      },
      lodLevels: ValueCell.create([] as LodLevelsValue),
      get boundingSphere() {
        const newHash = hashCode(cylinders);
        if (newHash !== currentHash) {
          const array = getData(cylinders);
          const count = cylinders.cylinderCount;
          const s = calculateInvariantBoundingSphere(array, count, 1, CylinderStride);
          const e = calculateInvariantBoundingSphere(array.subarray(4), count, 1, CylinderStride);

          Sphere3D.expandBySphere(boundingSphere, s, e);
          currentHash = newHash;
        }
        return boundingSphere;
      },
      get groupMapping() {
        if (cylinders.cylinderData.ref.version !== currentGroup) {
          const array = getData(cylinders);
          groupMapping = createGroupMapping(getDataWords(array), cylinders.cylinderCount, CylinderStride, 3);
          currentGroup = cylinders.cylinderData.ref.version;
        }
        return groupMapping;
      },
      setBoundingSphere(sphere: Sphere3D) {
        Sphere3D.copy(boundingSphere, sphere);
        currentHash = hashCode(cylinders);
      },
      hasBoundingSphere() {
        return currentHash === hashCode(cylinders);
      },
    };
    return cylinders;
  }

  export function transform(cylinders: Cylinders, t: Mat4) {
    const data = cylinders.cylinderData.ref.value;
    transformPositionArray(t, data.array, 0, cylinders.cylinderCount, CylinderStride);
    transformPositionArray(t, data.array, 4, cylinders.cylinderCount, CylinderStride);
    ValueCell.update(cylinders.cylinderData, data);
  }

  //

  export const Params = {
    ...BaseGeometry.Params,
    sizeFactor: PD.Numeric(1, { min: 0, max: 10, step: 0.1 }),
    sizeAspectRatio: PD.Numeric(1, { min: 0, max: 3, step: 0.01 }),
    doubleSided: PD.Boolean(false, BaseGeometry.CustomQualityParamInfo),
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
    solidInterior: PD.Boolean(true, BaseGeometry.ShadingCategory),
    bumpFrequency: PD.Numeric(0, { min: 0, max: 10, step: 0.1 }, BaseGeometry.ShadingCategory),
    bumpAmplitude: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }, BaseGeometry.ShadingCategory),
    interior: getInteriorParam(),
    animation: getAnimationParam(),
    colorMode: PD.Select(
      'default',
      PD.arrayToOptions(['default', 'interpolate'] as const),
      BaseGeometry.ShadingCategory,
    ),
  };
  export type Params = typeof Params;

  /**
   * The member cells that read props too (`createMemberValues`): by the instance granularity, the size factor (the
   * padding)
   */
  const MemberPropKeys = ['uInstanceGranularity', 'markerType', 'tMarker', 'padding', 'lodLevels'];

  /**
   * Of the sticks of a ball & stick, not a param: where they end at the pixel size of levels `lodPixelSize`
   * (`getLodSticksLevelsValue`), `Infinity` for nowhere, and their least width in pixels; without it the levels are the geometry's as its owner sets them
   */
  export type LodSticksProps = { lodSticksUntil?: number; lodPixelSize?: number; stickMinPixels?: number };

  /** The param of the least width of sticks with levels of detail */
  export function getStickMinPixelsParam(info?: PD.Info) {
    return PD.Numeric(
      LodStickMinPixels,
      { min: 0, max: 4, step: 0.5 },
      {
        ...info,
        description:
          'The least width of a stick on screen, in CSS pixels, with levels of detail by `lodPixelSize`: thin ones farther off are drawn wider, to a pixel of the canvas at least. More is more solid and costs more; 0: none.',
      },
    );
  }

  /** The levels of `count` sticks by `props` into `cell`, where they are not those it holds */
  function updateSticksLevels(cell: ValueCell<LodLevelsValue>, count: number, props: PD.Values<Params>) {
    const { lodSticksUntil, lodPixelSize = 0, stickMinPixels = 0 } = props as LodSticksProps;
    if (lodSticksUntil === undefined) return;
    const levels = getLodSticksLevelsValue(count, lodPixelSize, stickMinPixels, lodSticksUntil);
    const current = cell.ref.value;
    if (
      levels.length !== current.length ||
      levels[0]?.[1] !== current[0]?.[1] ||
      levels[0]?.[2] !== current[0]?.[2] ||
      levels.pixelSize !== current.pixelSize ||
      levels.minPixels !== current.minPixels
    ) {
      ValueCell.update(cell, levels);
    }
  }

  export const Utils: GeometryUtils<Cylinders, Params> = {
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

  /** per data vertex (2 per cylinder, see `Geometry.getVertexCount`): the cylinder's start, then its end */
  function createPositionIterator(cylinders: Cylinders, transform: TransformData): LocationIterator {
    const groupCount = cylinders.cylinderCount * 2;
    const instanceCount = transform.instanceCount.ref.value;
    const location = PositionLocation();
    const p = location.position;
    // where asked: of cylinders between centers made for it
    let d: Float32Array | undefined;
    const t = getInstanceTransforms(transform);
    const local = Vec3();
    // the instance's row: the grid stores them in its order (`getInstanceRows`)
    const rows = getInstanceRows(transform);
    const getLocation = (groupIndex: number, instanceIndex: number) => {
      d ??= getData(cylinders);
      const o = (groupIndex >> 1) * CylinderStride + (groupIndex & 1) * 4;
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
    cylinders: Cylinders,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<Params>,
  ): CylindersValues {
    return {
      ...createMemberValues(cylinders, transform, locationIt, theme, props),
      ...createPropValues(props),
      ...createEmptyLayersShared(),
    } as CylindersValues;
  }

  /**
   * The cells of `createValues` from the cylinders, their transform, locations and theme: a merged member's own
   * (the rest its visual's template's, `createPropValues` and the empty layers' shared cells); those reading props
   * too in `MemberPropKeys`
   */
  function createMemberValues(
    cylinders: Cylinders,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<Params>,
  ) {
    const { instanceCount, groupCount } = locationIt;
    const positionIt = createPositionIterator(cylinders, transform);
    updateSticksLevels(cylinders.lodLevels, cylinders.cylinderCount, props);

    const color = createColors(locationIt, positionIt, theme.color);
    const size = createSizes(locationIt, positionIt, theme.size);
    const marker = resolveInstanceGranularity(props.instanceGranularity, groupCount, instanceCount)
      ? createMarkers(instanceCount, 'instance')
      : createMarkers(instanceCount * groupCount, 'groupInstance');

    const counts = {
      drawCount: cylinders.cylinderCount * 2 * 3,
      vertexCount: cylinders.cylinderCount * 2,
      groupCount,
      instanceCount,
    };

    const padding = getMaxSize(size) * props.sizeFactor;
    const invariantBoundingSphere = Sphere3D.clone(cylinders.boundingSphere);
    const boundingSphere = calculateTransformDataBoundingSphere(invariantBoundingSphere, transform);
    return {
      tCylinder: cylinders.cylinderData,
      dSecondGroup: cylinders.secondGroup,
      siteTypes: cylinders.siteTypes,
      tCylinderSites: cylinders.shaderData.cylinders,
      tSite: cylinders.shaderData.sites,
      uSiteOrigin: cylinders.shaderData.uSiteOrigin,
      uSiteScale: cylinders.shaderData.uSiteScale,
      dCylinderSites: cylinders.shaderData.dCylinderSites,
      lodLevels: cylinders.lodLevels,
      ...createSiteColorValues(),
      boundingSphere: ValueCell.create(boundingSphere),
      invariantBoundingSphere: ValueCell.create(invariantBoundingSphere),
      uInvariantBoundingSphere: ValueCell.create(Vec4.ofSphere(invariantBoundingSphere)),
      ...color,
      ...size,
      ...marker,
      ...createEmptyLayersMember(),
      ...transform,

      padding: ValueCell.create(padding),

      ...BaseGeometry.createCountValues(props, counts),
    };
  }

  /** The cells of `createValues` from the props alone: a merged visual's template for its members */
  function createPropValues(props: PD.Values<Params>) {
    return {
      dGeometryType: ValueCell.create('cylinders'),
      ...BaseGeometry.createPropValues(props),
      uSizeFactor: ValueCell.create(props.sizeFactor * props.sizeAspectRatio),
      uDoubleSided: ValueCell.create(props.doubleSided),
      dIgnoreLight: ValueCell.create(props.ignoreLight),
      dCelShaded: ValueCell.create(props.celShaded),
      dXrayShaded: ValueCell.create(
        props.xrayShaded === 'inverted' ? 'inverted' : props.xrayShaded === true ? 'on' : 'off',
      ),
      dTransparentBackfaces: ValueCell.create(props.transparentBackfaces),
      dSolidInterior: ValueCell.create(props.solidInterior),
      dBump: ValueCell.create(BaseGeometry.hasBump(props)),
      uBumpFrequency: ValueCell.create(props.bumpFrequency),
      uBumpAmplitude: ValueCell.create(props.bumpAmplitude),
      dDualColor: ValueCell.create(props.colorMode === 'interpolate'),
      ...createInteriorValues(props.interior),
      ...createAnimationValues(props.animation),
    };
  }

  function createValuesSimple(
    cylinders: Cylinders,
    props: Partial<PD.Values<Params>>,
    colorValue: Color,
    sizeValue: number,
    transform?: TransformData,
  ) {
    const s = BaseGeometry.createSimple(colorValue, sizeValue, transform);
    const p = { ...PD.getDefaultValues(Params), ...props };
    return createValues(cylinders, s.transform, s.locationIterator, s.theme, p);
  }

  function updateValues(values: CylindersValues, props: PD.Values<Params>) {
    BaseGeometry.updateValues(values, props);
    ValueCell.updateIfChanged(values.uSizeFactor, props.sizeFactor * props.sizeAspectRatio);
    ValueCell.updateIfChanged(values.uDoubleSided, props.doubleSided);
    ValueCell.updateIfChanged(values.dIgnoreLight, props.ignoreLight);
    ValueCell.updateIfChanged(values.dCelShaded, props.celShaded);
    ValueCell.updateIfChanged(
      values.dXrayShaded,
      props.xrayShaded === 'inverted' ? 'inverted' : props.xrayShaded === true ? 'on' : 'off',
    );
    ValueCell.updateIfChanged(values.dTransparentBackfaces, props.transparentBackfaces);
    ValueCell.updateIfChanged(values.dSolidInterior, props.solidInterior);
    ValueCell.updateIfChanged(values.dBump, BaseGeometry.hasBump(props));
    ValueCell.updateIfChanged(values.uBumpFrequency, props.bumpFrequency);
    ValueCell.updateIfChanged(values.uBumpAmplitude, props.bumpAmplitude);
    ValueCell.updateIfChanged(values.dDualColor, props.colorMode === 'interpolate');
    updateSticksLevels(values.lodLevels as ValueCell<LodLevelsValue>, values.uVertexCount.ref.value / 2, props);
    updateInteriorValues(values, props.interior);
    updateAnimationValues(values, props.animation);
  }

  function updateBoundingSphere(values: CylindersValues, cylinders: Cylinders) {
    const invariantBoundingSphere = Sphere3D.clone(cylinders.boundingSphere);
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
