/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { hashFnv32a } from '@molstar/core/data/util';
import { LocationIterator } from '../../util/location-iterator.js';
import type { RenderableState } from '@molstar/graphics/gl/renderable';
import {
  calculateTransformBoundingSphere,
  createTextureImage,
  type TextureImage,
} from '@molstar/graphics/gl/renderable/util';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec2, Vec4, Vec3, Quat, Mat4 } from '@molstar/core/math/linear-algebra';
import type { Theme } from '@molstar/graphics/theme/theme';
import { ValueCell } from '@molstar/core/util';
import type { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BaseGeometry, resolveInstanceGranularity } from '../base.js';
import { createColors } from '../color-data.js';
import type { GeometryUtils } from '../geometry.js';
import { createMarkers } from '../marker-data.js';
import { createEmptyOverpaint } from '../overpaint-data.js';
import type { TransformData } from '../transform-data.js';
import { createEmptyTransparency } from '../transparency-data.js';
import type { ImageValues } from '@molstar/graphics/gl/renderable/image';
import { fillSerial } from '@molstar/core/util/array';
import { createEmptyClipping } from '../clipping-data.js';
import { NullLocation } from '@molstar/model/model/location';
import { QuadPositions } from '@molstar/graphics/gl/compute/util';
import { createEmptySubstance } from '../substance-data.js';
import { createEmptyEmissive } from '../emissive-data.js';
import { createEmptyWiggle } from '../wiggle-data.js';
import { createNullTexture, type Texture } from '@molstar/graphics/gl/texture';

const QuadIndices = new Uint32Array([0, 1, 2, 1, 3, 2]);

const QuadUvs = new Float32Array([0, 1, 0, 0, 1, 1, 1, 0]);

export const InterpolationTypes = {
  nearest: 'Nearest',
  catmulrom: 'Catmulrom (Cubic)',
  mitchell: 'Mitchell (Cubic)',
  bspline: 'B-Spline (Cubic)',
};
export type InterpolationTypes = keyof typeof InterpolationTypes;
export const InterpolationTypeNames = Object.keys(InterpolationTypes) as InterpolationTypes[];

/**
 * The most group instances an image's layers (overpaint and its kin) go by: 4 bytes each, 64 MB a layer (a 256³ grid's
 * slice by cell); past it by instance, while the markers (a byte each) still go by group
 */
export const MaxLayerEntries = 1 << 24;

function isLayerByInstance(instanceGranularity: boolean, groupCount: number, instanceCount: number) {
  return instanceGranularity || groupCount * instanceCount > MaxLayerEntries;
}

export { Image };

interface Image {
  readonly kind: 'image';

  readonly imageTexture: ValueCell<TextureImage<Uint8Array>>;
  readonly imageTextureDim: ValueCell<Vec2>;
  readonly cornerBuffer: ValueCell<Float32Array>;
  readonly groupTexture: ValueCell<TextureImage<Uint8Array>>;
  readonly valueTexture: ValueCell<TextureImage<Float32Array>>;

  readonly trimType: ValueCell<number>;
  readonly trimCenter: ValueCell<Vec3>;
  readonly trimRotation: ValueCell<Quat>;
  readonly trimScale: ValueCell<Vec3>;
  readonly trimTransform: ValueCell<Mat4>;

  readonly isoLevel: ValueCell<number>;

  /** What is drawn: the textures above, or a plane through a volume's grid texture (`Image.setVolumeSource`) */
  readonly source: ValueCell<Image.Source>;
  readonly uvBuffer: ValueCell<Float32Array>;
  readonly gridPositionBuffer: ValueCell<Float32Array>;
  readonly gridTexture: ValueCell<Texture>;
  readonly gridDim: ValueCell<Vec3>;
  readonly gridStrides: ValueCell<Vec3>;
  readonly gridStepU: ValueCell<Vec3>;
  readonly gridStepV: ValueCell<Vec3>;
  readonly slabCount: ValueCell<number>;
  readonly slabStep: ValueCell<Vec3>;
  readonly slabAtCell: ValueCell<boolean>;
  /** 0 the mean, 1 the greatest, 2 the least */
  readonly slabAggregation: ValueCell<number>;

  /**
   * Whether every fragment drawn is as opaque as the object: no texel drawn has an alpha below 1, or an iso level cuts
   * the image (its fragments then take the object's alpha). Said by what makes the image, never read from its texels (`geometry.md §2`)
   */
  readonly opaque: ValueCell<boolean>;

  /** Bounding sphere of the image */
  readonly boundingSphere: Sphere3D;

  setBoundingSphere(boundingSphere: Sphere3D): void;
  hasBoundingSphere(): boolean;

  readonly meta: { [k: string]: unknown };
}

namespace Image {
  export type Source = 'texels' | 'volume';

  /**
   * A plane through a volume's grid texture: the quad's corners, their places in the grid and in the lattice of the
   * in-plane reads; a fragment draws the cell of the nearest grid point, its value read there, and nothing outside the
   * box of the cells (`[-0.5, n - 0.5)` along each axis)
   */
  export type VolumeSource = {
    readonly texture: Texture;
    readonly dimensions: Vec3;
    /** the grid point's index into the data: `x * sx + y * sy + z * sz` */
    readonly strides: Vec3;
    /** four, as the texels' quad: x and y in the plane */
    readonly corners: Float32Array;
    readonly gridPositions: Float32Array;
    readonly uvs: Float32Array;
    readonly stepU: Vec3;
    readonly stepV: Vec3;
    /** the values of a slab around the plane taken together (`getSlab`): 0 samples without one */
    readonly slab: {
      readonly count: number;
      readonly step: Vec3;
      readonly atCell: boolean;
      readonly aggregation: 'mean' | 'max' | 'min';
    };
  };

  /**
   * Shows `source` in place of the texels, or moves the plane: the cells of the source and its level written, nothing
   * else made again. The texture stays its owner's
   */
  export function setVolumeSource(image: Image, source: VolumeSource, isoLevel: number, trim: Trim) {
    ValueCell.updateIfChanged(image.source, 'volume');
    ValueCell.update(image.cornerBuffer, source.corners);
    ValueCell.update(image.gridPositionBuffer, source.gridPositions);
    ValueCell.update(image.uvBuffer, source.uvs);
    ValueCell.updateIfChanged(image.gridTexture, source.texture);
    if (!Vec3.exactEquals(image.gridDim.ref.value, source.dimensions)) {
      ValueCell.update(image.gridDim, Vec3.copy(image.gridDim.ref.value, source.dimensions));
    }
    if (!Vec3.exactEquals(image.gridStrides.ref.value, source.strides)) {
      ValueCell.update(image.gridStrides, Vec3.copy(image.gridStrides.ref.value, source.strides));
    }
    ValueCell.update(image.gridStepU, Vec3.copy(image.gridStepU.ref.value, source.stepU));
    ValueCell.update(image.gridStepV, Vec3.copy(image.gridStepV.ref.value, source.stepV));
    const { slab } = source;
    ValueCell.updateIfChanged(image.slabCount, slab.count);
    if (!Vec3.exactEquals(image.slabStep.ref.value, slab.step)) {
      ValueCell.update(image.slabStep, Vec3.copy(image.slabStep.ref.value, slab.step));
    }
    ValueCell.updateIfChanged(image.slabAtCell, slab.atCell);
    ValueCell.updateIfChanged(image.slabAggregation, SlabAggregationIndex[slab.aggregation]);
    setTrim(image, trim);
    ValueCell.updateIfChanged(image.isoLevel, isoLevel);
    ValueCell.updateIfChanged(image.opaque, true);
    return image;
  }

  const SlabAggregationIndex = { mean: 0, max: 1, min: 2 };

  export type Trim = {
    type: 0 | 1 | 2 | 3 | 4 | 5;
    center: Vec3;
    rotation: Quat;
    scale: Vec3;
    transform: Mat4;
  };

  export function createEmptyTrim(): Trim {
    return { type: 0, center: Vec3(), rotation: Quat(), scale: Vec3(), transform: Mat4() };
  }

  export function create(
    imageTexture: TextureImage<Uint8Array>,
    corners: Float32Array,
    groupTexture: TextureImage<Uint8Array>,
    valueTexture: TextureImage<Float32Array>,
    trim: Trim,
    isoLevel: number,
    image?: Image,
    /** `Image.opaque`: at alpha 1 drawn by the opaque pass alone */
    opaque = false,
  ): Image {
    return image
      ? update(imageTexture, corners, groupTexture, valueTexture, trim, isoLevel, opaque, image)
      : fromData(imageTexture, corners, groupTexture, valueTexture, trim, isoLevel, opaque);
  }

  function hashCode(image: Image) {
    return hashFnv32a([image.cornerBuffer.ref.version]);
  }

  function fromData(
    imageTexture: TextureImage<Uint8Array>,
    corners: Float32Array,
    groupTexture: TextureImage<Uint8Array>,
    valueTexture: TextureImage<Float32Array>,
    trim: Trim,
    isoLevel: number,
    opaque: boolean,
  ): Image {
    const boundingSphere = Sphere3D();
    let currentHash = -1;

    const width = imageTexture.width;
    const height = imageTexture.height;

    const image = {
      kind: 'image' as const,
      imageTexture: ValueCell.create(imageTexture),
      imageTextureDim: ValueCell.create(Vec2.create(width, height)),
      cornerBuffer: ValueCell.create(corners),
      groupTexture: ValueCell.create(groupTexture),
      valueTexture: ValueCell.create(valueTexture),
      trimType: ValueCell.create(trim.type),
      trimCenter: ValueCell.create(trim.center),
      trimRotation: ValueCell.create(trim.rotation),
      trimScale: ValueCell.create(trim.scale),
      trimTransform: ValueCell.create(trim.transform),
      isoLevel: ValueCell.create(isoLevel),
      source: ValueCell.create<Source>('texels'),
      uvBuffer: ValueCell.create(QuadUvs),
      gridPositionBuffer: ValueCell.create(new Float32Array(4 * 3)),
      gridTexture: ValueCell.create(NullGridTexture),
      gridDim: ValueCell.create(Vec3.create(1, 1, 1)),
      gridStrides: ValueCell.create(Vec3()),
      gridStepU: ValueCell.create(Vec3()),
      gridStepV: ValueCell.create(Vec3()),
      slabCount: ValueCell.create(0),
      slabStep: ValueCell.create(Vec3()),
      slabAtCell: ValueCell.create(false),
      slabAggregation: ValueCell.create(0),
      opaque: ValueCell.create(opaque),
      get boundingSphere() {
        const newHash = hashCode(image);
        if (newHash !== currentHash) {
          const b = getBoundingSphere(image.cornerBuffer.ref.value);
          Sphere3D.copy(boundingSphere, b);
          currentHash = newHash;
        }
        return boundingSphere;
      },
      setBoundingSphere(sphere: Sphere3D) {
        Sphere3D.copy(boundingSphere, sphere);
        currentHash = hashCode(image);
      },
      hasBoundingSphere() {
        return currentHash === hashCode(image);
      },
      meta: {},
    };
    return image;
  }

  function update(
    imageTexture: TextureImage<Uint8Array>,
    corners: Float32Array,
    groupTexture: TextureImage<Uint8Array>,
    valueTexture: TextureImage<Float32Array>,
    trim: Trim,
    isoLevel: number,
    opaque: boolean,
    image: Image,
  ): Image {
    const width = imageTexture.width;
    const height = imageTexture.height;

    ValueCell.update(image.imageTexture, imageTexture);
    ValueCell.update(image.imageTextureDim, Vec2.set(image.imageTextureDim.ref.value, width, height));
    ValueCell.update(image.cornerBuffer, corners);
    ValueCell.update(image.groupTexture, groupTexture);
    ValueCell.update(image.valueTexture, valueTexture);
    ValueCell.updateIfChanged(image.source, 'texels');
    ValueCell.updateIfChanged(image.uvBuffer, QuadUvs);
    ValueCell.updateIfChanged(image.gridTexture, NullGridTexture);

    setTrim(image, trim);
    ValueCell.updateIfChanged(image.isoLevel, isoLevel);
    ValueCell.updateIfChanged(image.opaque, opaque);
    return image;
  }

  function setTrim(image: Image, trim: Trim) {
    ValueCell.updateIfChanged(image.trimType, trim.type);
    ValueCell.update(image.trimCenter, Vec3.copy(image.trimCenter.ref.value, trim.center));
    ValueCell.update(image.trimRotation, Quat.copy(image.trimRotation.ref.value, trim.rotation));
    ValueCell.update(image.trimScale, Vec3.copy(image.trimScale.ref.value, trim.scale));
    ValueCell.update(image.trimTransform, Mat4.copy(image.trimTransform.ref.value, trim.transform));
  }

  /** the texels' grid texture, a source's let go */
  const NullGridTexture = createNullTexture();

  export function createEmpty(image?: Image): Image {
    const imageTexture = createTextureImage(0, 4, Uint8Array);
    const corners = image ? image.cornerBuffer.ref.value : new Float32Array(8 * 3);
    const groupTexture = createTextureImage(0, 4, Uint8Array);
    const valueTexture = createTextureImage(0, 1, Float32Array);
    const trim = createEmptyTrim();
    return create(imageTexture, corners, groupTexture, valueTexture, trim, -1, image);
  }

  export const Params = {
    ...BaseGeometry.Params,
    interpolation: PD.Select('bspline', PD.objectToOptions(InterpolationTypes)),
  };
  export type Params = typeof Params;

  export const Utils: GeometryUtils<Image, Params> = {
    Params,
    createEmpty,
    createValues,
    createValuesSimple,
    updateValues,
    updateBoundingSphere,
    createRenderableState,
    updateRenderableState,
    createPositionIterator,
  };

  function createPositionIterator(_image: Image, _transform: TransformData): LocationIterator {
    return LocationIterator(1, 1, 1, () => NullLocation);
  }

  function createValues(
    image: Image,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<Params>,
  ): ImageValues {
    const { instanceCount, groupCount } = locationIt;
    const positionIt = createPositionIterator(image, transform);

    const color = createColors(locationIt, positionIt, theme.color);
    const marker = resolveInstanceGranularity(props.instanceGranularity, groupCount, instanceCount)
      ? createMarkers(instanceCount, 'instance')
      : createMarkers(instanceCount * groupCount, 'groupInstance');
    const overpaint = createEmptyOverpaint();
    const transparency = createEmptyTransparency();
    const emissive = createEmptyEmissive();
    const material = createEmptySubstance();
    const clipping = createEmptyClipping();
    const wiggle = createEmptyWiggle();

    const counts = { drawCount: QuadIndices.length, vertexCount: QuadPositions.length / 3, groupCount, instanceCount };
    const base = BaseGeometry.createValues(props, counts);

    const invariantBoundingSphere = Sphere3D.clone(image.boundingSphere);
    const boundingSphere = calculateTransformBoundingSphere(
      invariantBoundingSphere,
      transform.aTransform.ref.value,
      instanceCount,
      0,
    );

    return {
      dGeometryType: ValueCell.create('image'),

      ...color,
      ...marker,
      ...overpaint,
      ...transparency,
      ...emissive,
      ...material,
      ...clipping,
      ...wiggle,
      ...transform,
      ...base,
      uLayerInstanceGranularity: ValueCell.create(
        isLayerByInstance(base.uInstanceGranularity.ref.value, groupCount, instanceCount),
      ),

      aPosition: image.cornerBuffer,
      aUv: image.uvBuffer,
      elements: ValueCell.create(QuadIndices),
      dImageSource: image.source,
      aGridPosition: image.gridPositionBuffer,
      tGridTex: image.gridTexture,
      uGridDim: image.gridDim,
      uGridStrides: image.gridStrides,
      uGridStepU: image.gridStepU,
      uGridStepV: image.gridStepV,
      uSlabCount: image.slabCount,
      uSlabStep: image.slabStep,
      uSlabAtCell: image.slabAtCell,
      uSlabAggregation: image.slabAggregation,

      // aGroup is used as a vertex index here, group id is in tGroupTex
      aGroup: ValueCell.create(fillSerial(new Float32Array(4))),
      boundingSphere: ValueCell.create(boundingSphere),
      invariantBoundingSphere: ValueCell.create(invariantBoundingSphere),
      uInvariantBoundingSphere: ValueCell.create(Vec4.ofSphere(invariantBoundingSphere)),

      dInterpolation: ValueCell.create(props.interpolation),

      uImageTexDim: image.imageTextureDim,
      tImageTex: image.imageTexture,
      tGroupTex: image.groupTexture,
      tValueTex: image.valueTexture,

      uTrimType: image.trimType,
      uTrimCenter: image.trimCenter,
      uTrimRotation: image.trimRotation,
      uTrimScale: image.trimScale,
      uTrimTransform: image.trimTransform,

      uIsoLevel: image.isoLevel,
      imageOpaque: image.opaque,
    };
  }

  function createValuesSimple(
    image: Image,
    props: Partial<PD.Values<Params>>,
    colorValue: Color,
    sizeValue: number,
    transform?: TransformData,
  ) {
    const s = BaseGeometry.createSimple(colorValue, sizeValue, transform);
    const p = { ...PD.getDefaultValues(Params), ...props };
    return createValues(image, s.transform, s.locationIterator, s.theme, p);
  }

  function updateValues(values: ImageValues, props: PD.Values<Params>) {
    BaseGeometry.updateValues(values, props);
    ValueCell.updateIfChanged(values.dInterpolation, props.interpolation);
    ValueCell.updateIfChanged(
      values.uLayerInstanceGranularity,
      isLayerByInstance(
        values.uInstanceGranularity.ref.value,
        values.uGroupCount.ref.value,
        values.instanceCount.ref.value,
      ),
    );
  }

  function updateBoundingSphere(values: ImageValues, image: Image) {
    const invariantBoundingSphere = Sphere3D.clone(image.boundingSphere);
    const boundingSphere = calculateTransformBoundingSphere(
      invariantBoundingSphere,
      values.aTransform.ref.value,
      values.instanceCount.ref.value,
      0,
    );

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
    // an opaque image's is in its values (`imageOpaque`): the props alone don't say it
    state.opaque = false;
    return state;
  }

  function updateRenderableState(state: RenderableState, props: PD.Values<Params>) {
    BaseGeometry.updateRenderableState(state, props);
    state.opaque = false;
  }
}

//

function getBoundingSphere(corners: Float32Array) {
  const center = Vec3();
  const extrema: Vec3[] = [];
  for (let i = 0, il = corners.length; i < il; i += 3) {
    const e = Vec3.fromArray(Vec3(), corners, i);
    extrema.push(e);
    Vec3.add(center, center, e);
  }
  Vec3.scale(center, center, 1 / (corners.length / 3));

  let radius = 0;
  for (const e of extrema) {
    const d = Vec3.distance(center, e);
    if (d > radius) radius = d;
  }

  const sphere = Sphere3D.create(center, radius);
  Sphere3D.setExtrema(sphere, extrema);

  return sphere;
}
