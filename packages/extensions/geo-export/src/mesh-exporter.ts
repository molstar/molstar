/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sukolsak Sakshuwong <sukolsak@stanford.edu>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { sort, arraySwap } from '@molstar/core/data/util';
import {
  type GraphicsRenderObject,
  getFinestMergedMembers,
  isMergedRenderObject,
} from '@molstar/graphics/gl/render-object';
import type { MeshValues } from '@molstar/graphics/gl/renderable/mesh';
import { type LodLevelsValue, LodWholeCount } from '@molstar/graphics/gl/renderable';
import type { LinesValues } from '@molstar/graphics/gl/renderable/lines';
import type { PointsValues } from '@molstar/graphics/gl/renderable/points';
import type { SpheresValues } from '@molstar/graphics/gl/renderable/spheres';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import type { CylindersValues } from '@molstar/graphics/gl/renderable/cylinders';
import { Cylinders, CylinderStride } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import type { LodBare } from '@molstar/graphics/geo/geometry/lod-levels';
import { MaxSiteTypes } from '@molstar/graphics/gl/renderable/site-color';
import { floatBitsToInt32, getDataWords } from '@molstar/graphics/geo/geometry/center-group';
import { LineStride } from '@molstar/graphics/geo/geometry/lines/lines';
import { TubeStride } from '@molstar/graphics/geo/geometry/tubes/tubes';
import { createTubeMesh } from '@molstar/graphics/geo/geometry/tubes/tube-mesh';
import type { TubesValues } from '@molstar/graphics/gl/renderable/tubes';
import { ArenaSurface } from '@molstar/graphics/geo/geometry/arena-surface';
import type { TextureMeshValues } from '@molstar/graphics/gl/renderable/texture-mesh';
import type { BaseValues, SizeValues } from '@molstar/graphics/gl/renderable/schema';
import { createDataArray, type DataArray, readGpuDataArrays } from '@molstar/graphics/gl/renderable/util';
import type { GraphicsContext, TextureData } from '@molstar/graphics/gl/context';
import type { Texture } from '@molstar/graphics/gl/texture';
import { getTrilinearlyInterpolated } from '@molstar/graphics/geo/geometry/mesh/color-smoothing';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { addCylinder } from '@molstar/graphics/geo/geometry/mesh/builder/cylinder';
import { sizeDataFactor } from '@molstar/graphics/geo/geometry/size-data';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import { Color } from '@molstar/core/util/color/color';
import { unpackRGBToInt } from '@molstar/core/util/number-packing';
import type {
  RenderObjectExporter,
  RenderObjectExportData,
} from '@molstar/geo-export-extension/render-object-exporter';
import { assertUnreachable } from '@molstar/core/util/type-helpers';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { computeFrenetFrames } from '@molstar/core/math/linear-algebra/3d/frenet-frames';
import { addTube } from '@molstar/graphics/geo/geometry/mesh/builder/tube';
import { arrayCopyOffset } from '@molstar/core/util/array';
import { getInstanceMatricesById } from '@molstar/graphics/geo/geometry/transform-data';

// avoiding namespace lookup improved performance in Chrome (Aug 2020)
const v3fromArray = Vec3.fromArray;
const v3sub = Vec3.sub;
const v3dot = Vec3.dot;
const v3unitY = Vec3.unitY;

/** The textures of captured values (`capture`), by their cells: read when captured, their owner may destroy them */
const CapturedTextures = new WeakMap<ValueCell<Texture>, Promise<TextureData>>();

function readTexture(graphics: GraphicsContext, cell: ValueCell<Texture>) {
  return CapturedTextures.get(cell) ?? graphics.readTextureData(cell.ref.value);
}

/** The bytes of a texture (the color, overpaint and transparency grids of smoothed colors are rgba8 or r8) */
async function readTextureBytes(graphics: GraphicsContext, cell: ValueCell<Texture>) {
  const { array } = await readTexture(graphics, cell);
  if (!(array instanceof Uint8Array)) throw new Error('expected a ubyte texture');
  return array;
}

type MeshMode = 'points' | 'lines' | 'triangles';

export interface AddMeshInput {
  mesh:
    | {
        vertices: Float32Array;
        normals: Float32Array | undefined;
        indices: Uint32Array | undefined;
        groups: Float32Array | Uint32Array | Uint8Array;
        vertexCount: number;
        drawCount: number;
        vertexMapping?: ArrayLike<number>;
        /** where data by vertex is not by drawn vertex (`MeshGeoData.dataIndices`) */
        dataIndices?: ArrayLike<number>;
        /** the vertices of data by vertex per instance where not `vertexCount` (`MeshGeoData.dataVertexCount`) */
        dataVertexCount?: number;
      }
    | undefined;
  meshes: Mesh[] | undefined;
  values: BaseValues & {
    readonly uDoubleSided?: ValueCell<boolean>;
    readonly aGroup?: ValueCell<Float32Array | Uint32Array>;
    readonly tPositionGroup?: ValueCell<DataArray<Float32Array>>;
    readonly tCylinder?: ValueCell<DataArray<Float32Array>>;
    readonly tLine?: ValueCell<DataArray<Float32Array>>;
    readonly tTube?: ValueCell<DataArray<Float32Array>>;
  };
  isGeoTexture: boolean;
  mode: MeshMode;
  graphics: GraphicsContext | undefined;
  ctx: RuntimeContext;
  vertexMapping?: ArrayLike<number>;
}

export type MeshGeoData = {
  values: BaseValues & {
    readonly aGroup?: ValueCell<Float32Array | Uint32Array>;
    readonly tPositionGroup?: ValueCell<DataArray<Float32Array>>;
    readonly tCylinder?: ValueCell<DataArray<Float32Array>>;
    readonly tLine?: ValueCell<DataArray<Float32Array>>;
    readonly tTube?: ValueCell<DataArray<Float32Array>>;
  };
  groups?: Float32Array | Uint32Array | Uint8Array;
  vertexCount: number;
  instanceIndex: number;
  isGeoTexture: boolean;
  mode: MeshMode;
  vertexMapping?: ArrayLike<number>;
  /**
   * per drawn vertex the index of its data by vertex (`vertex`, `vertexInstance` colors and layers), where not the drawn
   * index: a surface's in the vertex arena, its index in the surface (`readArenaVertices`' `localIndices`)
   */
  dataIndices?: ArrayLike<number>;
  /**
   * the vertices of data by vertex per instance (the stride of `vertexInstance`), where not `vertexCount`: a surface's
   * in the vertex arena its capacity (`uIsoVertexCapacity`), lines' read back from it their upper bound (`uVertexCount`)
   */
  dataVertexCount?: number;
};

/** whether every level of `levels` is all of its geometry or none of it: a level a geometry of its own */
function isWholeLevels(levels: LodLevelsValue) {
  for (let j = 0; j < levels.length; ++j) if (levels[j][2] !== 0 && levels[j][2] !== LodWholeCount) return false;
  return true;
}

/**
 * Whether a geometry that is one level of detail of what it shows (`levels`: its range and, a coarser level's, the
 * range before it, each drawn whole or not) is not the finest one made: a finer one is drawn before its range
 */
function isCoarserLevelGeometry(levels: LodLevelsValue | undefined) {
  if (!levels?.ranges || levels.length === 0 || !isWholeLevels(levels)) return false;
  return levels[levels.length - 1][2] === 0;
}

/** The indices of the finest level made of a mesh whose levels are ranges of its indices; none without such levels */
function getFinestLevelRange(levels: LodLevelsValue | undefined) {
  if (!levels?.ranges || levels.length === 0 || isWholeLevels(levels)) return undefined;
  for (let j = 0; j < levels.length; ++j) {
    const count = levels[j][2];
    if (count > 0 && count !== LodWholeCount) return { first: levels[j][5] ?? 0, count };
  }
  return undefined;
}

type ArrayCopies = Map<ArrayBufferView, ArrayBufferView>;

function copyArray<T extends ArrayBufferView>(array: T, copies: ArrayCopies): T {
  let copy = copies.get(array);
  if (!copy) copies.set(array, (copy = (array as unknown as Uint8Array).slice()));
  return copy as T;
}

function isTypedArray(v: unknown): v is ArrayBufferView {
  return ArrayBuffer.isView(v) && !(v instanceof DataView);
}

/**
 * `values` (a merged member's inherited ones too) as they are now, whatever becomes of them: in cells of their own,
 * their arrays copied (what makes a geometry or its data anew writes into the same ones), one of several values once
 */
function copyValues<V extends object>(values: V, copies: ArrayCopies): V {
  const now: { [k: string]: unknown } = {};
  for (const k in values) {
    const cell = values[k] as ValueCell<unknown> | undefined;
    if (!cell || typeof cell !== 'object' || !('ref' in cell)) {
      now[k] = cell;
      continue;
    }
    let { ref } = cell;
    const { value } = ref;
    if (isTypedArray(value)) {
      ref = { ...ref, value: copyArray(value, copies) };
    } else if (value && typeof value === 'object' && 'array' in value && isTypedArray(value.array)) {
      // of one written on the GPU the array is not read
      if (!(value as DataArray<any>).gpu) ref = { ...ref, value: { ...value, array: copyArray(value.array, copies) } };
    }
    now[k] = { ref };
  }
  return now as V;
}

/** What is written of an object, as it was when taken */
interface Capture {
  /** the object, its values the live ones */
  readonly object: GraphicsRenderObject;
  readonly values: Promise<GraphicsRenderObject['values']>;
  /** its surface in the vertex arena, its pages kept till `release`, and the extraction `values` are of */
  readonly arena: ArenaSurface | undefined;
  readonly generation: number | undefined;
  readonly release: (() => void) | undefined;
}

/** Copies `object`'s values and begins to read what of them is on the GPU, before it returns */
function capture(object: GraphicsRenderObject, graphics: GraphicsContext, copies: ArrayCopies): Capture {
  const arena = 'meta' in object.values ? ArenaSurface.fromValues(object.values) : undefined;
  const values = copyValues(object.values, copies) as BaseValues & Partial<TextureMeshValues>;
  const reads: Promise<unknown>[] = [];
  const take = (cell: ValueCell<Texture> | undefined) => {
    if (!cell?.ref.value) return;
    const read = graphics.readTextureData(cell.ref.value);
    CapturedTextures.set(cell, read);
    reads.push(read);
  };
  if (values.colorType?.ref.value.startsWith('volume')) take(values.tColorGrid);
  if (values.overpaintType?.ref.value === 'volumeInstance') take(values.tOverpaintGrid);
  if (values.transparencyType?.ref.value === 'volumeInstance') take(values.tTransparencyGrid);
  if (object.type === 'texture-mesh' && !arena) {
    take(values.tPosition);
    take(values.tNormal);
    take(values.tGroup);
  }
  const read = readGpuDataArrays(values);
  return {
    object,
    values: Promise.all([read, ...reads]).then(([v]) => Cylinders.expandSites(v) as GraphicsRenderObject['values']),
    arena,
    generation: arena?.extraction,
    release: arena?.hold(),
  };
}

export abstract class MeshExporter<D extends RenderObjectExportData> implements RenderObjectExporter<D> {
  abstract readonly fileExtension: string;

  /**
   * The group of data vertex `vertexIndex` (`Geometry.getVertexCount`): from the items' data of spheres and points
   * (`tPositionGroup`), cylinders (`tCylinder`, a start and an end per cylinder), lines (`tLine`, a start and an end
   * per line) and tubes (`tTube`, a control point), else per vertex (`aGroup`)
   */
  protected static getVertexGroup(values: MeshGeoData['values'], vertexIndex: number): number {
    switch (values.dGeometryType.ref.value) {
      case 'spheres':
        // quantized centers (`dSites`): sphere `i` of group `i`
        if ((values as unknown as SpheresValues).dSites?.ref.value) return vertexIndex;
        return floatBitsToInt32(values.tPositionGroup!.ref.value.array[vertexIndex * 4 + 3]);
      case 'points':
        return floatBitsToInt32(values.tPositionGroup!.ref.value.array[vertexIndex * 4 + 3]);
      case 'cylinders':
        return floatBitsToInt32(values.tCylinder!.ref.value.array[(vertexIndex >> 1) * CylinderStride + 3]);
      case 'lines':
        return floatBitsToInt32(values.tLine!.ref.value.array[(vertexIndex >> 1) * LineStride + 3]);
      case 'tubes':
        return floatBitsToInt32(values.tTube!.ref.value.array[vertexIndex * TubeStride + 3]);
      default:
        return values.aGroup!.ref.value[vertexIndex];
    }
  }

  private static getSizeFromTexture(tSize: DataArray<Uint8Array>, i: number): number {
    const r = tSize.array[i * 4];
    const g = tSize.array[i * 4 + 1];
    const b = tSize.array[i * 4 + 2];
    return unpackRGBToInt(r, g, b) / sizeDataFactor;
  }

  private static getSize(
    values: BaseValues & SizeValues,
    instanceIndex: number,
    group: number,
    vertexIndex: number,
  ): number {
    const tSize = values.tSize.ref.value;
    let size = 0;
    switch (values.sizeType.ref.value) {
      case 'uniform':
        size = values.uSize.ref.value;
        break;
      case 'instance':
        size = MeshExporter.getSizeFromTexture(tSize, instanceIndex);
        break;
      case 'group':
        size = MeshExporter.getSizeFromTexture(tSize, group);
        break;
      case 'groupInstance':
        const groupCount = values.uGroupCount.ref.value;
        size = MeshExporter.getSizeFromTexture(tSize, instanceIndex * groupCount + group);
        break;
      case 'vertex':
        size = MeshExporter.getSizeFromTexture(tSize, vertexIndex);
        break;
      case 'vertexInstance':
        const vertexCount = values.uVertexCount.ref.value;
        size = MeshExporter.getSizeFromTexture(tSize, instanceIndex * vertexCount + vertexIndex);
        break;
      case 'siteType': {
        // a stick's by its start's type (`Cylinders.siteTypes`)
        if (values.dGeometryType.ref.value === 'cylinders') {
          const { array } = (values as unknown as CylindersValues).tCylinder.ref.value;
          const types = array[(vertexIndex >> 1) * CylinderStride + 11];
          size = MeshExporter.getSizeFromTexture(tSize, types % MaxSiteTypes);
          break;
        }
        // quantized sphere centers: the size table by the site's type (the uint16 of its `tSite` element)
        const site = (values as unknown as SpheresValues).tSite.ref.value.array;
        size = MeshExporter.getSizeFromTexture(tSize, site[vertexIndex * 4 + 3] & 0xffff);
        break;
      }
    }
    return size * values.uSizeFactor.ref.value;
  }

  protected static getGroup(groups: Float32Array | Uint8Array, i: number): number {
    const i4 = i * 4;
    const r = groups[i4];
    const g = groups[i4 + 1];
    const b = groups[i4 + 2];
    // the top byte in alpha (`packPickId`: groups past 2^24)
    const a = groups[i4 + 3];
    if (groups instanceof Float32Array) {
      return unpackRGBToInt(r * 255 + 0.5, g * 255 + 0.5, b * 255 + 0.5) + Math.floor(a * 255 + 0.5) * 16777216;
    }
    return unpackRGBToInt(r, g, b) + a * 16777216;
  }

  protected static async getInterpolatedColors(
    graphics: GraphicsContext,
    input: {
      vertices: Float32Array;
      vertexCount: number;
      values: BaseValues;
      stride: 3 | 4;
      colorType: 'volume' | 'volumeInstance';
    },
  ) {
    const { values, vertexCount, vertices, colorType, stride } = input;
    const colorGridTransform = values.uColorGridTransform.ref.value;
    const colorGridDim = values.uColorGridDim.ref.value;
    const colorTexDim = values.uColorGridTexDim.ref.value;
    const aTransform = getInstanceMatricesById(values);
    const instanceCount = values.uInstanceCount.ref.value;

    const colorGrid = await readTextureBytes(graphics, values.tColorGrid);
    const interpolated = getTrilinearlyInterpolated({
      vertexCount,
      instanceCount,
      transformBuffer: aTransform,
      positionBuffer: vertices,
      colorType,
      grid: colorGrid,
      gridDim: colorGridDim,
      gridTexDim: colorTexDim,
      gridTransform: colorGridTransform,
      vertexStride: stride,
      colorStride: 4,
      outputStride: 3,
    });
    return interpolated.array;
  }

  protected static async getInterpolatedOverpaint(
    graphics: GraphicsContext,
    input: {
      vertices: Float32Array;
      vertexCount: number;
      values: BaseValues;
      stride: 3 | 4;
      colorType: 'volumeInstance';
    },
  ) {
    const { values, vertexCount, vertices, colorType, stride } = input;
    const overpaintGridTransform = values.uOverpaintGridTransform.ref.value;
    const overpaintGridDim = values.uOverpaintGridDim.ref.value;
    const overpaintTexDim = values.uOverpaintGridTexDim.ref.value;
    const aTransform = getInstanceMatricesById(values);
    const instanceCount = values.uInstanceCount.ref.value;

    const overpaintGrid = await readTextureBytes(graphics, values.tOverpaintGrid);
    const interpolated = getTrilinearlyInterpolated({
      vertexCount,
      instanceCount,
      transformBuffer: aTransform,
      positionBuffer: vertices,
      colorType,
      grid: overpaintGrid,
      gridDim: overpaintGridDim,
      gridTexDim: overpaintTexDim,
      gridTransform: overpaintGridTransform,
      vertexStride: stride,
      colorStride: 4,
      outputStride: 4,
    });
    return interpolated.array;
  }

  protected static async getInterpolatedTransparency(
    graphics: GraphicsContext,
    input: {
      vertices: Float32Array;
      vertexCount: number;
      values: BaseValues;
      stride: 3 | 4;
      colorType: 'volumeInstance';
    },
  ) {
    const { values, vertexCount, vertices, colorType, stride } = input;
    const transparencyGridTransform = values.uTransparencyGridTransform.ref.value;
    const transparencyGridDim = values.uTransparencyGridDim.ref.value;
    const transparencyTexDim = values.uTransparencyGridTexDim.ref.value;
    const aTransform = getInstanceMatricesById(values);
    const instanceCount = values.uInstanceCount.ref.value;

    const transparencyGrid = await readTextureBytes(graphics, values.tTransparencyGrid);
    const interpolated = getTrilinearlyInterpolated({
      vertexCount,
      instanceCount,
      transformBuffer: aTransform,
      positionBuffer: vertices,
      colorType,
      grid: transparencyGrid,
      gridDim: transparencyGridDim,
      gridTexDim: transparencyTexDim,
      gridTransform: transparencyGridTransform,
      vertexStride: stride,
      colorStride: 4,
      outputStride: 1,
      itemOffset: 0,
    });

    return interpolated.array;
  }

  protected static quantizeColors(colorArray: Uint8Array, vertexCount: number) {
    if (vertexCount <= 1024) return;
    const rgb = Vec3();
    const min = Vec3();
    const max = Vec3();
    const sum = Vec3();
    const colorMap = new Map<Color, Color>();
    const colorComparers = [
      (colors: Color[], i: number, j: number) => Color.toVec3(rgb, colors[i])[0] - Color.toVec3(rgb, colors[j])[0],
      (colors: Color[], i: number, j: number) => Color.toVec3(rgb, colors[i])[1] - Color.toVec3(rgb, colors[j])[1],
      (colors: Color[], i: number, j: number) => Color.toVec3(rgb, colors[i])[2] - Color.toVec3(rgb, colors[j])[2],
    ];

    const medianCut = (colors: Color[], l: number, r: number, depth: number) => {
      if (l > r) return;
      if (l === r || depth >= 10) {
        // Find the average color.
        Vec3.set(sum, 0, 0, 0);
        for (let i = l; i <= r; ++i) {
          Color.toVec3(rgb, colors[i]);
          Vec3.add(sum, sum, rgb);
        }
        Vec3.round(rgb, Vec3.scale(rgb, sum, 1 / (r - l + 1)));
        const averageColor = Color.fromArray(rgb, 0);
        for (let i = l; i <= r; ++i) colorMap.set(colors[i], averageColor);
        return;
      }

      // Find the color channel with the greatest range.
      Vec3.set(min, 255, 255, 255);
      Vec3.set(max, 0, 0, 0);
      for (let i = l; i <= r; ++i) {
        Color.toVec3(rgb, colors[i]);
        for (let j = 0; j < 3; ++j) {
          Vec3.min(min, min, rgb);
          Vec3.max(max, max, rgb);
        }
      }
      let k = 0;
      if (max[1] - min[1] > max[k] - min[k]) k = 1;
      if (max[2] - min[2] > max[k] - min[k]) k = 2;

      sort(colors, l, r + 1, colorComparers[k], arraySwap);

      const m = (l + r) >> 1;
      medianCut(colors, l, m, depth + 1);
      medianCut(colors, m + 1, r, depth + 1);
    };

    // Create an array of unique colors and use the median cut algorithm.
    const colorSet = new Set<Color>();
    for (let i = 0; i < vertexCount; ++i) {
      colorSet.add(Color.fromArray(colorArray, i * 3));
    }
    const colors = Array.from(colorSet);
    medianCut(colors, 0, colors.length - 1, 0);

    // Map actual colors to quantized colors.
    for (let i = 0; i < vertexCount; ++i) {
      const color = colorMap.get(Color.fromArray(colorArray, i * 3));
      Color.toArray(color!, colorArray, i * 3);
    }
  }

  protected static getInstance(input: AddMeshInput, instanceIndex: number) {
    const { mesh, meshes } = input;
    if (mesh !== undefined) {
      return mesh;
    } else {
      const mesh = meshes![instanceIndex];
      return {
        vertices: mesh.vertexBuffer.ref.value,
        normals: mesh.normalBuffer.ref.value,
        indices: mesh.indexBuffer.ref.value,
        groups: mesh.groupBuffer.ref.value,
        vertexCount: mesh.vertexCount,
        drawCount: mesh.triangleCount * 3,
        vertexMapping: input.vertexMapping,
        dataIndices: undefined,
        dataVertexCount: undefined,
      };
    }
  }

  protected static getColor(
    vertexIndex: number,
    geoData: MeshGeoData,
    interpolatedColors?: Uint8Array,
    interpolatedOverpaint?: Uint8Array,
  ): Color {
    const { values, groups, instanceIndex, isGeoTexture } = geoData;
    const groupCount = values.uGroupCount.ref.value;
    const colorType = values.colorType.ref.value;
    const uColor = values.uColor.ref.value;
    const tColor = values.tColor.ref.value.array;
    const overpaintType = values.overpaintType.ref.value;
    const dOverpaint = values.dOverpaint.ref.value;
    const tOverpaint = values.tOverpaint.ref.value.array;
    const usePalette = values.dUsePalette.ref.value;

    let vertexCount = geoData.vertexCount;
    if (geoData.vertexMapping) {
      vertexIndex = geoData.vertexMapping[vertexIndex];
      vertexCount = values.uVertexCount.ref.value;
    }
    const { dataIndex, dataCount } = MeshExporter.getVertexData(geoData, vertexIndex, vertexCount);

    const group = isGeoTexture
      ? MeshExporter.getGroup(groups as Float32Array | Uint8Array, vertexIndex)
      : MeshExporter.getVertexGroup(values, vertexIndex);

    let color: Color;
    switch (colorType) {
      case 'uniform':
        color = Color.fromNormalizedArray(uColor, 0);
        break;
      // one color, the object's texel
      case 'object':
        color = Color.fromArray(tColor, 0);
        break;
      case 'instance':
        color = Color.fromArray(tColor, instanceIndex * 4);
        break;
      case 'group': {
        color = Color.fromArray(tColor, group * 4);
        break;
      }
      case 'groupInstance': {
        color = Color.fromArray(tColor, (instanceIndex * groupCount + group) * 4);
        break;
      }
      case 'vertex':
        color = Color.fromArray(tColor, dataIndex * 4);
        break;
      case 'vertexInstance':
        color = Color.fromArray(tColor, (instanceIndex * dataCount + dataIndex) * 4);
        break;
      case 'volume':
        color = Color.fromArray(interpolatedColors!, vertexIndex * 3);
        break;
      case 'volumeInstance':
        color = Color.fromArray(interpolatedColors!, (instanceIndex * vertexCount + vertexIndex) * 3);
        break;
      default:
        throw new Error('Unsupported color type.');
    }

    if (usePalette) {
      const palette = values.tPalette.ref.value;
      const paletteArray = palette.array;
      const paletteLength = paletteArray.length / 4;
      const [r, g, b] = Color.toRgb(color);
      const paletteValue = (r * 256 * 256 + g * 256 + b - 1) / ColorTheme.PaletteScale;
      const fIndex = paletteValue * (paletteLength - 1);
      if (palette.filter === 'nearest') {
        const index = Math.round(fIndex);
        color = Color.fromArray(paletteArray, index * 4);
      } else {
        // linear
        const index0 = Math.floor(fIndex);
        const index1 = index0 + 1;
        const t = fIndex - index0;
        const color0 = Color.fromArray(paletteArray, index0 * 4);
        const color1 = Color.fromArray(paletteArray, index1 * 4);
        color = Color.interpolate(color0, color1, t);
      }
    }

    if (dOverpaint) {
      let overpaintColor: Color;
      let overpaintAlpha: number;
      switch (overpaintType) {
        case 'instance': {
          const idx = instanceIndex * 4;
          overpaintColor = Color.fromArray(tOverpaint, idx);
          overpaintAlpha = tOverpaint[idx + 3] / 255;
          break;
        }
        case 'groupInstance': {
          const idx = (instanceIndex * groupCount + group) * 4;
          overpaintColor = Color.fromArray(tOverpaint, idx);
          overpaintAlpha = tOverpaint[idx + 3] / 255;
          break;
        }
        case 'vertexInstance': {
          const idx = (instanceIndex * dataCount + dataIndex) * 4;
          overpaintColor = Color.fromArray(tOverpaint, idx);
          overpaintAlpha = tOverpaint[idx + 3] / 255;
          break;
        }
        case 'volumeInstance': {
          const idx = (instanceIndex * vertexCount + vertexIndex) * 4;
          overpaintColor = Color.fromArray(interpolatedOverpaint!, idx);
          overpaintAlpha = interpolatedOverpaint![idx + 3] / 255;
          break;
        }
        default:
          throw new Error('Unsupported overpaint type.');
      }
      // interpolate twice to avoid darkening due to empty overpaint
      overpaintColor = Color.interpolate(color, overpaintColor, overpaintAlpha);
      color = Color.interpolate(color, overpaintColor, overpaintAlpha);
    }

    return color;
  }

  /**
   * The index of drawn vertex `vertexIndex`'s data by vertex and the stride of its instances (`dataIndices`,
   * `dataVertexCount`); the vertex and `vertexCount` themselves where not given
   */
  private static getVertexData(geoData: MeshGeoData, vertexIndex: number, vertexCount: number) {
    const { dataIndices, dataVertexCount } = geoData;
    return {
      dataIndex: dataIndices ? dataIndices[vertexIndex] : vertexIndex,
      dataCount: dataVertexCount ?? vertexCount,
    };
  }

  protected static getTransparency(
    vertexIndex: number,
    geoData: MeshGeoData,
    interpolatedTransparency?: Uint8Array,
  ): number {
    const { values, instanceIndex, isGeoTexture, groups } = geoData;
    const groupCount = values.uGroupCount.ref.value;
    const dTransparency = values.dTransparency.ref.value;
    const tTransparency = values.tTransparency.ref.value.array;
    const transparencyType = values.transparencyType.ref.value;

    let vertexCount = geoData.vertexCount;
    if (geoData.vertexMapping) {
      vertexIndex = geoData.vertexMapping[vertexIndex];
      vertexCount = values.uVertexCount.ref.value;
    }
    const { dataIndex, dataCount } = MeshExporter.getVertexData(geoData, vertexIndex, vertexCount);

    const group = isGeoTexture
      ? MeshExporter.getGroup(groups as Float32Array | Uint8Array, vertexIndex)
      : MeshExporter.getVertexGroup(values, vertexIndex);

    let transparency: number = 0;
    if (dTransparency) {
      switch (transparencyType) {
        case 'instance':
          transparency = tTransparency[instanceIndex] / 255;
          break;
        case 'groupInstance': {
          const idx = instanceIndex * groupCount + group;
          transparency = tTransparency[idx] / 255;
          break;
        }
        case 'vertexInstance': {
          const idx = instanceIndex * dataCount + dataIndex;
          transparency = tTransparency[idx] / 255;
          break;
        }
        case 'volumeInstance': {
          const idx = instanceIndex * vertexCount + vertexIndex;
          transparency = interpolatedTransparency![idx] / 255;
          break;
        }
        default:
          throw new Error('Unsupported transparency type.');
      }
    }
    return transparency;
  }

  protected abstract addMeshWithColors(input: AddMeshInput): Promise<void>;

  private async addMesh(values: MeshValues, graphics: GraphicsContext, ctx: RuntimeContext) {
    const aPosition = values.aPosition.ref.value;
    const aNormal = values.aNormal.ref.value;
    const aGroup = values.aGroup.ref.value;
    const originalData = Mesh.getOriginalData(values);
    let indices: Uint32Array;
    let vertexCount: number;
    let drawCount: number;
    if (originalData) {
      indices = originalData.indexBuffer;
      vertexCount = originalData.vertexCount;
      drawCount = originalData.triangleCount * 3;
    } else {
      indices = values.elements.ref.value;
      vertexCount = values.uVertexCount.ref.value;
      drawCount = values.drawCount.ref.value;
      // levels of detail that are ranges of the indices: the finest one made alone (the others are the same surface
      // again, coarser); its vertices among all of them
      const range = getFinestLevelRange(values.lodLevels?.ref.value as LodLevelsValue | undefined);
      if (range) {
        indices = indices.subarray(range.first, range.first + range.count);
        drawCount = range.count;
      }
    }

    await this.addMeshWithColors({
      mesh: { vertices: aPosition, normals: aNormal, indices, groups: aGroup, vertexCount, drawCount },
      meshes: undefined,
      values,
      isGeoTexture: false,
      mode: 'triangles',
      graphics: graphics,
      ctx,
    });
  }

  /**
   * The strips of the lines (`LineStride` floats each): runs of lines each continuing the one before (`tLine`'s end w),
   * as the first line and the line after the last of each
   */
  private static getLineStrips(data: Float32Array, lineCount: number) {
    const strips: [first: number, end: number][] = [];
    for (let k = 0; k < lineCount; ) {
      let e = k + 1;
      while (e < lineCount && data[e * LineStride + 7] > 0.5) ++e;
      strips.push([k, e]);
      k = e;
    }
    return strips;
  }

  /** Strips as tubes or as their segments: the points the first line's start and each line's end */
  private async addLineStrips(values: LinesValues, lineCount: number, graphics: GraphicsContext, ctx: RuntimeContext) {
    const data = values.tLine.ref.value.array;
    const strips = MeshExporter.getLineStrips(data, lineCount);

    if (this.options.linesAsTriangles) {
      const instanceCount = values.instanceCount.ref.value;
      const meshes: Mesh[] = [];
      const radialSegments = 6;
      const vertexMapping: number[] = [];

      for (let instanceIndex = 0; instanceIndex < instanceCount; ++instanceIndex) {
        const state = MeshBuilder.createState(512, 256);

        for (const [first, end] of strips) {
          const linearSegments = end - first;
          const nPoints = linearSegments + 1;
          const curvePoints = new Float32Array(nPoints * 3);
          // the data vertices the colors are read at: the first line's start, each line's end
          const curveOrigIndices: number[] = [];
          const widthValues = new Float32Array(nPoints);
          const heightValues = new Float32Array(nPoints);
          const group = floatBitsToInt32(data[first * LineStride + 3]);

          arrayCopyOffset(curvePoints, data, 0, first * LineStride, 3);
          curveOrigIndices.push(first * 2);
          const radius0 = MeshExporter.getSize(values, instanceIndex, group, first * 2) * 0.03;
          widthValues[0] = radius0;
          heightValues[0] = radius0;

          for (let k = first; k < end; ++k) {
            const j = k - first + 1;
            arrayCopyOffset(curvePoints, data, j * 3, k * LineStride + 4, 3);
            curveOrigIndices.push(k * 2 + 1);
            const lineGroup = floatBitsToInt32(data[k * LineStride + 3]);
            const radius = MeshExporter.getSize(values, instanceIndex, lineGroup, k * 2 + 1) * 0.03;
            widthValues[j] = radius;
            heightValues[j] = radius;
          }

          const normalVectors = new Float32Array(nPoints * 3);
          const binormalVectors = new Float32Array(nPoints * 3);
          computeFrenetFrames(curvePoints, normalVectors, binormalVectors, nPoints);

          addTube(
            state,
            curvePoints,
            normalVectors,
            binormalVectors,
            linearSegments,
            radialSegments,
            widthValues,
            heightValues,
            true,
            true,
            'elliptical',
          );

          // Build vertex mapping
          if (instanceIndex === 0) {
            for (let i = 0; i <= linearSegments; ++i) {
              for (let j = 0; j < radialSegments; ++j) {
                vertexMapping.push(curveOrigIndices[i]);
              }
            }
            for (let j = 0; j <= radialSegments; ++j) {
              vertexMapping.push(curveOrigIndices[0]);
            }
            for (let j = 0; j <= radialSegments; ++j) {
              vertexMapping.push(curveOrigIndices[linearSegments]);
            }
          }
        }

        meshes.push(MeshBuilder.getMesh(state));
      }

      await this.addMeshWithColors({
        mesh: undefined,
        meshes,
        values,
        isGeoTexture: false,
        mode: 'triangles',
        graphics: graphics,
        ctx,
        vertexMapping,
      });
    } else {
      await this.addLineSegments(values, lineCount, graphics, ctx);
    }
  }

  private async addLineSegments(
    values: LinesValues,
    lineCount: number,
    graphics: GraphicsContext,
    ctx: RuntimeContext,
  ) {
    // per line: start xyz and group, end xyz and whether it continues the line before (`LineStride` floats)
    const data = values.tLine.ref.value.array;

    if (this.options.linesAsTriangles) {
      const start = Vec3();
      const end = Vec3();

      const instanceCount = values.instanceCount.ref.value;
      const meshes: Mesh[] = [];

      const radialSegments = 6;
      const topCap = true;
      const bottomCap = true;

      const vertexMapping: number[] = [];

      for (let instanceIndex = 0; instanceIndex < instanceCount; ++instanceIndex) {
        const state = MeshBuilder.createState(512, 256);

        for (let k = 0; k < lineCount; ++k) {
          const o = k * LineStride;
          v3fromArray(start, data, o);
          v3fromArray(end, data, o + 4);

          const group = floatBitsToInt32(data[o + 3]);
          const radius = MeshExporter.getSize(values, instanceIndex, group, k * 2) * 0.03;

          const cylinderProps = { radiusTop: radius, radiusBottom: radius, topCap, bottomCap, radialSegments };
          const vertexOffset = state.vertices.elementCount;
          addCylinder(state, start, end, 1, cylinderProps);

          if (instanceIndex === 0) {
            for (let vi = vertexOffset; vi < state.vertices.elementCount; ++vi) {
              vertexMapping.push(k * 2);
            }
          }
        }

        meshes.push(MeshBuilder.getMesh(state));
      }

      await this.addMeshWithColors({
        mesh: undefined,
        meshes,
        values,
        isGeoTexture: false,
        mode: 'triangles',
        graphics: graphics,
        ctx,
        vertexMapping,
      });
    } else {
      // two vertices per line, its data vertices (start and end)
      const vertexCount = lineCount * 2;
      const vertices = new Float32Array(vertexCount * 3);
      const groups = new Uint32Array(vertexCount);
      for (let k = 0; k < lineCount; ++k) {
        arrayCopyOffset(vertices, data, k * 6, k * LineStride, 3);
        arrayCopyOffset(vertices, data, k * 6 + 3, k * LineStride + 4, 3);
        groups[k * 2] = groups[k * 2 + 1] = floatBitsToInt32(data[k * LineStride + 3]);
      }

      // data by vertex by the data vertices' index, `uVertexCount` of them per instance (lines read back from the vertex
      // arena: fewer drawn than its upper bound)
      const dataVertexCount = values.uVertexCount.ref.value;
      await this.addMeshWithColors({
        mesh: {
          vertices,
          normals: undefined,
          indices: undefined,
          groups,
          vertexCount,
          drawCount: lineCount,
          dataVertexCount,
        },
        meshes: undefined,
        values,
        isGeoTexture: false,
        mode: 'lines',
        graphics: graphics,
        ctx,
      });
    }
  }

  /** the items of a surface in the vertex arena, kept till they are read; said where there is nothing to read */
  private static async readArena(
    arena: ArenaSurface,
    values: { drawCount: ValueCell<number> },
    graphics: GraphicsContext,
  ) {
    const release = arena.hold();
    try {
      await graphics.resources.pending.whenReady();
      const read = await arena.read(graphics.compute!, values.drawCount.ref.value);
      if (!read) console.warn('geo-export: a surface with nothing to read (let go meanwhile?), left out');
      return read;
    } finally {
      release();
    }
  }

  /**
   * The values of lines with their lines in `tLine` and their count: of lines in pages of the vertex arena (WebGPU,
   * `tLine` empty) the drawn ones read back from the pages (the count read back, as the texture mesh's), each its start
   * and end as `tLine` holds them (the data vertices in the same order: per-vertex data, sized by the upper bound
   * `uVertexCount`, read as drawn)
   */
  private static async getLines(values: LinesValues, graphics: GraphicsContext) {
    const arena = ArenaSurface.fromValues(values);
    if (!arena || !graphics.compute) return { values, lineCount: values.uVertexCount.ref.value / 2 };
    const read = await MeshExporter.readArena(arena, values, graphics);
    if (!read) return { values, lineCount: 0 };
    const { vertices, groups, vertexCount } = read;
    const lineCount = vertexCount / 2;
    const tLine = createDataArray(lineCount * 2, 4, Float32Array);
    const data = tLine.array;
    const words = new Int32Array(data.buffer, data.byteOffset, data.length);
    for (let k = 0; k < lineCount; ++k) {
      const o = k * LineStride;
      arrayCopyOffset(data, vertices, o, k * 8, 3);
      arrayCopyOffset(data, vertices, o + 4, k * 8 + 4, 3);
      // the start's group (`readArenaVertices` packs it as group textures hold it)
      words[o + 3] = MeshExporter.getGroup(groups, k * 2);
    }
    // a view of `values` (not a spread: a merged member's values inherit its part's shared cells)
    const view: LinesValues = Object.create(values);
    (view as { tLine: LinesValues['tLine'] }).tLine = ValueCell.create(tLine);
    return { values: view, lineCount };
  }

  /** Strips (lines continuing the one before) as strips, else as segments */
  private async addLines(linesValues: LinesValues, graphics: GraphicsContext, ctx: RuntimeContext) {
    const { values, lineCount } = await MeshExporter.getLines(linesValues, graphics);
    const data = values.tLine.ref.value.array;
    let strips = false;
    for (let k = 0; k < lineCount && !strips; ++k) strips = data[k * LineStride + 7] > 0.5;
    if (strips) {
      await this.addLineStrips(values, lineCount, graphics, ctx);
    } else {
      await this.addLineSegments(values, lineCount, graphics, ctx);
    }
  }

  private async addPoints(values: PointsValues, graphics: GraphicsContext, ctx: RuntimeContext) {
    // center xyz and group per point; one vertex per point (drawn as quads of 6 vertices)
    const positionGroup = values.tPositionGroup.ref.value.array;
    // the groups an int32 as its bits
    const words = getDataWords(positionGroup);
    const vertexCount = values.uVertexCount.ref.value;
    const drawCount = vertexCount;

    if (this.options.pointsAsTriangles) {
      const center = Vec3();

      const instanceCount = values.instanceCount.ref.value;
      const meshes: Mesh[] = [];

      const detail = 0;
      const vertexMapping: number[] = [];

      for (let instanceIndex = 0; instanceIndex < instanceCount; ++instanceIndex) {
        const state = MeshBuilder.createState(512, 256);

        for (let i = 0; i < vertexCount; ++i) {
          v3fromArray(center, positionGroup, i * 4);

          const group = words[i * 4 + 3];
          const radius = MeshExporter.getSize(values, instanceIndex, group, i) * 0.03;
          const vertexOffset = state.vertices.elementCount;
          addSphere(state, center, radius, detail);

          if (instanceIndex === 0) {
            for (let vi = vertexOffset; vi < state.vertices.elementCount; ++vi) {
              vertexMapping.push(i);
            }
          }
        }

        meshes.push(MeshBuilder.getMesh(state));
      }

      await this.addMeshWithColors({
        mesh: undefined,
        meshes,
        values,
        isGeoTexture: false,
        mode: 'triangles',
        graphics: graphics,
        ctx,
        vertexMapping,
      });
    } else {
      // the writers take separate positions and groups
      const aPosition = new Float32Array(vertexCount * 3);
      const aGroup = new Uint32Array(vertexCount);
      for (let i = 0; i < vertexCount; ++i) {
        aPosition[i * 3] = positionGroup[i * 4];
        aPosition[i * 3 + 1] = positionGroup[i * 4 + 1];
        aPosition[i * 3 + 2] = positionGroup[i * 4 + 2];
        aGroup[i] = words[i * 4 + 3];
      }
      await this.addMeshWithColors({
        mesh: { vertices: aPosition, normals: undefined, indices: undefined, groups: aGroup, vertexCount, drawCount },
        meshes: undefined,
        values,
        isGeoTexture: false,
        mode: 'points',
        graphics: graphics,
        ctx,
      });
    }
  }

  private async addSpheres(values: SpheresValues, graphics: GraphicsContext, ctx: RuntimeContext) {
    const center = Vec3();

    // center xyz and group per sphere (quantized centers decoded)
    const positionGroup = Spheres.getPositionGroupArray(values);
    // the groups an int32 as its bits
    const sphereWords = getDataWords(positionGroup);
    const instanceCount = values.instanceCount.ref.value;
    const vertexCount = values.uVertexCount.ref.value;
    const meshes: Mesh[] = [];
    // a ball & stick's balls without bonds: of the size they are drawn at, their level's (`LodBare`)
    const levels = values.lodLevels.ref.value as (LodLevelsValue & { readonly bare?: LodBare }) | undefined;
    const scale = levels?.bare === 'whole' ? levels[0][3] : 1;

    const count = vertexCount;
    const sphereCount = count * instanceCount;
    let detail: number;
    switch (this.options.primitivesQuality) {
      case 'auto':
        if (sphereCount < 2000) detail = 3;
        else if (sphereCount < 20000) detail = 2;
        else detail = 1;
        break;
      case 'high':
        detail = 3;
        break;
      case 'medium':
        detail = 2;
        break;
      case 'low':
        detail = 1;
        break;
      default:
        assertUnreachable(this.options.primitivesQuality);
    }

    const vertexMapping: number[] = [];

    for (let instanceIndex = 0; instanceIndex < instanceCount; ++instanceIndex) {
      const state = MeshBuilder.createState(512, 256);

      // the spheres of one instance (the count over all instances chooses the detail)
      for (let i = 0; i < count; ++i) {
        v3fromArray(center, positionGroup, i * 4);

        const group = sphereWords[i * 4 + 3];
        const radius = MeshExporter.getSize(values, instanceIndex, group, i) * scale;
        const vertexOffset = state.vertices.elementCount;
        addSphere(state, center, radius, detail);

        if (instanceIndex === 0) {
          for (let vi = vertexOffset; vi < state.vertices.elementCount; ++vi) {
            vertexMapping.push(i);
          }
        }
      }

      meshes.push(MeshBuilder.getMesh(state));
    }

    await this.addMeshWithColors({
      mesh: undefined,
      meshes,
      values,
      isGeoTexture: false,
      mode: 'triangles',
      graphics: graphics,
      ctx,
      vertexMapping,
    });
  }

  private async addCylinders(values: CylindersValues, graphics: GraphicsContext, ctx: RuntimeContext) {
    const start = Vec3();
    const end = Vec3();
    const dir = Vec3();

    // per cylinder: start xyz and group, end xyz and radius scale, cap and color mode (`CylinderStride` floats)
    const data = values.tCylinder.ref.value.array;
    const instanceCount = values.instanceCount.ref.value;
    const vertexCount = values.uVertexCount.ref.value;
    const meshes: Mesh[] = [];

    const cylinderCount = (vertexCount / 2) * instanceCount;
    let radialSegments: number;
    switch (this.options.primitivesQuality) {
      case 'auto':
        if (cylinderCount < 2000) radialSegments = 36;
        else if (cylinderCount < 20000) radialSegments = 24;
        else radialSegments = 12;
        break;
      case 'high':
        radialSegments = 36;
        break;
      case 'medium':
        radialSegments = 24;
        break;
      case 'low':
        radialSegments = 12;
        break;
      default:
        assertUnreachable(this.options.primitivesQuality);
    }

    const vertexMapping: number[] = [];

    for (let instanceIndex = 0; instanceIndex < instanceCount; ++instanceIndex) {
      const state = MeshBuilder.createState(512, 256);

      // per cylinder its start's data vertex `i`
      for (let i = 0; i < vertexCount; i += 2) {
        const o = (i / 2) * CylinderStride;
        v3fromArray(start, data, o);
        v3fromArray(end, data, o + 4);
        v3sub(dir, end, start);

        const group = floatBitsToInt32(data[o + 3]);
        const radius = MeshExporter.getSize(values, instanceIndex, group, i) * data[o + 7];
        const cap = data[o + 8];
        let topCap = cap === 1 || cap === 3;
        let bottomCap = cap >= 2;
        if (v3dot(v3unitY, dir) > 0) {
          [bottomCap, topCap] = [topCap, bottomCap];
        }
        const cylinderProps = { radiusTop: radius, radiusBottom: radius, topCap, bottomCap, radialSegments };
        const vertexOffset = state.vertices.elementCount;
        addCylinder(state, start, end, 1, cylinderProps);

        if (instanceIndex === 0) {
          for (let vi = vertexOffset; vi < state.vertices.elementCount; ++vi) {
            vertexMapping.push(i);
          }
        }
      }

      meshes.push(MeshBuilder.getMesh(state));
    }

    await this.addMeshWithColors({
      mesh: undefined,
      meshes,
      values,
      isGeoTexture: false,
      mode: 'triangles',
      graphics: graphics,
      ctx,
      vertexMapping,
    });
  }

  /**
   * Tubes drawn from control points (a cartoon's trace, `tryUseGpu`): the surface their vertex stage makes, built here
   * at a grid by the quality (the finest at `high`; at `auto` the more points in all that is exported, the coarser: a
   * large structure's chains are objects of their own, each of few)
   */
  private async addTubes(values: TubesValues, graphics: GraphicsContext, ctx: RuntimeContext) {
    const data = values.tTube.ref.value.array;
    const pointCount = values.uVertexCount.ref.value;
    let level: number;
    switch (this.options.primitivesQuality) {
      case 'auto':
        level = this.tubePoints < 20000 ? 0 : this.tubePoints < 100000 ? 1 : this.tubePoints < 400000 ? 2 : 3;
        break;
      case 'high':
        level = 0;
        break;
      case 'medium':
        level = 1;
        break;
      case 'low':
        level = 2;
        break;
      default:
        assertUnreachable(this.options.primitivesQuality);
    }
    const mesh = createTubeMesh(data, pointCount, level);
    if (mesh.triangleCount === 0) return;
    await this.addMeshWithColors({
      mesh: {
        vertices: mesh.vertices,
        normals: mesh.normals,
        indices: mesh.indices,
        groups: mesh.groups,
        vertexCount: mesh.vertexCount,
        drawCount: mesh.triangleCount * 3,
        // data by vertex is by control point
        vertexMapping: mesh.points,
      },
      meshes: undefined,
      values,
      isGeoTexture: false,
      mode: 'triangles',
      graphics,
      ctx,
    });
  }

  private async addTextureMesh(values: TextureMeshValues, graphics: GraphicsContext, ctx: RuntimeContext) {
    const arena = ArenaSurface.fromValues(values);
    if (arena && graphics.compute) {
      // in pages of the vertex arena (WebGPU): the count read back, the vertices gathered from the pages
      const read = await MeshExporter.readArena(arena, values, graphics);
      if (!read) return;
      const { vertices, normals, groups, vertexCount, localIndices } = read;
      // data by vertex by a vertex's index in its surface, its capacity per instance (`uIsoVertexCapacity`)
      const dataVertexCount = values.uIsoVertexCapacity.ref.value;
      await this.addMeshWithColors({
        mesh: {
          vertices,
          normals,
          indices: undefined,
          groups,
          vertexCount,
          drawCount: vertexCount,
          dataIndices: localIndices,
          dataVertexCount,
        },
        meshes: undefined,
        values,
        isGeoTexture: true,
        mode: 'triangles',
        graphics,
        ctx,
      });
      return;
    }
    const [position, normal, group] = await Promise.all([
      readTexture(graphics, values.tPosition),
      readTexture(graphics, values.tNormal),
      readTexture(graphics, values.tGroup),
    ]);
    // positions and normals are float textures, groups rgba8 or float
    const vertices = position.array as Float32Array;
    const normals = normal.array as Float32Array;
    const groups = group.array;

    const vertexCount = values.uVertexCount.ref.value;
    const drawCount = values.drawCount.ref.value;

    await this.addMeshWithColors({
      mesh: { vertices, normals, indices: undefined, groups, vertexCount, drawCount },
      meshes: undefined,
      values,
      isGeoTexture: true,
      mode: 'triangles',
      graphics,
      ctx,
    });
  }

  add(renderObject: GraphicsRenderObject, graphics: GraphicsContext, ctx: RuntimeContext): Promise<void> {
    return this.addAll([renderObject], graphics, ctx);
  }

  /**
   * Adds `renderObjects` as they are now: what is written of all of them is copied, or its read from the GPU begun,
   * before the first wait, so that one gone or made anew, or a level of detail let go, while others are written is
   * neither lost nor written twice. But of a surface in the vertex arena extracted again meanwhile: written as it is
   * at its turn. `onObject` called before each is written (a merged object's members each)
   */
  async addAll(
    renderObjects: readonly GraphicsRenderObject[],
    graphics: GraphicsContext,
    ctx: RuntimeContext,
    onObject?: (index: number, count: number) => Promise<void> | void,
  ): Promise<void> {
    const objects: GraphicsRenderObject[] = [];
    for (const o of renderObjects) this.collect(o, objects);
    const copies: ArrayCopies = new Map();
    const captures: (Capture | undefined)[] = [];
    try {
      this.tubePoints = 0;
      for (const o of objects) {
        if (o.type !== 'tubes') continue;
        const { uVertexCount, instanceCount } = o.values as TubesValues;
        this.tubePoints += uVertexCount.ref.value * instanceCount.ref.value;
      }
      for (const o of objects) captures.push(capture(o, graphics, copies));
      copies.clear();
      await Promise.all(captures.map((c) => c!.values));
      for (let i = 0, il = captures.length; i < il; ++i) {
        await onObject?.(i, il);
        const { object, arena, generation, release, values } = captures[i]!;
        // its count read back first: too large for the room made, the surface is extracted again
        if (arena) await graphics.resources.pending.whenReady();
        const current =
          arena && arena.extraction !== generation && arena.active.ref.value
            ? capture(object, graphics, new Map())
            : undefined;
        try {
          const v = await (current?.values ?? values);
          await this.addObject({ ...object, values: v } as GraphicsRenderObject, graphics, ctx);
        } finally {
          current?.release?.();
        }
        // not kept past its turn
        release?.();
        captures[i] = undefined;
      }
    } finally {
      for (const c of captures) c?.release?.();
    }
  }

  /** the control points of the tubes being added, over all objects and instances (`addTubes`) */
  private tubePoints = 0;

  /** the objects written of `renderObject` into `out` */
  private collect(renderObject: GraphicsRenderObject, out: GraphicsRenderObject[]) {
    if (!renderObject.state.visible && !this.options.includeHidden) return;
    // a merged object's values are its members' in segments (group and layer offsets per member): its members are
    // exported, each with its own values
    if (isMergedRenderObject(renderObject)) {
      for (const member of getFinestMergedMembers(renderObject)) this.collect(member, out);
      return;
    }
    if (renderObject.values.drawCount.ref.value === 0) return;
    if (renderObject.values.instanceCount.ref.value === 0) return;
    // a level of detail that is a geometry of its own: the finest one made of what it shows alone
    const levels = (renderObject.values as { lodLevels?: ValueCell<LodLevelsValue> }).lodLevels?.ref.value;
    if (isCoarserLevelGeometry(levels)) return;
    out.push(renderObject);
  }

  private async addObject(renderObject: GraphicsRenderObject, graphics: GraphicsContext, ctx: RuntimeContext) {
    switch (renderObject.type) {
      case 'mesh':
        return this.addMesh(renderObject.values as MeshValues, graphics, ctx);
      case 'lines':
        return this.addLines(renderObject.values as LinesValues, graphics, ctx);
      case 'points':
        return this.addPoints(renderObject.values as PointsValues, graphics, ctx);
      case 'spheres':
        return this.addSpheres(renderObject.values as SpheresValues, graphics, ctx);
      case 'cylinders':
        return this.addCylinders(renderObject.values as CylindersValues, graphics, ctx);
      case 'texture-mesh':
        return this.addTextureMesh(renderObject.values as TextureMeshValues, graphics, ctx);
      case 'tubes':
        return this.addTubes(renderObject.values as TubesValues, graphics, ctx);
    }
  }

  protected options = {
    includeHidden: false,
    linesAsTriangles: false,
    pointsAsTriangles: false,
    primitivesQuality: 'auto' as 'auto' | 'high' | 'medium' | 'low',
  };

  abstract getData(ctx: RuntimeContext): Promise<D>;

  abstract getBlob(ctx: RuntimeContext): Promise<Blob>;
}
