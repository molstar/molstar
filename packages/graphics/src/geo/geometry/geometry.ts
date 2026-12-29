/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mesh } from './mesh/mesh.js';
import { Points } from './points/points.js';
import { Text, TextStride } from './text/text.js';
import type { RenderableState } from '@molstar/graphics/gl/renderable';
import type { LocationIterator } from '../util/location-iterator.js';
import type { ColorType } from '@molstar/graphics/theme/color';
import type { SizeType } from '@molstar/graphics/theme/size';
import { Lines, LineStride } from './lines/lines.js';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DirectVolume } from './direct-volume/direct-volume.js';
import type { Color } from '@molstar/core/util/color';
import { Spheres } from './spheres/spheres.js';
import { arrayMax } from '@molstar/core/util/array';
import { getPositionGroupGroupCount } from './center-group.js';
import type { TransformData } from './transform-data.js';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GeometryRequest } from './request.js';
import type { RenderObjectValues } from '@molstar/graphics/gl/render-object';
import { TextureMesh } from './texture-mesh/texture-mesh.js';
import { Image } from './image/image.js';
import { CylinderStride, Cylinders } from './cylinders/cylinders.js';
import { TubeStride, Tubes } from './tubes/tubes.js';
import { GaussianSplats } from './gaussian-splats/gaussian-splats.js';
import { arrayMaxPackedIntToRGBA } from '@molstar/core/util/number-packing';

export type GeometryKind =
  | 'mesh'
  | 'points'
  | 'spheres'
  | 'cylinders'
  | 'tubes'
  | 'text'
  | 'lines'
  | 'direct-volume'
  | 'image'
  | 'texture-mesh'
  | 'gaussian-splats';

export type Geometry<T extends GeometryKind = GeometryKind> = T extends 'mesh'
  ? Mesh
  : T extends 'points'
    ? Points
    : T extends 'spheres'
      ? Spheres
      : T extends 'cylinders'
        ? Cylinders
        : T extends 'tubes'
          ? Tubes
          : T extends 'text'
            ? Text
            : T extends 'lines'
              ? Lines
              : T extends 'direct-volume'
                ? DirectVolume
                : T extends 'image'
                  ? Image
                  : T extends 'texture-mesh'
                    ? TextureMesh
                    : T extends 'gaussian-splats'
                      ? GaussianSplats
                      : never;

type GeometryParams<T extends GeometryKind> = T extends 'mesh'
  ? Mesh.Params
  : T extends 'points'
    ? Points.Params
    : T extends 'spheres'
      ? Spheres.Params
      : T extends 'cylinders'
        ? Cylinders.Params
        : T extends 'tubes'
          ? Tubes.Params
          : T extends 'text'
            ? Text.Params
            : T extends 'lines'
              ? Lines.Params
              : T extends 'direct-volume'
                ? DirectVolume.Params
                : T extends 'image'
                  ? Image.Params
                  : T extends 'texture-mesh'
                    ? TextureMesh.Params
                    : T extends 'gaussian-splats'
                      ? GaussianSplats.Params
                      : never;

export interface GeometryUtils<
  G extends Geometry,
  P extends PD.Params = GeometryParams<G['kind']>,
  V = RenderObjectValues<G['kind']>,
> {
  Params: P;
  createEmpty(geometry?: G): G;
  createValues(
    geometry: G,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<P>,
  ): V;
  /**
   * The cells of `createValues` a merged member owns: from the geometry, its transform, locations and theme (the
   * rest from `createTemplateValues`); kinds that do not split omit both
   */
  createMemberValues?(
    geometry: G,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<P>,
  ): Partial<V>;
  /** The member cells that read props too (`createMemberValues`): made again per member where these props change */
  readonly MemberPropKeys?: readonly string[];
  /**
   * The cells of `createValues` not a member's (`createMemberValues`): from the props alone, and the empty layers'
   * beside their record cells; a merged visual's template for its members, the same for each of these props
   */
  createTemplateValues?(props: PD.Values<P>): Partial<V>;
  createValuesSimple(
    geometry: G,
    props: Partial<PD.Values<P>>,
    colorValue: Color,
    sizeValue: number,
    transform?: TransformData,
  ): V;
  updateValues(values: V, props: PD.Values<P>): void;
  updateBoundingSphere(values: V, geometry: G): void;
  createRenderableState(props: PD.Values<P>): RenderableState;
  updateRenderableState(state: RenderableState, props: PD.Values<P>): void;
  createPositionIterator(geometry: G, transform: TransformData): LocationIterator;
  /**
   * Readies data of `geometry` that creating or updating values needs (`request`, e.g. GPU data read back for the
   * position iterator); undefined when there is nothing to do, so that updates stay synchronous (kinds whose data is on
   * the CPU omit it)
   */
  prepare?(geometry: G, request: GeometryRequest, graphics: GraphicsContext | undefined): Promise<void> | undefined;
  /**
   * False where `geometry` relies on what `graphics` lacks (e.g. a mesh with varying groups without flat
   * interpolation), see `makeCompatible`; kinds without such dependencies omit it
   */
  isCompatible?(geometry: G, graphics: GraphicsContext): boolean;
  /** Changes `geometry` in place so that it draws correctly with `graphics` (where `isCompatible` is false) */
  makeCompatible?(geometry: G, graphics: GraphicsContext): void;
}

export namespace Geometry {
  export type Params<G extends Geometry> = GeometryParams<G['kind']>;

  export function getDrawCount(geometry: Geometry): number {
    switch (geometry.kind) {
      case 'mesh':
        return geometry.triangleCount * 3;
      case 'points':
        return geometry.pointCount * 2 * 3;
      case 'spheres':
        return geometry.sphereCount * 2 * 3;
      case 'cylinders':
        return geometry.cylinderCount * 2 * 3;
      case 'tubes':
        return Tubes.getDrawCount(geometry);
      case 'text':
        return geometry.charCount * 2 * 3;
      case 'lines':
        return geometry.lineCount * 2 * 3;
      case 'direct-volume':
        return 12 * 3;
      case 'image':
        return 2 * 3;
      case 'texture-mesh':
        return geometry.vertexCount;
      case 'gaussian-splats':
        return geometry.splatCount * 2 * 3;
    }
  }

  /**
   * The data vertices: the values of 'vertex' and 'vertexInstance' color, size and layers per instance (the shaders'
   * `uVertexCount`), not the drawn vertices; one per sphere, point, splat and text item, a start and an end per cylinder and
   * line
   */
  export function getVertexCount(geometry: Geometry): number {
    switch (geometry.kind) {
      case 'mesh':
        return geometry.vertexCount;
      case 'points':
        return geometry.pointCount;
      case 'spheres':
        return geometry.sphereCount;
      case 'cylinders':
        return geometry.cylinderCount * 2;
      case 'tubes':
        return geometry.pointCount;
      case 'text':
        return geometry.charCount;
      case 'lines':
        return geometry.lineCount * 2;
      case 'direct-volume':
        const [x, y, z] = geometry.gridDimension.ref.value;
        return x * y * z;
      case 'image':
        return 4;
      case 'texture-mesh':
        return geometry.vertexCount;
      case 'gaussian-splats':
        return geometry.splatCount;
    }
  }

  export function getGroupCount(geometry: Geometry): number {
    switch (geometry.kind) {
      case 'points':
        return getPositionGroupGroupCount(geometry.positionGroup.ref.value, geometry.pointCount);
      case 'spheres':
        // quantized centers: sphere `i` of group `i`
        if (geometry.sites) return geometry.sphereCount;
        return getPositionGroupGroupCount(geometry.positionGroup.ref.value, geometry.sphereCount);
      case 'cylinders':
        // between quantized centers: a group a center
        if (geometry.sites) return geometry.sites.siteCount;
        return getPositionGroupGroupCount(geometry.cylinderData.ref.value, geometry.cylinderCount, CylinderStride);
      case 'tubes':
        return getPositionGroupGroupCount(geometry.pointData.ref.value, geometry.pointCount, TubeStride);
      case 'lines':
        if (geometry.arena.active.ref.value) return geometry.arena.groupCount;
        return getPositionGroupGroupCount(geometry.lineData.ref.value, geometry.lineCount, LineStride);
      case 'text':
        return getPositionGroupGroupCount(geometry.textData.ref.value, geometry.charCount, TextStride);
      case 'mesh':
        return getDrawCount(geometry) === 0 ? 0 : arrayMax(geometry.groupBuffer.ref.value) + 1;
      case 'direct-volume':
        return 1;
      case 'image':
        return arrayMaxPackedIntToRGBA(geometry.groupTexture.ref.value.array, 4) + 1;
      case 'texture-mesh':
        return geometry.groupCount;
      case 'gaussian-splats':
        return getPositionGroupGroupCount(geometry.positionGroup.ref.value, geometry.splatCount);
    }
  }

  export function getUtils<G extends Geometry>(geometry: G): GeometryUtils<G> {
    // TODO avoid casting
    switch (geometry.kind) {
      case 'mesh':
        return Mesh.Utils as any;
      case 'points':
        return Points.Utils as any;
      case 'spheres':
        return Spheres.Utils as any;
      case 'cylinders':
        return Cylinders.Utils as any;
      case 'tubes':
        return Tubes.Utils as any;
      case 'text':
        return Text.Utils as any;
      case 'lines':
        return Lines.Utils as any;
      case 'direct-volume':
        return DirectVolume.Utils as any;
      case 'image':
        return Image.Utils as any;
      case 'texture-mesh':
        return TextureMesh.Utils as any;
      case 'gaussian-splats':
        return GaussianSplats.Utils as any;
    }
  }

  export function getGranularity<T extends ColorType | SizeType>(locationIt: LocationIterator, granularity: T) {
    return granularity === 'instance' && locationIt.nonInstanceable ? 'group' : granularity;
  }
}
