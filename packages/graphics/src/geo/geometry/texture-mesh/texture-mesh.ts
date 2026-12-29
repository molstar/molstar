/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Cai Huiyu <szmun.caihy@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import { ValueCell } from '@molstar/core/util';
import { Box3D, Sphere3D } from '@molstar/core/math/geometry';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { LocationIterator, PositionLocation } from '../../util/location-iterator.js';
import { type TransformData, getInstanceRows, getInstanceTransforms } from '../transform-data.js';
import { createColors } from '../color-data.js';
import { createMarkers } from '../marker-data.js';
import type { GeometryUtils } from '../geometry.js';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { Color } from '@molstar/core/util/color';
import { BaseGeometry, resolveInstanceGranularity } from '../base.js';
import { createEmptyLayersMember, createEmptyLayersShared } from '../empty-layers.js';
import type { TextureMeshValues } from '@molstar/graphics/gl/renderable/texture-mesh';
import { calculateInstancesBoundingSphere } from '@molstar/graphics/gl/renderable/util';
import { createNullTexture, isNullTexture, type Texture } from '@molstar/graphics/gl/texture';
import { type Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { NullLocation } from '@molstar/model/model/location';
import type { RenderableState } from '@molstar/graphics/gl/renderable';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GeometryRequest } from '../request.js';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { ArenaAllocation } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { ArenaSurface } from '../arena-surface.js';
import type { LodLevelsValue } from '../lod-levels.js';
import { createInteriorValues, getInteriorParam, updateInteriorValues } from '../interior.js';
import { getAnimationParam, createAnimationValues, updateAnimationValues } from '../animation.js';
import { createSiteColorMemberValues, createSiteColorPropValues } from '@molstar/graphics/gl/renderable/site-color';

export interface TextureMesh {
  readonly kind: 'texture-mesh';

  /** Number of vertices in the texture-mesh, an upper bound with `drawIndirect` */
  vertexCount: number;
  /** Number of groups in the texture-mesh */
  groupCount: number;

  readonly geoTextureDim: ValueCell<Vec2>;
  readonly vertexTexture: ValueCell<Texture>;
  readonly groupTexture: ValueCell<Texture>;
  readonly normalTexture: ValueCell<Texture>;
  readonly varyingGroup: ValueCell<boolean>;
  readonly doubleBuffer: TextureMesh.DoubleBuffer;
  /** `vertexCount`, shared with the render values (`drawCount`, `uVertexCount`) */
  readonly vertexCountCell: ValueCell<number>;
  /**
   * The vertices of an isosurface in pages of the vertex arena (WebGPU, `extractArenaIsosurface`), drawn from it
   * where `arena.active` instead of the textures (then null textures); its surface is kept for the next extraction and
   * its pages returned by `TextureMesh.destroy`
   */
  readonly arena: ArenaSurface;
  /**
   * The distances it is drawn over where it is one level of detail of several surfaces' (`applySurfaceLevel`: a surface
   * a grid, each its own geometry); none: at any
   */
  readonly lodLevels: ValueCell<LodLevelsValue>;

  readonly boundingSphere: Sphere3D;

  /** The render values' `meta`: with the arena for what reads them without the geometry (`ArenaSurface.fromValues`) */
  readonly meta: {
    readonly arena: ArenaSurface;
    /** The vertices and normals of the textures read back for the position iterator (`TextureMesh.Utils.prepare`) */
    vertexData?: { vertices: Float32Array; normals: Float32Array };
    /**
     * A box holding every untransformed vertex (e.g. the grid the surface was extracted from), which lets layer
     * smoothing leave out the instances a layer does not reach (`getTextureMeshSplatInstances`); unknown: all drawn
     */
    vertexBox?: Box3D;
    [k: string]: unknown;
  };
}

export namespace TextureMesh {
  /** The textures of the mesh (WebGL), two sets used in turn: one drawn while the other is filled */
  export class DoubleBuffer {
    private index = 0;
    private textures: ({ vertex: Texture; group: Texture; normal: Texture } | undefined)[] = [];

    /**
     * The textures to reuse (WebGL); textures of another graphics context than `graphics` (e.g. before a backend
     * switch, or a restore that replaced the context) are not reused, nor destroyed (their context does it)
     */
    get(graphics: GraphicsContext) {
      if (this.textures.some((t) => t && !graphics.resources.ownsTexture(t.vertex))) {
        this.textures = [];
        this.index = 0;
      }
      return this.textures[this.index];
    }

    /** Forgets the textures (the mesh filled into the vertex arena instead): of the previous context, not destroyed */
    dropTextures() {
      this.textures = [];
      this.index = 0;
    }

    set(vertex: Texture, group: Texture, normal: Texture) {
      this.textures[this.index] = Object.assign(this.textures[this.index] || {}, {
        vertex,
        group,
        normal,
      });
      this.index = (this.index + 1) % 2;
    }

    destroy() {
      for (const buffer of this.textures) {
        buffer!.vertex.destroy();
        buffer!.group.destroy();
        buffer!.normal.destroy();
      }
      this.dropTextures();
    }
  }

  export function create(
    vertexCount: number,
    groupCount: number,
    vertexTexture: Texture,
    groupTexture: Texture,
    normalTexture: Texture,
    boundingSphere: Sphere3D,
    textureMesh?: TextureMesh,
  ): TextureMesh {
    const width = vertexTexture.getWidth();
    const height = vertexTexture.getHeight();
    if (textureMesh) {
      textureMesh.vertexCount = vertexCount;
      textureMesh.groupCount = groupCount;
      textureMesh.meta.vertexData = undefined;
      textureMesh.meta.vertexBox = undefined;
      ValueCell.updateIfChanged(textureMesh.vertexCountCell, vertexCount);
      ValueCell.update(textureMesh.geoTextureDim, Vec2.set(textureMesh.geoTextureDim.ref.value, width, height));
      ValueCell.update(textureMesh.vertexTexture, vertexTexture);
      ValueCell.update(textureMesh.groupTexture, groupTexture);
      ValueCell.update(textureMesh.normalTexture, normalTexture);
      textureMesh.doubleBuffer.set(vertexTexture, groupTexture, normalTexture);
      // last filled into the vertex arena (before a switch to WebGL, or emptied): the textures now; the surface kept in
      // the arena is reused or returned by `destroy`
      textureMesh.arena.deactivate();
      Sphere3D.copy(textureMesh.boundingSphere, boundingSphere);
      return textureMesh;
    } else {
      const arena = new ArenaSurface('triangles');
      return {
        kind: 'texture-mesh',
        vertexCount,
        groupCount,
        geoTextureDim: ValueCell.create(Vec2.create(width, height)),
        vertexTexture: ValueCell.create(vertexTexture),
        groupTexture: ValueCell.create(groupTexture),
        normalTexture: ValueCell.create(normalTexture),
        varyingGroup: ValueCell.create(false),
        doubleBuffer: new DoubleBuffer(),
        vertexCountCell: ValueCell.create(vertexCount),
        arena,
        lodLevels: ValueCell.create([] as LodLevelsValue),
        boundingSphere: Sphere3D.clone(boundingSphere),
        meta: { arena },
      };
    }
  }

  /**
   * The texture mesh of a surface in the vertex arena of `compute` (see `extractArenaIsosurface`), drawn indirectly;
   * `vertexCount` is an upper bound (for draws without the GPU count, e.g. multi-draw lists)
   */
  export function createFromArena(
    vertexCount: number,
    groupCount: number,
    surface: ArenaAllocation,
    compute: ComputeContext,
    boundingSphere: Sphere3D,
    textureMesh?: TextureMesh,
  ): TextureMesh {
    let mesh: TextureMesh;
    if (textureMesh) {
      mesh = textureMesh;
      mesh.vertexCount = vertexCount;
      mesh.groupCount = groupCount;
      mesh.meta.vertexData = undefined;
      mesh.meta.vertexBox = undefined;
      ValueCell.updateIfChanged(mesh.vertexCountCell, vertexCount);
      Sphere3D.copy(mesh.boundingSphere, boundingSphere);
      // last filled into textures (before a switch from WebGL): of the previous context, not destroyed (it does it)
      if (!isNullTexture(mesh.vertexTexture.ref.value)) {
        const nullTexture = createNullTexture();
        ValueCell.update(mesh.vertexTexture, nullTexture);
        ValueCell.update(mesh.groupTexture, nullTexture);
        ValueCell.update(mesh.normalTexture, nullTexture);
        mesh.doubleBuffer.dropTextures();
      }
    } else {
      const nullTexture = createNullTexture();
      mesh = create(vertexCount, groupCount, nullTexture, nullTexture, nullTexture, boundingSphere);
    }
    mesh.arena.bind(surface, compute, groupCount);
    return mesh;
  }

  /** Destroys the textures of the mesh and returns its pages of the vertex arena */
  export function destroy(textureMesh: TextureMesh) {
    textureMesh.doubleBuffer.destroy();
    textureMesh.arena.destroy();
  }

  /**
   * The box of the points of a grid of `gridDim` points placed by `transform`, which holds every vertex of an isosurface
   * extracted from it (marching cubes puts them on the edges between grid points), for `meta.vertexBox`
   */
  export function getGridVertexBox(gridDim: Vec3, transform: Mat4) {
    const box = Box3D.create(Vec3.create(0, 0, 0), Vec3.create(gridDim[0] - 1, gridDim[1] - 1, gridDim[2] - 1));
    return Box3D.transform(box, box, transform);
  }

  /**
   * The vertices read back where the position iterator is used (see `createPositionIterator`), once they are final (a
   * mesh in the vertex arena may be extracted again with the exact count)
   */
  function prepare(textureMesh: TextureMesh, request: GeometryRequest, graphics: GraphicsContext | undefined) {
    if (!request.positions) return;
    if (textureMesh.arena.active.ref.value) return textureMesh.arena.prepare(graphics, textureMesh.vertexCount);
    if (!graphics || textureMesh.meta.vertexData) return;
    return readVertexData(textureMesh, graphics);
  }

  /** Reads the vertices and normals of the textures back into `meta.vertexData`, for the position iterator */
  async function readVertexData(textureMesh: TextureMesh, graphics: GraphicsContext) {
    const [vertices, normals] = await Promise.all([
      graphics.readTextureData(textureMesh.vertexTexture.ref.value),
      graphics.readTextureData(textureMesh.normalTexture.ref.value),
    ]);
    textureMesh.meta.vertexData = {
      vertices: vertices.array as Float32Array,
      normals: normals.array as Float32Array,
    };
  }

  /** Updates the vertex count (an upper bound in the vertex arena) after the textures were resized */
  export function setVertexCount(textureMesh: TextureMesh, vertexCount: number) {
    const texture = textureMesh.vertexTexture.ref.value;
    textureMesh.vertexCount = vertexCount;
    textureMesh.meta.vertexData = undefined;
    ValueCell.updateIfChanged(textureMesh.vertexCountCell, vertexCount);
    ValueCell.update(
      textureMesh.geoTextureDim,
      Vec2.set(textureMesh.geoTextureDim.ref.value, texture.getWidth(), texture.getHeight()),
    );
  }

  export function createEmpty(textureMesh?: TextureMesh): TextureMesh {
    const vt = textureMesh ? textureMesh.vertexTexture.ref.value : createNullTexture();
    const gt = textureMesh ? textureMesh.groupTexture.ref.value : createNullTexture();
    const nt = textureMesh ? textureMesh.normalTexture.ref.value : createNullTexture();
    const bs = textureMesh ? textureMesh.boundingSphere : Sphere3D();
    return create(0, 0, vt, gt, nt, bs, textureMesh);
  }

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
    solidInterior: PD.Boolean(false, {
      ...BaseGeometry.ShadingCategory,
      description: 'Render a solid cap where the camera near plane or a clip object cuts a closed surface',
    }),
    bumpFrequency: PD.Numeric(0, { min: 0, max: 10, step: 0.1 }, BaseGeometry.ShadingCategory),
    bumpAmplitude: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }, BaseGeometry.ShadingCategory),
    interior: getInteriorParam(),
    animation: getAnimationParam(),
  };
  export type Params = typeof Params;

  /** The member cells that read props too (`createMemberValues`): by the instance granularity */
  const MemberPropKeys = ['uInstanceGranularity', 'markerType', 'tMarker'];

  export const Utils: GeometryUtils<TextureMesh, Params> = {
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
    prepare,
    // drawn from the vertex arena of the previous context (a restore, a backend switch): extracted again on this one
    isCompatible: (textureMesh, graphics) => textureMesh.arena.isCompatible(graphics),
  };

  /**
   * The position iterator reads the vertices from `meta.vertexData`, read back asynchronously before (`prepare`, for a
   * request with `positions`); without them its locations are `NullLocation`. Of the vertex arena by their index in the
   * surface (`arena.localPositions`, `vertexCapacity` of them), as the shader reads data by vertex (`isoLocalIndex`):
   * not in the items' order of the read back, slots drawn by none `NullLocation`
   */
  function createPositionIterator(textureMesh: TextureMesh, transform: TransformData): LocationIterator {
    const { arena } = textureMesh;
    const inArena = arena.active.ref.value;
    // looked up per call: the read back may follow the creation of the iterator (e.g. a new color theme)
    const getData = (): { vertices: Float32Array; normals: Float32Array; present?: Uint8Array } | undefined =>
      inArena ? arena.localPositions : textureMesh.meta.vertexData;

    const groupCount = inArena ? arena.vertexCapacity.ref.value : textureMesh.vertexCount;
    const instanceCount = transform.instanceCount.ref.value;
    const location = PositionLocation();
    const p = location.position;
    const n = location.normal;
    const t = getInstanceTransforms(transform);
    // the instance's row: the grid stores them in its order (`getInstanceRows`)
    const rows = getInstanceRows(transform);
    const local = Vec3();
    const getLocation = (groupIndex: number, instanceIndex: number) => {
      const data = getData();
      if (!data || (data.present && !data.present[groupIndex])) return NullLocation;
      const { vertices, normals } = data;
      if (instanceIndex < 0) {
        Vec3.fromArray(p, vertices, groupIndex * 4);
        Vec3.fromArray(n, normals, groupIndex * 4);
      } else {
        const row = rows ? rows[instanceIndex] : instanceIndex;
        InstanceTransforms.getPoint(t, row, Vec3.fromArray(local, vertices, groupIndex * 4), p);
        InstanceTransforms.getDirection(t, row, Vec3.fromArray(local, normals, groupIndex * 4), n);
      }
      return location;
    };
    return LocationIterator(groupCount, instanceCount, 1, getLocation);
  }

  function createValues(
    textureMesh: TextureMesh,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<Params>,
  ): TextureMeshValues {
    return {
      ...createMemberValues(textureMesh, transform, locationIt, theme, props),
      ...createPropValues(props),
      ...createEmptyLayersShared(),
    } as TextureMeshValues;
  }

  /**
   * The cells of `createValues` from the texture mesh, its transform, locations and theme: a merged member's own (the
   * rest its visual's template's, `createPropValues` and the empty layers' shared cells); those reading props too in
   * `MemberPropKeys`
   */
  function createMemberValues(
    textureMesh: TextureMesh,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<Params>,
  ) {
    const { instanceCount, groupCount } = locationIt;
    const positionIt = Utils.createPositionIterator(textureMesh, transform);

    const color = createColors(locationIt, positionIt, theme.color);
    const marker = resolveInstanceGranularity(props.instanceGranularity, groupCount, instanceCount)
      ? createMarkers(instanceCount, 'instance')
      : createMarkers(instanceCount * groupCount, 'groupInstance');

    const counts = {
      drawCount: textureMesh.vertexCount,
      vertexCount: textureMesh.vertexCount,
      groupCount,
      instanceCount,
    };

    const invariantBoundingSphere = Sphere3D.clone(textureMesh.boundingSphere);
    const boundingSphere = calculateInstancesBoundingSphere(invariantBoundingSphere, getInstanceTransforms(transform));

    return {
      uGeoTexDim: textureMesh.geoTextureDim,
      tPosition: textureMesh.vertexTexture,
      tGroup: textureMesh.groupTexture,
      tNormal: textureMesh.normalTexture,
      dVaryingGroup: textureMesh.varyingGroup,

      boundingSphere: ValueCell.create(boundingSphere),
      invariantBoundingSphere: ValueCell.create(invariantBoundingSphere),
      uInvariantBoundingSphere: ValueCell.create(Vec4.ofSphere(invariantBoundingSphere)),

      ...color,
      ...marker,
      ...createEmptyLayersMember(),
      // set by a particle target (`setTargetSiteColor`)
      ...createSiteColorMemberValues(),
      ...transform,

      ...BaseGeometry.createCountValues(props, counts),
      drawCount: textureMesh.vertexCountCell,
      uVertexCount: textureMesh.vertexCountCell,
      drawIndirect: textureMesh.arena.drawIndirect,
      lodLevels: textureMesh.lodLevels,
      dIsoArena: textureMesh.arena.active,
      sIsoTable: textureMesh.arena.table,
      uIsoTableBase: textureMesh.arena.tableBase,
      uIsoVertexCapacity: textureMesh.arena.vertexCapacity,
      sIsoVertices: textureMesh.arena.vertices,
      sIsoPageIndex: textureMesh.arena.pageIndex,
      isoIndices: textureMesh.arena.triangles,
      meta: ValueCell.create(textureMesh.meta),
    };
  }

  /** The cells of `createValues` from the props alone: a merged visual's template for its members */
  function createPropValues(props: PD.Values<Params>) {
    return {
      dGeometryType: ValueCell.create('textureMesh'),
      ...BaseGeometry.createPropValues(props),
      uDoubleSided: ValueCell.create(props.doubleSided),
      dFlatShaded: ValueCell.create(props.flatShaded),
      dFlipSided: ValueCell.create(props.flipSided),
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
      ...createInteriorValues(props.interior),
      ...createAnimationValues(props.animation),
      ...createSiteColorPropValues(),
    };
  }

  function createValuesSimple(
    textureMesh: TextureMesh,
    props: Partial<PD.Values<Params>>,
    colorValue: Color,
    sizeValue: number,
    transform?: TransformData,
  ) {
    const s = BaseGeometry.createSimple(colorValue, sizeValue, transform);
    const p = { ...PD.getDefaultValues(Params), ...props };
    return createValues(textureMesh, s.transform, s.locationIterator, s.theme, p);
  }

  function updateValues(values: TextureMeshValues, props: PD.Values<Params>) {
    BaseGeometry.updateValues(values, props);
    ValueCell.updateIfChanged(values.uDoubleSided, props.doubleSided);
    ValueCell.updateIfChanged(values.dFlatShaded, props.flatShaded);
    ValueCell.updateIfChanged(values.dFlipSided, props.flipSided);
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
    updateInteriorValues(values, props.interior);
    updateAnimationValues(values, props.animation);
  }

  function updateBoundingSphere(values: TextureMeshValues, textureMesh: TextureMesh) {
    const invariantBoundingSphere = Sphere3D.clone(textureMesh.boundingSphere);
    const boundingSphere = calculateInstancesBoundingSphere(invariantBoundingSphere, getInstanceTransforms(values));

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
