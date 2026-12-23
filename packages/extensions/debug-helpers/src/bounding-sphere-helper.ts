/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  createRenderObject,
  type GraphicsRenderObject,
  getNextMaterialId,
  getMergedMembers,
  isMergedRenderObject,
  type MergedGraphicsRenderObject,
} from '@molstar/graphics/gl/render-object';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Scene } from '@molstar/graphics/gl/scene';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Color } from '@molstar/core/util/color';
import { ColorNames } from '@molstar/core/util/color/names';
import type { TransformData } from '@molstar/graphics/geo/geometry/transform-data';
import { sphereVertexCount } from '@molstar/graphics/geo/primitive/sphere';
import { ValueCell } from '@molstar/core/util';
import { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import type { DebugHelper } from '@molstar/graphics/canvas3d/helper/debug-registry';

export const BoundingSphereHelperParams = {
  sceneBoundingSpheres: PD.Boolean(false, { description: 'Show full scene bounding spheres.' }),
  visibleSceneBoundingSpheres: PD.Boolean(false, { description: 'Show visible scene bounding spheres.' }),
  objectBoundingSpheres: PD.Boolean(false, { description: 'Show bounding spheres of visible render objects.' }),
  instanceBoundingSpheres: PD.Boolean(false, { description: 'Show bounding spheres of visible instances.' }),
};
export type BoundingSphereHelperParams = typeof BoundingSphereHelperParams;
export type BoundingSphereHelperProps = PD.Values<BoundingSphereHelperParams>;

type BoundingSphereData = { boundingSphere: Sphere3D; renderObject: GraphicsRenderObject; mesh: Mesh };

export class BoundingSphereHelper implements DebugHelper<BoundingSphereHelperProps> {
  readonly scene: Scene;

  private readonly parent: Scene;
  private _props: BoundingSphereHelperProps;
  private objectsData = new Map<GraphicsRenderObject, BoundingSphereData>();
  private instancesData = new Map<GraphicsRenderObject, BoundingSphereData>();
  /**
   * the members of the merged objects as last read (`update`): `syncVisibility` runs in every frame and doesn't read
   * them again (a page store's are written out as read)
   */
  private mergedMembers = new Map<GraphicsRenderObject, readonly GraphicsRenderObject[]>();
  /** the objects whose members couldn't be written out, told once */
  private readonly unread = new WeakSet<GraphicsRenderObject>();
  private sceneData: BoundingSphereData | undefined;
  private visibleSceneData: BoundingSphereData | undefined;

  constructor(ctx: GraphicsContext, parent: Scene, props: Partial<BoundingSphereHelperProps>) {
    this.scene = Scene.create(ctx, 'blended');
    this.parent = parent;
    this._props = { ...PD.getDefaultValues(BoundingSphereHelperParams), ...props };
  }

  update() {
    const newSceneData = updateBoundingSphereData(
      this.scene,
      this.parent.boundingSphere,
      this.sceneData,
      ColorNames.lightgrey,
      sceneMaterialId,
    );
    if (newSceneData) this.sceneData = newSceneData;

    const newVisibleSceneData = updateBoundingSphereData(
      this.scene,
      this.parent.boundingSphereVisible,
      this.visibleSceneData,
      ColorNames.black,
      visibleSceneMaterialId,
    );
    if (newVisibleSceneData) this.visibleSceneData = newVisibleSceneData;

    const live = new Set<GraphicsRenderObject>();
    const mergedMembers = new Map<GraphicsRenderObject, readonly GraphicsRenderObject[]>();
    this.parent.forEach((r, ro) => {
      const objectData = this.objectsData.get(ro);
      const newObjectData = updateBoundingSphereData(
        this.scene,
        r.values.boundingSphere.ref.value,
        objectData,
        ColorNames.tomato,
        objectMaterialId,
      );
      if (newObjectData) this.objectsData.set(ro, newObjectData);

      live.add(ro);
      if (isMergedRenderObject(ro)) {
        // one instance-spheres entry per merged segment
        // (a page store's written out for it: where shown alone)
        if (ro.merged.source && !this._props.instanceBoundingSpheres) return;
        const members = this.readMembers(ro);
        mergedMembers.set(ro, members);
        for (const member of members) {
          this.updateInstancesData(member);
          live.add(member);
        }
      } else {
        this.updateInstancesData(ro);
      }
    });

    this.mergedMembers = mergedMembers;

    this.objectsData.forEach((objectData, ro) => {
      if (!this.parent.has(ro)) {
        this.scene.remove(objectData.renderObject);
        this.objectsData.delete(ro);
      }
    });
    this.instancesData.forEach((instanceData, ro) => {
      if (!live.has(ro)) {
        this.scene.remove(instanceData.renderObject);
        this.instancesData.delete(ro);
      }
    });

    this.scene.update(void 0, false);
    this.scene.commit();
  }

  /** `ro`'s members, none where there are too many copies to write out (thrown: a helper doesn't break a commit) */
  private readMembers(ro: MergedGraphicsRenderObject): readonly GraphicsRenderObject[] {
    if (this.unread.has(ro)) return [];
    try {
      return getMergedMembers(ro);
    } catch (e) {
      this.unread.add(ro);
      console.warn('No instance bounding spheres:', e);
      return [];
    }
  }

  private updateInstancesData(ro: GraphicsRenderObject) {
    const instanceData = this.instancesData.get(ro);
    const newInstanceData = updateBoundingSphereData(
      this.scene,
      ro.values.invariantBoundingSphere.ref.value,
      instanceData,
      ColorNames.skyblue,
      instanceMaterialId,
      {
        aTransform: ro.values.aTransform,
        matrix: ro.values.matrix,
        uObjectTransform: ro.values.uObjectTransform,
        transform: ro.values.transform,
        extraTransform: ro.values.extraTransform,
        hasExtraTransform: ro.values.hasExtraTransform,
        // a particle target's poses (`TransformData.poses`), none on objects without them
        poses: ro.values.poses ?? ValueCell.create(undefined),
        instancePoses: ro.values.instancePoses ?? ValueCell.create(undefined),
        uInstanceCount: ro.values.uInstanceCount,
        instanceCount: ro.values.instanceCount,
        aInstance: ro.values.aInstance,
        hasReflection: ro.values.hasReflection,
        instanceGrid: ro.values.instanceGrid,
        instanceCellSize: ro.values.instanceCellSize,
        instanceBatchSize: ro.values.instanceBatchSize,
      },
    );
    if (newInstanceData) this.instancesData.set(ro, newInstanceData);
  }

  syncVisibility() {
    if (this.sceneData) {
      this.sceneData.renderObject.state.visible = this._props.sceneBoundingSpheres;
    }

    if (this.visibleSceneData) {
      this.visibleSceneData.renderObject.state.visible = this._props.visibleSceneBoundingSpheres;
    }

    this.parent.forEach((_, ro) => {
      const objectData = this.objectsData.get(ro);
      if (objectData) objectData.renderObject.state.visible = ro.state.visible && this._props.objectBoundingSpheres;

      if (isMergedRenderObject(ro)) {
        for (const member of this.mergedMembers.get(ro) ?? []) {
          const instanceData = this.instancesData.get(member);
          if (instanceData)
            instanceData.renderObject.state.visible = ro.state.visible && this._props.instanceBoundingSpheres;
        }
      } else {
        const instanceData = this.instancesData.get(ro);
        if (instanceData)
          instanceData.renderObject.state.visible = ro.state.visible && this._props.instanceBoundingSpheres;
      }
    });
  }

  clear() {
    this.sceneData = undefined;
    this.objectsData.clear();
    this.mergedMembers.clear();
    this.scene.clear();
  }

  get isEnabled() {
    return (
      this._props.sceneBoundingSpheres ||
      this._props.visibleSceneBoundingSpheres ||
      this._props.objectBoundingSpheres ||
      this._props.instanceBoundingSpheres
    );
  }
  get props() {
    return this._props as Readonly<BoundingSphereHelperProps>;
  }

  setProps(props: Partial<BoundingSphereHelperProps>) {
    Object.assign(this._props, props);
    if (this.isEnabled) this.update();
  }
}

function updateBoundingSphereData(
  scene: Scene,
  boundingSphere: Sphere3D,
  data: BoundingSphereData | undefined,
  color: Color,
  materialId: number,
  transform?: TransformData,
) {
  if (!data || !Sphere3D.equals(data.boundingSphere, boundingSphere)) {
    const mesh = createBoundingSphereMesh(boundingSphere, data && data.mesh);
    const renderObject = data
      ? data.renderObject
      : createBoundingSphereRenderObject(mesh, color, materialId, transform);
    if (data) {
      ValueCell.updateIfChanged(renderObject.values.drawCount, Geometry.getDrawCount(mesh));
    } else {
      scene.add(renderObject);
    }
    return { boundingSphere: Sphere3D.clone(boundingSphere), renderObject, mesh };
  }
}

function createBoundingSphereMesh(boundingSphere: Sphere3D, mesh?: Mesh) {
  const detail = 2;
  const vertexCount = sphereVertexCount(detail);
  const builderState = MeshBuilder.createState(vertexCount, vertexCount / 2, mesh);
  if (boundingSphere.radius) {
    addSphere(builderState, boundingSphere.center, boundingSphere.radius, detail);
    // the balls around the extrema where they have them (`extremaRadius`)
    const er = Sphere3D.getExtremaRadius(boundingSphere) || boundingSphere.radius * 0.01;
    if (Sphere3D.hasExtrema(boundingSphere)) {
      for (const e of boundingSphere.extrema) addSphere(builderState, e, er, 0);
    }
  }
  return MeshBuilder.getMesh(builderState);
}

const sceneMaterialId = getNextMaterialId();
const visibleSceneMaterialId = getNextMaterialId();
const objectMaterialId = getNextMaterialId();
const instanceMaterialId = getNextMaterialId();

function createBoundingSphereRenderObject(mesh: Mesh, color: Color, materialId: number, transform?: TransformData) {
  const values = Mesh.Utils.createValuesSimple(
    mesh,
    { alpha: 0.1, doubleSided: false, cellSize: 0, batchSize: 0 },
    color,
    1,
    transform,
  );
  return createRenderObject(
    'mesh',
    values,
    {
      disposed: false,
      visible: true,
      pickable: false,
      colorOnly: false,
      opaque: false,
      writeDepth: false,
    },
    materialId,
  );
}
