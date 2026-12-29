/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { ValueCell } from '@molstar/core/util/value-cell';
import { createMergedRenderObject, type GraphicsRenderObject } from '../render-object.js';
import type { LodView } from '../renderable.js';
import { Scene } from '../scene.js';
import { createContext } from '../webgl/context.js';
import { createMeshObject, createSpheresObject } from './frame-cases.js';
import { createGl } from './gl.shim.js';

/** a scene of `objects`, and whether its number advanced since the last time asked */
function createScene(...objects: GraphicsRenderObject[]) {
  const scene = Scene.create(createContext(createGl(32, 32)));
  for (const o of objects) scene.add(o);
  scene.commit();
  scene.updateChangedMembers(false);
  let version = scene.contentVersion;
  const isAdvanced = () => {
    const is = scene.contentVersion > version;
    version = scene.contentVersion;
    return is;
  };
  return { scene, isAdvanced };
}

/** a merged object of two members, and a change of a cell of theirs it reads (as a surface's count read back) */
function createMerged(view?: () => void) {
  const members = [createSpheresObject(3, 0), createSpheresObject(2, 2)];
  const wants = view && { finest: new Uint8Array(2), count: 0, version: 0, view };
  const changeMember = () => ValueCell.update(members[1].values.markerStatus, -1);
  return { merged: createMergedRenderObject(members, { wants }), changeMember };
}

describe('what a scene draws, by a number', () => {
  it('advances as an object is added, shown, hidden, updated or removed, not by a mark', () => {
    const a = createMeshObject(30, 0);
    const b = createMeshObject(30, 4);
    const { scene, isAdvanced } = createScene(a);
    expect(isAdvanced()).toBe(false);
    scene.add(b);
    scene.commit();
    expect(isAdvanced()).toBe(true);
    b.state.visible = false;
    scene.syncVisibility();
    expect(isAdvanced()).toBe(true);
    b.state.visible = true;
    scene.syncVisibility();
    expect(isAdvanced()).toBe(true);
    scene.update([a], false);
    expect(isAdvanced()).toBe(true);

    ValueCell.update(a.values.markerAverage, 1);
    ValueCell.update(a.values.markerStatus, 1);
    scene.updateChanged(false);
    expect(isAdvanced()).toBe(false);

    scene.remove(b);
    scene.commit();
    expect(isAdvanced()).toBe(true);
    expect(isAdvanced()).toBe(false);
  });

  it("advances with a merged object's members, not with what culls and draws write into it", () => {
    const { merged, changeMember } = createMerged();
    const { scene, isAdvanced } = createScene(merged);
    ValueCell.update(merged.values.uMetalness, 0.3);
    expect(scene.updateChangedMembers(false)).toBe(true);
    expect(isAdvanced()).toBe(false);
    changeMember();
    expect(scene.updateChangedMembers(false)).toBe(true);
    expect(isAdvanced()).toBe(true);
    expect(scene.updateChangedMembers(false)).toBe(false);
    expect(isAdvanced()).toBe(false);
  });

  it('advances where an object told of a view changes its members for it', () => {
    let isChanging = false;
    const { merged, changeMember } = createMerged(() => isChanging && changeMember());
    const { scene, isAdvanced } = createScene(merged);
    for (isChanging of [false, true, false]) {
      scene.tellView(Plane3D(), Frustum3D(), {} as LodView);
      expect(isAdvanced()).toBe(isChanging);
    }
  });

  it('has nothing left of what it drew once cleared', async () => {
    const { scene } = createScene(createMerged(() => {}).merged);
    scene.clear();
    expect(scene.whenViewMade()).toBeUndefined();
    expect(scene.letGoViewMade()).toBeUndefined();
  });
});
