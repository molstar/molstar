/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { createRenderObject } from '../render-object.js';
import { Scene } from '../scene.js';
import { createContext } from '../webgl/context.js';
import { getGLContext, tryGetGLContext } from './gl.js';
import { createGl } from './gl.shim.js';

function createMesh() {
  const mesh = Mesh.createEmpty();
  const props = PD.getDefaultValues(Mesh.Params);
  const values = Mesh.Utils.createValuesSimple(mesh, props, ColorNames.orange, 1);
  const state = Mesh.Utils.createRenderableState(props);
  return createRenderObject('mesh', values, state, -1);
}

// the program cache keys the generated declarations by schema and defines (memoized): equal ones share programs,
// defines that change the declarations don't
describe('WebGL program cache', () => {
  const ctx = tryGetGLContext(32, 32);

  (ctx ? it : it.skip)('shares programs of equal defines, not of others', { tags: ['medium'] }, () => {
    const ctx = getGLContext(32, 32);
    const { resourceCounts } = ctx.stats;
    const scene = Scene.create(ctx);
    const programs = () => {
      scene.commit();
      ctx.resources.linkPrograms();
      return resourceCounts.program;
    };

    scene.add(createMesh());
    const first = programs();
    expect(first).toBeGreaterThan(0);

    scene.add(createMesh());
    expect(programs()).toBe(first);

    const other = createMesh();
    ValueCell.update(other.values.dFlatShaded, true);
    scene.add(other);
    expect(programs()).toBeGreaterThan(first);
    ctx.destroy();
  });

  // (e.g. the globals of a scene set, and set back, before a pass first needs a variant: drawn as in between)
  it('compiles programs by the defines they were created with, whatever has changed until they are linked', () => {
    const ctx = createContext(createGl(32, 32));
    const mesh = createMesh();
    const scene = Scene.create(ctx);
    scene.add(mesh);
    scene.commit();
    const { globals } = scene;
    expect(globals.dLinearColor).toBe(false);
    const sources = vi.spyOn(ctx.gl, 'shaderSource');
    scene.setGlobals({ ...globals, dLinearColor: true });
    // links those of before too
    ctx.resources.linkPrograms();
    // (the other variants have none of it)
    const colors = sources.mock.calls.map(([, source]) => source).filter((s) => /#define dRenderVariant_color/.test(s));
    const isLinear = new Set(colors.map((s) => /#define dLinearColor\b/.test(s)));
    expect(isLinear).toEqual(new Set([false, true]));
    ctx.destroy();
  });
});
