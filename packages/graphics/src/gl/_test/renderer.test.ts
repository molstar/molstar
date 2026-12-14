/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { createGl } from './gl.shim.js';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Points } from '@molstar/graphics/geo/geometry/points/points';
import { PointsBuilder } from '@molstar/graphics/geo/geometry/points/points-builder';
import { createRenderObject } from '../render-object.js';
import { Renderer } from '../renderer.js';
import { createContext } from '../webgl/context.js';
import { Scene } from '../scene.js';
import { createPoints } from './points.test.js';

export function createRenderer(gl: WebGLRenderingContext) {
  const ctx = createContext(gl);
  const camera = new Camera({
    position: Vec3.create(0, 0, 50),
  });
  const renderer = Renderer.create(ctx);
  return { ctx, camera, renderer };
}

describe('renderer', () => {
  it('basic', () => {
    const [width, height] = [32, 32];
    const gl = createGl(width, height, { preserveDrawingBuffer: true });
    const { ctx, renderer } = createRenderer(gl);

    expect(ctx.gl.drawingBufferWidth).toBe(32);
    expect(ctx.gl.drawingBufferHeight).toBe(32);

    expect(ctx.stats.resourceCounts.attribute).toBe(0);
    expect(ctx.stats.resourceCounts.texture).toBe(2);
    expect(ctx.stats.resourceCounts.vertexArray).toBe(0);
    expect(ctx.stats.resourceCounts.program).toBe(0);
    expect(ctx.stats.resourceCounts.shader).toBe(0);

    // applied in render passes, flipped to GL's bottom-left origin
    renderer.setViewport(0, 0, 64, 48);
    ctx.beginRenderPass('drawing-buffer');
    expect(ctx.gl.getParameter(ctx.gl.VIEWPORT)[1]).toBe(32 - 48);
    expect(ctx.gl.getParameter(ctx.gl.VIEWPORT)[2]).toBe(64);
    expect(ctx.gl.getParameter(ctx.gl.VIEWPORT)[3]).toBe(48);
    ctx.endRenderPass();
  });

  it('points', async () => {
    const [width, height] = [32, 32];
    const gl = createGl(width, height, { preserveDrawingBuffer: true });
    const { ctx } = createRenderer(gl);
    const scene = Scene.create(ctx);

    const points = createPoints();

    scene.add(points);
    scene.commit();
    expect(ctx.stats.resourceCounts.attribute).toBe(ctx.isWebGL2 ? 2 : 3);
    // the data arrays in the context's data pages, a texture per format (`data-pages.ts`)
    expect(ctx.stats.resourceCounts.texture).toBe(6);
    expect(ctx.stats.resourceCounts.vertexArray).toBe(ctx.extensions.vertexArrayObject ? 1 : 0);
    expect(ctx.stats.resourceCounts.program).toBe(5);
    // a program's shaders compiled when it links, not when created: a variant no frame links is never compiled
    expect(ctx.stats.resourceCounts.shader).toBe(0);
    ctx.resources.linkPrograms(['color']);
    expect(ctx.stats.resourceCounts.shader).toBe(2);
    ctx.resources.linkPrograms();
    expect(ctx.stats.resourceCounts.shader).toBe(10);

    scene.remove(points);
    scene.commit();
    expect(ctx.stats.resourceCounts.attribute).toBe(0);
    // the last data page of each format stays for the next items
    expect(ctx.stats.resourceCounts.texture).toBe(5);
    expect(ctx.stats.resourceCounts.vertexArray).toBe(0);
    expect(ctx.stats.resourceCounts.program).toBe(5);
    expect(ctx.stats.resourceCounts.shader).toBe(10);

    ctx.resources.destroy();
    expect(ctx.stats.resourceCounts.program).toBe(0);
    expect(ctx.stats.resourceCounts.shader).toBe(0);
  });

  it('draws with a program rebuilt by a define change after the frame finalized its programs', () => {
    const gl = createGl(32, 32, { preserveDrawingBuffer: true });
    const { ctx } = createRenderer(gl);
    const scene = Scene.create(ctx);
    const builder = PointsBuilder.create(1, 1);
    builder.add(0, 0, 0, 0);
    const props = PD.getDefaultValues(Points.Params);
    const values = Points.Utils.createValuesSimple(builder.getPoints(), props, ColorNames.orange, 1);
    const points = createRenderObject('points', values, Points.Utils.createRenderableState(props), -1);
    scene.add(points);
    scene.commit();
    const renderable = scene.renderables[0];
    renderable.getProgram('color').finalize(true);

    ValueCell.update(points.values.dPointStyle, 'circle');
    scene.update([points], false);
    expect(renderable.getProgram('color').isReady()).toBe(false);
    ctx.beginRenderPass('drawing-buffer');
    expect(() => renderable.renderItem.render('color')).not.toThrow();
    ctx.endRenderPass();
    ctx.destroy();
  });

  it('transparency', async () => {
    const [width, height] = [32, 32];
    const gl = createGl(width, height, { preserveDrawingBuffer: true });
    const { ctx } = createRenderer(gl);
    const points = createPoints();

    const sceneBlended = Scene.create(ctx, 'blended');
    sceneBlended.add(points);
    sceneBlended.commit();

    const sceneWboit = Scene.create(ctx, 'wboit');
    sceneWboit.add(points);
    sceneWboit.commit();

    const sceneDpoit = Scene.create(ctx, 'dpoit');
    sceneDpoit.add(points);
    sceneDpoit.commit();
    ctx.resources.linkPrograms();

    expect(ctx.stats.resourceCounts.attribute).toBe(ctx.isWebGL2 ? 6 : 9);
    expect(ctx.stats.resourceCounts.texture).toBe(8);
    expect(ctx.stats.resourceCounts.vertexArray).toBe(ctx.extensions.vertexArrayObject ? 3 : 0);
    expect(ctx.stats.resourceCounts.program).toBe(7);
    expect(ctx.stats.resourceCounts.shader).toBe(14);
  });
});
