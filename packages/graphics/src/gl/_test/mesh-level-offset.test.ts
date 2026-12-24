/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '../../canvas3d/camera.js';
import { Viewport } from '../../canvas3d/camera/util.js';
import { Mesh } from '../../geo/geometry/mesh/mesh.js';
import { MeshLodTolerance, setMeshLodLevels } from '../../geo/geometry/mesh/mesh-levels.js';
import { createTransform } from '../../geo/geometry/transform-data.js';
import { createMergedRenderObject, createRenderObject, type GraphicsRenderObject } from '../render-object.js';
import { createFrame, LodView } from '../renderable.js';
import { Renderer } from '../renderer.js';
import { Scene } from '../scene.js';
import { getGLContext, tryGetGLContext } from './gl.js';

const Size = 64;
/** the coarse level's offset along its normals (Å): its square about twice the area */
const CoarseOffset = 0.3;

/**
 * `n` by `n` quads over a square of `size` in the xy plane about (`shift`, `shift`), its normals tilted out from its
 * center (a vertex at (x, y) about it: (x, y, 1)), its vertices moved along them by `moved`
 */
function tiles(n: number, size: number, shift: number, moved = 0) {
  const vertices: number[] = [];
  const indices: number[] = [];
  const step = size / n;
  for (let i = 0; i < n; ++i) {
    for (let j = 0; j < n; ++j) {
      const x = shift - size / 2 + i * step;
      const y = shift - size / 2 + j * step;
      const b = vertices.length / 3;
      vertices.push(x, y, 0, x + step, y, 0, x + step, y + step, 0, x, y + step, 0);
      indices.push(b, b + 1, b + 2, b, b + 2, b + 3);
    }
  }
  const vertexCount = vertices.length / 3;
  const normals = new Float32Array(vertexCount * 3);
  for (let i = 0; i < vertexCount; ++i) {
    const n = Vec3.normalize(Vec3(), Vec3.create(vertices[i * 3] - shift, vertices[i * 3 + 1] - shift, 1));
    Vec3.toArray(n, normals, i * 3);
    for (let k = 0; k < 3; ++k) vertices[i * 3 + k] += n[k] * moved;
  }
  return Mesh.create(
    new Float32Array(vertices),
    new Uint32Array(indices),
    normals,
    new Uint32Array(vertexCount),
    vertexCount,
    indices.length / 3,
  );
}

describe("a mesh's level offset on WebGL", () => {
  const available = !!tryGetGLContext(Size, Size);

  (available ? it : it.skip)(
    "moves a level along its normals where drawn, its own and a merged member's, the finest as made",
    { tags: ['medium'] },
    async () => {
      const ctx = getGLContext(Size, Size);
      const center = Vec3();
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      const look = (scale: number) => {
        camera.setState(camera.getFocus(center, 4 * scale), 0);
        camera.update();
        const view = LodView.set(LodView(), camera.projection, Size / ctx.pixelRatio, false);
        return Vec3.distance(camera.position, center) * view.depthScale;
      };
      const boundary = Math.sqrt(look(1) * look(3));
      const member = (kind: 'levels' | 'fine' | 'moved', at: Vec3, offset: number) => {
        const mesh = kind === 'moved' ? tiles(1, 1, 1, offset) : tiles(2, 2, 0);
        if (kind === 'levels') {
          setMeshLodLevels(mesh, [{ mesh: tiles(1, 1, 1), error: boundary * MeshLodTolerance, offset }]);
        }
        const props = { ...PD.getDefaultValues(Mesh.Params), doubleSided: true };
        const sphere = Sphere3D.create(Vec3(), 2.2);
        const transforms = Mat4.toArray(Mat4.fromTranslation(Mat4(), at), new Float32Array(16), 0);
        const transform = createTransform(transforms, 1, sphere, props.cellSize, props.batchSize);
        mesh.setBoundingSphere(sphere);
        const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform);
        return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
      };
      // two members, the second's offset its own (merged: a segment's)
      const at = [Vec3.create(-1.5, -1.2, 0), Vec3.create(1.5, 0.5, 0)];
      const members = (kind: 'levels' | 'fine' | 'moved', scale = 1) => [
        member(kind, at[0], CoarseOffset * scale),
        member(kind, at[1], 2 * CoarseOffset * scale),
      ];
      const scene = (objects: GraphicsRenderObject[]) => {
        const s = Scene.create(ctx);
        for (const o of objects) s.add(o);
        s.commit();
        return s;
      };
      const scenes = {
        fine: scene(members('fine')),
        moved: scene(members('moved')),
        unmoved: scene(members('moved', 0)),
        unmerged: scene(members('levels')),
        merged: scene([createMergedRenderObject(members('levels'))]),
      };
      const renderer = Renderer.create(ctx);
      const target = ctx.createRenderTarget(Size, Size, 'depth-stencil');
      // the programs linked (on WebGL when a frame first draws them otherwise)
      ctx.resources.finalizePrograms(undefined, true);
      const image = async (s: Scene) => {
        let pixels: number[] = [];
        for (let i = 0; i < 3; ++i) {
          renderer.update(camera, s, createFrame());
          renderer.prepareCull(s);
          ctx.beginRenderPass(target);
          renderer.setViewport(0, 0, Size, Size);
          renderer.clear(true);
          renderer.renderOpaque(s.primitives, camera);
          ctx.endRenderPass();
          ctx.flush();
          pixels = Array.from(await ctx.readRenderTarget(target, 0, 0, Size, Size));
        }
        return pixels;
      };
      const isDrawn = (pixels: number[], i: number) =>
        pixels.slice(i * 4, i * 4 + 4).join() !== pixels.slice(0, 4).join();
      const covered = (pixels: number[]) => {
        let n = 0;
        for (let i = 0; i < Size * Size; ++i) if (isDrawn(pixels, i)) n++;
        return n;
      };
      const differing = (a: number[], b: number[]) => {
        let n = 0;
        for (let i = 0; i < Size * Size; ++i) if (isDrawn(a, i) !== isDrawn(b, i)) n++;
        return n;
      };

      look(3);
      const moved = await image(scenes.moved);
      expect(covered(moved)).toBeGreaterThan(covered(await image(scenes.unmoved)) * 1.5);
      for (const name of ['unmerged', 'merged'] as const) {
        // as moved when made, within the normals' encoding (an edge's pixel)
        expect(differing(await image(scenes[name]), moved), `${name}, far`).toBeLessThanOrEqual(2);
      }
      look(1);
      const fine = await image(scenes.fine);
      for (const name of ['unmerged', 'merged'] as const) {
        expect(differing(await image(scenes[name]), fine), `${name}, near`).toBe(0);
      }
      target.destroy();
      ctx.destroy();
    },
  );
});
