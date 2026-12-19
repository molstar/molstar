/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshLodFade, MeshLodTolerance, setMeshLodLevels } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import {
  canMergeRenderObjects,
  createMergedRenderObject,
  createRenderObject,
  type GraphicsRenderObject,
} from '@molstar/graphics/gl/render-object';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { createFrame, LodView } from '@molstar/graphics/gl/renderable';
import { Scene } from '@molstar/graphics/gl/scene';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 64;
/** the radius of a member's bounds, the same whatever its level */
const MemberRadius = 2.2;

/** `n` by `n` quads over a square of `size` in the xy plane, around (`shift`, `shift`) */
function tiles(n: number, size: number, shift = 0) {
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
  for (let i = 0; i < vertexCount; ++i) normals[i * 3 + 2] = 1;
  return Mesh.create(
    new Float32Array(vertices),
    new Uint32Array(indices),
    normals,
    new Uint32Array(vertexCount),
    vertexCount,
    indices.length / 3,
  );
}

/**
 * The finest level: a square of 2 in four quads; the coarse one: a square of 1 in one, half of it beside the finest
 * (told apart by what it covers, and seen where both are drawn)
 */
const fine = () => tiles(2, 2);
const coarse = () => tiles(1, 1, 1);

type Kind = 'levels' | 'fine' | 'coarse';

/**
 * `copies` instances along y at `offset` of the two-level mesh (`levels`: the coarse one from where a pixel covers
 * `boundary` Å), or of one of its levels alone
 */
function createMember(kind: Kind, boundary: number, copies: number, offset: Vec3) {
  const mesh = kind === 'coarse' ? coarse() : fine();
  if (kind === 'levels') setMeshLodLevels(mesh, [{ mesh: coarse(), error: boundary * MeshLodTolerance }]);
  const transforms = new Float32Array(copies * 16);
  for (let i = 0; i < copies; ++i) {
    Mat4.toArray(
      Mat4.fromTranslation(Mat4(), Vec3.add(Vec3(), offset, Vec3.create(0, i * 2.4, 0))),
      transforms,
      i * 16,
    );
  }
  const props = { ...PD.getDefaultValues(Mesh.Params), doubleSided: true };
  // the same bounds whatever the level: the cull's spheres, and the camera's
  const sphere = Sphere3D.create(Vec3(), MemberRadius);
  const transform = createTransform(transforms, copies, sphere, props.cellSize, props.batchSize);
  mesh.setBoundingSphere(sphere);
  const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform);
  return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
}

/** two members: one of two instances, one of one (drawn without an instance grid) */
const createMembers = (kind: Kind, boundary: number) => [
  createMember(kind, boundary, 2, Vec3.create(-1.5, -1.2, 0)),
  createMember(kind, boundary, 1, Vec3.create(1.5, 0, 0)),
];

type Drawn = 'unmerged' | 'merged' | 'gpu';

/**
 * The two-level members drawn as `drawn` (their own objects, or merged and culled on the CPU or the GPU) are the
 * finest alone near and the coarse one alone far, the finest alone with the boundary across them, and the finest again
 * back near
 */
async function expectLevelsByDistance(drawn: readonly Drawn[]) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const center = Vec3();
    const radius = 4;
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    /** the camera fit to `scale` times the scene's radius; the Å a pixel covers at the scene's center */
    const look = (scale: number) => {
      camera.setState(camera.getFocus(center, radius * scale), 0);
      camera.update();
      const view = LodView.set(LodView(), camera.projection, Size / graphics.pixelRatio, false);
      return Vec3.distance(camera.position, center) * view.depthScale;
    };
    const near = look(1);
    const far = look(3);
    // the levels' boundary between the two views, the members' spheres clear of it in both
    const boundary = Math.sqrt(near * far);
    expect(far / near).toBeGreaterThan(2.5);

    const scene = (objects: GraphicsRenderObject[]) => {
      const s = Scene.create(graphics);
      for (const o of objects) s.add(o);
      s.commit();
      return s;
    };
    const merging = createMembers('levels', boundary);
    expect(canMergeRenderObjects(merging)).toBe(true);
    const create: Record<Drawn, () => GraphicsRenderObject[]> = {
      unmerged: () => createMembers('levels', boundary),
      merged: () => [createMergedRenderObject(merging)],
      gpu: () => [createMergedRenderObject(createMembers('levels', boundary), { gpuCulling: true })],
    };
    const scenes: Record<string, Scene> = {
      fine: scene(createMembers('fine', boundary)),
      coarse: scene(createMembers('coarse', boundary)),
    };
    for (const name of drawn) scenes[name] = scene(create[name]());

    const renderer = Renderer.create(graphics);
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    for (const s of Object.values(scenes)) {
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, s, graphics.describeTarget(target)),
      );
    }
    const frame = async (s: Scene) => {
      renderer.update(camera, s, createFrame());
      renderer.prepareCull(s);
      graphics.beginRenderPass(target);
      renderer.setViewport(0, 0, Size, Size);
      renderer.clear(true);
      renderer.renderOpaque(s, camera);
      graphics.flush();
      const pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
      await graphics.resources.pending.whenReady();
      return pixels;
    };
    /** the third frame (the first clears otherwise; the GPU cull's kernels compile over the first ones) */
    const image = async (s: Scene) => {
      await frame(s);
      await frame(s);
      return frame(s);
    };
    /** an image as text (a letter a pixel by its color, a dot the background): a difference readable */
    const picture = (pixels: number[]) => {
      const background = pixels.slice(0, 4).join();
      const letters = new Map<string, string>();
      const rows: string[] = [];
      for (let y = 0; y < Size; ++y) {
        let row = '';
        for (let x = 0; x < Size; ++x) {
          const c = pixels.slice((y * Size + x) * 4, (y * Size + x) * 4 + 4).join();
          if (c === background) row += '.';
          else {
            if (!letters.has(c)) letters.set(c, String.fromCharCode(97 + (letters.size % 26)));
            row += letters.get(c);
          }
        }
        rows.push(row);
      }
      return rows.join('\n');
    };
    const covered = (pixels: number[]) => {
      const background = pixels.slice(0, 4).join();
      let n = 0;
      for (let i = 0; i < pixels.length; i += 4) if (pixels.slice(i, i + 4).join() !== background) n++;
      return n;
    };

    look(1);
    const nearFine = await image(scenes.fine);
    // the levels told apart: the coarse one covers a quarter of the finest
    expect(covered(nearFine)).toBeGreaterThan(covered(await image(scenes.coarse)) * 3);
    for (const name of drawn) {
      expect(picture(await image(scenes[name])), `${name}, near`).toBe(picture(nearFine));
    }

    look(3);
    const farCoarse = await image(scenes.coarse);
    expect(covered(farCoarse)).toBeGreaterThan(0);
    expect(covered(await image(scenes.fine))).toBeGreaterThan(covered(farCoarse) * 3);
    for (const name of drawn) {
      expect(picture(await image(scenes[name])), `${name}, far`).toBe(picture(farCoarse));
    }

    // across the boundary (the centers at it: the culls' lists hold the instances at both levels): each drawn once,
    // at the level of its nearest point, the finer
    look(Math.sqrt(3));
    const acrossFine = await image(scenes.fine);
    for (const name of drawn) {
      expect(picture(await image(scenes[name])), `${name}, across`).toBe(picture(acrossFine));
    }

    // and back: the lists of the view, not of the first one drawn
    look(1);
    for (const name of drawn) {
      expect(picture(await image(scenes[name])), `${name}, near again`).toBe(picture(nearFine));
    }

    // in the band before the boundary (the instances' nearest points, which their levels go by): a fragment is one
    // level's by the dither's threshold of its pixel, so of two pixels of the same threshold where one level alone
    // covers each, one is drawn
    look(1);
    const k = LodView.set(LodView(), camera.projection, Size / graphics.pixelRatio, false).depthScale;
    let lo = 1;
    let hi = 3;
    for (let i = 0; i < 30; ++i) {
      const mid = (lo + hi) / 2;
      if (look(mid) - MemberRadius * k < boundary * (1 - MeshLodFade / 2)) lo = mid;
      else hi = mid;
    }
    look(lo);
    const bandFine = await image(scenes.fine);
    const bandCoarse = await image(scenes.coarse);
    const isDrawn = (pixels: number[], i: number) =>
      pixels.slice(i * 4, i * 4 + 4).join() !== pixels.slice(0, 4).join();
    for (const name of drawn) {
      const band = await image(scenes[name]);
      /** per threshold (a pixel's place in the 4x4 order): whether the finest's and the coarse level's pixels are drawn */
      const finest = new Map<number, Set<boolean>>();
      const coarser = new Map<number, Set<boolean>>();
      for (let i = 0; i < Size * Size; ++i) {
        const f = isDrawn(bandFine, i);
        const c = isDrawn(bandCoarse, i);
        if (f === c) continue;
        const key = ((i % Size) % 4) * 4 + (Math.floor(i / Size) % 4);
        const of = f ? finest : coarser;
        if (!of.has(key)) of.set(key, new Set());
        of.get(key)!.add(isDrawn(band, i));
      }
      expect(finest.size, `${name}, band`).toBe(16);
      expect(coarser.size, `${name}, band`).toBe(16);
      let finestDrawn = 0;
      for (const [key, set] of finest) {
        expect([...set], `${name}, band, threshold ${key}`).toHaveLength(1);
        expect([...coarser.get(key)!], `${name}, band, threshold ${key}`).toEqual([!set.has(true)]);
        if (set.has(true)) finestDrawn++;
      }
      // half way through the band: about half of the thresholds each
      expect(finestDrawn, `${name}, band`).toBeGreaterThan(4);
      expect(finestDrawn, `${name}, band`).toBeLessThan(12);
    }

    if (drawn.includes('merged')) {
      look(1);
      // a member's levels written for a geometry the merged object has yet to pack (its scene not committed, as while
      // a representation updates over frames): drawn by the ranges packed, not by ones its buffers lack
      const cell = merging[0].values.lodLevels as ValueCell<LodLevelsValue>;
      const levels = cell.ref.value;
      const unpacked = levels.map((l) => [...l]) as LodLevelsValue;
      unpacked[1][2] *= 1000;
      unpacked[1][5] = (unpacked[1][5] ?? 0) + 6000;
      ValueCell.update(cell, Object.assign(unpacked, { pixelSize: levels.pixelSize, ranges: levels.ranges }));
      expect(picture(await image(scenes.merged)), 'merged, unpacked levels, near').toBe(picture(nearFine));
      look(3);
      expect(picture(await image(scenes.merged)), 'merged, unpacked levels, far').toBe(picture(farCoarse));
    }

    // a member without levels in an object of leveled ones (the members' levels changed one by one and not grouped
    // again yet, as a list's targets made over frames): all of it at every level, the others by theirs
    for (const name of drawn) {
      if (name === 'unmerged') continue;
      const mixed = scene([
        createMergedRenderObject(
          [
            createMember('levels', boundary, 2, Vec3.create(-1.5, -1.2, 0)),
            createMember('fine', boundary, 1, Vec3.create(1.5, 0, 0)),
          ],
          name === 'gpu' ? { gpuCulling: true } : undefined,
        ),
      ]);
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, mixed, graphics.describeTarget(target)),
      );
      look(1);
      expect(picture(await image(mixed)), `${name}, mixed, near`).toBe(picture(nearFine));
      look(3);
      const farMixed = covered(await image(mixed));
      expect(farMixed, `${name}, mixed, far`).toBeGreaterThan(covered(farCoarse));
      expect(farMixed, `${name}, mixed, far`).toBeLessThan(covered(await image(scenes.fine)));
    }

    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

describe.skipIf(!WebGPU.module)("a mesh's levels of detail", () => {
  it('draws the level of its distance', () => expectLevelsByDistance(['unmerged']), 60_000);

  it(
    'draws the level of its distance merged, on the CPU cull and on the GPU cull',
    { tags: ['medium'], timeout: 120_000 },
    () => expectLevelsByDistance(['merged', 'gpu']),
  );
});
