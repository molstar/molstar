/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createRequire } from 'node:module';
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
import { createFrame, getLevelSpread, LevelSpread, LodView } from '@molstar/graphics/gl/renderable';
import { Scene } from '@molstar/graphics/gl/scene';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import type { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { getUnspreadPlacements } from './level-spread.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 64;

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  glModule(1, 1)?.getExtension('STACKGL_destroy_context')?.destroy();
} catch {
  glModule = undefined;
}

/** a plugin on WebGPU (Dawn), or on WebGL (native `gl`) */
type Backend = 'webgpu' | 'webgl';
const createPlugin = (backend: Backend): Promise<PluginContext> =>
  backend === 'webgpu'
    ? createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size })
    : Promise.resolve(
        new HeadlessPluginContext({ gl: glModule! }, DefaultPluginSpec(), { width: Size, height: Size }, {}),
      );
/** the radius of a member's bounds, the same whatever its level */
const MemberRadius = 2.2;

/**
 * `n` by `n` quads over a square of `size` in the xy plane, around (`shift`, `shift`); its normals along z, or `tilted`
 * out from its center as well (a vertex at (x, y) about it: (x, y, 1)), its vertices moved along them by `moved`
 */
function tiles(n: number, size: number, shift = 0, tilted = false, moved = 0) {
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
    const n = tilted ? Vec3.create(vertices[i * 3] - shift, vertices[i * 3 + 1] - shift, 1) : Vec3.create(0, 0, 1);
    Vec3.normalize(n, n);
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

/**
 * The finest level: a square of 2 in four quads; the coarse one: a square of 1 in one, half of it beside the finest
 * (told apart by what it covers, and seen where both are drawn)
 */
const fine = () => tiles(2, 2);
const coarse = () => tiles(1, 1, 1);

type Kind = 'levels' | 'fine' | 'coarse';

/**
 * Instances at `at` of the two-level mesh (`levels`: the coarse one from where a pixel covers
 * `boundary` Å), or of one of its levels alone
 */
function createMember(kind: Kind, boundary: number, at: readonly Vec3[]) {
  const copies = at.length;
  const mesh = kind === 'coarse' ? coarse() : fine();
  if (kind === 'levels') setMeshLodLevels(mesh, [{ mesh: coarse(), error: boundary * MeshLodTolerance }]);
  const transforms = new Float32Array(copies * 16);
  for (let i = 0; i < copies; ++i) {
    Mat4.toArray(Mat4.fromTranslation(Mat4(), at[i]), transforms, i * 16);
  }
  const props = { ...PD.getDefaultValues(Mesh.Params), doubleSided: true };
  // the same bounds whatever the level: the cull's spheres, and the camera's
  const sphere = Sphere3D.create(Vec3(), MemberRadius);
  const transform = createTransform(transforms, copies, sphere, props.cellSize, props.batchSize);
  mesh.setBoundingSphere(sphere);
  const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform);
  return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
}

/** where the members are, about `Center`: all changing level at one distance, not spread over a range */
const { center: Center, placed: Placed } = getUnspreadPlacements([
  Vec3.create(-1.5, -1.2, 0),
  Vec3.create(-1.5, 1.2, 0),
  Vec3.create(1.5, 0, 0),
]);

/** two members: one of two instances, one of one (drawn without an instance grid) */
const createMembers = (kind: Kind, boundary: number) => [
  createMember(kind, boundary, Placed.slice(0, 2)),
  createMember(kind, boundary, Placed.slice(2)),
];

type Drawn = 'unmerged' | 'merged' | 'gpu';

/**
 * The two-level members drawn as `drawn` (their own objects, or merged and culled on the CPU or the GPU) are the
 * finest alone near and the coarse one alone far, the finest alone with the boundary across them, and the finest again
 * back near
 */
async function expectLevelsByDistance(drawn: readonly Drawn[], backend: Backend = 'webgpu') {
  const plugin = await createPlugin(backend);
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const center = Center;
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
      // WebGL's programs linked before they draw (WebGPU's pipelines prepared above)
      graphics.resources.finalizePrograms(undefined, true);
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
          [createMember('levels', boundary, Placed.slice(0, 2)), createMember('fine', boundary, Placed.slice(2))],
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

/** The coarse level's offset along its normals (Å): its square about twice the area */
const CoarseOffset = 0.3;

/**
 * Two-level members (their normals tilted out, the coarse level offset by `CoarseOffset`) drawn as `drawn` are far the
 * coarse level moved along its normals by the offset when made, near the finest as made: the offset applied where a
 * level is drawn, its own alone
 */
async function expectLevelOffset(drawn: readonly Drawn[]) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const center = Vec3();
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    const look = (scale: number) => {
      camera.setState(camera.getFocus(center, 4 * scale), 0);
      camera.update();
      const view = LodView.set(LodView(), camera.projection, Size / graphics.pixelRatio, false);
      return Vec3.distance(camera.position, center) * view.depthScale;
    };
    const boundary = Math.sqrt(look(1) * look(3));
    const member = (kind: 'levels' | 'fine' | 'moved', at: Vec3, offset = CoarseOffset) => {
      const mesh = kind === 'moved' ? tiles(1, 1, 1, true, offset) : tiles(2, 2, 0, true);
      if (kind === 'levels') {
        setMeshLodLevels(mesh, [{ mesh: tiles(1, 1, 1, true), error: boundary * MeshLodTolerance, offset }]);
      }
      const props = { ...PD.getDefaultValues(Mesh.Params), doubleSided: true };
      const sphere = Sphere3D.create(Vec3(), MemberRadius);
      const transforms = Mat4.toArray(Mat4.fromTranslation(Mat4(), at), new Float32Array(16), 0);
      const transform = createTransform(transforms, 1, sphere, props.cellSize, props.batchSize);
      mesh.setBoundingSphere(sphere);
      const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform);
      return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
    };
    // two members, the second's offset its own (merged: a segment's)
    const at = [Vec3.create(-1.5, -1.2, 0), Vec3.create(1.5, 0.5, 0)];
    const members = (kind: 'levels' | 'fine' | 'moved') => [member(kind, at[0]), member(kind, at[1], 2 * CoarseOffset)];
    const scene = (objects: GraphicsRenderObject[]) => {
      const s = Scene.create(graphics);
      for (const o of objects) s.add(o);
      s.commit();
      return s;
    };
    const scenes: Record<string, Scene> = {
      fine: scene(members('fine')),
      moved: scene([member('moved', at[0]), member('moved', at[1], 2 * CoarseOffset)]),
      unmoved: scene([member('moved', at[0], 0), member('moved', at[1], 0)]),
    };
    for (const name of drawn) {
      const objects = members('levels');
      scenes[name] = scene(
        name === 'unmerged'
          ? objects
          : [createMergedRenderObject(objects, name === 'gpu' ? { gpuCulling: true } : undefined)],
      );
    }
    const renderer = Renderer.create(graphics);
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    for (const s of Object.values(scenes)) {
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, s, graphics.describeTarget(target)),
      );
    }
    const frame = async (s: Scene) => {
      // WebGL's programs linked before they draw (WebGPU's pipelines prepared above)
      graphics.resources.finalizePrograms(undefined, true);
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
    const image = async (s: Scene) => {
      await frame(s);
      await frame(s);
      return frame(s);
    };
    const isDrawn = (pixels: number[], i: number) =>
      pixels.slice(i * 4, i * 4 + 4).join() !== pixels.slice(0, 4).join();
    const covered = (pixels: number[]) => {
      let n = 0;
      for (let i = 0; i < Size * Size; ++i) if (isDrawn(pixels, i)) n++;
      return n;
    };
    /** the pixels drawn in one image and not the other */
    const differing = (a: number[], b: number[]) => {
      let n = 0;
      for (let i = 0; i < Size * Size; ++i) if (isDrawn(a, i) !== isDrawn(b, i)) n++;
      return n;
    };

    look(3);
    const moved = await image(scenes.moved);
    const unmoved = await image(scenes.unmoved);
    // the offset told apart: the moved squares cover more
    expect(covered(moved)).toBeGreaterThan(covered(unmoved) * 1.5);
    for (const name of drawn) {
      // as moved when made, within the normals' encoding (an edge's pixel)
      expect(differing(await image(scenes[name]), moved), `${name}, far`).toBeLessThanOrEqual(2);
    }
    look(1);
    const fine = await image(scenes.fine);
    for (const name of drawn) {
      expect(differing(await image(scenes[name]), fine), `${name}, near`).toBe(0);
    }
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/**
 * Copies side by side at one distance, where their levels' boundary is: each drawn as `drawn` is at the level of that
 * distance times its own factor (`LevelSpread`), so they change level over a range of distances, not all at once; the
 * camera still and the spread off (`RendererProps.levelSpread`), all at the finer level, and as before with it on again
 * (WebGPU's alone: the native WebGL is WebGL1, its shaders without integers, not spread)
 */
async function expectSpreadLevels(drawn: readonly Drawn[]) {
  const plugin = await createPlugin('webgpu');
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const n = 6;
    const copies: Vec3[] = [];
    // off the eighths of an Å the spread goes by
    for (let i = 0; i < n * n; ++i)
      copies.push(Vec3.create((i % n) * 3 + 0.0625, Math.floor(i / n) * 3 + 0.0625, 0.0625));
    const center = Vec3.create(((n - 1) * 3) / 2, ((n - 1) * 3) / 2, 0.0625);
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(camera.getFocus(center, 12), 0);
    camera.update();
    const view = LodView.set(LodView(), camera.projection, Size / graphics.pixelRatio, false);
    // all the copies' nearest points 2 % before the boundary: the finer level by a factor below `End`
    const End = 1.02;
    const boundary = (Vec3.distance(camera.position, center) - MemberRadius) * view.depthScale * End;
    const member = (kind: Kind, at: readonly Vec3[]) => {
      const mesh = kind === 'coarse' ? coarse() : fine();
      // no band: a copy at one level
      if (kind === 'levels')
        setMeshLodLevels(mesh, [{ mesh: coarse(), error: boundary * MeshLodTolerance }], MeshLodTolerance, 0);
      const props = { ...PD.getDefaultValues(Mesh.Params), doubleSided: true };
      const transforms = new Float32Array(at.length * 16);
      at.forEach((p, i) => Mat4.toArray(Mat4.fromTranslation(Mat4(), p), transforms, i * 16));
      const sphere = Sphere3D.create(Vec3(), MemberRadius);
      const transform = createTransform(transforms, at.length, sphere, props.cellSize, props.batchSize);
      mesh.setBoundingSphere(sphere);
      const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform);
      return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
    };
    const members = () => [member('levels', copies.slice(0, 20)), member('levels', copies.slice(20))];
    const scene = (objects: GraphicsRenderObject[]) => {
      const s = Scene.create(graphics);
      for (const o of objects) s.add(o);
      s.commit();
      return s;
    };
    const renderer = Renderer.create(graphics);
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const image = async (s: Scene) => {
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, s, graphics.describeTarget(target)),
      );
      let pixels: number[] = [];
      for (let k = 0; k < 3; ++k) {
        graphics.resources.finalizePrograms(undefined, true);
        renderer.update(camera, s, createFrame());
        renderer.prepareCull(s);
        graphics.beginRenderPass(target);
        renderer.setViewport(0, 0, Size, Size);
        renderer.clear(true);
        renderer.renderOpaque(s, camera);
        graphics.flush();
        pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
        await graphics.resources.pending.whenReady();
      }
      return pixels.join();
    };
    const before = copies.filter((p) => getLevelSpread(p[0], p[1], p[2]) < End);
    const after = copies.filter((p) => getLevelSpread(p[0], p[1], p[2]) >= End);
    expect(before.length).toBeGreaterThan(5);
    expect(after.length).toBeGreaterThan(5);
    const alike = await image(scene([member('fine', before), member('coarse', after)]));
    const allFine = await image(scene([member('fine', copies)]));
    expect(allFine === alike).toBe(false);
    for (const name of drawn) {
      const objects =
        name === 'unmerged'
          ? members()
          : [createMergedRenderObject(members(), name === 'gpu' ? { gpuCulling: true } : undefined)];
      const s = scene(objects);
      expect((await image(s)) === alike, name).toBe(true);
      renderer.setProps({ levelSpread: 0 });
      expect((await image(s)) === allFine, `${name}, no spread`).toBe(true);
      renderer.setProps({ levelSpread: LevelSpread });
      expect((await image(s)) === alike, `${name}, spread again`).toBe(true);
      // out of its range: the nearest in it
      renderer.setProps({ levelSpread: -3 });
      expect((await image(s)) === allFine, `${name}, below the range`).toBe(true);
      renderer.setProps({ levelSpread: LevelSpread });
    }
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/** levels of a member of `ManyLevels`: level `j` a square of `ManyLevels + 1 - j` by as many quads, smaller by level */
const ManyLevels = 7;
const manyLevel = (j: number) => tiles(ManyLevels + 1 - j, 2 - 0.2 * j);

/**
 * Members of `ManyLevels` levels (more than four: the culls' second texels of levels) drawn as `drawn` are, at a view
 * of a pixel `at` Å in the range of level `j`, that level alone: each member's levels made with boundaries below `at`
 * up to level `j` and far above it after
 */
async function expectManyLevels(drawn: readonly Drawn[], backend: Backend = 'webgpu') {
  const plugin = await createPlugin(backend);
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const center = Vec3();
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(camera.getFocus(center, 4), 0);
    camera.update();
    const view = LodView.set(LodView(), camera.projection, Size / graphics.pixelRatio, false);
    const at = Vec3.distance(camera.position, center) * view.depthScale;
    const member = (j: number | 'only', level: number, offset: Vec3) => {
      const mesh = j === 'only' ? manyLevel(level) : manyLevel(0);
      if (j !== 'only') {
        const coarser = [];
        for (let i = 1; i < ManyLevels; ++i) {
          // level i begins where a pixel covers its boundary: below `at` to level j, far above it after
          const boundary = i <= j ? at * 0.01 * 2 ** i : at * 100 * 2 ** i;
          coarser.push({ mesh: manyLevel(i), error: boundary * MeshLodTolerance });
        }
        setMeshLodLevels(mesh, coarser, MeshLodTolerance, 0);
        expect(mesh.lodLevels.ref.value.length).toBe(ManyLevels);
      }
      const props = { ...PD.getDefaultValues(Mesh.Params), doubleSided: true };
      const sphere = Sphere3D.create(Vec3(), MemberRadius);
      const transforms = Mat4.toArray(Mat4.fromTranslation(Mat4(), offset), new Float32Array(16), 0);
      const transform = createTransform(transforms, 1, sphere, props.cellSize, props.batchSize);
      mesh.setBoundingSphere(sphere);
      const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform);
      return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
    };
    const offsets = [Vec3.create(-1.2, -1.2, 0), Vec3.create(1.2, 1.2, 0)];
    const members = (j: number | 'only', level = 0) => offsets.map((o) => member(j, level, o));
    const scene = (objects: GraphicsRenderObject[]) => {
      const s = Scene.create(graphics);
      for (const o of objects) s.add(o);
      s.commit();
      return s;
    };
    const create = (name: Drawn, j: number) =>
      name === 'unmerged'
        ? members(j)
        : [createMergedRenderObject(members(j), name === 'gpu' ? { gpuCulling: true } : undefined)];
    const renderer = Renderer.create(graphics);
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const frame = async (s: Scene) => {
      graphics.resources.finalizePrograms(undefined, true);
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
    const image = async (s: Scene) => {
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, s, graphics.describeTarget(target)),
      );
      await frame(s);
      await frame(s);
      return frame(s);
    };
    const covered = (pixels: number[]) => {
      const background = pixels.slice(0, 4).join();
      let n = 0;
      for (let i = 0; i < pixels.length; i += 4) if (pixels.slice(i, i + 4).join() !== background) n++;
      return n;
    };
    const coverage: number[] = [];
    for (let j = 0; j < ManyLevels; ++j) {
      const alone = await image(scene(members('only', j)));
      coverage.push(covered(alone));
      for (const name of drawn) {
        const pixels = await image(scene(create(name, j)));
        expect(covered(pixels), `${name}, level ${j}`).toBe(coverage[j]);
        expect(pixels.join() === alone.join(), `${name}, level ${j}`).toBe(true);
      }
    }
    // the levels told apart: each covers less than the one before
    for (let j = 1; j < ManyLevels; ++j) expect(coverage[j]).toBeLessThan(coverage[j - 1]);
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/**
 * A level of flat pieces (`MeshLodLevel.flat`: a sheet of two back to back, either first) is drawn as its sheet towards
 * the eye alone, whatever is culled and flipped: the other lies in its place, else drawn over it in the interior color
 */
async function expectFlatLevel(drawn: readonly Drawn[], backend: Backend = 'webgpu') {
  const plugin = await createPlugin(backend);
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(camera.getFocus(Vec3(), 4), 0);
    camera.update();
    /** the sheet towards +z (the eye's) alone, or with the one towards -z before or after it, a flat level */
    const sheet = (kind: 'one' | 'before' | 'after') => {
      const front = tiles(2, 2);
      if (kind === 'one') return front;
      const n = front.vertexCount;
      const at = front.vertexBuffer.ref.value.slice(0, n * 3);
      const normals = front.normalBuffer.ref.value.slice(0, n * 3);
      const towards = front.indexBuffer.ref.value.slice(0, front.triangleCount * 3);
      const away = towards.map((v, i) => towards[i - (i % 3) + 2 - (i % 3)] + n);
      const mesh = Mesh.create(
        Float32Array.of(...at, ...at),
        Uint32Array.of(...(kind === 'before' ? [...away, ...towards] : [...towards, ...away])),
        Float32Array.of(...normals, ...normals.map((v) => -v)),
        new Uint32Array(n * 2),
        n * 2,
        front.triangleCount * 2,
      );
      return setMeshLodLevels(mesh, [], MeshLodTolerance, 0, [1], true);
    };
    const member = (kind: 'one' | 'before' | 'after', x: number, params: Partial<PD.Values<Mesh.Params>>) => {
      const mesh = sheet(kind);
      const props = { ...PD.getDefaultValues(Mesh.Params), ...params };
      const sphere = Sphere3D.create(Vec3(), MemberRadius);
      const transforms = Mat4.toArray(Mat4.fromTranslation(Mat4(), Vec3.create(x, 0, 0)), new Float32Array(16), 0);
      const transform = createTransform(transforms, 1, sphere, props.cellSize, props.batchSize);
      mesh.setBoundingSphere(sphere);
      const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform);
      return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
    };
    const renderer = Renderer.create(graphics);
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const image = async (objects: GraphicsRenderObject[]) => {
      const s = Scene.create(graphics);
      for (const o of objects) s.add(o);
      s.commit();
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, s, graphics.describeTarget(target)),
      );
      let pixels: number[] = [];
      for (let k = 0; k < 3; ++k) {
        graphics.resources.finalizePrograms(undefined, true);
        renderer.update(camera, s, createFrame());
        renderer.prepareCull(s);
        graphics.beginRenderPass(target);
        renderer.setViewport(0, 0, Size, Size);
        renderer.clear(true);
        renderer.renderOpaque(s, camera);
        graphics.flush();
        pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
        await graphics.resources.pending.whenReady();
      }
      return pixels.join();
    };
    const empty = await image([]);
    for (const doubleSided of [false, true]) {
      for (const flipSided of [false, true]) {
        const params = { doubleSided, flipSided };
        const expected = await image([member('one', -1.2, params), member('one', 1.2, params)]);
        expect(expected === empty).toBe(false);
        for (const name of drawn) {
          const members = [member('before', -1.2, params), member('after', 1.2, params)];
          const objects = name === 'unmerged' ? members : [createMergedRenderObject(members)];
          expect((await image(objects)) === expected, `${name} ${JSON.stringify(params)}`).toBe(true);
        }
      }
    }
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

describe.skipIf(!WebGPU.module)("a mesh's levels of detail", () => {
  it('draws a level of flat pieces by its sides towards the eye', { tags: ['medium'], timeout: 60_000 }, () =>
    expectFlatLevel(['unmerged', 'merged']),
  );

  it('draws the level of its distance', () => expectLevelsByDistance(['unmerged']), 60_000);

  it(
    'draws the level of its distance merged, on the CPU cull and on the GPU cull',
    { tags: ['medium'], timeout: 120_000 },
    () => expectLevelsByDistance(['merged', 'gpu']),
  );

  it(
    "draws a level moved along its normals by its offset, its own and a merged member's",
    () => expectLevelOffset(['unmerged', 'merged']),
    60_000,
  );

  it(
    'draws a level moved along its normals by its offset on the GPU cull',
    { tags: ['medium'], timeout: 120_000 },
    () => expectLevelOffset(['gpu']),
  );

  it(
    'draws each of more than four levels, its own and merged, on the CPU cull and on the GPU cull',
    { tags: ['medium'], timeout: 120_000 },
    () => expectManyLevels(['unmerged', 'merged', 'gpu']),
  );

  it(
    'draws copies at one distance each at the level of its own factor, its own and merged, on both culls',
    { tags: ['medium'], timeout: 60_000 },
    () => expectSpreadLevels(['unmerged', 'merged', 'gpu']),
  );
});

describe("a mesh's levels of detail on WebGL", () => {
  (glModule ? it : it.skip)(
    'draws a level of flat pieces by its sides towards the eye',
    { tags: ['medium'], timeout: 60_000 },
    () => expectFlatLevel(['unmerged', 'merged'], 'webgl'),
  );

  (glModule ? it : it.skip)(
    'draws the level of its distance, an instance in a band by both levels, each pixel by one',
    { tags: ['medium'], timeout: 60_000 },
    () => expectLevelsByDistance(['unmerged'], 'webgl'),
  );

  (glModule ? it : it.skip)(
    'draws each of more than four levels, its own and merged',
    { tags: ['medium'], timeout: 60_000 },
    () => expectManyLevels(['unmerged', 'merged'], 'webgl'),
  );
});
