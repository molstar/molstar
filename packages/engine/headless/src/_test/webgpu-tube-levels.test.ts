/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { createTubeMesh } from '@molstar/graphics/geo/geometry/tubes/tube-mesh';
import { getTubeOctahedronFrame, writeTubeOctahedron } from '@molstar/graphics/geo/geometry/tubes/tube-octahedron';
import { octahedronIndices } from '@molstar/graphics/geo/primitive/octahedron';
import { Tubes, TubeStride } from '@molstar/graphics/geo/geometry/tubes/tubes';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import {
  TubeFarShift,
  TubeFarStride,
  TubeHidden,
  TubeLevels,
  TubeProfile,
  TubeAxisAfter,
  TubeAxisBefore,
  TubeEndAfter,
  TubeRoundCaps,
  TubeShortSpan,
  TubeStraightEnd,
  TubeStraightStart,
} from '@molstar/graphics/gl/quad-indices';
import {
  canMergeRenderObjects,
  createMergedRenderObject,
  createRenderObject,
  type GraphicsRenderObject,
} from '@molstar/graphics/gl/render-object';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { createFrame, LodView } from '@molstar/graphics/gl/renderable';
import { MergedCullerCounts, MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import type { MergedWants } from '@molstar/graphics/gl/renderable/merged-wants';
import { Scene } from '@molstar/graphics/gl/scene';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { describe, expect, it } from 'vitest';
import { getUnspreadPlacements } from './level-spread.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// A tube drawn from control points (`Tubes`) with levels of detail by the distance, as objects made by hand:
// drawn as its own object, merged and culled on the CPU, and merged and culled on the GPU, each is the grid of its
// distance drawn alone.

const Size = 64;
/** the radius of a member's bounds */
const MemberRadius = 2.2;
/** the grids told apart: four around (a diamond) and two (a flat strip) */
const Fine = 3;
const Coarse = 4;

type Kind = 'levels' | 'fine' | 'coarse';

/** A round tube through `n` points of an arc in the xy plane, closed at its ends */
function createTubeData(n: number) {
  const data = new Float32Array(n * TubeStride);
  const words = new Int32Array(data.buffer);
  for (let i = 0; i < n; ++i) {
    const o = i * TubeStride;
    const a = (i / (n - 1) - 0.5) * 2.4;
    data[o] = 1.6 * Math.sin(a);
    data[o + 1] = 1.6 * Math.cos(a) - 1;
    words[o + 3] = i;
    // across the tube: out of the arc's plane
    data[o + 6] = 1;
    data[o + 7] = 0.5;
    data[o + 8] = 0.5;
    data[o + 9] =
      Math.min(2, i) |
      (Math.min(2, n - 1 - i) << 2) |
      (i === 0 ? 16 : 0) |
      (i === n - 1 ? 32 : 0) |
      (TubeProfile.elliptical << 6);
    data[o + 11] = 0.5;
  }
  return data;
}

/** the tube of `createTubeData` with its octahedron the first point: its grid, then from `boundary` on the octahedron */
function createOctahedronTube(boundary: number) {
  const n = 6;
  const data = new Float32Array((n + 1) * TubeStride);
  data.set(createTubeData(n), TubeStride);
  writeTubeOctahedron(data, n, TubeStride, 0, 0.1);
  const tube = Tubes.create(data, n + 1, undefined, true);
  // the levels between (a coarser grid, the strips) past its start: none drawn
  return Tubes.setLevels(tube, [100, 100], 1, 0, undefined, boundary);
}

/** the octahedron as a mesh, read from its point */
function createOctahedronMesh() {
  const data = createOctahedronTube(1).pointData.ref.value.array;
  const a = Vec3.create(data[4], data[5], data[6]);
  const [u, v] = getTubeOctahedronFrame(a);
  const b = Vec3.scaleAndAdd(Vec3(), Vec3.scale(Vec3(), u, Math.cos(data[11])), v, Math.sin(data[11]));
  const vertices = new Float32Array(18);
  const normals = new Float32Array(18);
  [a, b, Vec3.cross(Vec3(), a, b)].forEach((d, k) => {
    for (const end of [0, 1]) {
      for (let i = 0; i < 3; ++i) {
        const n = (end === 0 ? 1 : -1) * d[i];
        normals[(k * 2 + end) * 3 + i] = n;
        vertices[(k * 2 + end) * 3 + i] = data[i] + n * [data[7], data[8], data[10]][k];
      }
    }
  });
  return Mesh.create(vertices, new Uint32Array(octahedronIndices), normals, new Uint32Array(6), 6, 8);
}

function createTube(kind: Kind, boundary: number, octahedron: boolean) {
  if (octahedron && kind === 'levels') return createOctahedronTube(boundary);
  const n = 6;
  const tube = Tubes.create(createTubeData(n), n);
  // the coarse grid from where a pixel covers `boundary` Å
  if (kind === 'levels') Tubes.setLevels(tube, [boundary], 1);
  return tube;
}

/** instances at `at` of the tube with its two levels, or at one of its grids alone */
function createMember(kind: Kind, boundary: number, at: readonly Vec3[], octahedron = false) {
  const copies = at.length;
  const tube = createTube(kind, boundary, octahedron);
  const transforms = new Float32Array(copies * 16);
  for (let i = 0; i < copies; ++i) {
    Mat4.toArray(Mat4.fromTranslation(Mat4(), at[i]), transforms, i * 16);
  }
  const props = PD.getDefaultValues(Tubes.Params);
  const sphere = Sphere3D.create(Vec3(), MemberRadius);
  const transform = createTransform(transforms, copies, sphere, props.cellSize, props.batchSize);
  if (octahedron && kind === 'coarse') {
    const mesh = createOctahedronMesh();
    mesh.setBoundingSphere(sphere);
    const meshProps = PD.getDefaultValues(Mesh.Params);
    const meshValues = Mesh.Utils.createValuesSimple(mesh, meshProps, Color(0xff8800), 1, transform);
    return createRenderObject('mesh', meshValues, Mesh.Utils.createRenderableState(meshProps), -1);
  }
  tube.setBoundingSphere(sphere);
  const values = Tubes.Utils.createValuesSimple(tube, props, Color(0xff8800), 1, transform);
  ValueCell.update(
    (values as unknown as { itemLevel: ValueCell<number> }).itemLevel,
    kind === 'coarse' ? Coarse : Fine,
  );
  return createRenderObject('tubes', values, Tubes.Utils.createRenderableState(props), -1);
}

/** where the members are, about `Center`: all changing level at one distance, not spread over a range */
const { center: Center, placed: Placed } = getUnspreadPlacements([
  Vec3.create(-1.5, -1.2, 0),
  Vec3.create(-1.5, 1.2, 0),
  Vec3.create(1.5, 0, 0),
]);

/** two members: one of two instances, one of one (drawn without an instance grid) */
const createMembers = (kind: Kind, boundary: number, octahedron = false) => [
  createMember(kind, boundary, Placed.slice(0, 2), octahedron),
  createMember(kind, boundary, Placed.slice(2), octahedron),
];

type Drawn = 'unmerged' | 'merged' | 'gpu';

/**
 * `packed`: culled on the GPU with less room a level than its instances (`MergedCullerLimits.regionSlots`), its members
 * with wants an image's renders tell nothing of
 */
async function expectLevelsByDistance(drawn: readonly Drawn[], octahedron = false, packed = false) {
  const { regionSlots, regionLeast } = MergedCullerLimits;
  if (packed) MergedCullerLimits.regionSlots = 0;
  if (packed) MergedCullerLimits.regionLeast = 1;
  const { grown } = MergedCullerCounts;
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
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
    expect(canMergeRenderObjects(createMembers('levels', boundary, octahedron))).toBe(true);
    const create: Record<Drawn, () => GraphicsRenderObject[]> = {
      unmerged: () => createMembers('levels', boundary, octahedron),
      merged: () => [createMergedRenderObject(createMembers('levels', boundary, octahedron))],
      gpu: () => {
        const wants: MergedWants | undefined = packed
          ? { finest: new Uint8Array(2), count: 2, version: 0, drawn: true, made: false, want: () => {} }
          : undefined;
        return [createMergedRenderObject(createMembers('levels', boundary, octahedron), { gpuCulling: true, wants })];
      },
    };
    const scenes: Record<string, Scene> = {
      fine: scene(createMembers('fine', boundary, octahedron)),
      coarse: scene(createMembers('coarse', boundary, octahedron)),
    };
    const layouts = MergedCullerCounts.layouts;
    for (const name of drawn) scenes[name] = scene(create[name]());
    // culled on the GPU: its culler laid out
    if (drawn.includes('gpu')) expect(MergedCullerCounts.layouts).toBeGreaterThan(layouts);

    const renderer = Renderer.create(graphics);
    renderer.setStillViews(packed);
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
      // the regions a cull found too small grown
      if (packed) for (let i = 0; i < 3; ++i) await frame(s);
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

    look(1);
    const nearFine = picture(await image(scenes.fine));
    // a tube drawn, the grids told apart
    expect(nearFine).toMatch(/[a-z]/);
    expect(picture(await image(scenes.coarse))).not.toBe(nearFine);
    for (const name of drawn) expect(picture(await image(scenes[name])), `${name}, near`).toBe(nearFine);

    look(3);
    const farPixels = await image(scenes.coarse);
    const farCoarse = picture(farPixels);
    expect(farCoarse).toMatch(/[a-z]/);
    expect(picture(await image(scenes.fine))).not.toBe(farCoarse);
    for (const name of drawn) {
      const pixels = await image(scenes[name]);
      if (!octahedron) expect(picture(pixels), `${name}, far`).toBe(farCoarse);
      // as the mesh: the same pixels, the same shading but at its edges (a tube's normals there not away from the view)
      else {
        const shape = (p: string) => p.replace(/[a-z]/g, '#');
        expect(shape(picture(pixels)), `${name}, far`).toBe(shape(farCoarse));
        expect(pixels.filter((c, i) => c < farPixels[i] - 8).length, `${name}, far: darker`).toBe(0);
        const covered = shape(farCoarse).split('#').length - 1;
        const same = pixels.filter((c, i) => i % 4 === 0 && c !== pixels[0] && Math.abs(c - farPixels[i]) <= 8).length;
        expect(same, `${name}, far: shaded alike`).toBeGreaterThan(covered * 0.6);
      }
    }

    // across the boundary: each instance once, at the level of its nearest point, the finer
    look(Math.sqrt(3));
    const acrossFine = picture(await image(scenes.fine));
    for (const name of drawn) expect(picture(await image(scenes[name])), `${name}, across`).toBe(acrossFine);

    // and back: the lists of the view, not of the first one drawn
    look(1);
    for (const name of drawn) expect(picture(await image(scenes[name])), `${name}, near again`).toBe(nearFine);
    if (packed) expect(MergedCullerCounts.grown).toBeGreaterThan(grown);

    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    MergedCullerLimits.regionSlots = regionSlots;
    MergedCullerLimits.regionLeast = regionLeast;
    plugin.dispose();
  }
}

/**
 * A tube of `n` points whole, or cut in pieces of `size`: each a tube of its own of its points and the two beyond a
 * cut (not drawn, their neighbors'), at the grid `level`
 */
function createCut(cut: boolean, level: number, copies: number, n = 12, size = 6) {
  const whole = createTubeData(n);
  const pieces: [first: number, end: number][] = [];
  if (cut) for (let first = 0; first < n; first += size) pieces.push([first, Math.min(n, first + size)]);
  else pieces.push([0, n]);
  return pieces.map(([first, end]) => {
    const from = Math.max(0, first - 2);
    const to = Math.min(n, end + 2);
    const data = whole.slice(from * TubeStride, to * TubeStride);
    for (let i = from; i < to; ++i) {
      if (i < first || i >= end) data[(i - from) * TubeStride + 9] += TubeHidden;
    }
    const tube = Tubes.create(data, to - from);
    const transforms = new Float32Array(copies * 16);
    for (let i = 0; i < copies; ++i) {
      Mat4.toArray(Mat4.fromTranslation(Mat4(), Vec3.create(0, i * 1.5 - 0.5, 0)), transforms, i * 16);
    }
    const props = PD.getDefaultValues(Tubes.Params);
    const sphere = Sphere3D.create(Vec3(), MemberRadius);
    const transform = createTransform(transforms, copies, sphere, props.cellSize, props.batchSize);
    tube.setBoundingSphere(sphere);
    const values = Tubes.Utils.createValuesSimple(tube, props, Color(0xff8800), 1, transform);
    ValueCell.update((values as unknown as { itemLevel: ValueCell<number> }).itemLevel, level);
    return createRenderObject('tubes', values, Tubes.Utils.createRenderableState(props), -1);
  });
}

/**
 * A tube cut in pieces (objects of their own, merged, and merged and culled on the GPU) is the tube whole: one of
 * twelve points in two pieces, or (`long`) one of 2,500 points in pieces of 256
 */
async function expectPiecesAsWhole(long = false) {
  const n = long ? 2500 : 12;
  const size = long ? 256 : 6;
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(camera.getFocus(Vec3(), 3.5), 0);
    camera.update();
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
      for (let i = 0; i < 3; ++i) {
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
      return pixels;
    };
    const differing = (a: number[], b: number[]) => {
      let n = 0;
      for (let i = 0; i < a.length; i += 4) if (a[i] !== b[i] || a[i + 1] !== b[i + 1] || a[i + 2] !== b[i + 2]) n++;
      return n;
    };
    for (const level of long ? [1] : [1, Fine]) {
      const whole = await image(scene(createCut(false, level, 2, n, size)));
      // a tube drawn
      expect(differing(whole, new Array(whole.length).fill(whole[0]))).toBeGreaterThan(50);
      expect(differing(await image(scene(createCut(true, level, 2, n, size))), whole), `unmerged, grid ${level}`).toBe(
        0,
      );
      // a piece draws its own points alone, not the two beyond its cut: the pieces cover the tube once
      const blank = new Array(whole.length).fill(whole[0]);
      if (!long) {
        const [first, second] = createCut(true, level, 2);
        const apart = differing(await image(scene([first])), blank) + differing(await image(scene([second])), blank);
        expect(apart, `pieces apart, grid ${level}`).toBeLessThan(differing(whole, blank) * 1.15);
      }
      const merged = scene([createMergedRenderObject(createCut(true, level, 2, n, size))]);
      expect(differing(await image(merged), whole), `merged, grid ${level}`).toBe(0);
      // the pieces culled on the GPU (a piece a record); the tube whole too, one record of more points than a run
      // (its pattern's indices of as many)
      const layouts = MergedCullerCounts.layouts;
      const culled = scene([createMergedRenderObject(createCut(true, level, 2, n, size), { gpuCulling: true })]);
      expect(differing(await image(culled), whole), `culled on the GPU, grid ${level}`).toBe(0);
      expect(MergedCullerCounts.layouts, `culled on the GPU, grid ${level}`).toBeGreaterThan(layouts);
      if (long) {
        const before = MergedCullerCounts.layouts;
        const uncut = scene([createMergedRenderObject(createCut(false, level, 2, n, size), { gpuCulling: true })]);
        expect(differing(await image(uncut), whole), 'whole, the GPU cull asked for').toBe(0);
        expect(MergedCullerCounts.layouts, 'whole, the GPU cull asked for').toBeGreaterThan(before);
      }
    }
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/**
 * The mesh of a tube (`createTubeMesh`, an export's) drawn as the tube: the same surface at each grid, a flat ribbon
 * with an arrow, a round tube, one of round caps and points alone
 */
async function expectMeshAsTube() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size * 2, height: Size * 2 });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const size = Size * 2;
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, size, size);
    camera.setState(camera.getFocus(Vec3(), 3.2), 0);
    camera.update();

    const n = 6;
    const kinds = [
      'round',
      'ellipse',
      'ribbon',
      'domed',
      'continued',
      'cut',
      'short',
      'sizes',
      'arrows',
      'alone',
    ] as const;
    /** an arc's points: round (of flat or round caps), or a ribbon of square profile ending in an arrow */
    const data = (kind: (typeof kinds)[number]) => {
      const d = createTubeData(n);
      // a helix's flat profile, its edges' normals far off its faces at a coarse grid
      if (kind === 'ellipse') for (let i = 0; i < n; ++i) d.set([0.9, 0.18], i * TubeStride + 7);
      if (kind === 'domed') for (let i = 0; i < n; ++i) d[i * TubeStride + 9] += TubeRoundCaps;
      // spans from nearer the point before
      if (kind === 'short') for (let i = 0; i < n; ++i) d[i * TubeStride + 9] += TubeShortSpan;
      if (kind === 'continued') {
        // a trace of its own from the second point to the last but one, straight beyond them
        // (round caps on it), those next to it on to its axis
        const ends = [1, n - 2];
        d[TubeStride + 9] += 16 + TubeStraightStart + TubeRoundCaps;
        d[9] += 32 + TubeAxisAfter;
        d[(n - 3) * TubeStride + 9] += TubeEndAfter;
        d[(n - 2) * TubeStride + 9] += 32 + TubeStraightEnd + TubeRoundCaps;
        d[(n - 1) * TubeStride + 9] += 16 + TubeAxisBefore;
        for (const i of ends) {
          const from = (i === 1 ? 2 : n - 3) * TubeStride;
          const o = i * TubeStride;
          const away = Vec3.create(d[o] - d[from], d[o + 1] - d[from + 1], d[o + 2] - d[from + 2]);
          Vec3.toArray(Vec3.setMagnitude(away, away, 0.6), d, o + 4);
        }
      }
      if (kind === 'cut') {
        // helices along their axis cut to a point, a chain's first and last: straight both ways, their neighbors on to
        // their axis
        for (const [i, inside] of [
          [0, 1],
          [n - 1, n - 2],
        ]) {
          const [o, from] = [i * TubeStride, inside * TubeStride];
          d[o + 9] += TubeStraightStart + TubeStraightEnd;
          d[from + 9] += i === 0 ? 16 + TubeAxisBefore : 32 + TubeAxisAfter;
          const before = Vec3.create(d[o] - d[from], d[o + 1] - d[from + 1], d[o + 2] - d[from + 2]);
          Vec3.toArray(Vec3.setMagnitude(before, before, i === 0 ? 1.4 : -1.4), d, o + 4);
        }
      }
      if (kind === 'alone') {
        // each a chain of its own: spheres, by the height or by the size given
        for (let i = 0; i < n; ++i)
          d.set([0.4, 0.2, 16 | 32 | (TubeProfile.elliptical << 6), i % 2 ? -0.3 : 0], i * TubeStride + 7);
      }
      if (kind !== 'ribbon' && kind !== 'sizes' && kind !== 'arrows') return d;
      for (let i = 0; i < n; ++i) {
        const o = i * TubeStride;
        d[o + 7] = 0.9;
        d[o + 8] = 0.2;
        // (of a chain's first and last point: half a span long)
        const arrow = kind === 'arrows' ? i === 0 || i === n - 1 : i === n - 2;
        d[o + 9] =
          Math.min(2, i) |
          (Math.min(2, n - 1 - i) << 2) |
          (i === 0 || arrow ? 16 : 0) |
          (i >= n - 3 ? 32 : 0) |
          (TubeProfile.square << 6);
        d[o + 10] = arrow ? 1.5 : 0;
      }
      if (kind === 'sizes') {
        // each point of another size, the third a round one wider than its size: up to a cap on to the neighbor's
        for (let i = 0; i < n; ++i) for (const k of [7, 8]) d[i * TubeStride + k] *= i % 2 ? 0.5 : 1.2;
        const o = 2 * TubeStride;
        d.set([0.6, 0.6, 2 | (2 << 2) | 16 | 32 | (TubeProfile.elliptical << 6), -0.3], o + 7);
        d[o - TubeStride + 9] += 32;
        // (closed on both sides already: the span before the arrow)
        d[o + TubeStride + 9] += 16;
      }
      return d;
    };
    const sphere = Sphere3D.create(Vec3(), 3.2);
    const transform = () => createTransform(Mat4.toArray(Mat4.identity(), new Float32Array(16), 0), 1, sphere, 0, 0);
    const tubeObject = (d: Float32Array, level: number) => {
      const tube = Tubes.create(d, n);
      tube.setBoundingSphere(sphere);
      const props = PD.getDefaultValues(Tubes.Params);
      const values = Tubes.Utils.createValuesSimple(tube, props, Color(0xff8800), 1, transform());
      ValueCell.update((values as unknown as { itemLevel: ValueCell<number> }).itemLevel, level);
      return createRenderObject('tubes', values, Tubes.Utils.createRenderableState(props), -1);
    };
    const meshObject = (d: Float32Array, level: number) => {
      const m = createTubeMesh(d, n, level);
      const mesh = Mesh.create(m.vertices, m.indices, m.normals, m.groups, m.vertexCount, m.triangleCount);
      mesh.setBoundingSphere(sphere);
      const props = PD.getDefaultValues(Mesh.Params);
      const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform());
      return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
    };
    const renderer = Renderer.create(graphics);
    const target = graphics.createRenderTarget(size, size, 'depth-stencil');
    const image = async (object: GraphicsRenderObject) => {
      const s = Scene.create(graphics);
      s.add(object);
      s.commit();
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, s, graphics.describeTarget(target)),
      );
      let pixels: number[] = [];
      for (let i = 0; i < 3; ++i) {
        renderer.update(camera, s, createFrame());
        renderer.prepareCull(s);
        graphics.beginRenderPass(target);
        renderer.setViewport(0, 0, size, size);
        renderer.clear(true);
        renderer.renderOpaque(s, camera);
        graphics.flush();
        pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, size, size));
        await graphics.resources.pending.whenReady();
      }
      return pixels;
    };
    for (const kind of kinds) {
      for (const level of [0, 2, 3]) {
        const tube = await image(tubeObject(data(kind), level));
        const mesh = await image(meshObject(data(kind), level));
        let covered = 0;
        let apart = 0;
        let shade = 0;
        let far = 0;
        for (let i = 0; i < tube.length; i += 4) {
          const a = tube[i] !== tube[0] || tube[i + 1] !== tube[1] || tube[i + 2] !== tube[2];
          const b = mesh[i] !== mesh[0] || mesh[i + 1] !== mesh[1] || mesh[i + 2] !== mesh[2];
          if (a) covered += 1;
          if (a !== b) apart += 1;
          else if (a) {
            const d = Math.abs(tube[i] - mesh[i]) + Math.abs(tube[i + 1] - mesh[i + 1]);
            shade += d;
            if (d > 30) far += 1;
          }
        }
        const name = `${kind}, grid ${level}`;
        expect(covered, name).toBeGreaterThan(size * size * 0.03);
        // the same triangles: an edge's pixel at most; the same normals: no line of pixels shaded another way
        expect(apart / covered, name).toBeLessThan(0.01);
        expect(shade / covered, name).toBeLessThan(0.5);
        expect(far / covered, name).toBeLessThan(0.001);
      }
    }
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/**
 * A tube's coarser level drawn with its width scale (`Tubes.setLevels`' `scales`): its round profiles that much wider,
 * drawn alone and merged (the level from any distance: a boundary of a hair)
 */
async function expectWidthScaled() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(camera.getFocus(Vec3(), 2.5), 0);
    camera.update();
    const member = (scale: number) => {
      const tube = Tubes.create(createTubeData(6), 6);
      Tubes.setLevels(tube, [1e-6], 1, 0, [1, scale]);
      const props = PD.getDefaultValues(Tubes.Params);
      const sphere = Sphere3D.create(Vec3(), MemberRadius);
      const transform = createTransform(new Float32Array(Mat4.identity()), 1, sphere, props.cellSize, props.batchSize);
      tube.setBoundingSphere(sphere);
      const values = Tubes.Utils.createValuesSimple(tube, props, Color(0xff8800), 1, transform);
      // 16 around, the coarser level 8
      ValueCell.update((values as unknown as { itemLevel: ValueCell<number> }).itemLevel, 1);
      return createRenderObject('tubes', values, Tubes.Utils.createRenderableState(props), -1);
    };
    const renderer = Renderer.create(graphics);
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    /** the pixels the tube covers */
    const covered = async (object: GraphicsRenderObject) => {
      const s = Scene.create(graphics);
      s.add(object);
      s.commit();
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, s, graphics.describeTarget(target)),
      );
      let pixels = new Uint8Array(0);
      for (let i = 0; i < 3; ++i) {
        renderer.update(camera, s, createFrame());
        renderer.prepareCull(s);
        graphics.beginRenderPass(target);
        renderer.setViewport(0, 0, Size, Size);
        renderer.clear(true);
        renderer.renderOpaque(s, camera);
        graphics.flush();
        pixels = new Uint8Array(await graphics.readRenderTarget(target, 0, 0, Size, Size));
        await graphics.resources.pending.whenReady();
      }
      let n = 0;
      for (let i = 0; i < pixels.length; i += 4) {
        if (pixels[i] !== pixels[0] || pixels[i + 1] !== pixels[1] || pixels[i + 2] !== pixels[2]) n++;
      }
      return n;
    };
    const plain = await covered(member(1));
    expect(plain).toBeGreaterThan(100);
    // its silhouette half as wide again (the profile's vertex across the view on the grid of 8 too)
    expect((await covered(member(1.5))) / plain).toBeGreaterThan(1.35);
    const merged = await covered(createMergedRenderObject([member(1.5), member(1.5)]));
    expect(merged / plain).toBeGreaterThan(1.35);
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/**
 * The ghost of what a clip plane removes of near copies, culled on the GPU: the strips', of every copy, as of a tube of
 * the strips alone; with bands by instance and by each fragment's distance.
 */
async function expectGhostByStrips() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(camera.getFocus(Center, 4), 0);
    camera.update();
    const clip = {
      variant: 'pixel' as const,
      objects: [
        {
          type: 'plane' as const,
          invert: false,
          position: Center,
          rotation: { axis: Vec3.create(0, 0, 1), angle: 20 },
          scale: Vec3.create(1, 1, 1),
          transform: Mat4.identity(),
        },
      ],
    };
    /** a copy at each place, a member of two and one of one: in levels (the octahedron far off), or strips alone */
    const members = (fadeBy?: 'instance' | 'fragment') =>
      [Placed.slice(0, 2), Placed.slice(2)].map((at) => {
        const tube = createOctahedronTube(100);
        // the points the strips run over, every fourth (`createTubeData` has none)
        const data = tube.pointData.ref.value.array;
        for (let i = 0; i < 6; ++i) {
          data[(i + 1) * TubeStride + 9] +=
            ((i % TubeFarStride) << TubeFarShift) + (Math.min(TubeFarStride, 5 - i) << (TubeFarShift + 2));
        }
        if (!fadeBy) ValueCell.update(tube.lodLevels, [] as never);
        else {
          Tubes.setLevels(tube, [50, 60], 1, 0.2, undefined, 100);
          ValueCell.update(tube.lodLevels, Object.assign(tube.lodLevels.ref.value, { fadeBy }));
        }
        const transforms = new Float32Array(at.length * 16);
        at.forEach((p, i) => Mat4.toArray(Mat4.fromTranslation(Mat4(), p), transforms, i * 16));
        const props = { ...PD.getDefaultValues(Tubes.Params), clip };
        const sphere = Sphere3D.create(Vec3(), MemberRadius);
        const transform = createTransform(transforms, at.length, sphere, props.cellSize, props.batchSize);
        tube.setBoundingSphere(sphere);
        const values = Tubes.Utils.createValuesSimple(tube, props, Color(0xff8800), 1, transform);
        const { itemLevel } = values as unknown as { itemLevel: ValueCell<number> };
        ValueCell.update(itemLevel, fadeBy ? Fine : TubeLevels);
        return createRenderObject('tubes', values, Tubes.Utils.createRenderableState(props), -1);
      });
    const renderer = Renderer.create(graphics);
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const ghostTarget = graphics.createRenderTarget(Size, Size, 'depth-stencil', 'uint8', 'nearest');
    const ghost = async (objects: GraphicsRenderObject[]) => {
      const s = Scene.create(graphics);
      for (const o of objects) s.add(o);
      s.commit();
      await graphics.resources.preparePipelines([
        ...renderer.collect({ name: 'opaque' }, s, graphics.describeTarget(target)),
        ...renderer.collect({ name: 'clipGhost' }, s, graphics.describeTarget(ghostTarget)),
      ]);
      let pixels: number[] = [];
      for (let i = 0; i < 4; ++i) {
        renderer.update(camera, s, createFrame());
        renderer.prepareCull(s, false, true);
        graphics.beginRenderPass(target);
        renderer.setViewport(0, 0, Size, Size);
        renderer.clear(true);
        renderer.renderOpaque(s, camera);
        graphics.beginRenderPass(ghostTarget);
        renderer.clearDepth(true);
        renderer.renderClipGhost(s, camera);
        graphics.flush();
        pixels = Array.from(await graphics.readRenderTarget(ghostTarget, 0, 0, Size, Size));
        await graphics.resources.pending.whenReady();
      }
      return pixels;
    };
    const strips = await ghost(members());
    const covered = strips.filter((c, i) => i % 4 === 0 && strips.slice(i, i + 4).some((v, k) => v !== strips[k]));
    expect(covered.length).toBeGreaterThan(40);
    for (const fadeBy of ['instance', 'fragment'] as const) {
      const culled = await ghost([createMergedRenderObject(members(fadeBy), { gpuCulling: true })]);
      expect(culled, fadeBy).toEqual(strips);
    }
    target.destroy();
    ghostTarget.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

describe.skipIf(!WebGPU.module)("a tube's levels of detail", () => {
  it(
    "draws the ghost of near copies' clipped parts by their strips, culled on the GPU",
    { tags: ['medium'], timeout: 120_000 },
    () => expectGhostByStrips(),
  );

  it("draws a coarser level's round profiles by its width scale, alone and merged", () => expectWidthScaled(), 60_000);

  it("draws a tube's mesh (an export's) as the tube", { tags: ['medium'], timeout: 120_000 }, () => expectMeshAsTube());

  it('draws the grid of its distance', () => expectLevelsByDistance(['unmerged']), 60_000);

  it(
    'draws the grid of its distance merged, on the CPU cull and on the GPU cull',
    { tags: ['medium'], timeout: 120_000 },
    () => expectLevelsByDistance(['merged', 'gpu']),
  );

  it('draws the grid of its distance with less room a level than its instances', { timeout: 120_000 }, () =>
    expectLevelsByDistance(['gpu'], false, true),
  );

  it("draws a tube's octahedron from its start on, as the mesh of its axes", () => {
    return expectLevelsByDistance(['unmerged'], true);
  }, 60_000);

  it(
    "draws a tube's octahedron merged, on the CPU cull and on the GPU cull",
    { tags: ['medium'], timeout: 120_000 },
    () => expectLevelsByDistance(['merged', 'gpu'], true),
  );

  it('draws a tube cut into pieces as the tube whole', { tags: ['medium'], timeout: 120_000 }, () =>
    expectPiecesAsWhole(),
  );

  it(
    'draws a tube of more points than a draw covers cut into pieces, culled on the GPU',
    { tags: ['medium'], timeout: 120_000 },
    () => expectPiecesAsWhole(true),
  );
});
