/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// a smoothed layer on a texture mesh (a GPU surface): its grid splatted on the GPU (compute kernels), drawn as the CPU
// mesh's grid, the instances it does not reach left out of the grid
import { afterAll, describe, expect, it } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { Box3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Interval } from '@molstar/core/data/int';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Structure, StructureElement } from '@molstar/model/model/structure';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { createFrame } from '@molstar/graphics/gl/renderable';
import { Scene } from '@molstar/graphics/gl/scene';
import { isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { Theme } from '@molstar/graphics/theme/theme';
import { UnitsRepresentation } from '@molstar/graphics/repr/structure/units-representation';
import {
  GaussianSurfaceMeshParams,
  GaussianSurfaceMeshVisual,
  GaussianSurfaceTextureMeshVisual,
} from '@molstar/graphics/repr/structure/visual/gaussian-surface-mesh';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 128;
const TwoChainsPdb = `${Array.from({ length: 48 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const chain = i < 24 ? 'A' : 'B';
  const k = i % 24;
  const [x, y, z] = [(i < 24 ? 0 : 6) + Math.cos(k * 0.6) * 2, Math.sin(k * 0.6) * 2, k * 0.6];
  return `ATOM  ${String(i + 1).padStart(5)}  CA  ALA ${chain}${String(k + 1).padStart(4)}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Smooth = { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } };
const Off = { name: 'off', params: {} };

async function createPlugin() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  await plugin.init();
  return plugin;
}

/** one plugin for the file: its device's pipelines compiled once */
let shared: Promise<HeadlessPluginContext> | undefined;
const sharedPlugin = () => (shared ??= createPlugin());
afterAll(async () => (await shared)?.dispose());

async function setup(plugin: HeadlessPluginContext) {
  const data = await plugin.builders.data.rawData({ data: TwoChainsPdb, label: 'test' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = (await plugin.builders.structure.createStructure(model)).obj!.data;
  const registries = {
    colorThemeRegistry: plugin.representation.structure.themes.colorThemeRegistry,
    sizeThemeRegistry: plugin.representation.structure.themes.sizeThemeRegistry,
  };
  return { structure, registries };
}

/** an overpaint on the half of `unit` toward the camera (along the helices' axis): the smoothing seen at its edge */
function overpaintOf(structure: Structure, unit: Structure['units'][number]) {
  const n = unit.elements.length;
  const loci = StructureElement.Loci(structure, [{ unit, indices: Interval.ofBounds(n / 2, n) }]);
  return { kind: 'element-loci', layers: [{ loci, color: Color(0xff0000), clear: false }] } as const;
}

/** pixels of `a` and `b` that differ by more than 24 summed over rgb */
function differing(a: Uint8Array, b: Uint8Array) {
  let n = 0;
  for (let i = 0; i < a.length; i += 4) {
    if (Math.abs(a[i] - b[i]) + Math.abs(a[i + 1] - b[i + 1]) + Math.abs(a[i + 2] - b[i + 2]) > 24) n++;
  }
  return n;
}

/**
 * a Gaussian surface of `structure` with `overpaint`, a texture mesh or a CPU mesh per group (`merged`: the texture
 * meshes merged), its visual's props
 */
async function createRepr(
  graphics: GraphicsContext,
  registries: any,
  structure: Structure,
  geometry: 'texture-mesh' | 'mesh',
  overpaint: any,
  smoothColors: any,
  colorTheme = 'uniform',
  merged = false,
) {
  // the visuals themselves, not the representation's choice by size (these surfaces are small: on the CPU); per group
  // without their merge builders (the mesh's grid sampled by the fragments)
  const perGroup = <V extends object>(visual: V) =>
    merged ? visual : new Proxy(visual, { get: (t, k) => (k === 'builder' ? undefined : Reflect.get(t, k)) });
  const visualCtor = (materialId: number) =>
    perGroup(
      geometry === 'texture-mesh'
        ? GaussianSurfaceTextureMeshVisual(materialId)
        : GaussianSurfaceMeshVisual(materialId),
    );
  const repr = UnitsRepresentation(
    'test',
    { graphics, ...registries },
    () => GaussianSurfaceMeshParams as any,
    visualCtor as any,
  );
  repr.setTheme(
    Theme.create(registries, { structure }, { colorTheme: { name: colorTheme }, sizeTheme: { name: 'physical' } }),
  );
  const props = { ...PD.getDefaultValues(GaussianSurfaceMeshParams), resolution: 0.5, smoothColors };
  await repr.createOrUpdate(props as any, structure).run();
  repr.setState({ overpaint });
  return repr;
}

/** `repr` drawn opaque from the side (the helices' axis across the view) */
async function image(graphics: GraphicsContext, repr: ReturnType<typeof UnitsRepresentation>) {
  const scene = Scene.create(graphics);
  for (const o of repr.renderObjects) scene.add(o);
  scene.commit();
  const camera = new Camera();
  Viewport.set(camera.viewport, 0, 0, Size, Size);
  const { center, radius } = scene.boundingSphere;
  camera.setState(camera.getFocus(center, radius, Vec3.create(0, 0, 1), Vec3.create(0, 1, 0)), 0);
  camera.update();
  const renderer = Renderer.create(graphics);
  const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
  await graphics.resources.preparePipelines(
    renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
  );
  let pixels = new Uint8Array(0);
  for (let i = 0; i < 2; ++i) {
    // a merged object's members' changes (their counts read back, their tables moved), as a frame of the viewer takes
    scene.updateChanged(false);
    renderer.update(camera, scene, createFrame());
    graphics.beginRenderPass(target);
    renderer.setViewport(0, 0, Size, Size);
    renderer.clear(true);
    renderer.renderOpaque(scene, camera);
    graphics.flush();
    await graphics.resources.pending.whenReady();
    pixels = new Uint8Array(await graphics.readRenderTarget(target, 0, 0, Size, Size));
  }
  for (const o of repr.renderObjects) scene.remove(o);
  return pixels;
}

/**
 * `repr` drawn while its extraction settles (a surface extracted again: its vertices placed anew, its data by vertex
 * sampled again), then drawn settled
 */
async function settledImage(graphics: GraphicsContext, repr: ReturnType<typeof UnitsRepresentation>) {
  await image(graphics, repr);
  await graphics.resources.pending.whenReady();
  return image(graphics, repr);
}

describe.skipIf(!WebGPU.module)('smoothed layers on texture meshes (WebGPU)', () => {
  it(
    'draws an overpaint on one chain as the CPU mesh does',
    { tags: ['medium'] },
    async () => {
      const plugin = await sharedPlugin();
      const graphics = plugin.canvas3d!.graphics;
      const { structure, registries } = await setup(plugin);
      const overpaint = overpaintOf(structure, structure.units[0]);
      const draw = async (geometry: 'texture-mesh' | 'mesh', smoothColors: any, merged = false) => {
        const repr = await createRepr(
          graphics,
          registries,
          structure,
          geometry,
          overpaint,
          smoothColors,
          'uniform',
          merged,
        );
        const types = repr.renderObjects.map((o) => o.type);
        const isMerged = repr.renderObjects.every((o) => isMergedRenderObject(o));
        const values = repr.renderObjects[0].values as any;
        const layerType = values.dOverpaintType.ref.value;
        const gpu = !!values.tOverpaint.ref.value.gpu;
        const pixels = await settledImage(graphics, repr);
        repr.destroy();
        return { types, merged: isMerged, layerType, gpu, pixels };
      };
      const smoothed = await draw('texture-mesh', Smooth);
      const cpu = await draw('mesh', Smooth);
      const plain = await draw('texture-mesh', Off);
      const merged = await draw('texture-mesh', Smooth, true);
      const toCpu = differing(smoothed.pixels, cpu.pixels);
      const plainToCpu = differing(plain.pixels, cpu.pixels);
      // a texture mesh a group, its layer sampled at its vertices (per instance) on the GPU: no grid; the CPU mesh's a
      // grid sampled per fragment
      expect(smoothed.types).toEqual(['texture-mesh', 'texture-mesh']);
      expect(smoothed.layerType).toBe('vertexInstance');
      expect(smoothed.gpu).toBe(true);
      expect(cpu.layerType).toBe('volumeInstance');
      expect(plain.layerType).not.toBe('volumeInstance');
      // the plain layer's hard edge apart from the CPU grid's soft one, the GPU's samples nearer it (measured 37 to 134
      // against 277 pixels, from run to run, merged 66 to 141; without a layer the surfaces 32 apart: marching cubes on
      // the GPU's density). Not closer: the grids' lattices differ (the CPU's on the bounding box's cells), the GPU's
      // splat takes every ninth vertex of the arena, whose order is its kernels' appends, and the colors are
      // interpolated across a triangle
      expect(plainToCpu).toBeGreaterThan(200);
      expect(toCpu).toBeLessThan(plainToCpu * 0.75);
      // merged: an object a part (the reached chain's segment of a layer of its own), its layer sampled per vertex
      // alike
      expect(merged.types).toEqual(['texture-mesh', 'texture-mesh']);
      expect(merged.merged).toBe(true);
      expect(merged.layerType).toBe('vertexInstance');
      expect(differing(merged.pixels, cpu.pixels)).toBeLessThan(plainToCpu * 0.75);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    },
    60_000,
  );

  it(
    "samples smoothed colors at the vertices (data by vertex written on the GPU), near the CPU mesh's grid",
    { tags: ['medium'] },
    async () => {
      const plugin = await sharedPlugin();
      const graphics = plugin.canvas3d!.graphics;
      const { structure, registries } = await setup(plugin);
      const draw = async (geometry: 'texture-mesh' | 'mesh', smoothColors: any) => {
        const repr = await createRepr(
          graphics,
          registries,
          structure,
          geometry,
          undefined,
          smoothColors,
          'element-index',
        );
        const values = repr.renderObjects[0].values as any;
        const colorType = values.colorType.ref.value;
        const gpu = !!values.tColor.ref.value.gpu;
        const pixels = await settledImage(graphics, repr);
        repr.destroy();
        return { colorType, gpu, pixels };
      };
      const smoothed = await draw('texture-mesh', Smooth);
      const cpu = await draw('mesh', Smooth);
      const plain = await draw('texture-mesh', Off);
      // per vertex (and instance: element-index colors by group and instance), sampled on the GPU: no grid; the CPU
      // mesh's a grid sampled per fragment
      expect(smoothed.colorType).toBe('vertexInstance');
      expect(smoothed.gpu).toBe(true);
      expect(cpu.colorType).toBe('volumeInstance');
      expect(plain.colorType).toBe('groupInstance');
      // the plain colors' hard edges apart from the CPU grid's soft ones, the vertices' samples near them (measured 29
      // to 34 against 432 pixels; the colors interpolated across a triangle, not sampled per fragment)
      const toCpu = differing(smoothed.pixels, cpu.pixels);
      const plainToCpu = differing(plain.pixels, cpu.pixels);
      expect(plainToCpu).toBeGreaterThan(200);
      expect(toCpu).toBeLessThan(plainToCpu * 0.3);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    },
    60_000,
  );

  it('leaves the instances the layer does not reach out: their vertices zero', async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics;
    const { structure: single, registries } = await setup(plugin);
    // three copies 40 Å apart, a group of three instances a chain
    const transforms = [0, 1, 2].map((i) => Mat4.fromTranslation(Mat4(), Vec3.create(i * 40, 0, 0)));
    const structure = Structure.create([...Structure.instances(single, transforms).units]);
    const reached = structure.units[0];
    const repr = await createRepr(
      graphics,
      registries,
      structure,
      'texture-mesh',
      overpaintOf(structure, reached),
      Smooth,
    );
    await graphics.resources.pending.whenReady();
    const object = repr.renderObjects.find((o) => (o.values as any).dOverpaintType.ref.value === 'vertexInstance')!;
    const values = object.values as any;
    expect(values.instanceCount.ref.value).toBe(3);
    // sampled at the vertices of each instance (by instance, its surface's vertex capacity apart): the reached one's
    // overpainted, the others' (40 Å away, no cell shared with it) zero
    const capacity = values.uIsoVertexCapacity.ref.value;
    const data = await values.tOverpaint.ref.value.gpu.read();
    const painted = [0, 0, 0];
    for (let i = 0; i < 3; ++i) {
      for (let v = 0; v < capacity; ++v) if (data[(i * capacity + v) * 4 + 3] > 0) painted[i]++;
    }
    expect(painted.filter((n) => n > 0).length).toBe(1);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    repr.destroy();
  }, 60_000);
});
