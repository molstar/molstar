/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, afterAll, describe, expect, it, vi } from 'vitest';
import { until } from '@molstar/test-harness/wait';
import { Mat4, Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { StructureUnitTransforms } from '@molstar/model/model/structure/structure/util/unit-transforms';
import { setTimingMode } from '@molstar/core/util/debug';
import { now } from '@molstar/core/util/now';
import { RuntimeContext, Task } from '@molstar/core/task';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Structure, StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { Interval } from '@molstar/core/data/int';
import { Color } from '@molstar/core/util/color';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { isPositionLocation } from '@molstar/graphics/geo/util/location-iterator';
import { PickType, Renderer } from '@molstar/graphics/gl/renderer';
import { createRenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import { createFrame, type LodLevelsValue, type MultiDrawBaseData } from '@molstar/graphics/gl/renderable';
import {
  createMergedRenderObject,
  createRenderObject,
  getMergedMembers,
  type GraphicsRenderObject,
  isMergedRenderObject,
} from '@molstar/graphics/gl/render-object';
import { MergedCullerCounts, MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import type { MergedWants } from '@molstar/graphics/gl/renderable/merged-wants';
import { AutoIsoClass, getIsoClass, IsoClasses, type OcclusionPyramid } from '@molstar/graphics/gl/compute/cell-cull';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import {
  computeTextureMeshIsosurface,
  extractIsosurface,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import type { DataArray } from '@molstar/graphics/gl/renderable/util';
import type { ComputeContext, KernelRequest, StorageBuffer } from '@molstar/graphics/gl/compute';
import {
  getVertexArenas,
  getVertexArenaStats,
  readArenaVertices,
  type VertexArena,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { IsosurfaceTableHeader } from '@molstar/graphics/gl/compute/marching-cubes/page-size';
import { SegmentTexels } from '@molstar/graphics/gl/renderable/schema';
import { Scene } from '@molstar/graphics/gl/scene';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { Theme } from '@molstar/graphics/theme/theme';
import { UnitsRepresentation } from '@molstar/graphics/repr/structure/units-representation';
import {
  MolecularSurfaceMeshParams,
  MolecularSurfaceVisual,
} from '@molstar/graphics/repr/structure/visual/molecular-surface-mesh';
import {
  MolecularSurfaceWireframeParams,
  MolecularSurfaceWireframeVisual,
} from '@molstar/graphics/repr/structure/visual/molecular-surface-wireframe';
import {
  GaussianSurfaceMeshParams,
  GaussianSurfaceVisual,
} from '@molstar/graphics/repr/structure/visual/gaussian-surface-mesh';
import {
  GaussianWireframeParams,
  GaussianWireframeVisual,
} from '@molstar/graphics/repr/structure/visual/gaussian-surface-wireframe';
import {
  getBatchedIsosurfaceKernels,
  type IsosurfacePrimitive,
} from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { type AddMeshInput, MeshExporter } from '@molstar/geo-export-extension/mesh-exporter';
import type { RenderObjectExportData } from '@molstar/geo-export-extension/render-object-exporter';
import { createWebGPUPlugin } from '@molstar/engine-headless/testing/webgpu-plugin';
import { WebGPU } from '@molstar/engine-headless/testing/webgpu-module';
import { identifyRead } from '@molstar/engine-headless/testing/settled-view';

const Size = 96;

/** `count` atoms of a ball of chain `chain`, its center at `offset` along x, its atoms' distances by `scale` */
function globulePdb(count: number, chain: string, offset: number, scale = 1) {
  const spacing = Math.cbrt(11);
  const n = Math.ceil(Math.cbrt(count)) + 2;
  const points: number[][] = [];
  for (let i = 0; i < n; ++i) {
    for (let j = 0; j < n; ++j) {
      for (let k = 0; k < n; ++k) {
        const q = [i, j, k];
        points.push(q.map((v, a) => (v - n / 2) * spacing + 0.4 * Math.sin(1.7 * q[(a + 1) % 3] + 2.3 * v)));
      }
    }
  }
  points.sort((a, b) => Math.hypot(...a) - Math.hypot(...b));
  const f = (v: number) => v.toFixed(3).padStart(8);
  return points.slice(0, count).map((p, i) => {
    const serial = String(i + 1).padStart(5);
    const residue = String(i + 1).padStart(4);
    const [x, y, z] = p.map((v) => v * scale);
    return `ATOM  ${serial}  CA  ALA ${chain}${residue}    ${f(x + offset)}${f(y)}${f(z)}  1.00  0.00           C`;
  });
}

/**
 * What a mesh exporter writes of a geometry texture's first instance: per drawn vertex its position (a key) and the
 * colors exported at it
 */
class ColorExporter extends MeshExporter<RenderObjectExportData> {
  readonly fileExtension = 'test';
  readonly colors = new Map<string, Set<Color>>();
  readonly colorTypes = new Set<string>();
  vertices = 0;
  black = 0;

  protected async addMeshWithColors(input: AddMeshInput) {
    const { mesh, values, isGeoTexture, mode } = input;
    if (!mesh || !isGeoTexture) return;
    this.colorTypes.add(values.colorType.ref.value);
    const { vertices, groups, vertexCount, vertexMapping, dataIndices, dataVertexCount } = mesh;
    const geoData = { values, groups, vertexCount, instanceIndex: 0, isGeoTexture, mode, vertexMapping };
    for (let i = 0; i < mesh.drawCount; ++i) {
      const color = ColorExporter.getColor(i, { ...geoData, dataIndices, dataVertexCount });
      const key = Array.from(vertices.subarray(i * 4, i * 4 + 3)).join();
      const colors = this.colors.get(key) ?? new Set();
      colors.add(color);
      this.colors.set(key, colors);
      this.vertices += 1;
      if (color === Color(0)) this.black += 1;
    }
  }

  async getData() {
    return {};
  }

  async getBlob(): Promise<Blob> {
    throw new Error('not exported');
  }
}

/** What a mesh exporter writes of lines: per data vertex of each instance its position, transformed, and its color */
class LineColorExporter extends MeshExporter<RenderObjectExportData> {
  readonly fileExtension = 'test';
  readonly samples: { position: Vec3; color: Color }[] = [];
  readonly colorTypes = new Set<string>();
  instances = 0;

  protected async addMeshWithColors(input: AddMeshInput) {
    const { mesh, values, isGeoTexture, mode } = input;
    if (!mesh || mode !== 'lines') return;
    this.colorTypes.add(values.colorType.ref.value);
    const { vertices, groups, vertexCount, vertexMapping, dataIndices, dataVertexCount } = mesh;
    const instanceCount = values.instanceCount.ref.value;
    this.instances += instanceCount;
    const transform = Mat4();
    for (let k = 0; k < instanceCount; ++k) {
      Mat4.fromArray(transform, values.aTransform.ref.value, k * 16);
      const geoData = { values, groups, vertexCount, instanceIndex: k, isGeoTexture, mode, vertexMapping };
      for (let i = 0; i < vertexCount; ++i) {
        const color = LineColorExporter.getColor(i, { ...geoData, dataIndices, dataVertexCount });
        const position = Vec3.transformMat4(Vec3(), Vec3.fromArray(Vec3(), vertices, i * 3), transform);
        this.samples.push({ position, color });
      }
    }
  }

  async getData() {
    return {};
  }

  async getBlob(): Promise<Blob> {
    throw new Error('not exported');
  }
}

/** a plugin on a context of its own, or the worker's (`own` false: one plugin on it at a time) */
async function createPlugin(own = true) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { own });
  await plugin.init();
  return plugin;
}

let shared: Promise<HeadlessPluginContext> | undefined;
const sharedPlugin = () => (shared ??= createPlugin(false));
afterAll(async () => (await shared)?.dispose());

/** three chains of 300 atoms in a row: each a GPU surface (above the CPU cutoff), small (pages of one arena) */
async function loadChains(plugin: HeadlessPluginContext) {
  const lines = [...globulePdb(300, 'A', 0), ...globulePdb(300, 'B', 30), ...globulePdb(300, 'C', 60)];
  const data = await plugin.builders.data.rawData({ data: `${lines.join('\n')}\nEND\n`, label: 'chains' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const cell = await plugin.builders.structure.createStructure(model);
  return cell.obj!.data as Structure;
}

/**
 * The three chains of `loadChains` in two frames, the second's chain B spread out (its atoms 1.8 times as far apart): its
 * density's bricks many more than the first frame's, its other chains moved a little. The structure of the first frame and that of the second (its units
 * remapped: the same units, another conformation)
 */
async function loadSpreadingChains(plugin: HeadlessPluginContext) {
  // the second frame's chains A and C moved a little (a thousandth): their densities computed again too, in one batch
  const frame = (spread: number, others: number) => [
    ...globulePdb(300, 'A', 0, others),
    ...globulePdb(300, 'B', 30, spread),
    ...globulePdb(300, 'C', 60, others),
  ];
  const lines = ['MODEL        1', ...frame(1, 1), 'ENDMDL', 'MODEL        2', ...frame(1.8, 1.001), 'ENDMDL'];
  const data = await plugin.builders.data.rawData({ data: `${lines.join('\n')}\nEND\n`, label: 'spreading chains' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const cell = await plugin.builders.structure.createStructure(model);
  const first = cell.obj!.data as Structure;
  const next = trajectory.obj!.data.getFrameAtIndex(1);
  return { first, second: first.remapModel(Task.is(next) ? await next.run() : next) };
}

/**
 * Two chains of 300 atoms (at x 0 and 30) and one of 4000 (at x 80): the small ones' surfaces of small pages, the
 * large one's of large (more than 32 K vertices, `getArenaPageShift`), so a batch of units in two arenas
 */
async function loadMixedChains(plugin: HeadlessPluginContext) {
  const lines = [...globulePdb(300, 'A', 0), ...globulePdb(300, 'B', 30), ...globulePdb(4000, 'C', 80)];
  const data = await plugin.builders.data.rawData({ data: `${lines.join('\n')}\nEND\n`, label: 'mixed chains' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const cell = await plugin.builders.structure.createStructure(model);
  return cell.obj!.data as Structure;
}

/**
 * Three chains of 600, 120 and 300 atoms in two frames, their surfaces all of small pages (one arena): in the second
 * the largest chain drawn together (fewer pages: its surplus returned) and the others spread (more pages)
 */
async function loadUnevenChains(plugin: HeadlessPluginContext) {
  const frame = (first: number, others: number) => [
    ...globulePdb(600, 'A', 0, first),
    ...globulePdb(120, 'B', 40, others),
    ...globulePdb(300, 'C', 80, others),
  ];
  const lines = ['MODEL        1', ...frame(1.2, 1), 'ENDMDL', 'MODEL        2', ...frame(0.6, 1.2), 'ENDMDL'];
  const data = await plugin.builders.data.rawData({ data: `${lines.join('\n')}\nEND\n`, label: 'uneven chains' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const cell = await plugin.builders.structure.createStructure(model);
  const first = cell.obj!.data as Structure;
  const next = trajectory.obj!.data.getFrameAtIndex(1);
  return { first, second: first.remapModel(Task.is(next) ? await next.run() : next) };
}

/** The vertex pages of each of `members` (its page table's), and the free ones of `arena` (its free stack's) */
async function readPages(members: readonly any[], arena: VertexArena) {
  const pages: number[][] = [];
  for (const { values } of members) {
    const table = values.sIsoTable.ref.value as StorageBuffer;
    const base = values.uIsoTableBase.ref.value as number;
    const count = new Uint32Array(await table.readAsync(base * 4, IsosurfaceTableHeader * 4))[1];
    pages.push(Array.from(new Uint32Array(await table.readAsync((base + IsosurfaceTableHeader) * 4, count * 4))));
  }
  const stack = new Uint32Array(await arena.free.readAsync());
  return { pages, free: Array.from(stack.subarray(1, stack[0] + 1)) };
}

/** `count` chains of 300 atoms in a row, 30 Å apart: each a GPU surface of small pages */
async function loadManyChains(plugin: HeadlessPluginContext, count: number) {
  const lines: string[] = [];
  for (let c = 0; c < count; ++c) lines.push(...globulePdb(300, String.fromCharCode(65 + c), 30 * c));
  const data = await plugin.builders.data.rawData({ data: `${lines.join('\n')}\nEND\n`, label: 'many chains' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const cell = await plugin.builders.structure.createStructure(model);
  return cell.obj!.data as Structure;
}

/**
 * `graphics` whose arenas' buffers (`tryCreateBuffer`, `tryCreateBuffers`: their vertices, free stacks and grown
 * triangle buffers) fail beyond `budget.bytes` of arena buffers: a device out of memory
 */
function limitArenaMemory(graphics: GraphicsContext & { compute: ComputeContext }, budget: { bytes: number }) {
  const base = graphics.compute;
  const compute: ComputeContext = Object.create(base, {
    tryCreateBuffer: {
      value: (size: number, label: string) =>
        (getVertexArenaStats(compute)?.byteCount ?? 0) + size > budget.bytes
          ? Promise.resolve(undefined)
          : base.tryCreateBuffer(size, label),
    },
    tryCreateBuffers: {
      value: (specs: { byteLength: number; label?: string }[]) =>
        (getVertexArenaStats(compute)?.byteCount ?? 0) + specs.reduce((sum, s) => sum + s.byteLength, 0) > budget.bytes
          ? Promise.resolve(undefined)
          : base.tryCreateBuffers(specs),
    },
  });
  return Object.create(graphics, { compute: { value: compute } }) as typeof graphics;
}

/**
 * Two chains of 300 atoms (at x 0 and 30) in an assembly of two copies (the second 30 Å along y): units of two
 * instances each (the copies of a chain one symmetry group)
 */
async function loadAssembly(plugin: HeadlessPluginContext) {
  const biomt = (id: number, ty: number) =>
    [
      [1, 0, 0, 0],
      [0, 1, 0, ty],
      [0, 0, 1, 0],
    ].map(
      (r, k) =>
        `REMARK 350   BIOMT${k + 1}${String(id).padStart(4)}${r
          .slice(0, 3)
          .map((v) => v.toFixed(6).padStart(10))
          .join('')}${r[3].toFixed(5).padStart(15)}`,
    );
  const lines = [
    'REMARK 350 BIOMOLECULE: 1',
    'REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B',
    ...biomt(1, 0),
    ...biomt(2, 30),
    ...globulePdb(300, 'A', 0),
    ...globulePdb(300, 'B', 30),
  ];
  const data = await plugin.builders.data.rawData({ data: `${lines.join('\n')}\nEND\n`, label: 'assembly' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const cell = await plugin.builders.structure.createStructure(model, { name: 'assembly', params: { id: '1' } });
  return cell.obj!.data as Structure;
}

/**
 * The chains' molecular surfaces on the GPU (`gaussian`: their Gaussian surfaces), merged (a units merged visual: one
 * object of their arena) or per group (the visual's builder hidden: an object a unit, not batched); `wireframe` their
 * wireframes (not merged: per group, batched unless `per-group`); `options` another color theme or resolution
 */
async function surfaceRepr(
  plugin: HeadlessPluginContext,
  structure: Structure,
  mode: 'merged' | 'per-group',
  wireframe = false,
  gaussian = false,
  options?: { colorTheme?: string; resolution?: number; gpuCulling?: boolean; smoothColors?: unknown },
) {
  const graphics = plugin.canvas3d!.graphics as GraphicsContext;
  const registries = {
    colorThemeRegistry: plugin.representation.structure.themes.colorThemeRegistry,
    sizeThemeRegistry: plugin.representation.structure.themes.sizeThemeRegistry,
  };
  // the selecting visual (GPU or CPU by the unit), per group its variants' builders hidden
  const hide = <V extends object>(visual: V) =>
    new Proxy(visual, { get: (t, k) => (k === 'builder' ? undefined : Reflect.get(t, k)) });
  const factory = (
    gaussian
      ? wireframe
        ? GaussianWireframeVisual
        : GaussianSurfaceVisual
      : wireframe
        ? MolecularSurfaceWireframeVisual
        : MolecularSurfaceVisual
  ) as any;
  const params = gaussian
    ? wireframe
      ? GaussianWireframeParams
      : GaussianSurfaceMeshParams
    : wireframe
      ? MolecularSurfaceWireframeParams
      : MolecularSurfaceMeshParams;
  const visualCtor =
    mode === 'merged'
      ? factory
      : Object.assign((...a: unknown[]) => hide(factory(...a)), factory, {
          variants: Object.fromEntries(
            Object.entries(factory.variants).map(([k, v]: [string, any]) => [k, (id: number) => hide(v(id))]),
          ),
        });
  const repr = UnitsRepresentation('test', { graphics, ...registries }, () => params as any, visualCtor as any);
  repr.setTheme(
    Theme.create(
      registries,
      { structure },
      { colorTheme: { name: options?.colorTheme ?? 'chain-id' }, sizeTheme: { name: 'physical' } },
    ),
  );
  // the Gaussian surfaces of the chains on the GPU at a finer resolution (coarser ones of their size on the CPU)
  const props = {
    ...PD.getDefaultValues(params),
    resolution: options?.resolution ?? (gaussian ? 0.5 : 1),
    tryUseGpu: true,
    ...(options?.gpuCulling !== undefined ? { gpuCulling: options.gpuCulling } : {}),
    ...(options?.smoothColors !== undefined ? { smoothColors: options.smoothColors } : {}),
  };
  await repr.createOrUpdate(props as any, structure).run();
  // a surface extracted again (its pages, its input) before it is read
  await graphics.resources.pending.whenReady();
  return repr;
}

/**
 * The chains' surfaces (`surfaceRepr`, `wireframe` their wireframes) drawn opaque; `inspect` once drawn; `state` set
 * once made (a layer); `bounds` framed (else the scene's: merged objects' spheres are not the per-group ones')
 */
type ReprState = Parameters<Awaited<ReturnType<typeof surfaceRepr>>['setState']>[0];

async function image(
  plugin: HeadlessPluginContext,
  structure: Structure,
  mode: 'merged' | 'per-group',
  inspect?: (objects: readonly any[], scene: Scene, draw: () => Promise<Uint8Array>) => Promise<void>,
  wireframe = false,
  options?: Parameters<typeof surfaceRepr>[5],
  /** set in order before the first frame */
  state?: ReprState | readonly ReprState[],
  bounds?: { readonly center: Vec3; readonly radius: number },
  /** once the surfaces are made, before `state` is set */
  built?: () => void,
) {
  const graphics = plugin.canvas3d!.graphics as GraphicsContext;
  const repr = await surfaceRepr(plugin, structure, mode, wireframe, false, options);
  built?.();
  for (const s of state === undefined ? [] : Array.isArray(state) ? state : [state]) repr.setState(s);
  const scene = Scene.create(graphics);
  for (const o of repr.renderObjects) scene.add(o);
  scene.commit();
  const camera = new Camera();
  Viewport.set(camera.viewport, 0, 0, Size, Size);
  const { center, radius } = bounds ?? scene.boundingSphere;
  camera.setState(camera.getFocus(center, radius, Vec3.create(0, 0, -1), Vec3.create(0, 1, 0)), 0);
  camera.update();
  const renderer = Renderer.create(graphics);
  const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
  await graphics.resources.preparePipelines(
    renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
  );
  const draw = async () => {
    let pixels = new Uint8Array(0);
    // the second frame: the first after the extractions' counts were read back
    for (let i = 0; i < 2; ++i) {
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
    return pixels;
  };
  const pixels = await draw();
  const objects = [...repr.renderObjects];
  await inspect?.(objects, scene, draw);
  for (const o of repr.renderObjects) scene.remove(o);
  repr.destroy();
  target.destroy();
  return { pixels, objects };
}

const NoPostprocessing: Partial<PostprocessingProps> = {
  occlusion: { name: 'off', params: {} },
  outline: { name: 'off', params: {} },
  antialiasing: { name: 'off', params: {} },
  shadow: { name: 'off', params: {} },
};

/**
 * The triangles of a per-group object's surface read back: its vertices' positions (xyzw), 3 a triangle; of
 * `primitive` `'lines'` its lines', 2 a line
 */
async function readSurface(graphics: GraphicsContext, object: any, primitive: IsosurfacePrimitive = 'triangles') {
  const { values } = object;
  const table = values.sIsoTable.ref.value as StorageBuffer;
  const tableBase = values.uIsoTableBase.ref.value as number;
  const count = new Uint32Array(await table.readAsync(tableBase * 4, 16))[3];
  const { vertices, vertexCount, foreignSlots } = await readArenaVertices(
    graphics.compute!,
    {
      table,
      tableBase,
      vertices: () => values.sIsoVertices.ref.value,
      triangles: () => (primitive === 'lines' ? values.sIsoTriangles : values.isoIndices).ref.value,
    },
    count,
    primitive,
  );
  expect(foreignSlots).toBe(0);
  return { vertices, vertexCount };
}

/** a segment's page table base (`segmentIsoTableBase`), its first level's: texel 2's x */
function segmentTableBase(object: any, segment: number) {
  const { array } = object.values.tSegment.ref.value as DataArray<Float32Array>;
  return array[(segment * SegmentTexels + 2) * 4];
}

type ChainSurface = { items: number; vertexCount: number; sum: number[]; min: number[]; max: number[] };

/** Per chain (by its x: 0, 30, 60) its surface's triangles (or lines) and their vertices' sum and box */
async function readChains(
  graphics: GraphicsContext,
  objects: readonly any[],
  primitive: IsosurfacePrimitive = 'triangles',
) {
  const out: ChainSurface[] = [];
  for (const object of objects) {
    const { vertices, vertexCount } = await readSurface(graphics, object, primitive);
    const sum = [0, 0, 0];
    const min = [Infinity, Infinity, Infinity];
    const max = [-Infinity, -Infinity, -Infinity];
    for (let i = 0; i < vertexCount; ++i) {
      for (let k = 0; k < 3; ++k) {
        const v = vertices[4 * i + k];
        sum[k] += v;
        min[k] = Math.min(min[k], v);
        max[k] = Math.max(max[k], v);
      }
    }
    const items = vertexCount / (primitive === 'lines' ? 2 : 3);
    out[Math.round(sum[0] / vertexCount / 30)] = { items, vertexCount, sum, min, max };
  }
  return out;
}

/** Each chain's surface alone: a structure of its unit, its visual not batched (per group: its builder hidden) */
async function readAlone(
  plugin: HeadlessPluginContext,
  structure: Structure,
  primitive?: IsosurfacePrimitive,
  gaussian = false,
) {
  const graphics = plugin.canvas3d!.graphics as GraphicsContext;
  const alone: ChainSurface[] = [];
  for (const unit of structure.units) {
    const repr = await surfaceRepr(plugin, Structure.create([unit]), 'per-group', primitive === 'lines', gaussian);
    expect(repr.renderObjects).toHaveLength(1);
    const [own] = await readChains(graphics, repr.renderObjects, primitive).then((r) => r.filter(Boolean));
    alone[Math.round(own.sum[0] / own.vertexCount / 30)] = own;
    repr.destroy();
  }
  return alone;
}

/**
 * `merged` as `perGroup`: at least `drawnShare` of the image drawn, the same pixels covered, each within `levels` of
 * the other (rounding in the shading: e.g. a segment's sphere)
 */
function expectSameImage(merged: Uint8Array, perGroup: Uint8Array, drawnShare: number, levels = 1) {
  let drawn = 0;
  for (let i = 0; i < merged.length; i += 4) if (merged[i + 3] > 0) drawn++;
  expect(drawn).toBeGreaterThan(Size * Size * drawnShare);
  let covered = 0;
  let largest = 0;
  for (let i = 0; i < merged.length; i += 4) {
    const m = merged[i] + merged[i + 1] + merged[i + 2] > 0;
    const p = perGroup[i] + perGroup[i + 1] + perGroup[i + 2] > 0;
    if (m !== p) covered++;
    for (let k = 0; k < 3; ++k) largest = Math.max(largest, Math.abs(merged[i + k] - perGroup[i + k]));
  }
  expect(covered).toBe(0);
  expect(largest).toBeLessThanOrEqual(levels);
}

/** The chains' surfaces of a batch as each alone: the same field, but at the rounding of the stacked positions */
function expectAsAlone(together: readonly ChainSurface[], alone: readonly ChainSurface[]) {
  for (let c = 0; c < 3; ++c) {
    const a = together[c];
    const b = alone[c];
    expect(a.items).toBeGreaterThan(1000);
    // the same triangles but at ties
    expect(Math.abs(a.items - b.items) / b.items).toBeLessThan(0.005);
    for (let k = 0; k < 3; ++k) {
      expect(Math.abs(a.sum[k] / a.vertexCount - b.sum[k] / b.vertexCount)).toBeLessThan(0.05);
      expect(Math.abs(a.min[k] - b.min[k])).toBeLessThan(0.05);
      expect(Math.abs(a.max[k] - b.max[k])).toBeLessThan(0.05);
    }
  }
}

/** where the balls' second level starts (Å a pixel covers): at a distance of 75 in a view of 45 degrees */
const BallsStart = (75 * 2 * Math.tan(Math.PI / 8)) / Size;

/**
 * Balls of `radii` (cells of a field each its own, extracted in one arena: few triangles to many) as members of 5 x 5
 * copies in layers one behind the other, each drawn as the first ball's surface past a distance, and the merged object
 * of them, culled on the GPU and told its wants by what it drew
 */
async function createBalls(graphics: GraphicsContext & { compute: ComputeContext }, radii: readonly number[]) {
  const spacing = 8;
  const clip = {
    variant: 'pixel' as const,
    objects: [
      {
        type: 'plane' as const,
        invert: false,
        position: Vec3.create(3, 2, 0),
        rotation: { axis: Vec3.create(0, 0, 1), angle: 20 },
        scale: Vec3.create(1, 1, 1),
        transform: Mat4.identity(),
      },
    ],
  };
  const members: GraphicsRenderObject<'texture-mesh'>[] = [];
  const meshes: TextureMesh[] = [];
  for (const radius of radii) {
    const n = 2 * Math.ceil(radius) + 1;
    const array = new Float32Array(n * n * n * 4);
    const c = (n - 1) / 2;
    for (let i = 0; i < n * n * n; ++i) {
      const d = Math.hypot((i % n) - c, (Math.floor(i / n) % n) - c, Math.floor(i / (n * n)) - c);
      array[i * 4 + 2] = 1 / 255;
      array[i * 4 + 3] = Math.max(0, 0.5 + (radius - d) / 4);
    }
    const field = graphics.resources.texture('volume-float32', 'rgba', 'float', 'nearest');
    field.load({ array, width: n, height: n, depth: n });
    const input = { kind: 'texture', texture: field, channel: 'alpha', packedGroup: true } as const;
    // all of one size
    const scale = 2 / radius;
    const toBall = Mat4.mul(
      Mat4(),
      Mat4.fromUniformScaling(Mat4(), scale),
      Mat4.fromTranslation(Mat4(), Vec3.create(-c, -c, -c)),
    );
    const sphere = Sphere3D.create(Vec3(), 3);
    const mesh = await computeTextureMeshIsosurface(
      graphics,
      (target) => extractIsosurface(graphics, input, Vec3.create(n, n, n), 0.5, toBall, false, target),
      1,
      sphere,
    );
    meshes.push(mesh);
    await graphics.resources.pending.whenReady();
    field.destroy();
    const i = members.length;
    const transforms = new Float32Array(25 * 16);
    for (let k = 0; k < 25; ++k) {
      const at = Vec3.create(((k % 5) - 2) * spacing + i * 0.9, (Math.floor(k / 5) - 2) * spacing + i * 0.7, i * -12);
      Mat4.toArray(Mat4.fromTranslation(Mat4(), at), transforms, k * 16);
    }
    const props = { ...PD.getDefaultValues(TextureMesh.Params), cellSize: 16, batchSize: 4, clip };
    const transform = createTransform(transforms, 25, sphere, props.cellSize, props.batchSize);
    const color = Color(0x3060c0 + i * 0x170b05);
    const values = TextureMesh.Utils.createValuesSimple(mesh, props, color, 1, transform);
    members.push(createRenderObject('texture-mesh', values, TextureMesh.Utils.createRenderableState(props), -1));
  }
  // the balls' own levels: as made up to a distance, then the first's surface
  const args = members.map((m) => m.values.drawIndirect.ref.value!);
  const bases = members.map((m) => m.values.uIsoTableBase.ref.value);
  const levels = members.map((_, i) => {
    const rows = [
      [0, BallsStart, args[i].count, 1, 1, 0],
      [BallsStart, 1e9, args[0].count, 1, 1, args[0].firstIndex! - args[i].firstIndex!],
    ];
    const own = { ranges: true, own: true, pixelSize: 8, isoBases: [bases[i], bases[0]] };
    return Object.assign(rows, own) as unknown as LodLevelsValue;
  });
  for (let i = 0; i < members.length; ++i) ValueCell.update(members[i].values.lodLevels as ValueCell<any>, levels[i]);
  /** every ball's surfaces of at most `most` triangles drawn by class (`LodLevelsValue.classTriangles`) */
  const setClassTriangles = (
    most: LodLevelsValue['classTriangles'],
    balls: readonly number[] = members.map((_, i) => i),
  ) => {
    for (const i of balls) {
      const cell = members[i].values.lodLevels as ValueCell<any>;
      const value = cell.ref.value as LodLevelsValue;
      const { ranges, own, pixelSize, isoBases } = value;
      ValueCell.update(cell, Object.assign([...value], { ranges, own, pixelSize, isoBases, classTriangles: most }));
    }
  };
  const create = (records?: ValueCell<number>) => {
    const wants: MergedWants = {
      records,
      finest: new Uint8Array(members.length),
      count: 0,
      version: 0,
      made: false,
      levels: levels[0],
      byInstance: true,
      drawn: true,
      want: () => {},
    };
    return createMergedRenderObject(members, { gpuCulling: true, wants });
  };
  const destroy = () => {
    for (const mesh of meshes) TextureMesh.destroy(mesh);
  };
  /** ball `i`'s levels: the balls whose surfaces they draw (-1: none), the second from `start` on */
  const setLevels = (i: number, drawn: readonly number[], start = BallsStart) => {
    const row = (b: number, min: number, max: number) =>
      b < 0 ? [min, max, 0, 1, 1, 0] : [min, max, args[b].count, 1, 1, (args[b].firstIndex! - args[i].firstIndex!) | 0];
    const rows = [row(drawn[0], 0, start), row(drawn[1], start, 1e9)];
    const isoBases = drawn.map((b) => bases[Math.max(b, 0)]);
    const own = { ranges: true, own: true, pixelSize: 8, isoBases };
    ValueCell.update(members[i].values.lodLevels as ValueCell<any>, Object.assign(rows, own));
  };
  return { create, counts: args.map((a) => a.count!), setLevels, setClassTriangles, destroy };
}

describe.skipIf(!WebGPU.module)('surfaces in the vertex arena merged', () => {
  const limits = { ...MergedCullerLimits };
  afterEach(() => {
    Object.assign(MergedCullerLimits, limits);
  });

  it('draws small surfaces several by one draw as a draw each: every pass, the ghost and the second phase', async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext };
    const { create, counts, setClassTriangles, destroy } = await createBalls(
      graphics,
      [0.6, 3.2, 6.5, 1.2, 1.6, 2.3, 2.6, 0.6],
    );
    // surfaces of several classes, two of some, and two of none (near: drawn as they are, not as the first)
    const classes = counts.map((c) => getIsoClass(c));
    expect(new Set(classes).size).toBeGreaterThan(3);
    expect([classes[1], classes[2]]).toEqual([-1, -1]);
    // of larger ones where they are used, the largest still of none at 512
    expect(getIsoClass(counts[1], 512)).toBeGreaterThan(4);
    expect(getIsoClass(counts[2], 512)).toBe(-1);
    expect(getIsoClass(counts[2], 2048)).toBeGreaterThan(getIsoClass(counts[1], 2048));

    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState({ ...camera.getFocus(Vec3.create(3, 3, -40), 42), radius: 120, radiusMax: 120 }, 0);
    camera.update();
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const ghostTarget = graphics.createRenderTarget(Size, Size, 'depth-stencil', 'uint8', 'nearest');
    // objects, instances, groups and depths
    const pickTextures = Array.from({ length: 4 }, () => {
      const t = graphics.resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      t.define(Size, Size);
      return t;
    });
    const pickDepth = graphics.resources.renderbuffer('depth32f-stencil8', 'depth-stencil', Size, Size);
    const pickTarget = createRenderPassAttachments(graphics.resources, pickTextures, pickDepth);
    const texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
    texture.load({ array: new Float32Array(1).fill(1), width: 1, height: 1 });
    const near = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
    near.load({ array: new Float32Array(1), width: 1, height: 1 });
    let version = 0;
    const pyramid = (t: typeof texture) => (): OcclusionPyramid => ({
      texture: t,
      levelCount: 1,
      minLevel: 0,
      width: 1,
      height: 1,
      view: camera.view,
      projection: camera.projection,
      near: camera.near,
      far: camera.far,
      version: ++version,
      now: 0,
      of: 0,
      isSettled: false,
    });

    const draw = async (isoClasses: boolean, most?: LodLevelsValue['classTriangles'], packed = false) => {
      setClassTriangles(most);
      const { regionSlots } = MergedCullerLimits;
      if (packed) MergedCullerLimits.regionSlots = 0;
      const before = MergedCullerLimits.isoClasses;
      MergedCullerLimits.isoClasses = isoClasses;
      const scene = Scene.create(graphics);
      scene.add(create());
      scene.commit();
      MergedCullerLimits.isoClasses = before;
      const renderer = Renderer.create(graphics, { sphereRaster: 'off' });
      renderer.setViewport(0, 0, Size, Size);
      await graphics.resources.preparePipelines([
        ...renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
        ...renderer.collect({ name: 'depthOpaque' }, scene, graphics.describeTarget(target)),
        ...renderer.collect({ name: 'pick', variant: 'pick' }, scene, graphics.describeTarget(pickTarget)),
        ...renderer.collect({ name: 'clipGhost' }, scene, graphics.describeTarget(ghostTarget)),
      ]);
      const item = scene.renderables[0].renderItem;
      const render = item.render;
      let lists: MultiDrawBaseData[] = [];
      item.render = (variant, globals, list) => {
        lists = list ?? [];
        render(variant, globals, list);
      };
      const pass = async (t: typeof target, f: () => void) => {
        graphics.beginRenderPass(t);
        renderer.clear(true);
        f();
        graphics.flush();
        return Array.from(await graphics.readRenderTarget(t, 0, 0, Size, Size));
      };
      const cull = (twoPhase: boolean) => {
        scene.updateChanged(false);
        renderer.update(camera, scene, createFrame());
        renderer.prepareCull(scene, twoPhase, !twoPhase);
      };
      // the kernels compile in the background
      for (let i = 0; i < 20 && !lists[0]?.indirect; ++i) {
        cull(false);
        await pass(target, () => renderer.renderOpaque(scene, camera));
        await graphics.resources.pending.whenReady();
      }
      cull(false);
      const images: { [k: string]: number[] } = {};
      images.opaque = await pass(target, () => renderer.renderOpaque(scene, camera));
      const draws = lists.map((l) => ({ indexed: l.indirect!.indexed, count: l.count }));
      images.depth = await pass(target, () => renderer.renderDepthOpaque(scene, camera));
      graphics.beginRenderPass(pickTarget);
      renderer.clear(false);
      renderer.renderPick(scene, camera, 'pick', PickType.None);
      graphics.flush();
      images.instances = Array.from(await graphics.readTextureAsync(pickTextures[1], 0, 0, Size, Size));
      images.ghost = await pass(ghostTarget, () => renderer.renderClipGhost(scene, camera));
      // all hidden by the frame before, none by its own: all drawn by the second part
      renderer.setOcclusionPyramid(pyramid(texture));
      cull(true);
      images.hidden = await pass(target, () => renderer.renderOpaque(scene, camera));
      renderer.prepareCullSecond(scene, pyramid(near)());
      images.second = await pass(target, () => renderer.renderOpaqueSecond(scene, camera));
      await graphics.resources.pending.whenReady();
      scene.clear();
      renderer.dispose();
      MergedCullerLimits.regionSlots = regionSlots;
      return { images, draws };
    };
    const alone = await draw(false);
    const together = await draw(true);
    for (const k of Object.keys(alone.images)) {
      // (compared as text: a difference of arrays this long is slow to print)
      expect(`${k} ${together.images[k].join() === alone.images[k].join()}`).toBe(`${k} true`);
      if (k !== 'hidden') expect(new Set(alone.images[k]).size).toBeGreaterThan(3);
    }
    expect(alone.images.second).toEqual(alone.images.opaque);
    // the regions laid out one after another by their room (here for all), the coarsest level's and the ghost's first
    for (const isoClasses of [false, true]) {
      const { images } = await draw(isoClasses, undefined, true);
      for (const k of Object.keys(alone.images)) {
        expect(`packed ${k} ${images[k].join() === alone.images[k].join()}`).toBe(`packed ${k} true`);
      }
    }
    // a draw a class and level beside those of the surface of none
    expect(alone.draws.every((d) => d.indexed)).toBe(true);
    const indexed = together.draws.filter((d) => d.indexed).reduce((n, d) => n + d.count, 0);
    const byClass = together.draws.filter((d) => !d.indexed).reduce((n, d) => n + d.count, 0);
    expect(indexed).toBeGreaterThan(0);
    expect(indexed).toBeLessThanOrEqual(4);
    expect(byClass).toBeGreaterThan(1);
    expect(byClass).toBeLessThanOrEqual(2 * IsoClasses.length);
    // each member's own limit: the same images, records of their own those above it alone
    for (const most of [0, 512, 2048]) {
      const { images, draws } = await draw(true, most);
      for (const k of Object.keys(alone.images)) {
        expect(`${most} ${k} ${images[k].join() === alone.images[k].join()}`).toBe(`${most} ${k} true`);
      }
      const own = draws.filter((d) => d.indexed).reduce((n, d) => n + d.count, 0);
      const classed = draws.reduce((n, d) => n + d.count, 0) - own;
      // (those without copies in view left out once the cull's counts are read back: how many differs)
      if (most === 0) expect([own > 2, classed]).toEqual([true, 0]);
      else expect([own, classed > 1], `${most}`).toEqual([most === 512 ? 1 : 0, true]);
    }
    // by the object's members: as 128 with few, as 512 from so many on
    const few = await draw(true, 'auto');
    const { members } = AutoIsoClass;
    AutoIsoClass.members = 8;
    const many = await draw(true, 'auto');
    AutoIsoClass.members = members;
    const own = [few, many].map((d) => d.draws.filter((l) => l.indexed).reduce((n, l) => n + l.count, 0));
    expect([own[0] > 1, own[1]]).toEqual([true, 1]);
    expect(many.images.opaque.join() === alone.images.opaque.join()).toBe(true);
    destroy();
    target.destroy();
    ghostTarget.destroy();
    pickTarget.destroy();
    for (const t of pickTextures) t.destroy();
    pickDepth.destroy();
    texture.destroy();
    near.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  }, 60_000);

  it('draws the copies a level has no room for at the coarsest, none left out, until its region has grown', async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext };
    const { create, counts, destroy } = await createBalls(graphics, [0.6, 1.2, 1.6, 0.6, 2.3, 6.5, 2.6, 6]);
    // drawn by class and by records of their own
    expect(new Set(counts.map((c) => getIsoClass(c) < 0)).size).toBe(2);
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState({ ...camera.getFocus(Vec3.create(3, 3, -40), 42), radius: 120, radiusMax: 120 }, 0);
    camera.update();
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const depth = (value: number) => {
      const t = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
      t.load({ array: new Float32Array(1).fill(value), width: 1, height: 1 });
      return t;
    };
    // of a frame that hides everything, and of one that hides nothing
    const far = depth(1);
    const near = depth(0);
    let version = 0;
    const pyramid = (texture: typeof far) => (): OcclusionPyramid => ({
      texture,
      levelCount: 1,
      minLevel: 0,
      width: 1,
      height: 1,
      view: camera.view,
      projection: camera.projection,
      near: camera.near,
      far: camera.far,
      version: ++version,
      now: 0,
      of: 0,
      isSettled: false,
    });
    const open = async () => {
      const object = create();
      // a list that has its drawn copies read back (`MergedWants.drawn`)
      (object.merged.wants as { count: number }).count = 1;
      const scene = Scene.create(graphics);
      scene.add(object);
      scene.commit();
      const renderer = Renderer.create(graphics, { sphereRaster: 'off' });
      renderer.setViewport(0, 0, Size, Size);
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
      );
      const item = scene.renderables[0].renderItem;
      const render = item.render;
      let lists: MultiDrawBaseData[] = [];
      item.render = (variant, globals, list) => {
        lists = list ?? [];
        render(variant, globals, list);
      };
      const frame = async () => {
        scene.updateChanged(false);
        renderer.update(camera, scene, createFrame());
        renderer.prepareCull(scene, false, true);
        graphics.beginRenderPass(target);
        renderer.clear(true);
        renderer.renderOpaque(scene, camera);
        graphics.flush();
        const pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
        if (!lists[0]?.indirect) return undefined;
        // the copies issued, by level
        const copies = await count();
        // the ghost's: the region after the two levels'
        const args = new Uint32Array(await (lists[0].indirect!.buffer as StorageBuffer).readAsync());
        let ghost = 0;
        for (let m = 0; m < 8; ++m) ghost += args[(2 * 8 + m) * 5 + 1];
        return { pixels, copies, ghost };
      };
      const count = async () => {
        const copies = [0, 0];
        const args = new Uint32Array(await (lists[0].indirect!.buffer as StorageBuffer).readAsync());
        lists.forEach((l, i) => {
          const { byteOffset, indexed, records } = l.indirect!;
          const words = indexed ? 5 : 4;
          for (const r of records!.subarray(0, l.count)) copies[i % 2] += args[byteOffset / 4 + r * words + 1];
        });
        return copies;
      };
      const sum = (copies: number[]) => copies[0] + copies[1];
      const twoPhases = async () => {
        const pass = (f: () => void) => {
          graphics.beginRenderPass(target);
          renderer.clear(true);
          f();
          graphics.flush();
        };
        renderer.setOcclusionPyramid(pyramid(far));
        scene.updateChanged(false);
        renderer.update(camera, scene, createFrame());
        renderer.prepareCull(scene, true, true);
        pass(() => renderer.renderOpaque(scene, camera));
        const first = sum(await count());
        renderer.prepareCullSecond(scene, pyramid(near)());
        pass(() => renderer.renderOpaqueSecond(scene, camera));
        const second = sum(await count());
        // both phases' together
        pass(() => renderer.renderOpaque(scene, camera));
        const copies = await count();
        const args = new Uint32Array(await (lists[0].indirect!.buffer as StorageBuffer).readAsync());
        let ghost = 0;
        for (let m = 0; m < 8; ++m) ghost += args[(2 * 8 + m) * 5 + 1];
        return { first, second, copies, ghost };
      };
      const first = async () => {
        for (let i = 0; i < 20; ++i) {
          const f = await frame();
          if (f) return f;
          await graphics.resources.pending.whenReady();
        }
        throw new Error('not culled on the GPU');
      };
      const close = () => {
        scene.clear();
        renderer.dispose();
      };
      return { frame, first, twoPhases, close };
    };
    const roomy = await open();
    const reference = await roomy.first();
    roomy.close();
    MergedCullerLimits.regionSlots = 0;
    MergedCullerLimits.regionLeast = 1;
    const before = MergedCullerCounts.grown;
    const small = await open();
    const short = await small.first();
    const all = reference.copies[0] + reference.copies[1];
    // the near level short of room: its copies at the coarsest level, as many drawn
    expect(short.copies[0]).toBeGreaterThan(0);
    expect(short.copies[0]).toBeLessThan(reference.copies[0]);
    expect(short.copies[0] + short.copies[1]).toBe(all);
    expect(short.pixels.join() === reference.pixels.join()).toBe(false);
    // read back after its cull, laid out larger at the next one
    let last = short;
    for (let i = 0; i < 3; ++i) {
      last = (await small.frame())!;
      await graphics.resources.pending.whenReady();
    }
    expect(MergedCullerCounts.grown).toBe(before + 1);
    expect(last.copies).toEqual(reference.copies);
    expect(last.pixels.join() === reference.pixels.join()).toBe(true);
    small.close();
    // in two phases, all hidden by the frame before and none by its own: short of room in the second alone, beside the
    // ghost's region (the frames before from far away, no copy at the near level: its region not grown)
    const split = await open();
    const snapshot = camera.getSnapshot();
    camera.setState({ ...camera.getFocus(Vec3.create(3, 3, -40), 4000), radius: 120, radiusMax: 120 }, 0);
    camera.update();
    expect((await split.first()).copies[0]).toBe(0);
    camera.setState(snapshot, 0);
    camera.update();
    const second = await split.twoPhases();
    expect(second.first).toBe(0);
    expect(second.copies[0]).toBeGreaterThan(0);
    expect(second.copies[0]).toBeLessThan(reference.copies[0]);
    expect([second.second, second.copies[0] + second.copies[1]]).toEqual([all, all]);
    expect(second.ghost).toBe(reference.ghost);
    split.close();
    far.destroy();
    near.destroy();
    destroy();
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  }, 60_000);

  it.each([
    ['', false],
    [', in regions by their room', true],
  ])(
    "draws a member's levels written alone as the object made of them: their records, the others kept%s",
    async (_, packed) => {
      if (packed) MergedCullerLimits.regionSlots = 0;
      /** the records but their first slots where the regions are by their room: laid out by what was there before */
      const recordsOf = (args: number[]) =>
        packed ? args.filter((_, i) => (i < classBase ? i % 5 !== 4 : (i - classBase) % 4 !== 3)) : args;
      const plugin = await sharedPlugin();
      const graphics = plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext };
      const { create, counts, setLevels, setClassTriangles, destroy } = await createBalls(
        graphics,
        [0.6, 1.2, 1.6, 0.6, 2.3, 6.5, 2.6, 6],
      );
      const classes = counts.map((c) => getIsoClass(c));
      expect([classes[5], classes[7]]).toEqual([-1, -1]);
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      camera.setState({ ...camera.getFocus(Vec3.create(3, 3, -40), 42), radius: 120, radiusMax: 120 }, 0);
      camera.update();
      // the classes' records after the segments': of the two levels and the ghost's two regions
      // (the levels' starts each member's own: copies at the last apart)
      const classBase = 4 * 8 * 5;
      const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
      const open = async (object: GraphicsRenderObject) => {
        const scene = Scene.create(graphics);
        scene.add(object);
        scene.commit();
        const renderer = Renderer.create(graphics, { sphereRaster: 'off' });
        renderer.setViewport(0, 0, Size, Size);
        await graphics.resources.preparePipelines(
          renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
        );
        const item = scene.renderables[0].renderItem;
        const render = item.render;
        let lists: MultiDrawBaseData[] = [];
        item.render = (variant, globals, list) => {
          lists = list ?? [];
          render(variant, globals, list);
        };
        /** the image, the records issued and all of the records with their instance counts */
        const draw = async () => {
          for (let i = 0; i < 20; ++i) {
            scene.updateChanged(false);
            renderer.update(camera, scene, createFrame());
            renderer.prepareCull(scene, false, true);
            graphics.beginRenderPass(target);
            renderer.clear(true);
            renderer.renderOpaque(scene, camera);
            graphics.flush();
            if (lists[0]?.indirect) break;
            await graphics.resources.pending.whenReady();
          }
          // before the reads: at rest for a while (`ViewRestTimes`) the lists are written again, of fewer
          const issued = lists.map((l) => Array.from(l.indirect!.records!.subarray(0, l.count)));
          const pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
          const bytes = (classBase + 2 * IsoClasses.length * 4) * 4;
          const args = new Uint32Array(await (lists[0].indirect!.buffer as StorageBuffer).readAsync(0, bytes));
          return { pixels, args: Array.from(args), issued };
        };
        const close = () => {
          scene.clear();
          renderer.dispose();
        };
        return { scene, draw, close };
      };
      const records = ValueCell.create(0);
      const object = create(records);
      const kept = await open(object);
      await kept.draw();
      const steps: (() => void)[] = [
        // a level of no triangles, two members at once
        () => [setLevels(2, [-1, 0]), setLevels(6, [6, -1])],
        // and drawn again, by a surface of another class
        () => setLevels(2, [4, 0]),
        // none of a class: a record of its own, from one of a class and back
        () => setLevels(1, [5, 7]),
        () => setLevels(5, [1, 3]),
        () => setLevels(1, [1, 0]),
        // of the same class: no slots moved
        () => setLevels(3, [0, 3]),
        // from one without a class to another
        () => setLevels(7, [5, 0]),
        // another start than the others': the object's ranges with it
        () => setLevels(3, [0, 3], BallsStart * 0.8),
        // the largest class used another: all of them to classes, one back
        () => setClassTriangles(2048),
        () => setClassTriangles(0, [4]),
        () => setClassTriangles('auto', [4]),
      ];
      const drawnCopies = new Set<number>();
      let listedFirst = 0;
      for (let i = 0; i < steps.length; ++i) {
        const layouts = MergedCullerCounts.layouts;
        const changes = Array.from(object.merged.memberChanges);
        steps[i]();
        // told by its count, as an owner does
        ValueCell.update(object.values.drawCount, object.values.drawCount.ref.value);
        kept.scene.update([object], false);
        // what the update wrote itself is no change: not updated again for it
        expect(kept.scene.updateChangedMembers(true)).toBe(false);
        expect(MergedCullerCounts.layouts).toBe(layouts);
        expect(object.merged.memberChanges.filter((c, m) => c !== changes[m])).toHaveLength(
          i === 0 ? 2 : i === 8 ? 8 : 1,
        );
        const a = await kept.draw();
        const made = await open(create());
        const b = await made.draw();
        made.close();
        expect(a.issued, `step ${i}`).toEqual(b.issued);
        expect(recordsOf(a.args), `step ${i}`).toEqual(recordsOf(b.args));
        expect(`step ${i} ${a.pixels.join() === b.pixels.join()}`).toBe(`step ${i} true`);
        expect(new Set(a.pixels).size).toBeGreaterThan(3);
        // a level without triangles issued by none
        for (const l of a.issued.slice(0, 2)) expect(l.every((s) => s < 8)).toBe(true);
        if (i === 0) expect(a.args[2 * 5]).toBe(0);
        // copies at both levels: of records of their own or of classes
        let all = 0;
        for (let j = 0; j < 2; ++j) {
          let copies = 0;
          for (let m = 0; m < 8; ++m) copies += a.args[(j * 8 + m) * 5 + 1];
          for (let c = 0; c < IsoClasses.length; ++c) copies += a.args[classBase + (j * IsoClasses.length + c) * 4 + 1];
          expect(copies).toBeGreaterThan(10);
          all += copies;
        }
        if (i > 0) drawnCopies.add(all);
        else listedFirst = all;
      }
      // a copy at one level, also where a member's starts are others than the object's ranges (the last step)
      expect(Array.from(drawnCopies)).toHaveLength(1);
      // but those at a level of no triangles (the first step's): not listed
      expect(listedFirst).toBeLessThan(Array.from(drawnCopies)[0]);
      // another member's cells written: read with the rest once the owner's version says so
      const all = Array.from(object.merged.memberChanges);
      ValueCell.update(records, records.ref.value + 1);
      ValueCell.update(object.values.drawCount, object.values.drawCount.ref.value);
      kept.scene.update([object], false);
      expect(Array.from(object.merged.memberChanges)).toEqual(all);
      expect(object.merged.recordsUnchanged!()).toBe(true);
      kept.close();
      destroy();
      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    },
    60_000,
  );

  it("gives each unit of a batch pages of its own: units of different sizes, one's surplus taken by the next", async () => {
    // a context of its own: its arena's pages all these surfaces' or free
    const plugin = await createPlugin();
    try {
      const graphics = plugin.canvas3d!.graphics as GraphicsContext;
      const { first, second } = await loadUnevenChains(plugin);
      const repr = await surfaceRepr(plugin, first, 'merged');
      const counts: number[][] = [];
      for (const structure of [first, second]) {
        if (structure === second) {
          await repr.createOrUpdate({}, second).run();
          await graphics.resources.pending.whenReady();
        }
        expect(repr.renderObjects).toHaveLength(1);
        const members = getMergedMembers(repr.renderObjects[0] as any);
        expect(members).toHaveLength(3);
        const arenas = getVertexArenas(graphics.compute!);
        expect(arenas).toHaveLength(1);
        const { pages, free } = await readPages(members, arenas[0]);
        // every page of one surface or free, once: none of two surfaces (one's vertices over the other's), none lost
        const all = [...pages.flat(), ...free].sort((a, b) => a - b);
        expect(all).toEqual(Array.from({ length: arenas[0].pageCount }, (_, i) => i));
        counts.push(pages.map((p) => p.length));
      }
      // units of several pages each, of different sizes; the largest's fewer in the second frame, the others' more
      expect(new Set(counts[0]).size).toBe(3);
      expect(Math.min(...counts[0])).toBeGreaterThan(1);
      const largest = counts[0].indexOf(Math.max(...counts[0]));
      for (let i = 0; i < 3; ++i) {
        if (i === largest) expect(counts[1][i]).toBeLessThan(counts[0][i]);
        else expect(counts[1][i]).toBeGreaterThan(counts[0][i]);
      }
      repr.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('draw the units of one arena merged as each unit alone: each segment from its page table', {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadChains(plugin);
    const merged = await image(plugin, structure, 'merged', async (objects) => {
      // one object of the three units' surfaces, its segments' tables at their members' bases
      expect(objects).toHaveLength(1);
      const [object] = objects;
      expect(isMergedRenderObject(object)).toBe(true);
      expect(object.type).toBe('texture-mesh');
      const members = getMergedMembers(object);
      expect(members).toHaveLength(3);
      const bases = members.map((m: any) => m.values.uIsoTableBase.ref.value);
      expect(new Set(bases).size).toBe(3);
      for (let i = 0; i < 3; ++i) expect(segmentTableBase(object, i)).toBe(bases[i]);
    });
    const perGroup = await image(plugin, structure, 'per-group');
    expect(perGroup.objects).toHaveLength(3);
    expect(perGroup.objects.every((o) => !isMergedRenderObject(o))).toBe(true);
    expectSameImage(merged.pixels, perGroup.pixels, 0.1);
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("draw the wireframes of one arena merged as each unit alone: each segment's lines from its page table", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadChains(plugin);
    const merged = await image(
      plugin,
      structure,
      'merged',
      async (objects) => {
        // one object of the three units' lines, its segments' tables at their members' bases
        expect(objects).toHaveLength(1);
        const [object] = objects;
        expect(isMergedRenderObject(object)).toBe(true);
        expect(object.type).toBe('lines');
        const members = getMergedMembers(object);
        expect(members).toHaveLength(3);
        const bases = members.map((m: any) => m.values.uIsoTableBase.ref.value);
        expect(new Set(bases).size).toBe(3);
        for (let i = 0; i < 3; ++i) expect(segmentTableBase(object, i)).toBe(bases[i]);
      },
      true,
    );
    const perGroup = await image(plugin, structure, 'per-group', undefined, true);
    expect(perGroup.objects).toHaveLength(3);
    expect(perGroup.objects.every((o) => !isMergedRenderObject(o))).toBe(true);
    expectSameImage(merged.pixels, perGroup.pixels, 0.01);
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("draws the wireframes of one arena merged as each unit alone colored by vertex: each segment's own data", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadChains(plugin);
    // a color by a vertex's position: data by vertex, each unit's (the chains along x apart in color)
    const provider: ColorTheme.Provider<{}, any> = {
      name: 'test-vertex-position',
      label: 'Test vertex position',
      category: 'Misc',
      factory: (_ctx, props) => ({
        factory: provider.factory,
        granularity: 'vertex',
        color: (location) => {
          if (!isPositionLocation(location)) return Color(0);
          const [x, y] = location.position;
          const c = (v: number) => Math.round(Math.min(255, Math.max(0, v)));
          return Color.fromRgb(c(x * 3 + 20), c(y * 8 + 128), 100);
        },
        props,
        description: '',
      }),
      getParams: () => ({}),
      defaultValues: {},
      isApplicable: () => true,
    };
    const registry = plugin.representation.structure.themes.colorThemeRegistry;
    registry.add(provider);
    try {
      const options = { colorTheme: provider.name };
      const merged = await image(
        plugin,
        structure,
        'merged',
        async (objects) => {
          expect(objects).toHaveLength(1);
          expect(isMergedRenderObject(objects[0])).toBe(true);
          expect(objects[0].values.colorType.ref.value).toBe('vertex');
        },
        true,
        options,
      );
      const perGroup = await image(plugin, structure, 'per-group', undefined, true, options);
      // a few levels apart: the batch's positions at the rounding of its stacked field (measured 5; another unit's
      // data 223)
      expectSameImage(merged.pixels, perGroup.pixels, 0.01, 8);
    } finally {
      registry.remove(provider);
    }
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("makes a batch's surfaces as each unit's own field: its units stacked in one field, each extracted alone", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const structure = await loadChains(plugin);
    // the merged visual of the three chains (batched: one window, one batch), read by its members
    const batched = await surfaceRepr(plugin, structure, 'merged');
    expect(batched.renderObjects).toHaveLength(1);
    const members = getMergedMembers(batched.renderObjects[0] as any);
    expect(members).toHaveLength(3);
    const together = await readChains(graphics, members);
    batched.destroy();
    // each chain alone: a structure of its unit, its visual not batched (per group: its builder hidden)
    expectAsAlone(together, await readAlone(plugin, structure));
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("prepares a batch's extraction kernels with its field's: none compiled once the batch holds the queue", {
    tags: ['medium'],
  }, async () => {
    for (const gaussian of [false, true]) {
      // a context of its own: no kernel prepared before
      const plugin = await createPlugin();
      try {
        const graphics = plugin.canvas3d!.graphics as GraphicsContext;
        const compute = graphics.compute!;
        const calls: (readonly KernelRequest[])[] = [];
        const prepare = compute.prepareKernels.bind(compute);
        compute.prepareKernels = (kernels) => {
          calls.push(kernels);
          return prepare(kernels);
        };
        const structure = await loadChains(plugin);
        const batched = await surfaceRepr(plugin, structure, 'merged', false, gaussian);
        expect(batched.renderObjects).toHaveLength(1);
        const kernels = getBatchedIsosurfaceKernels('triangles');
        // the first preparation of any of them prepared them all (the visual's, not the extraction's)
        const first = calls.find((c) => kernels.some((k) => c.includes(k)));
        expect(first).toBeDefined();
        expect(kernels.every((k) => first!.includes(k))).toBe(true);
        batched.destroy();
        expect(graphics.takeErrors?.() ?? []).toEqual([]);
      } finally {
        plugin.dispose();
      }
    }
  });

  it("makes a batch's wireframes as each unit's own: their lines extracted together from the stacked field", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const structure = await loadChains(plugin);
    // the three chains' wireframes merged (batched: one window, one batch), read by its members
    const batched = await surfaceRepr(plugin, structure, 'merged', true);
    expect(batched.renderObjects).toHaveLength(1);
    const members = getMergedMembers(batched.renderObjects[0] as any);
    expect(members).toHaveLength(3);
    const together = await readChains(graphics, members, 'lines');
    batched.destroy();
    expectAsAlone(together, await readAlone(plugin, structure, 'lines'));
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("makes a batch's Gaussian surfaces as each unit's own: their densities in bricks stacked, extracted together", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const structure = await loadChains(plugin);
    const batched = await surfaceRepr(plugin, structure, 'merged', false, true);
    expect(batched.renderObjects).toHaveLength(1);
    const members = getMergedMembers(batched.renderObjects[0] as any);
    expect(members).toHaveLength(3);
    const together = await readChains(graphics, members);
    batched.destroy();
    // each alone: its density in the dense texture
    expectAsAlone(together, await readAlone(plugin, structure, 'triangles', true));
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("makes a batch's Gaussian wireframes as each unit's own: their lines extracted together from the bricks", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const structure = await loadChains(plugin);
    const batched = await surfaceRepr(plugin, structure, 'merged', true, true);
    expect(batched.renderObjects).toHaveLength(1);
    const members = getMergedMembers(batched.renderObjects[0] as any);
    expect(members).toHaveLength(3);
    const together = await readChains(graphics, members, 'lines');
    batched.destroy();
    expectAsAlone(together, await readAlone(plugin, structure, 'lines', true));
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("extracts again alone a unit of a batch whose density outgrew its bricks: a trajectory's frame, the unit spread", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const { first, second } = await loadSpreadingChains(plugin);
    const repr = await surfaceRepr(plugin, first, 'merged', false, true);
    const before = await readChains(graphics, getMergedMembers(repr.renderObjects[0] as any));
    // the next frame batched again: the units' bricks a tenth over what their first densities marked, chain B's many
    // more, short; the others' not (each its own slots: none taken by B's); the timing mode's log says why a surface is
    // extracted again
    const log = vi.spyOn(console, 'log').mockImplementation(() => {});
    setTimingMode(true);
    try {
      await repr.createOrUpdate({}, second).run();
      await graphics.resources.pending.whenReady();
    } finally {
      setTimingMode(false);
    }
    const again = log.mock.calls.filter(([m]) => typeof m === 'string' && m.includes('its input incomplete'));
    log.mockRestore();
    expect(again).toHaveLength(1);
    expect(repr.renderObjects).toHaveLength(1);
    const members = getMergedMembers(repr.renderObjects[0] as any);
    expect(members).toHaveLength(3);
    const together = await readChains(graphics, members);
    repr.destroy();
    expect(together[1].items).toBeGreaterThan(2 * before[1].items);
    // each as its own: chain B's extracted again from its dense texture, the others' from the batch's bricks
    expectAsAlone(together, await readAlone(plugin, second, 'triangles', true));
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it('merges the surfaces of a theme that prefers smoothing: per vertex, not smoothed where coarse (resolution 3)', {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    // GPU surfaces (above their CPU cutoff at resolutions 2 and 3: 160 and 360 atoms, at most 100), by element index
    const structure = await loadMixedChains(plugin);
    const flat = await surfaceRepr(plugin, structure, 'merged', false, false, {
      colorTheme: 'element-index',
      resolution: 3,
    });
    const objects = [...flat.renderObjects];
    flat.destroy();
    expect(objects.some((o) => o.type === 'texture-mesh')).toBe(true);
    expect(objects.filter((o) => o.type === 'texture-mesh').every((o) => isMergedRenderObject(o))).toBe(true);
    const colorTypes = (objects: readonly any[]) => [
      ...new Set(
        objects
          .filter((o) => o.type === 'texture-mesh')
          .flatMap((o) => getMergedMembers(o).map((m: any) => m.values.colorType.ref.value)),
      ),
    ];
    expect(colorTypes(objects)).toEqual(['groupInstance']);
    // finer: smoothed, sampled per vertex (by group and instance), merged as well
    const smooth = await surfaceRepr(plugin, structure, 'merged', false, false, {
      colorTheme: 'element-index',
      resolution: 2,
    });
    const smoothed = [...smooth.renderObjects];
    smooth.destroy();
    expect(smoothed.some((o) => o.type === 'texture-mesh')).toBe(true);
    expect(smoothed.filter((o) => o.type === 'texture-mesh').every((o) => isMergedRenderObject(o))).toBe(true);
    expect(colorTypes(smoothed)).toEqual(['vertexInstance']);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it('draws smoothed surfaces merged as per group: their colors sampled per vertex alike', {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const structure = await loadMixedChains(plugin);
    const options = { colorTheme: 'element-index', resolution: 2 };
    const merged = await image(plugin, structure, 'merged', undefined, false, options);
    const perGroup = await image(plugin, structure, 'per-group', undefined, false, options);
    expect(merged.objects.filter((o) => o.type === 'texture-mesh').every((o) => isMergedRenderObject(o))).toBe(true);
    expect(perGroup.objects.every((o) => !isMergedRenderObject(o))).toBe(true);
    // the same pixels drawn, of the same colors but a few (measured 0 and 1 of 415: the splat of a surface the same
    // merged, its vertices' samples rounded alike)
    let covered = 0;
    let differing = 0;
    let lit = 0;
    const a = merged.pixels;
    const b = perGroup.pixels;
    for (let i = 0; i < a.length; i += 4) {
      const drawn = a[i] + a[i + 1] + a[i + 2] > 0;
      if (drawn) lit++;
      if (drawn !== b[i] + b[i + 1] + b[i + 2] > 0) covered++;
      if (Math.abs(a[i] - b[i]) + Math.abs(a[i + 1] - b[i + 1]) + Math.abs(a[i + 2] - b[i + 2]) > 24) differing++;
    }
    expect(lit).toBeGreaterThan(Size * Size * 0.03);
    expect(differing).toBeLessThanOrEqual(4);
    expect(covered).toBe(0);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("draws smoothed surfaces merged as per group after a layer splits the founding chain's part off", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const structure = await loadChains(plugin);
    // a few atoms of chain A, the part's first segment (its colors seen around them): moved to a part of its own, its
    // first part's values another's
    const unit = structure.units[0];
    const loci = StructureElement.Loci(structure, [{ unit, indices: Interval.ofBounds(0, 10) }]);
    const overpaint = { kind: 'element-loci', layers: [{ loci, color: Color(0xff0000), clear: false }] } as const;
    const options = { colorTheme: 'element-index', resolution: 1 };
    // framed alike: the structure's sphere and the surfaces' reach beyond it
    const { center, radius } = structure.boundary.sphere;
    const bounds = { center, radius: radius + 4 };
    const merged = await image(plugin, structure, 'merged', undefined, false, options, { overpaint }, bounds);
    const perGroup = await image(plugin, structure, 'per-group', undefined, false, options, { overpaint }, bounds);
    expect(merged.objects.filter((o) => isMergedRenderObject(o)).length).toBeGreaterThan(1);
    let lit = 0;
    let differing = 0;
    const a = merged.pixels;
    const b = perGroup.pixels;
    for (let i = 0; i < a.length; i += 4) {
      if (a[i] + a[i + 1] + a[i + 2] > 0) lit++;
      if (Math.abs(a[i] - b[i]) + Math.abs(a[i + 1] - b[i + 1]) + Math.abs(a[i + 2] - b[i + 2]) > 24) differing++;
    }
    expect(lit).toBeGreaterThan(Size * Size * 0.03);
    // measured 3–11 of 790 differing, by the order the GPU gives the pages out (the vertices sampled every 3rd); about
    // 265 with the founding chain's cells read
    expect(differing).toBeLessThanOrEqual(lit / 20);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("draws a layer smoothed before a unit moves where the plain layer is, merged: splatted where it's sampled", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const structure = await loadChains(plugin);
    // the outer half of chain A overpainted, then chain A moved across the view (as an explode writes the transforms)
    const unit = structure.units[0];
    const n = unit.elements.length;
    const loci = StructureElement.Loci(structure, [{ unit, indices: Interval.ofBounds(n / 2, n) }]);
    const overpaint = { kind: 'element-loci', layers: [{ loci, color: Color(0xff0000), clear: false }] } as const;
    const unitTransforms = new StructureUnitTransforms(structure);
    unitTransforms.setTransform(Mat4.fromTranslation(Mat4(), Vec3.create(0, 0, 12)), unit);
    const states = [{ overpaint }, { unitTransforms }];
    const { center, radius } = structure.boundary.sphere;
    // framed with room for the move (the view along y: a move along it leaves the depth range)
    const bounds = { center, radius: radius + 8 };
    const options = { colorTheme: 'uniform', resolution: 1 };
    const smoothed = await image(plugin, structure, 'merged', undefined, false, options, states, bounds);
    const off = { ...options, smoothColors: { name: 'off', params: {} } };
    const plain = await image(plugin, structure, 'merged', undefined, false, off, states, bounds);
    const red = (pixels: Uint8Array) => {
      let count = 0;
      for (let i = 0; i < pixels.length; i += 4) if (pixels[i] > 150 && pixels[i + 1] < 90) count++;
      return count;
    };
    let differing = 0;
    for (let i = 0; i < plain.pixels.length; i += 4) {
      const [a, b] = [smoothed.pixels, plain.pixels];
      if (Math.abs(a[i] - b[i]) + Math.abs(a[i + 1] - b[i + 1]) + Math.abs(a[i + 2] - b[i + 2]) > 24) differing++;
    }
    // measured 199 red pixels as the plain layer's, none differing (27 red, 208 differing, with the splat placed where
    // the unit moved while sampled where it was)
    expect(red(plain.pixels)).toBeGreaterThan(100);
    expect(red(smoothed.pixels)).toBeGreaterThan(red(plain.pixels) * 0.8);
    expect(differing).toBeLessThan(red(plain.pixels) / 3);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("coarsens a smoothed layer's grid in a storage buffer to the buffers' size limit: still drawn smoothed", {
    tags: ['medium'],
  }, async () => {
    const plugin = await createPlugin();
    try {
      const graphics = plugin.canvas3d!.graphics as GraphicsContext;
      const compute = graphics.compute!;
      const structure = await loadChains(plugin);
      const unit = structure.units[0];
      const n = unit.elements.length;
      const loci = StructureElement.Loci(structure, [{ unit, indices: Interval.ofBounds(n / 2, n) }]);
      const overpaint = { kind: 'element-loci', layers: [{ loci, color: Color(0xff0000), clear: false }] } as const;
      // the limit lowered once the surfaces are in the arena (its pages within the device's): below the layer's grid
      // (measured 107648 bytes)
      const limit = 32 * 1024;
      const grids: number[] = [];
      const createBuffer = compute.createBuffer;
      const lower = () =>
        Object.assign(compute, {
          maxStorageBufferSize: limit,
          createBuffer: (byteLength: number, label?: string) => {
            if (label === 'color smoothing grid') grids.push(byteLength);
            return createBuffer(byteLength, label);
          },
        });
      const options = { colorTheme: 'uniform', resolution: 1 };
      const { pixels } = await image(
        plugin,
        structure,
        'merged',
        undefined,
        false,
        options,
        [{ overpaint }],
        undefined,
        lower,
      );
      expect(grids.length).toBeGreaterThan(0);
      for (const bytes of grids) expect(bytes).toBeLessThanOrEqual(limit);
      let red = 0;
      for (let i = 0; i < pixels.length; i += 4) if (pixels[i] > 150 && pixels[i + 1] < 90) red++;
      expect(red).toBeGreaterThan(50);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('draws smoothed surfaces merged again in new render items: their data made again from no grid, as first drawn', {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const structure = await loadMixedChains(plugin);
    const options = { colorTheme: 'element-index', resolution: 2 };
    let again: Uint8Array | undefined;
    const textures = { drawn: 0, again: 0 };
    const first = await image(
      plugin,
      structure,
      'merged',
      async (objects, scene, draw) => {
        textures.drawn = graphics.stats.resourceCounts.texture;
        // new render items: every part written again, its grid splatted again (the first one released when written)
        for (const o of objects) scene.remove(o);
        scene.commit();
        for (const o of objects) scene.add(o);
        scene.commit();
        again = await draw();
        textures.again = graphics.stats.resourceCounts.texture;
      },
      false,
      options,
    );
    expect(first.objects.some((o) => o.type === 'texture-mesh' && isMergedRenderObject(o))).toBe(true);
    // the same image: the splat's sums fixed-point, its grid the same
    expect(again).toEqual(first.pixels);
    // no grid kept by the data written again
    expect(textures.again).toBe(textures.drawn);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it('exports smoothed surfaces with the colors drawn, merged or not: each vertex its own (geo-export)', {
    tags: ['medium'],
  }, async () => {
    const plugin = await createPlugin();
    try {
      const canvas = plugin.canvas3d!;
      const lines = [...globulePdb(300, 'A', 0), ...globulePdb(300, 'B', 30)];
      const data = await plugin.builders.data.rawData({ data: `${lines.join('\n')}\nEND\n`, label: 'chains' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const cell = await plugin.builders.structure.createStructure(model);
      const smooth = { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } };
      // a units surface (merged) and a structure's (never merged): the colors sampled per vertex, written on the GPU
      for (const visual of ['gaussian-surface-mesh', 'structure-gaussian-surface-mesh']) {
        const repr = await plugin.builders.structure.representation.addRepresentation(cell, {
          type: 'gaussian-surface',
          typeParams: { visuals: [visual], smoothColors: smooth } as never,
          color: 'sequence-id',
        });
        canvas.commit(true);
        await canvas.graphics.resources.pending.whenReady();
        const exporter = new ColorExporter();
        for (const o of canvas.getRenderObjects()) await exporter.add(o, canvas.graphics, RuntimeContext.Synchronous);
        expect([...exporter.colorTypes]).toEqual(['vertex']);
        expect(exporter.vertices).toBeGreaterThan(1000);
        // none read from the CPU's zeros, nor beyond the data (a drawn index past the surface's capacity)
        expect(exporter.black).toBe(0);
        // the corners of the triangles at a vertex its color (its data by its index in the surface, not the corner's)
        const varied = new Set([...exporter.colors.values()].flatMap((c) => [...c]));
        expect(varied.size).toBeGreaterThan(10);
        const split = [...exporter.colors.values()].filter((c) => c.size > 1).length;
        expect(split).toBe(0);
        await plugin.build().delete(repr).commit();
      }
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('releases the arenas a while after the merged surfaces are destroyed: no buffers kept without surfaces', {
    tags: ['medium'],
  }, async () => {
    // a context of its own: the worker's may hold arenas of a file run before
    const plugin = await createPlugin();
    try {
      const graphics = plugin.canvas3d!.graphics as GraphicsContext;
      const structure = await loadChains(plugin);
      const molecular = await surfaceRepr(plugin, structure, 'merged');
      const gaussian = await surfaceRepr(plugin, structure, 'merged', false, true);
      await graphics.resources.pending.whenReady();
      expect(getVertexArenaStats(graphics.compute!)!.usedPages).toBeGreaterThan(0);
      // the merged objects hold the arenas they bind (kept while drawn, its members moved away or not)
      expect(getVertexArenas(graphics.compute!).some((a) => a.holds > 0)).toBe(true);
      vi.useFakeTimers();
      try {
        molecular.destroy();
        gaussian.destroy();
        expect(getVertexArenas(graphics.compute!).every((a) => a.holds === 0)).toBe(true);
        // kept for a trajectory's next frame, then released
        vi.advanceTimersByTime(1000);
        expect(getVertexArenaStats(graphics.compute!)!.arenas).toBeGreaterThan(0);
        vi.advanceTimersByTime(5000);
        expect(getVertexArenaStats(graphics.compute!)).toMatchObject({ arenas: 0, byteCount: 0 });
      } finally {
        vi.useRealTimers();
      }
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it("takes a member's table moved after the commit into its segment, without an update of the object", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadChains(plugin);
    await image(plugin, structure, 'merged', async (objects, scene) => {
      const [object] = objects;
      const member = (getMergedMembers(object)[1] as any).values;
      const base: number = member.uIsoTableBase.ref.value;
      // as `ArenaSurface.rebind` after an extraction again into a larger table: the base cell alone
      ValueCell.update(member.uIsoTableBase, base + 70_000);
      scene.updateChanged(false);
      expect(segmentTableBase(object, 1)).toBe(base + 70_000);
      ValueCell.update(member.uIsoTableBase, base);
      scene.updateChanged(false);
      expect(segmentTableBase(object, 1)).toBe(base);
    });
  });

  it("draws each member's count read back, a count changed or a member in another arena without a new layout", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadChains(plugin);
    await image(plugin, structure, 'merged', async (objects, scene, draw) => {
      const [object] = objects;
      const { merged } = object;
      const members = getMergedMembers(object).map((m: any) => m.values);
      // the counts read back (below the upper bounds), each segment's drawn count
      for (let i = 0; i < 3; ++i) {
        const { count } = members[i].drawIndirect.ref.value;
        expect(count).toBeGreaterThan(0);
        expect(count).toBeLessThan(members[i].drawCount.ref.value);
        expect(merged.drawnCounts[i].ref.value).toBe(count);
      }
      const before = await draw();
      // the layout's cells: not written again
      const layout = () => [object.values.drawCount.ref.version, object.values.tSegment.ref.version];
      const laidOut = layout();

      // the middle chain's count 0: its pixels gone, the other chains' (the outer thirds) the same
      const args = members[1].drawIndirect.ref.value;
      ValueCell.update(members[1].drawIndirect, { ...args, count: 0 });
      const hidden = await draw();
      expect(merged.drawnCounts[1].ref.value).toBe(0);
      expect(layout()).toEqual(laidOut);
      let gone = 0;
      for (let y = 0; y < Size; ++y) {
        for (let x = 0; x < Size; ++x) {
          const o = (y * Size + x) * 4;
          if (x < Size / 3 || x >= (2 * Size) / 3) {
            for (let k = 0; k < 4; ++k) expect(hidden[o + k]).toBe(before[o + k]);
          } else if (before[o] + before[o + 1] + before[o + 2] > 0 && hidden[o] + hidden[o + 1] + hidden[o + 2] === 0) {
            gone++;
          }
        }
      }
      expect(gone).toBeGreaterThan(Size * 2);
      ValueCell.update(members[1].drawIndirect, args);
      expect(await draw()).toEqual(before);
      expect(layout()).toEqual(laidOut);

      // a member moved to another arena (`ArenaSurface.bind`: its arguments and its arena another) draws none until an
      // update regroups it: drawn from the object's buffers
      const { meta } = members[2];
      const value = meta.ref.value;
      const moved = members[2].drawIndirect.ref.value;
      ValueCell.update(meta, { ...value, arena: { vertexArena: {} } });
      ValueCell.update(members[2].drawIndirect, { ...moved });
      scene.updateChanged(false);
      expect(merged.drawnCounts[2].ref.value).toBe(0);
      ValueCell.update(meta, value);
      ValueCell.update(members[2].drawIndirect, moved);
      scene.updateChanged(false);
      expect(merged.drawnCounts[2].ref.value).toBe(moved.count);
      expect(layout()).toEqual(laidOut);
    });
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("lays a GPU-culled object's records out again for a member extracted into another range, its count the same", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadChains(plugin);
    const inspect = async (objects: readonly any[], _scene: Scene, draw: () => Promise<Uint8Array>) => {
      const [object] = objects;
      expect(isMergedRenderObject(object)).toBe(true);
      const before = await draw();
      const members = getMergedMembers(object).map((m: any) => m.values);
      const args = members[1].drawIndirect.ref.value;
      const layouts = MergedCullerCounts.layouts;
      // as `ArenaSurface.rebind` after an extraction again into another range of the arena's triangles: the first
      // index alone (its count read back the same), the old range freed
      ValueCell.update(members[1].drawIndirect, { ...args, firstIndex: args.firstIndex + 3 });
      await draw();
      expect(MergedCullerCounts.layouts).toBeGreaterThan(layouts);
      ValueCell.update(members[1].drawIndirect, args);
      expect(await draw()).toEqual(before);
    };
    // the members culled on the GPU (indirect records of each segment's first index)
    await image(plugin, structure, 'merged', inspect, false, { gpuCulling: true });
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("draws a member's count changed after the commit in the canvas's next image, without an update of the object", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadChains(plugin);
    const canvas = plugin.canvas3d!;
    const repr = await surfaceRepr(plugin, structure, 'merged');
    canvas.add(repr);
    canvas.commit(true);
    try {
      canvas.requestCameraReset({ durationMs: 0 });
      await canvas.graphics.resources.pending.whenReady();
      const [object] = repr.renderObjects as any[];
      const member = (getMergedMembers(object)[1] as any).values;
      // pixels of one image other than in the other
      const changed = (a: { data: ArrayLike<number> }, b: { data: ArrayLike<number> }) => {
        let n = 0;
        for (let i = 0; i < a.data.length; i += 4) {
          if (a.data[i] !== b.data[i] || a.data[i + 1] !== b.data[i + 1] || a.data[i + 2] !== b.data[i + 2]) n++;
        }
        return n;
      };
      const getImage = () => plugin.getImageRaw({ width: Size, height: Size }, NoPostprocessing);
      const before = await getImage();
      // as `ArenaSurface.setDrawnCount` (or `rebind`) after the commit: the member's arguments alone, the object's
      // values not updated; the canvas applies them before it draws (`Scene.updateChanged`)
      const args = member.drawIndirect.ref.value;
      ValueCell.update(member.drawIndirect, { ...args, count: 0 });
      const hidden = await getImage();
      expect(object.merged.drawnCounts[1].ref.value).toBe(0);
      // the middle chain's pixels gone
      expect(changed(hidden, before)).toBeGreaterThan(Size * 2);
      ValueCell.update(member.drawIndirect, args);
      expect((await getImage()).data).toEqual(before.data);
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      canvas.remove(repr);
      canvas.commit(true);
      repr.destroy();
    }
  });

  it('picks a merged surface through the canvas: the chain under the pixel, its atom nearest the hit', {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadChains(plugin);
    const canvas = plugin.canvas3d!;
    const repr = await surfaceRepr(plugin, structure, 'merged');
    canvas.add(repr);
    try {
      const { pending } = canvas.graphics.resources;
      let time = now();
      // the chains' row in view, drawn after their counts were read back
      for (let i = 0; i < 3; ++i) {
        canvas.commit(true);
        canvas.camera.setState(canvas.camera.getFocus(Vec3.create(30, 0, 0), 45), 0);
        canvas.requestDraw();
        canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
        await pending.whenReady();
      }
      const [object] = repr.renderObjects;
      expect(isMergedRenderObject(object)).toBe(true);
      const chains = new Map<string, number>();
      const atom = Vec3();
      for (let y = 2; y < Size; y += 4) {
        for (let x = 2; x < Size; x += 4) {
          const hit = await identifyRead(canvas, Vec2.create(x, y));
          if (!hit || hit.id.objectId !== object.id) continue;
          const loci = repr.getLoci(hit.id);
          expect(StructureElement.Loci.is(loci)).toBe(true);
          const location = StructureElement.Loci.getFirstLocation(loci as StructureElement.Loci)!;
          // the chain whose ball the hit is on (centered at x 0, 30, 60), its atom (the group) at the surface there:
          // within the probe and its radius, and the pick's depth
          const chain = StructureProperties.chain.auth_asym_id(location);
          expect(chain).toBe(['A', 'B', 'C'][Math.round(hit.position[0] / 30)]);
          location.unit.conformation.position(location.element, atom);
          expect(Vec3.distance(atom, hit.position)).toBeLessThan(6);
          chains.set(chain, (chains.get(chain) ?? 0) + 1);
        }
      }
      // every chain picked, each by many pixels
      expect([...chains.keys()].sort()).toEqual(['A', 'B', 'C']);
      for (const n of chains.values()) expect(n).toBeGreaterThan(10);
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      canvas.remove(repr);
      canvas.commit(true);
      repr.destroy();
    }
  });

  it("exports the wireframes of units of two instances with each instance's colors by vertex (geo-export)", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const graphics = plugin.canvas3d!.graphics as GraphicsContext;
    const structure = await loadAssembly(plugin);
    // a color by a vertex's position, as drawn (its instance's transform applied): data by vertex and instance
    const colorAt = (x: number, y: number) => {
      const c = (v: number) => Math.round(Math.min(255, Math.max(0, v)));
      return Color.fromRgb(c(x * 3 + 40), c(y * 3 + 60), 100);
    };
    const provider: ColorTheme.Provider<{}, any> = {
      name: 'test-instance-position',
      label: 'Test instance position',
      category: 'Misc',
      factory: (_ctx, props) => ({
        factory: provider.factory,
        granularity: 'vertexInstance',
        color: (location) => (isPositionLocation(location) ? colorAt(location.position[0], location.position[1]) : 0),
        props,
        description: '',
      }),
      getParams: () => ({}),
      defaultValues: {},
      isApplicable: () => true,
    };
    const registry = plugin.representation.structure.themes.colorThemeRegistry;
    registry.add(provider);
    try {
      const repr = await surfaceRepr(plugin, structure, 'merged', true, false, { colorTheme: provider.name });
      const exporter = new LineColorExporter();
      for (const o of repr.renderObjects) await exporter.add(o, graphics, RuntimeContext.Synchronous);
      repr.destroy();
      expect([...exporter.colorTypes]).toEqual(['vertexInstance']);
      // the copies of each chain: one group of two instances
      expect(exporter.instances).toBe(4);
      expect(exporter.samples.length).toBeGreaterThan(1000);
      // each instance's data by vertex at the stride of the data vertices (`uVertexCount`), not of those read back
      let wrong = 0;
      for (const { position, color } of exporter.samples) {
        const [r, g, b] = Color.toRgb(color);
        const [er, eg, eb] = Color.toRgb(colorAt(position[0], position[1]));
        if (Math.abs(r - er) > 3 || Math.abs(g - eg) > 3 || Math.abs(b - eb) > 3) wrong++;
      }
      // measured none of 31296 (half, the second instance's, at the stride of the lines read back)
      expect(wrong).toBe(0);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      registry.remove(provider);
    }
  });

  it('draw units of two instances merged as each unit alone: a segment per symmetry group, its instances', {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadAssembly(plugin);
    // two copies of two chains: a unit each, the copies of a chain one group of two instances
    expect(structure.units).toHaveLength(4);
    expect(structure.unitSymmetryGroups).toHaveLength(2);
    const merged = await image(plugin, structure, 'merged', async (objects) => {
      expect(objects).toHaveLength(1);
      const [object] = objects;
      expect(isMergedRenderObject(object)).toBe(true);
      const members = getMergedMembers(object);
      expect(members).toHaveLength(2);
      for (const m of members as any[]) expect(m.values.instanceCount.ref.value).toBe(2);
    });
    const perGroup = await image(plugin, structure, 'per-group');
    expect(perGroup.objects).toHaveLength(2);
    // all four copies drawn: the pixels covered in each quadrant (chains along x, copies along y)
    const half = Size / 2;
    const quadrants = [0, 0, 0, 0];
    for (let y = 0; y < Size; ++y) {
      for (let x = 0; x < Size; ++x) {
        const o = (y * Size + x) * 4;
        if (merged.pixels[o] + merged.pixels[o + 1] + merged.pixels[o + 2] > 0) {
          quadrants[(y < half ? 0 : 2) + (x < half ? 0 : 1)]++;
        }
      }
    }
    for (const q of quadrants) expect(q).toBeGreaterThan(Size * Size * 0.01);
    // the same pixels covered, each within a level of the other
    let covered = 0;
    let largest = 0;
    for (let i = 0; i < merged.pixels.length; i += 4) {
      const m = merged.pixels[i] + merged.pixels[i + 1] + merged.pixels[i + 2] > 0;
      const p = perGroup.pixels[i] + perGroup.pixels[i + 1] + perGroup.pixels[i + 2] > 0;
      if (m !== p) covered++;
      for (let k = 0; k < 3; ++k) largest = Math.max(largest, Math.abs(merged.pixels[i + k] - perGroup.pixels[i + k]));
    }
    expect(covered).toBe(0);
    expect(largest).toBeLessThanOrEqual(1);
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("draw a batch of units of two arenas merged as each unit alone: each arena's kernels skip the other's units", {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadMixedChains(plugin);
    const merged = await image(plugin, structure, 'merged', async (objects) => {
      // an object per arena: the small chains' merged, the large one's of its own arena (other vertex buffers)
      expect(objects).toHaveLength(2);
      const [a, b] = objects.map((o) => o.values.sIsoVertices.ref.value);
      expect(a).not.toBe(b);
    });
    const perGroup = await image(plugin, structure, 'per-group');
    // the same coverage (other units' work done by an arena's kernels: pixels covered or left by the wrong pages), the
    // shading within two levels (the large unit's, rounded otherwise)
    expectSameImage(merged.pixels, perGroup.pixels, 0.1, 2);
  });

  it('keeps each merged object of one arena when the memory runs out, every unit drawn again at a coarser resolution', {
    tags: ['medium'],
  }, async () => {
    const plugin = await sharedPlugin();
    const structure = await loadManyChains(plugin, 12);
    const budget = { bytes: Infinity };
    const graphics = limitArenaMemory(
      plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext },
      budget,
    );
    const reports: string[] = [];
    const sub = graphics.resources.outOfMemory.subscribe((m) => reports.push(m));
    const registries = {
      colorThemeRegistry: plugin.representation.structure.themes.colorThemeRegistry,
      sizeThemeRegistry: plugin.representation.structure.themes.sizeThemeRegistry,
    };
    const repr = UnitsRepresentation(
      'test',
      { graphics, ...registries },
      () => MolecularSurfaceMeshParams as any,
      MolecularSurfaceVisual as any,
    );
    repr.setTheme(
      Theme.create(registries, { structure }, { colorTheme: { name: 'chain-id' }, sizeTheme: { name: 'physical' } }),
    );
    const props = { ...PD.getDefaultValues(MolecularSurfaceMeshParams), tryUseGpu: true };
    /**
     * per unit (of every object) what its object draws of it: its page table's header in the object's table buffer
     * (vertex count, pages, status, drawn), `undefined` for a unit of another arena than its object's (drawn none)
     */
    const read = async () => {
      // the counts and the extractions again (a surface short of pages) read back
      for (const o of repr.renderObjects as any[]) {
        for (const m of getMergedMembers(o)) await (m.values as any).meta.ref.value.arena.extracted;
      }
      await graphics.resources.pending.whenReady();
      const units: (number[] | undefined)[] = [];
      for (const o of repr.renderObjects as any[]) {
        expect(isMergedRenderObject(o)).toBe(true);
        const drawn = o.values.meta.ref.value.arena.vertexArena;
        // the object binds its arena's buffers
        expect(o.values.sIsoVertices.ref.value).toBe(drawn.vertices.ref.value);
        expect(o.values.sIsoTable.ref.value).toBe(drawn.tables.ref.value);
        for (const m of getMergedMembers(o)) {
          const values = m.values as any;
          if (values.meta.ref.value.arena.vertexArena !== drawn) {
            units.push(undefined);
            continue;
          }
          const table = o.values.sIsoTable.ref.value as StorageBuffer;
          const header = new Uint32Array(await table.readAsync(values.uIsoTableBase.ref.value * 4, 16));
          units.push([...header.slice(0, 4)]);
        }
      }
      return units;
    };
    const update = async (resolution: number) => {
      await repr.createOrUpdate({ ...props, resolution } as any, structure).run();
      return read();
    };
    const coarse = await update(2);
    expect(coarse).toHaveLength(12);
    for (const unit of coarse) {
      // complete (status 0), drawn
      expect(unit![2]).toBe(0);
      expect(unit![3]).toBeGreaterThan(1000);
    }
    await update(0.5);
    // a finer resolution beyond the arenas' memory: surfaces extracted again in other arenas or drawn incomplete
    budget.bytes = getVertexArenaStats(graphics.compute)!.byteCount + 2 * 2 ** 20;
    const fine = await update(0.3);
    await until(() => reports.some((m) => /^Not enough GPU memory/.test(m)), { message: 'no report of the memory' });
    // every unit in its object's arena (the objects by arena), its table its own: complete or flagged incomplete
    for (const unit of fine) {
      expect(unit).toBeDefined();
      expect(unit![0]).toBeGreaterThan(0);
      expect(unit![2] === 0 || unit![2] === 1).toBe(true);
    }
    const arenaBytes = getVertexArenaStats(graphics.compute)!.byteCount;
    // back to the coarser resolution: every unit as at first, the arenas not grown (its pages reserved for its new
    // grid's estimate, not for the finer surface it was)
    const back = await update(2);
    expect(back).toEqual(coarse.map(() => expect.anything()));
    for (const unit of back) expect(unit).toEqual(coarse[0]);
    expect(getVertexArenaStats(graphics.compute)!.byteCount).toBe(arenaBytes);
    sub.unsubscribe();
    repr.destroy();
  });
});
