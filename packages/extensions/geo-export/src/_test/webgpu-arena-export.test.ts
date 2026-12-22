/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

// What the exporters read of surfaces kept in the GPU's vertex arena, on the WebGPU backend (Dawn's Node bindings):
// here, not beside the arena's tests in `@molstar/engine-headless`, which this extension's packages depend on.

import { createRequire } from 'node:module';
import { pathToFileURL } from 'node:url';
import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { DxProvider } from '@molstar/engine/state/formats/volume/dx';
import { createVolumeRepresentationParams } from '@molstar/engine/state/helpers/volume-representation-params';
import { VolumeRepresentation3D } from '@molstar/engine/state/transforms/volume/representation';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import type { ExternalModules } from '@molstar/engine-headless/screenshot';
import { isPositionLocation } from '@molstar/graphics/geo/util/location-iterator';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { UnitsRepresentation } from '@molstar/graphics/repr/structure/units-representation';
import {
  MolecularSurfaceWireframeParams,
  MolecularSurfaceWireframeVisual,
} from '@molstar/graphics/repr/structure/visual/molecular-surface-wireframe';
import { IsosurfaceRepresentationProvider } from '@molstar/graphics/repr/volume/isosurface';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { Theme } from '@molstar/graphics/theme/theme';
import type { Structure } from '@molstar/model/model/structure';
import { Volume } from '@molstar/model/model/volume';
import { type AddMeshInput, MeshExporter } from '../mesh-exporter.js';
import type { RenderObjectExportData } from '../render-object-exporter.js';

type WebGPUModule = NonNullable<ExternalModules['webgpu']>;

// as `@molstar/engine-headless`'s `_test/webgpu-module.ts` (tests are not exported): `import` ignores the `NODE_PATH`
// of `native:run`, so the fallback resolves it with `require.resolve`
const WebGPU: { module?: WebGPUModule; skipReason?: string } = await (async () => {
  let module: WebGPUModule;
  try {
    try {
      module = (await import('webgpu' as string)) as WebGPUModule;
    } catch {
      module = (await import(pathToFileURL(createRequire(import.meta.url).resolve('webgpu')).href)) as WebGPUModule;
    }
  } catch {
    return { skipReason: 'the optional package "webgpu" is not installed (pnpm native:install -- --webgpu)' };
  }
  if (!(await module.create([]).requestAdapter())) return { skipReason: 'no WebGPU adapter' };
  return { module };
})();
if (WebGPU.skipReason && process.env.MOLSTAR_REQUIRE_WEBGPU) {
  throw new Error(`WebGPU tests required (MOLSTAR_REQUIRE_WEBGPU) but cannot run: ${WebGPU.skipReason}.`);
}
if (WebGPU.skipReason) console.warn(`Skipping WebGPU tests: ${WebGPU.skipReason}.`);

async function createPlugin() {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: 16, height: 16 },
    { backend: 'webgpu' },
  );
  await plugin.init();
  return plugin;
}

/** A ball as a DX volume: the distance to its surface, 20³ values (above the CPU's 1000) */
async function loadBall(plugin: HeadlessPluginContext) {
  const n = 20;
  const c = (n - 1) / 2 + 0.3;
  const values: string[] = [];
  for (let i = 0; i < n; ++i) {
    for (let j = 0; j < n; ++j) {
      for (let k = 0; k < n; ++k) values.push((7.4 - Math.hypot(i - c, j - c, k - c)).toFixed(3));
    }
  }
  const dx = [
    `object 1 class gridpositions counts ${n} ${n} ${n}`,
    'origin 0 0 0',
    'delta 1 0 0',
    'delta 0 1 0',
    'delta 0 0 1',
    `object 2 class gridconnections counts ${n} ${n} ${n}`,
    `object 3 class array type double rank 0 items ${n * n * n} data follows`,
    ...values,
    '',
  ].join('\n');
  const data = await plugin.builders.data.rawData({ data: dx, label: 'ball.dx' });
  return (await DxProvider.parse(plugin, data)).volume;
}

/** `count` atoms of a ball of chain `chain`, its center at `offset` along x */
function globulePdb(count: number, chain: string, offset: number) {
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
    const [x, y, z] = p;
    return `ATOM  ${serial}  CA  ALA ${chain}${residue}    ${f(x + offset)}${f(y)}${f(z)}  1.00  0.00           C`;
  });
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

/** The wireframes of the units' molecular surfaces on the GPU, their lines in the arena, by color theme `colorTheme` */
async function wireframeRepr(plugin: HeadlessPluginContext, structure: Structure, colorTheme: string) {
  const graphics = plugin.canvas3d!.graphics as GraphicsContext;
  const { colorThemeRegistry, sizeThemeRegistry } = plugin.representation.structure.themes;
  const registries = { colorThemeRegistry, sizeThemeRegistry };
  const repr = UnitsRepresentation(
    'test',
    { graphics, ...registries },
    () => MolecularSurfaceWireframeParams,
    MolecularSurfaceWireframeVisual,
  );
  repr.setTheme(
    Theme.create(registries, { structure }, { colorTheme: { name: colorTheme }, sizeTheme: { name: 'physical' } }),
  );
  const props = { ...PD.getDefaultValues(MolecularSurfaceWireframeParams), resolution: 1, tryUseGpu: true };
  await repr.createOrUpdate(props, structure).run();
  // a surface extracted again (its pages, its input) before it is read
  await graphics.resources.pending.whenReady();
  return repr;
}

/** What a mesh exporter is given: per drawn vertex (of the triangles or the lines' ends) its position and group */
class CapturingExporter extends MeshExporter<RenderObjectExportData> {
  readonly fileExtension = 'test';
  readonly positions: number[][] = [];
  readonly groups: number[] = [];
  modes: string[] = [];

  protected async addMeshWithColors(input: AddMeshInput) {
    const { mesh, isGeoTexture, mode } = input;
    if (!mesh) return;
    this.modes.push(mode);
    const stride = isGeoTexture ? 4 : 3;
    const count = mesh.indices ? mesh.drawCount : mesh.vertexCount;
    for (let i = 0; i < count; ++i) {
      const v = mesh.indices ? mesh.indices[i] : i;
      this.positions.push(Array.from(mesh.vertices.subarray(v * stride, v * stride + 3)));
      this.groups.push(
        isGeoTexture
          ? CapturingExporter.getGroup(mesh.groups as Uint8Array, v)
          : CapturingExporter.getVertexGroup(input.values, v),
      );
    }
  }

  async getData() {
    return {};
  }

  async getBlob(): Promise<Blob> {
    throw new Error('not exported');
  }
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

describe.skipIf(!WebGPU.module)('surfaces in the vertex arena exported', () => {
  it("exports a volume isosurface and its wireframe from the arena as the CPU's (geo-export)", async () => {
    const plugin = await createPlugin();
    try {
      const canvas = plugin.canvas3d!;
      const volume = await loadBall(plugin);
      /** by geometry type what the exporter is given, and whether drawn from the arena */
      const exported = async (tryUseGpu: boolean) => {
        const repr = await plugin
          .build()
          .to(volume)
          .apply(
            VolumeRepresentation3D,
            createVolumeRepresentationParams(plugin, volume.data, {
              type: IsosurfaceRepresentationProvider,
              typeParams: { isoValue: Volume.IsoValue.absolute(0), visuals: ['solid', 'wireframe'], tryUseGpu },
            }),
          )
          .commit();
        canvas.commit(true);
        await canvas.graphics.resources.pending.whenReady();
        const out: { [type: string]: { exporter: CapturingExporter; arena: boolean } } = {};
        for (const o of canvas.getRenderObjects()) {
          const exporter = new CapturingExporter();
          await exporter.add(o, canvas.graphics, RuntimeContext.Synchronous);
          const values = o.values as typeof o.values & { dIsoArena?: { ref: { value: boolean } } };
          out[o.type] = { exporter, arena: !!values.dIsoArena?.ref.value };
        }
        await plugin.build().delete(repr).commit();
        return out;
      };
      const gpu = await exported(true);
      const cpu = await exported(false);
      expect(Object.keys(gpu).sort()).toEqual(['lines', 'texture-mesh']);
      expect(Object.keys(cpu).sort()).toEqual(['lines', 'mesh']);
      expect(gpu.lines.arena && gpu['texture-mesh'].arena).toBe(true);

      /** sorted per axis: as far apart as the furthest pair */
      const furthest = (a: number[][], b: number[][]) => {
        let d = 0;
        for (let k = 0; k < 3; ++k) {
          const x = a.map((p) => p[k]).sort((u, v) => u - v);
          const y = b.map((p) => p[k]).sort((u, v) => u - v);
          for (let i = 0; i < x.length; ++i) d = Math.max(d, Math.abs(x[i] - y[i]));
        }
        return d;
      };
      const sortedGroups = (e: CapturingExporter) => [...e.groups].sort((u, v) => u - v);
      for (const [g, c] of [
        [gpu['texture-mesh'].exporter, cpu.mesh.exporter],
        [gpu.lines.exporter, cpu.lines.exporter],
      ]) {
        expect(g.modes).toEqual(c.modes);
        expect(c.positions.length).toBeGreaterThan(0);
        // the drawn lines and triangles, not the upper bound
        expect(g.positions.length).toBe(c.positions.length);
        expect(furthest(g.positions, c.positions)).toBeLessThan(1e-3);
        expect(sortedGroups(g)).toEqual(sortedGroups(c));
      }
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('exports smoothed surfaces with the colors drawn, merged or not: each vertex its own (geo-export)', async () => {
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

  it("exports the wireframes of units of two instances with each instance's colors by vertex (geo-export)", async () => {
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
    const plugin = await createPlugin();
    try {
      const graphics = plugin.canvas3d!.graphics as GraphicsContext;
      const structure = await loadAssembly(plugin);
      const registry = plugin.representation.structure.themes.colorThemeRegistry;
      registry.add(provider);
      const repr = await wireframeRepr(plugin, structure, provider.name);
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
      plugin.dispose();
    }
  });
});
