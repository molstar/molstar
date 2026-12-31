/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { getBoundary } from '@molstar/core/math/geometry/boundary';
import type { FieldBricks } from '@molstar/core/math/geometry/field-bricks';
import { calcMolecularSurface } from '@molstar/core/math/geometry/molecular-surface';
import { Mat4, Tensor, Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { Lines, LineStride } from '@molstar/graphics/geo/geometry/lines/lines';
import { GeometryRequest } from '@molstar/graphics/geo/geometry/request';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import {
  computeLinesIsosurface,
  extractIsosurface,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import * as Shape from '@molstar/graphics/geo/shape/shape';
import { isPositionLocation, type PositionLocation } from '@molstar/graphics/geo/util/location-iterator';
import { computeMarchingCubesLines } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import { IsosurfaceTableTriangleBase } from '@molstar/graphics/gl/compute/marching-cubes/page-size';
import {
  type ArenaAllocation,
  extractArenaIsosurface,
  destroyArenaAllocation,
  getPageCount,
  growVertexArena,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { IsosurfaceInput } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { canMergeValues } from '@molstar/graphics/gl/renderable/merged';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import { getCpuFieldBricks } from '@molstar/graphics/repr/structure/visual/molecular-surface-mesh';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { Volume } from '@molstar/model/model/volume';
import {
  getIsosurfaceWireframeGpuFallbackReason,
  IsosurfaceRepresentationProvider,
  IsosurfaceWireframeParams,
} from '@molstar/graphics/repr/volume/isosurface';
import { DxProvider } from '@molstar/engine/state/formats/volume/dx';
import { createVolumeRepresentationParams } from '@molstar/engine/state/helpers/volume-representation-params';
import { VolumeRepresentation3D } from '@molstar/engine/state/transforms/volume/representation';
import { type AddMeshInput, MeshExporter } from '@molstar/geo-export-extension/mesh-exporter';
import type { RenderObjectExportData } from '@molstar/geo-export-extension/render-object-exporter';
import { createWebGPUPlugin } from '@molstar/engine-headless/testing/webgpu-plugin';
import { WebGPU } from '@molstar/engine-headless/testing/webgpu-module';

/** A density falling off from `c`, `n` minus the distance (`sign` −1 negated): a sphere of radius `r` at `n − r` */
function sphereValues(n: number, c: Vec3, sign = 1) {
  const values = new Float32Array(n * n * n);
  for (let z = 0; z < n; ++z) {
    for (let y = 0; y < n; ++y) {
      for (let x = 0; x < n; ++x) {
        values[x + y * n + z * n * n] = sign * (n - Math.hypot(x - c[0], y - c[1], z - c[2]));
      }
    }
  }
  return values;
}

/** start, end, the group (the start's) */
type Line = [number, number, number, number, number, number, number];

/** The point indices of an `n`³ grid, x fastest: the groups of the GPU's `buffer` and `texture` inputs */
function pointIds(n: number) {
  const space = Tensor.Space([n, n, n], [2, 1, 0], Int32Array);
  return Tensor.create(space, Tensor.Data1(Int32Array.from({ length: n * n * n }, (_, i) => i)));
}

/** The CPU wireframe's lines, start and end (`computeMarchingCubesLines`) */
async function cpuLines(scalarField: Tensor, isoLevel: number, idField: Tensor, bricks?: FieldBricks) {
  const lines = await computeMarchingCubesLines({ isoLevel, scalarField, idField, bricks }).run();
  const data = lines.lineData.ref.value.array;
  // the group as integer bits
  const bits = new Int32Array(data.buffer, data.byteOffset, data.length);
  const out: Line[] = [];
  for (let i = 0; i < lines.lineCount; ++i) {
    const o = i * LineStride;
    out.push([data[o], data[o + 1], data[o + 2], data[o + 4], data[o + 5], data[o + 6], bits[o + 3]]);
  }
  return out;
}

/**
 * The lines of a surface extracted with `primitive: 'lines'`: per line slot (the triangles' pages) its start and end
 * vertices, positions in quantization steps of the table's box (the box's min and step too), and its start's group
 */
async function gpuLines(compute: ComputeContext, surface: ArenaAllocation, count: number) {
  // its range of the arena's table buffer
  const header = new Uint32Array(await surface.table.readAsync(surface.tableBase * 4, surface.tableWords * 4));
  const lineCount = count / 6;
  const box = new Float32Array(header.buffer, 4 * 4, 6);
  const words = new Uint32Array(await surface.arena.vertices.ref.value.readAsync());
  // its range of the arena's triangles: a line's ends their vertices' arena slots in a triangle's slot
  const base = header[IsosurfaceTableTriangleBase];
  const ends = new Uint32Array(
    await surface.arena.triangles.ref.value.readAsync(base * 12, Math.max(1, lineCount) * 12),
  );
  const steps = (s: number) => [words[s * 3] & 0xffff, words[s * 3] >>> 16, words[s * 3 + 1] & 0xffff];
  const out: Line[] = [];
  for (let i = 0; i < lineCount; ++i) {
    const start = ends[i * 3];
    // the group plus one
    const group = words[start * 3 + 2] - 1;
    out.push([...steps(start), ...steps(ends[i * 3 + 1]), group] as Line);
  }
  return { lines: out, min: Vec3.create(box[0], box[1], box[2]), step: Vec3.create(box[3], box[4], box[5]) };
}

/**
 * Whether the GPU lines (in steps) are the CPU lines, start and end and group: each CPU line's ends quantized as the
 * kernel quantizes them, matched exactly, the rest within a step (a position on a rounding boundary), the group equal
 */
function compareLines(cpu: Line[], gpu: { lines: Line[]; min: Vec3; step: Vec3 }) {
  const { min, step } = gpu;
  const q = (l: Line) =>
    l.map((v, i) => (i === 6 ? v : step[i % 3] > 0 ? Math.round((v - min[i % 3]) / step[i % 3]) : 0));
  const remaining = new Map<string, number>();
  for (const l of gpu.lines) remaining.set(l.join(), (remaining.get(l.join()) ?? 0) + 1);
  const unmatched: number[][] = [];
  for (const l of cpu) {
    const key = q(l).join();
    const n = remaining.get(key) ?? 0;
    if (n > 0) remaining.set(key, n - 1);
    else unmatched.push(q(l));
  }
  const rest = [...remaining].flatMap(([k, n]) => Array.from({ length: n }, () => k.split(',').map(Number)));
  let missing = 0;
  for (const a of unmatched) {
    const i = rest.findIndex((b) => a.every((v, j) => Math.abs(v - b[j]) <= (j === 6 ? 0 : 1)));
    if (i < 0) ++missing;
    else rest.splice(i, 1);
  }
  return { missing, extra: rest.length, nearby: unmatched.length - missing };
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

async function withCompute(fn: (graphics: GraphicsContext & { compute: ComputeContext }) => Promise<void>) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 }, { own: true });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    if (!graphics.compute) throw new Error('no compute');
    await fn(graphics as GraphicsContext & { compute: ComputeContext });
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

async function extractLines(compute: ComputeContext, input: IsosurfaceInput, dim: Vec3, iso: number, invert = false) {
  const r = await extractArenaIsosurface(
    compute,
    input,
    dim,
    iso,
    Mat4.identity(),
    invert,
    undefined,
    undefined,
    undefined,
    undefined,
    'lines',
  );
  const state = await r.count;
  expect(state.missingPages).toBe(0);
  expect(state.drawn).toBe(state.count);
  expect(state.count % 6).toBe(0);
  expect(state.pages).toBe(getPageCount(state.vertices));
  const lines = await gpuLines(compute, r.surface, state.count);
  destroyArenaAllocation(compute, r.surface);
  return lines;
}

describe.skipIf(!WebGPU.module)('isosurface lines on WebGPU', () => {
  it("draws the CPU wireframe's lines of buffer and texture inputs, above and below level 0", async () => {
    await withCompute(async ({ compute, resources }) => {
      // cut by the grid's lower faces: the first cells' lower faces drawn
      const n = 20;
      const c = Vec3.create(3.3, 9.6, 2.7);
      const r = 6.35;
      const dim = Vec3.create(n, n, n);
      // x fastest, as the buffer's strides
      const space = Tensor.Space([n, n, n], [2, 1, 0], Float32Array);
      for (const sign of [1, -1]) {
        const values = sphereValues(n, c, sign);
        const iso = sign * (n - r);
        const cpu = await cpuLines(Tensor.create(space, Tensor.Data1(values)), iso, pointIds(n));
        expect(cpu.length).toBeGreaterThan(500);
        const volume = compute.createBuffer(values.byteLength, 'test volume');
        volume.write(values);
        const input: IsosurfaceInput = { kind: 'buffer', volume, strides: Vec3.create(1, n, n * n) };
        // below 0 the winding reversed, with it which end starts a line
        const gpu = await extractLines(compute, input, dim, iso, sign < 0);
        volume.destroy();
        expect(gpu.lines.length).toBe(cpu.length);
        expect(compareLines(cpu, gpu)).toMatchObject({ missing: 0, extra: 0 });
      }

      const values = sphereValues(n, c);
      const rgba = new Float32Array(values.length * 4);
      for (let i = 0; i < values.length; ++i) rgba[i * 4] = values[i];
      const texture = resources.texture('volume-float32', 'rgba', 'float', 'nearest');
      texture.load({ array: rgba, width: n, height: n, depth: n });
      const input: IsosurfaceInput = { kind: 'texture', texture, channel: 'red', packedGroup: false };
      const gpu = await extractLines(compute, input, dim, n - r);
      texture.destroy();
      const cpu = await cpuLines(Tensor.create(space, Tensor.Data1(values)), n - r, pointIds(n));
      expect(gpu.lines.length).toBe(cpu.length);
      expect(compareLines(cpu, gpu)).toMatchObject({ missing: 0, extra: 0 });
    });
  });

  it("draws the CPU wireframe's lines of a molecular surface field in bricks", async () => {
    await withCompute(async ({ compute }) => {
      let s = 7;
      const next = () => {
        s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
        return s / 4294967296;
      };
      const count = 40;
      const x = new Float64Array(count),
        y = new Float64Array(count),
        z = new Float64Array(count);
      for (let i = 0; i < count; ++i) {
        x[i] = next() * 10;
        y[i] = next() * 10;
        z[i] = next() * 10;
      }
      const probeRadius = 1.4;
      const radius = new Float32Array(count).fill(1.7 + probeRadius);
      const id = Int32Array.from({ length: count }, (_, i) => i);
      const position = { indices: OrderedSet.ofBounds(0, count), x, y, z, id, radius };
      const boundary = getBoundary(position);
      const density = await calcMolecularSurface(
        RuntimeContext.Synchronous,
        position,
        boundary,
        1.7,
        boundary.box,
        { probeRadius, resolution: 0.5 },
        { bricks: true },
      );
      const cpu = await cpuLines(density.field, probeRadius, density.idField, density.bricks);
      expect(cpu.length).toBeGreaterThan(500);
      const input = getCpuFieldBricks(compute, density, probeRadius);
      if (!input) throw new Error('no bricks');
      const dim = Vec3.create(...(density.field.space.dimensions as [number, number, number]));
      const gpu = await extractLines(compute, input, dim, 0);
      expect(gpu.lines.length).toBe(cpu.length);
      expect(compareLines(cpu, gpu)).toMatchObject({ missing: 0, extra: 0 });
    });
  });

  it('draws and picks the lines from the arena as the CPU lines, extracted again into its pages, the arena grown', async () => {
    const size = 64;
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: size, height: size }, { own: true });
    try {
      await plugin.init();
      const canvas = plugin.canvas3d!;
      canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode: 'off' } });
      const graphics = canvas.graphics as GraphicsContext & { compute: ComputeContext };
      const { compute } = graphics;
      const n = 20;
      const values = sphereValues(n, Vec3.create(9.6, 9.3, 9.8));
      const volume = compute.createBuffer(values.byteLength, 'test volume');
      volume.write(values);
      const input: IsosurfaceInput = { kind: 'buffer', volume, strides: Vec3.create(1, n, n * n) };
      const dim = Vec3.create(n, n, n);
      const field = Tensor.create(Tensor.Space([n, n, n], [2, 1, 0], Float32Array), Tensor.Data1(values));
      const cpuLinesOf = (iso: number) =>
        computeMarchingCubesLines({ isoLevel: iso, scalarField: field, idField: pointIds(n) }).run();
      const extract = (iso: number) => (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(graphics, input, dim, iso, Mat4.identity(), false, target);

      let time = now();
      /** the image and the picks (a group a point of a grid of 8 px) of `lines` drawn alone */
      const show = async (lines: Lines) => {
        const repr = ShapeRepresentation(
          () =>
            Shape.create(
              'lines',
              {},
              lines,
              () => Color(0xff8800),
              () => 1,
              () => 'lines',
            ),
          Lines.Utils,
        );
        await repr.createOrUpdate({ ...PD.getDefaultValues(Lines.Params), sizeFactor: 2 }, {}).run();
        canvas.add(repr);
        canvas.requestCameraReset({ durationMs: 0 });
        try {
          for (let i = 0; i < 2; ++i) {
            canvas.commit(true);
            canvas.requestDraw();
            canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
            await graphics.resources.pending.whenReady();
          }
          const picks: number[] = [];
          for (let y = 4; y < size; y += 8) {
            for (let x = 4; x < size; x += 8) {
              const pick = await canvas
                .asyncIdentify(Vec2.create(x / graphics.pixelRatio, y / graphics.pixelRatio))
                ?.wait();
              picks.push(pick ? pick.id.groupId : -1);
            }
          }
          const { data } = await plugin.getImageRaw({ width: size, height: size });
          return { image: new Uint8ClampedArray(data), picks };
        } finally {
          canvas.remove(repr);
          repr.destroy();
          canvas.commit(true);
        }
      };
      /** pixels further than 10 levels apart (a line's edge shifted by the quantization) */
      const differing = (a: Uint8ClampedArray, b: Uint8ClampedArray) => {
        let count = 0;
        for (let i = 0; i < a.length; i += 4) {
          if (Math.max(...[0, 1, 2].map((c) => Math.abs(a[i + c] - b[i + c]))) > 10) count += 1;
        }
        return count;
      };
      /** the GPU lines drawn and picked as the CPU's of `iso`, in the same bounds (the same camera) */
      const compare = async (gpu: Lines, cpu: Lines) => {
        const a = await show(gpu);
        const b = await show(cpu);
        let drawn = 0;
        for (let i = 0; i < b.image.length; i += 4) {
          if ([0, 1, 2].some((c) => b.image[i + c] !== b.image[c])) drawn += 1;
        }
        expect(drawn).toBeGreaterThan(200);
        expect(differing(a.image, b.image)).toBeLessThan(drawn * 0.02);
        expect(b.picks.filter((g) => g >= 0).length).toBeGreaterThan(4);
        const same = a.picks.filter((g, i) => g === b.picks[i]).length;
        expect(same).toBeGreaterThanOrEqual(a.picks.length - 2);
      };

      const iso = n - 6.3;
      const cpu = await cpuLinesOf(iso);
      const lines = await computeLinesIsosurface(graphics, extract(iso), n * n * n, cpu.boundingSphere);
      await lines.arena.extracted;
      expect(lines.arena.active.ref.value).toBe(true);
      expect(lines.lineCount).toBeGreaterThanOrEqual(cpu.lineCount);
      // read back: drawn directly, the count of the CPU's
      expect(lines.arena.readCount).toBe(cpu.lineCount * 6);
      expect(lines.arena.drawIndirect.ref.value?.count).toBe(cpu.lineCount * 6);
      await compare(lines, cpu);
      // drawn from their pages: merged with the lines of their arena only, not with lines of their own buffers
      const props = PD.getDefaultValues(Lines.Params);
      const arenaValues = Lines.Utils.createValuesSimple(lines, props, Color(0), 1);
      const cpuValues = Lines.Utils.createValuesSimple(cpu, props, Color(0), 1);
      expect(canMergeValues('lines', [arenaValues])).toBe(true);
      expect(canMergeValues('lines', [cpuValues])).toBe(true);
      expect(canMergeValues('lines', [arenaValues, cpuValues])).toBe(false);

      // again with another level: into the same lines and pages of the arena
      const surface = lines.arena.get(graphics)!;
      const iso2 = n - 7.6;
      const cpu2 = await cpuLinesOf(iso2);
      const again = await computeLinesIsosurface(graphics, extract(iso2), n * n * n, cpu2.boundingSphere, lines);
      await again.arena.extracted;
      expect(again).toBe(lines);
      expect(lines.arena.get(graphics)).toBe(surface);
      expect(lines.arena.readCount).toBe(cpu2.lineCount * 6);
      await compare(lines, cpu2);

      // the arena grown: its buffers replaced, the lines bind the new ones (the surface's arena now: sized by its count
      // read back, it may have moved to an arena of small pages)
      const { arena } = surface;
      const vertices = lines.arena.vertices.ref.value;
      expect(await growVertexArena(compute, arena, 64)).toBe(true);
      expect(lines.arena.vertices.ref.value).not.toBe(vertices);
      expect(lines.arena.vertices.ref.value).toBe(arena.vertices.ref.value);
      await compare(lines, cpu2);

      Lines.destroy(lines);
      volume.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it("reads the arena lines' ends back on request, for a per-vertex theme, as the CPU lines' ends", async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 20;
      const values = sphereValues(n, Vec3.create(9.6, 9.3, 9.8));
      const volume = compute.createBuffer(values.byteLength, 'test volume');
      volume.write(values);
      const input: IsosurfaceInput = { kind: 'buffer', volume, strides: Vec3.create(1, n, n * n) };
      const field = Tensor.create(Tensor.Space([n, n, n], [2, 1, 0], Float32Array), Tensor.Data1(values));
      const iso = n - 6.3;
      const cpu = await computeMarchingCubesLines({ isoLevel: iso, scalarField: field, idField: pointIds(n) }).run();
      const lines = await computeLinesIsosurface(
        graphics,
        (target) => extractIsosurface(graphics, input, Vec3.create(n, n, n), iso, Mat4.identity(), false, target),
        n * n * n,
        cpu.boundingSphere,
      );
      const transform = createTransform(Mat4.identity() as unknown as Float32Array, 1, lines.boundingSphere, 0, 0);
      const simple = BaseGeometry.createSimple(0 as never, 1, transform);
      /** per data vertex (2 a line) of the upper bound: its position, of none undefined */
      const positions = (l: Lines) => {
        const it = Lines.Utils.createPositionIterator(l, transform);
        const out: (number[] | undefined)[] = [];
        while (it.hasNext) {
          const { location } = it.move();
          out.push(isPositionLocation(location) ? Array.from(location.position) : undefined);
        }
        return out;
      };
      /** the x, y or z of the defined positions, in order */
      const sorted = (ps: (number[] | undefined)[], k: number) =>
        ps.flatMap((p) => (p ? [p[k]] : [])).sort((a, b) => a - b);

      // without a request: nothing read back, no positions
      expect(Lines.Utils.prepare!(lines, GeometryRequest.None, graphics)).toBeUndefined();
      expect(positions(lines).every((p) => p === undefined)).toBe(true);
      await Lines.Utils.prepare!(lines, { positions: true }, graphics);
      const gpu = positions(lines);
      const ref = positions(cpu);
      // the drawn lines' ends, start then end; none of the rest of the upper bound
      expect(gpu.length).toBe(lines.lineCount * 2);
      expect(gpu.filter((p) => p !== undefined).length).toBe(cpu.lineCount * 2);
      expect(gpu.slice(0, cpu.lineCount * 2).every((p) => p !== undefined)).toBe(true);
      // the CPU's ends, within the quantization (sorted per axis: as far apart as the furthest pair)
      for (let k = 0; k < 3; ++k) {
        const a = sorted(gpu, k);
        const b = sorted(ref, k);
        expect(Math.max(...a.map((v, i) => Math.abs(v - b[i])))).toBeLessThan(1e-3);
      }
      // a line's ends in one cell
      for (let i = 0; i < cpu.lineCount; ++i) {
        const [s, e] = [gpu[i * 2]!, gpu[i * 2 + 1]!];
        expect(Math.hypot(s[0] - e[0], s[1] - e[1], s[2] - e[2])).toBeLessThan(Math.sqrt(2) + 1e-3);
      }

      // a 'vertex' color theme by x, per data vertex: the CPU lines' colors; white where no position (beyond the drawn)
      const byX = (l: unknown) =>
        isPositionLocation(l as never) ? Color(Math.round((l as PositionLocation).position[0] * 100)) : Color(0xffffff);
      const theme = { ...simple.theme, color: { ...simple.theme.color, granularity: 'vertex', color: byX } } as never;
      const colors = (l: Lines) => {
        const v = Lines.Utils.createValues(
          l,
          transform,
          simple.locationIterator,
          theme,
          PD.getDefaultValues(Lines.Params),
        );
        const c = v.tColor.ref.value.array;
        return Array.from({ length: l.lineCount * 2 }, (_, i) => Color.fromArray(c, i * 4) as number);
      };
      const gpuColors = colors(lines);
      const cpuColors = colors(cpu).sort((a, b) => a - b);
      expect(gpuColors.slice(cpu.lineCount * 2).every((c) => c === 0xffffff)).toBe(true);
      const drawnColors = gpuColors.slice(0, cpu.lineCount * 2).sort((a, b) => a - b);
      expect(Math.max(...drawnColors.map((c, i) => Math.abs(c - cpuColors[i])))).toBeLessThanOrEqual(1);

      // extracted again (another level): the read back dropped, read again on request
      const iso2 = n - 7.6;
      const cpu2 = await computeMarchingCubesLines({ isoLevel: iso2, scalarField: field, idField: pointIds(n) }).run();
      await computeLinesIsosurface(
        graphics,
        (target) => extractIsosurface(graphics, input, Vec3.create(n, n, n), iso2, Mat4.identity(), false, target),
        n * n * n,
        cpu2.boundingSphere,
        lines,
      );
      expect(lines.arena.positions).toBeUndefined();
      await Lines.Utils.prepare!(lines, { positions: true }, graphics);
      expect(positions(lines).filter((p) => p !== undefined).length).toBe(cpu2.lineCount * 2);

      Lines.destroy(lines);
      volume.destroy();
    });
  });

  it("draws a volume isosurface's wireframe from the arena with the CPU wireframe's lines", {
    tags: ['medium'],
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 }, { own: true });
    try {
      await plugin.init();
      const canvas = plugin.canvas3d!;
      const volume = await loadBall(plugin);
      const props = { ...PD.getDefaultValues(IsosurfaceWireframeParams), isoValue: Volume.IsoValue.absolute(0) };
      expect(getIsosurfaceWireframeGpuFallbackReason(volume.data!, props, canvas.graphics)).toBeUndefined();
      expect(
        getIsosurfaceWireframeGpuFallbackReason(volume.data!, { ...props, floodfill: 'inside' }, canvas.graphics),
      ).toMatch(/floodfill/);

      /** the drawn vertices of the wireframe, 6 a line, and whether in the vertex arena */
      const drawn = async (tryUseGpu: boolean) => {
        const repr = await plugin
          .build()
          .to(volume)
          .apply(
            VolumeRepresentation3D,
            createVolumeRepresentationParams(plugin, volume.data, {
              type: IsosurfaceRepresentationProvider,
              typeParams: { isoValue: Volume.IsoValue.absolute(0), visuals: ['wireframe'], tryUseGpu },
            }),
          )
          .commit();
        canvas.commit(true);
        await canvas.graphics.resources.pending.whenReady();
        const objects = canvas.getRenderObjects().filter((o) => o.type === 'lines');
        expect(objects.length).toBe(1);
        const v = objects[0].values as (typeof objects)[0]['values'] & {
          dIsoArena: { ref: { value: boolean } };
          sIsoTable: { ref: { value: StorageBuffer } };
          drawCount: { ref: { value: number } };
        };
        const arena = v.dIsoArena.ref.value;
        const base = (v as unknown as { uIsoTableBase: { ref: { value: number } } }).uIsoTableBase.ref.value;
        const count = arena
          ? new Uint32Array(await v.sIsoTable.ref.value.readAsync(base * 4, 16))[3]
          : v.drawCount.ref.value;
        await plugin.build().delete(repr).commit();
        return { arena, count };
      };
      const gpu = await drawn(true);
      const cpu = await drawn(false);
      expect(gpu.arena).toBe(true);
      expect(cpu.arena).toBe(false);
      expect(cpu.count).toBeGreaterThan(0);
      // the same values and cells: the same lines
      expect(gpu.count).toBe(cpu.count);
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it("exports a volume isosurface and its wireframe from the arena as the CPU's (geo-export)", {
    tags: ['medium'],
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 }, { own: true });
    try {
      await plugin.init();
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
});
