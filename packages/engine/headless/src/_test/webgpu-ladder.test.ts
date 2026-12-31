/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// @module-tag medium

import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it, vi } from 'vitest';
import { type Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import {
  getMergedMembers,
  isMergedRenderObject,
  type GraphicsRenderObject,
  type MergedGraphicsRenderObject,
} from '@molstar/graphics/gl/render-object';
import { MeshLodTolerance } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import { getLodLevelsBase, getSpacingHalvings } from '@molstar/graphics/gl/lod-pixels';
import { PagedCoarsePixels } from '@molstar/graphics/gl/renderable/merged-paged-culler';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { getLevelSpread, LodView, LodWholeCount, type LodLevelsValue } from '@molstar/graphics/gl/renderable';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { ParticleTargetRepresentationParams } from '@molstar/graphics/repr/particles/representation/target/common';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { ParticleTileSetFromList, ParticleTilesView } from '@molstar/engine/state/transforms/particles/tiles';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { drawSettled, getLevelChange } from './level-change.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';
import { png } from './png.js';

// The levels of detail along a camera path on six scenes, at the default pixel size: a field of compact copies, the
// same of a dimension of 2.7 (an estimated one: a flat or noisy compact layout), a sheet beside compact targets (one
// page store, strides by dimension), copies of a template (its coarse levels by the copies' distance), copies of a
// surface target with levels (merged meshes) and a structure's cartoon and surface with levels (an assembly of many
// copies, no list, no page store). On each path: the popping metric (`getLevelChange`), the primitives drawn by kind (a
// model of the culls' rule at each view: spheres a copy's level's items, triangles its level's indices) and the frame
// time at three views. Bounded by what the levels drew before they were on one ladder of distances.
//
// The figures and images (near, mid and whole, tinted by level and not): `MOLSTAR_LADDER_OUT=<folder>
// pnpm test:native -- webgpu packages/plugin/headless/src/_test/webgpu-ladder.test.ts`.

const Size = 128;
const Out = process.env.MOLSTAR_LADDER_OUT;
const readExample = (name: string) => readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url));

const ListOf = PluginStateTransform.BuiltIn({
  name: 'test-ladder-list-of',
  from: SO.Root,
  to: SO.Particle.List,
  params: { list: PD.Value<ParticleList>(undefined as any, { isHidden: true }) },
})({
  apply: ({ params }) => new SO.Particle.List(params.list, { label: 'ladder' }),
});

function createList(coordinates: Float32Array, targets: Int32Array, mapping: ParticleTarget[]): ParticleList {
  return {
    label: 'ladder',
    count: targets.length,
    coordinates,
    targets,
    targetInfo: new Map(mapping.map((_, i) => [i, { name: `target ${i}` }])),
    targetMapping: new Map(mapping.map((t, i) => [i, t])),
    getParticleLabel: (i: number) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  } as ParticleList;
}

/** sites of radius 3 Å on a lattice `nx` by `ny` by `nz`, 4 Å apart, about the origin, row by row */
function lattice(nx: number, ny: number, nz: number, dimension?: number): ParticleTarget {
  const n = nx * ny * nz;
  const positions = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i) {
    const x = i % nx;
    const y = Math.floor(i / nx) % ny;
    const z = Math.floor(i / (nx * ny));
    positions.set([(x - (nx - 1) / 2) * 4, (y - (ny - 1) / 2) * 4, (z - (nz - 1) / 2) * 4], i * 3);
  }
  const sites = { count: n, positions, radii: new Float32Array(n).fill(3) };
  return { kind: 'sites', sites: dimension === undefined ? sites : { ...sites, dimension } };
}

/** `n` by `n` copies `spacing` apart on the plane z = 0, from `origin` */
function grid(n: number, spacing: number, origin = Vec3()) {
  const coordinates = new Float32Array(n * n * 3);
  for (let i = 0; i < n * n; ++i) {
    coordinates.set([origin[0] + (i % n) * spacing, origin[1] + Math.floor(i / n) * spacing, origin[2]], i * 3);
  }
  return coordinates;
}

type Canvas = NonNullable<Awaited<ReturnType<typeof createWebGPUPlugin>>['canvas3d']>;
type Plugin = Awaited<ReturnType<typeof createWebGPUPlugin>>;

interface Scene {
  readonly name: string;
  /** drawn otherwise than as a list's targets: its state's root and its objects (instances by their transforms) */
  setup?(plugin: Plugin): Promise<{ readonly ref: string; objects(): GraphicsRenderObject[] }>;
  /** the list drawn, its copies the instances counted (`countPrimitives`) */
  list(plugin: Plugin): Promise<ParticleList>;
  /** a tile view of the list's slots (a page store), or the list as it is */
  readonly slots: boolean;
  readonly structure: Record<string, unknown>;
  /** the path's views: centre and distance */
  readonly center: Vec3;
  readonly distance: (i: number) => number;
  readonly frames: number;
  /** near, mid and whole */
  readonly views: readonly number[];
}

const Field: Scene = {
  name: 'field',
  // 32² copies of a cube of 4³ sites, 24 Å apart (744 Å across)
  list: async () => createList(grid(32, 24), new Int32Array(32 * 32), [lattice(4, 4, 4)]),
  slots: false,
  structure: {},
  center: Vec3.create(372, 372, 0),
  distance: (i) => 60 * 1.25 ** i,
  frames: 16,
  views: [60, 400, 1600],
};

const Field27: Scene = {
  ...Field,
  name: 'field-2.7',
  // 16² copies of a cube of 8³ sites, 48 Å apart (720 Å across), its layout of a dimension of 2.7 (the data's): strides
  // by it, the third's error 0.5–2 % past a boundary (a cube of 8³ that its strides 64 and 512 draw apart)
  list: async () => createList(grid(16, 48), new Int32Array(16 * 16), [lattice(8, 8, 8, 2.7)]),
  center: Vec3.create(360, 360, 0),
};

/** an 8³ grid of sites 4 Å apart, two targets (alternating slabs along z), an entity a target: coarse levels of its own */
function createTemplate(): ParticleList {
  const n = 512;
  const coordinates = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i) {
    coordinates.set([(i % 8) * 4, (Math.floor(i / 8) % 8) * 4, Math.floor(i / 64) * 4], i * 3);
  }
  const targets = Int32Array.from({ length: n }, (_, i) => Math.floor(i / 64) % 2);
  const site = lattice(1, 1, 1);
  return {
    ...createList(coordinates, targets, [site, site]),
    label: 'template',
    entities: Int32Array.from(targets),
    entityInfo: new Map([
      [0, { name: 'A' }],
      [1, { name: 'B' }],
    ]),
  } as ParticleList;
}

const Templates: Scene = {
  name: 'templates',
  // 16² copies of a template of 512 sites, 60 Å apart (900 Å across): each at a coarse level by its distance
  list: async () =>
    createList(grid(16, 60), new Int32Array(256), [
      { kind: 'particles', particles: createTemplate(), center: Vec3.create(14, 14, 14) },
    ]),
  slots: false,
  structure: {},
  center: Vec3.create(450, 450, 0),
  distance: (i) => 40 * 1.3 ** i,
  frames: 14,
  views: [40, 250, 1000],
};

/**
 * The spheres of a list's template copies (a store's, their levels by the store's cull) by the cull's rule at each
 * copy (a model): its coarse level by its template's spacing (as the store has it) at its centre's depth spread by its
 * placement, from its own distance (`getSpacingHalvings` of `PagedCoarsePixels`, as the store's expansion); a level's sample,
 * or the template's leaves at level 0
 */
function countTemplateCopies(list: ParticleList, depth: (x: number, y: number, z: number) => number, view: LodView) {
  let spheres = 0;
  for (let i = 0; i < list.count; ++i) {
    const target = list.targetMapping!.get(list.targets[i]);
    if (target?.kind !== 'particles') continue;
    const template = target.particles;
    const levels = ParticleNesting.getTemplateLevels(list, template);
    const leaves = ParticleNesting.getLeafList(list, template);
    const r = Particle.getBoundary(template).sphere.radius;
    const spacing = Math.cbrt(((4 / 3) * Math.PI * r * r * r) / Math.max(1, leaves.count));
    const [x, y, z] = [list.coordinates[i * 3], list.coordinates[i * 3 + 1], list.coordinates[i * 3 + 2]];
    const perPixel = Math.max(depth(x, y, z), 1e-3) * getLevelSpread(x, y, z) * view.depthScale;
    const l = getSpacingHalvings(spacing, perPixel, PagedCoarsePixels, getLodLevelsBase(undefined), levels.length);
    spheres += l === 0 ? leaves.count : levels[l - 1].list.count;
  }
  return spheres;
}

/** the sheet's side (rows of 253: every stride-th site not a column of the lattice), the blobs' rows */
const SheetSide = 253;
const BlobRows = 6;

const Sheet: Scene = {
  name: 'sheet',
  // one copy of a sheet of 253² sites and 6² copies of a compact blob of 16³ sites beside it, 100 Å apart
  list: async () => {
    const blobs = grid(BlobRows, 100, Vec3.create(560, -250, 0));
    const coordinates = new Float32Array(3 + blobs.length);
    coordinates.set(blobs, 3);
    const targets = new Int32Array(1 + BlobRows * BlobRows).fill(1);
    targets[0] = 0;
    return createList(coordinates, targets, [lattice(SheetSide, SheetSide, 1), lattice(16, 16, 16)]);
  },
  slots: true,
  structure: {},
  center: Vec3.create(500, 0, 0),
  distance: (i) => 260 * 1.4 ** i,
  frames: 10,
  views: [260, 800, 2400],
};

const Surface: Scene = {
  name: 'surface',
  // 6² copies of crambin as a Gaussian surface with levels (on the CPU: a mesh of its levels), 40 Å apart
  list: async (plugin) => {
    const data = await plugin.builders.data.rawData({ data: readExample('1crn.cif').toString(), label: '1crn' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = (await plugin.builders.structure.createStructure(model)).cell!.obj!.data;
    return createList(grid(6, 40), new Int32Array(36), [{ kind: 'structure', structure }]);
  },
  slots: false,
  structure: { type: 'gaussian-surface', tryUseGpu: false },
  center: Vec3.create(100, 100, 0),
  distance: (i) => 30 * 1.3 ** i,
  frames: 14,
  views: [30, 120, 480],
};

/** crambin as an assembly of `n` by `n` copies `spacing` apart on the plane z = 0 (its operators the copies) */
function crambinAssembly(n: number, spacing: number) {
  const cif = readExample('1crn.cif').toString();
  const start = cif.indexOf('_pdbx_struct_assembly_gen.assembly_id');
  const end = cif.indexOf('#', cif.indexOf('_pdbx_struct_oper_list.vector[3]'));
  const ids = Array.from({ length: n * n }, (_, i) => i + 1);
  const opers = ids.map((id, i) => {
    const [x, y] = [(i % n) * spacing, Math.floor(i / n) * spacing];
    return `${id} 'general operation' ${id} ? 1 0 0 ${x} 0 1 0 ${y} 0 0 1 0`;
  });
  const loops = [
    '_pdbx_struct_assembly_gen.assembly_id 1',
    `_pdbx_struct_assembly_gen.oper_expression '(1-${n * n})'`,
    '_pdbx_struct_assembly_gen.asym_id_list A',
    '#',
    'loop_',
    ...['id', 'type', 'name', 'symmetry_operation'].map((c) => `_pdbx_struct_oper_list.${c}`),
    ...[1, 2, 3].flatMap((r) => [
      ...[1, 2, 3].map((c) => `_pdbx_struct_oper_list.matrix[${r}][${c}]`),
      `_pdbx_struct_oper_list.vector[${r}]`,
    ]),
    ...opers,
    '',
  ];
  return cif.slice(0, start) + loops.join('\n') + cif.slice(end);
}

const Assembly: Scene = {
  name: 'assembly',
  // a structure of 12² copies of crambin 40 Å apart (an assembly: units of one group, instances), its cartoon and
  // Gaussian surface with levels at the meshes' default tolerance (on the CPU; the surface's grids 1 to 8 Å)
  setup: async (plugin) => {
    const data = await plugin.builders.data.rawData({ data: crambinAssembly(12, 40), label: 'assembly' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model, {
      name: 'assembly',
      params: { id: '1' },
    });
    const reprs = [
      await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'cartoon',
        typeParams: { lodTolerance: MeshLodTolerance },
      }),
      await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'gaussian-surface',
        typeParams: { lodTolerance: MeshLodTolerance, tryUseGpu: false, quality: 'custom', resolution: 1 },
      }),
    ];
    return {
      ref: data.ref,
      objects: () => reprs.flatMap((r) => r.data!.repr.renderObjects as GraphicsRenderObject[]),
    };
  },
  list: async () => createList(new Float32Array(0), new Int32Array(0), []),
  slots: false,
  structure: {},
  center: Vec3.create(220, 220, 0),
  distance: (i) => 30 * 1.3 ** i,
  frames: 16,
  views: [30, 150, 600],
};

/** a plugin on WebGPU with `scene` drawn as targets with levels at the default pixel size and tolerance */
async function withScene(
  scene: Scene,
  run: (canvas: Canvas, objects: () => GraphicsRenderObject[], list: ParticleList) => Promise<void>,
) {
  const spec = DefaultPluginSpec();
  const plugin = await createWebGPUPlugin(
    { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
    { width: Size, height: Size },
  );
  if (typeof ImageData === 'undefined') {
    vi.stubGlobal(
      'ImageData',
      class {
        constructor(
          readonly data: Uint8ClampedArray,
          readonly width: number,
          readonly height: number,
        ) {}
      },
    );
  }
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({
      camera: { ...canvas.props.camera, mode: 'perspective' },
      cameraFog: { name: 'off', params: {} },
      multiSample: { mode: 'off' } as never,
      postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
      marking: { enabled: false } as never,
    });
    const list = await scene.list(plugin);
    if (scene.setup) {
      const { ref, objects } = await scene.setup(plugin);
      await drawSettled(canvas);
      await run(canvas, objects, list);
      expect((canvas.graphics as WebGPUContext).takeErrors?.() ?? []).toEqual([]);
      await plugin.build().delete(ref).commit();
      return;
    }
    const data = await plugin.build().toRoot().apply(ListOf, { list }).commit();
    let parent: { ref: string } = data;
    if (scene.slots) {
      const tiles = await plugin.build().to(data.ref).apply(ParticleTileSetFromList, { cells: 2 }).commit();
      parent = await plugin
        .build()
        .to(tiles.ref)
        .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids: '0-7' } }, frame: 0, slots: true })
        .commit();
    }
    const structure = {
      ...PD.getDefaultValues(ParticleTargetRepresentationParams).structure,
      siteColor: { name: 'off', params: {} },
      ...scene.structure,
    };
    const repr = await plugin
      .build()
      .to(parent.ref)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { structure } },
        colorTheme: { name: 'particle-entity', params: {} },
      } as never)
      .commit();
    await drawSettled(canvas);
    await run(canvas, () => repr.data!.repr.renderObjects as GraphicsRenderObject[], list);
    expect((canvas.graphics as WebGPUContext).takeErrors?.() ?? []).toEqual([]);
    await plugin.build().delete(data.ref).commit();
  } finally {
    plugin.dispose();
  }
}

const Range: number[] = [];

/** the level of `levels` an instance at view depth `d` is drawn at (`LodView.getRange`), -1 none */
function levelAt(levels: LodLevelsValue, d: number, view: LodView) {
  for (let j = 0; j < levels.length; ++j) {
    const [min, max] = LodView.getRange(levels, j, view, Range);
    if (d >= min && d < max) return j;
  }
  return -1;
}

/**
 * The primitives the view draws by kind, by the culls' rule at each instance (a model, not a read-back; the frustum
 * not tested): a copy by its centre's depth spread by its placement, or of levels of ranges by its bounds' nearest
 * point; spheres a level's items, triangles a level's indices
 */
function countPrimitives(canvas: Canvas, objects: GraphicsRenderObject[], list: ParticleList) {
  const view = LodView.set(LodView(), canvas.camera.projection, Size, false);
  const v = canvas.camera.view;
  const depth = (x: number, y: number, z: number) => -(v[2] * x + v[6] * y + v[10] * z + v[14]);
  const counts = { spheres: countTemplateCopies(list, depth, view), triangles: 0 };
  const add = (type: string, levels: LodLevelsValue, j: number, drawCount: number) => {
    if (j < 0) return;
    const count = levels[j][2] === LodWholeCount ? drawCount : levels[j][2];
    if (type === 'spheres') counts.spheres += count / 6;
    else counts.triangles += count / 3;
  };
  for (const o of objects) {
    const merged = isMergedRenderObject(o) ? (o as MergedGraphicsRenderObject) : undefined;
    if (merged?.merged.source?.paged) {
      // a page store's: a member a target, its copies the list's particles of that target
      for (const r of merged.merged.records) {
        const levels = r.lodLevels?.ref.value as LodLevelsValue | undefined;
        if (!levels?.length) continue;
        const items = Math.round(levels[0][2] / 6) * levels[0][4];
        for (let i = 0; i < list.count; ++i) {
          const target = list.targetMapping!.get(list.targets[i])!;
          if (target.kind !== 'sites' || target.sites.count !== items) continue;
          const [x, y, z] = [list.coordinates[i * 3], list.coordinates[i * 3 + 1], list.coordinates[i * 3 + 2]];
          add(o.type, levels, levelAt(levels, depth(x, y, z) * getLevelSpread(x, y, z), view), 0);
        }
      }
      continue;
    }
    // an object's instances: by their transforms where the CPU has them (a structure's units), else the list's copies
    // in order (their transforms on the GPU alone), each placing its target's centre at its coordinates
    for (const m of merged ? getMergedMembers(merged) : [o]) {
      const values = m.values as unknown as {
        lodLevels?: { ref: { value: LodLevelsValue } };
        instanceCount: { ref: { value: number } };
        drawCount: { ref: { value: number } };
        aTransform?: { ref: { value: Float32Array } };
        invariantBoundingSphere: { ref: { value: { center: Vec3; radius: number } } };
      };
      const levels = values.lodLevels?.ref.value;
      const { center, radius } = values.invariantBoundingSphere.ref.value;
      const drawCount = values.drawCount.ref.value;
      const transforms = values.aTransform?.ref.value;
      const instances = values.instanceCount.ref.value;
      const byTransform = !!transforms && transforms.length >= instances * 16;
      for (let k = 0, kl = byTransform ? instances : Math.min(instances, list.count); k < kl; ++k) {
        if (!levels?.length) {
          add(m.type, [[0, Infinity, LodWholeCount, 1, 1]] as LodLevelsValue, 0, drawCount);
          continue;
        }
        const [x, y, z] = byTransform
          ? Vec3.transformMat4(Vec3(), center, transforms!.subarray(k * 16, k * 16 + 16) as unknown as Mat4)
          : [list.coordinates[k * 3], list.coordinates[k * 3 + 1], list.coordinates[k * 3 + 2]];
        // levels of ranges by the nearest point, of items by the centre, either spread by the instance's placement
        const t = byTransform ? transforms!.subarray(k * 16 + 12, k * 16 + 15) : [x, y, z];
        const d =
          (levels.ranges ? Math.max(depth(x, y, z) - radius, 0) : depth(x, y, z)) * getLevelSpread(t[0], t[1], t[2]);
        add(m.type, levels, levelAt(levels, d, view), drawCount);
      }
    }
  }
  return counts;
}

/** The figures of `scene` along its path and at its views, and its images into `Out` */
/**
 * The scene's figures along its path: `timed`, the frame time at its views alone (the wall clock: the heavy lane's);
 * else the primitives and the popping along it, the images at its views (no clock read)
 */
async function measure(scene: Scene, timed: boolean) {
  const figures: Record<string, unknown> = {};
  if (Out) mkdirSync(Out, { recursive: true });
  await withScene(scene, async (canvas, objects, list) => {
    const graphics = canvas.graphics as WebGPUContext;
    const setView = (distance: number) => canvas.camera.setState(canvas.camera.getFocus(scene.center, distance), 0);
    if (timed) {
      figures.frameMs = await measureFrames(canvas, graphics, scene, setView);
      return;
    }

    // the primitives by kind at each view of the path, settled
    const spheres: number[] = [];
    const triangles: number[] = [];
    for (let i = 0; i < scene.frames; ++i) {
      setView(scene.distance(i));
      // (by the levels, not by a picture: a frame that has them)
      await canvas.whenLevelsMade();
      await drawSettled(canvas, 1);
      const c = countPrimitives(canvas, objects(), list);
      spheres.push(c.spheres);
      triangles.push(c.triangles);
    }
    figures.spheres = { sum: spheres.reduce((a, b) => a + b, 0), path: spheres };
    figures.triangles = { sum: triangles.reduce((a, b) => a + b, 0), path: triangles };

    // the popping metric along the path
    const change = await getLevelChange(canvas, (i) => setView(scene.distance(i)), scene.frames);
    figures.popping = {
      sum: +change.levels.reduce((s, c) => s + c.mean, 0).toFixed(3),
      max: +Math.max(...change.levels.map((c) => c.mean)).toFixed(3),
      floor: +Math.max(...change.floors.map((c) => c.mean)).toFixed(3),
      path: change.levels.map((c) => +c.mean.toFixed(3)),
    };

    // the images at the views, with and without the levels' tint
    if (Out) {
      for (const [k, distance] of scene.views.entries()) {
        setView(distance);
        for (const debugLevels of [false, true]) {
          canvas.setProps({ renderer: { ...canvas.props.renderer, debugLevels } });
          await drawSettled(canvas, 8);
          const { data } = await graphics.readDrawingBuffer();
          const name = `${scene.name}-${['near', 'mid', 'whole'][k]}${debugLevels ? '-levels' : ''}.png`;
          writeFileSync(join(Out, name), png(data, Size, Size));
        }
        canvas.setProps({ renderer: { ...canvas.props.renderer, debugLevels: false } });
      }
    }
  });
  if (Out)
    writeFileSync(join(Out, `${scene.name}${timed ? '-frames' : ''}.json`), JSON.stringify(figures, undefined, 2));
  return figures as {
    spheres: { sum: number };
    triangles: { sum: number };
    popping: { sum: number; max: number; floor: number };
    frameMs: number[];
  };
}

/** The frame time at the scene's views: the wall clock of a frame drawn and done, the median of 15 (ms) */
async function measureFrames(
  canvas: Canvas,
  graphics: WebGPUContext,
  scene: Scene,
  setView: (distance: number) => void,
) {
  const frameMs: number[] = [];
  for (const distance of scene.views) {
    setView(distance);
    await drawSettled(canvas);
    const times: number[] = [];
    let time = now();
    for (let i = 0; i < 15; ++i) {
      const t = performance.now();
      canvas.requestDraw();
      canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
      await graphics.waitForGpuCommandsComplete();
      times.push(performance.now() - t);
    }
    times.sort((a, b) => a - b);
    frameMs.push(+times[7].toFixed(2));
  }
  return frameMs;
}

/**
 * What the levels drew before they were on one ladder (measured by this case at its parent): the popping metric's sum
 * along the path (its luma's mean change, % a frame, summed), the primitives by kind summed over the path's views, the
 * median frame time at the near, mid and whole views (ms; Dawn on a software Vulkan, a frame of a millisecond or so:
 * twice that or 2 ms more allowed)
 */
const Before = {
  // strides by 7 (the default; by 10 before: 50968 spheres, 37.263 popping): about 10 % more spheres, as much popping
  field: { popping: 37.744, spheres: 56117, triangles: 0, frameMs: [0.55, 0.51, 0.43] },
  // strides by 7 (by 10 before: 52746 spheres, 6.728 popping)
  sheet: { popping: 0.01, spheres: 82460, triangles: 0, frameMs: [2.86, 2.29, 2.21] },
  // each copy's level at its own distance times its factor (`LevelSpread`; without it 112032 triangles, 15.917 popping):
  // half the popping, more triangles for this few copies (the assembly's, 144 of them, fewer). Its copies' distances from
  // their target's boundary sphere, one center for every kind (from the surface's own: 7.25 popping)
  surface: { popping: 7.32, spheres: 0, triangles: 165040, frameMs: [0.56, 0.52, 0.79] },
  // strides by 7 (by 10 before: 88530 spheres, 85.259 popping): half the popping for 11 % more spheres
  'field-2.7': { popping: 42.559, spheres: 97887, triangles: 0, frameMs: [2.8, 2.34, 1.53] },
  // strides by 7 (by 10 before: 42.829 popping); its copies' levels at their own distance (on the ladder before:
  // 1136128 spheres, 11.51 popping: two halvings a switch where a band held them)
  templates: { popping: 14.01, spheres: 792512, triangles: 0, frameMs: [2.32, 2.2, 2.06] },
  assembly: { popping: 16.847, spheres: 0, triangles: 4701312, frameMs: [1.52, 0.7, 0.44] },
};

describe.skipIf(!WebGPU.module)('the levels of detail along a camera path on WebGPU, at the default pixel size', () => {
  for (const scene of [Field, Field27, Sheet, Templates, Surface, Assembly]) {
    // medium (this file's tag): the popping and the primitives, no clock read; heavy (`itWithin`'s bounded run, the
    // best of its tries): the frame time at the views, no slower than before's
    itWithin(
      `pops, draws and takes no more than before on the ${scene.name}'s path`,
      async (within) => {
        const before = Before[scene.name as keyof typeof Before];
        const timed = isBounded(within);
        const f = await measure(scene, timed);
        if (timed) {
          for (let k = 0; k < 3; ++k) {
            expect(f.frameMs[k]).toBeLessThanOrEqual(Math.max(2 * before.frameMs[k], before.frameMs[k] + 2));
          }
          return;
        }
        // the popping metric within its floor's noise of before's
        expect(f.popping.sum).toBeLessThanOrEqual(before.popping + scene.frames * f.popping.floor + 0.01);
        expect(f.spheres.sum).toBeLessThanOrEqual(before.spheres);
        expect(f.triangles.sum).toBeLessThanOrEqual(before.triangles);
      },
      600_000,
    );
  }
});
