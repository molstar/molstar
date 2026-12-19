/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { Mat4, Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { Asset } from '@molstar/core/util/assets';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { getMergedMembers, type GraphicsRenderObject, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { BlobSurfaceTargetLevelGrids } from '@molstar/graphics/repr/particles/representation/target/blob-surface';
import {
  GaussianSurfaceTargetGpuAutoGrid,
  GaussianSurfaceTargetGpuLevelGrids,
  GaussianSurfaceTargetLevelGrids,
} from '@molstar/graphics/repr/particles/representation/target/gaussian-surface';
import { MolecularSurfaceTargetLevelGrids } from '@molstar/graphics/repr/particles/representation/target/molecular-surface';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlePackProvider } from '@molstar/engine/state/formats/particles/pack';
import { writeParticlePack } from '@molstar/model/formats/particles/pack';
import { Particle, type ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { createStructureSiteTrace } from '@molstar/model/formats/particles/site-trace';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { RelionStarParticlesProvider } from '@molstar/engine/state/formats/particles/star';
import { ParticleListWithTargets } from '@molstar/engine/state/transforms/particles/ops';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { defaultImagePassParams } from '@molstar/engine-headless/screenshot';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const readExample = (name: string) => readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url));

const Size = 128;
// small blobs: crambin still a surface at the coarsest grid
const Blob = { quality: 'custom', resolution: 1, blobSize: 8 };
// a level from where it is off by half a pixel: the levels spread over the list's own size at the image's
const Tolerance = 0.5;
/**
 * The particles of a test whose views are by the list's own size (its radius, a copy in it) and that holds on a part of
 * the list as on the whole: every frame draws every copy, and CI's software renderer took a minute or two a test with
 * the 300 (a mesh made on the CPU at each). The tests that count the copies of a level, or the levels a view inside a
 * copy makes, keep the whole list: on CI a view made the coarsest level alone on the part.
 */
const Part = 60;
/** how far a copy of a target's sites is off the one before (Å): `createPack` */
const CopyStep = 12;

/**
 * 300 particles with crambin as their target, drawn as blob surfaces of `structure` (the target params); the list's
 * first `particles` alone where a test is about a target, not the copies: every frame draws every copy (a tube of 48
 * chains at 300 particles is seconds a frame on a software renderer, as CI's)
 */
async function createScene(particles?: number) {
  const spec = DefaultPluginSpec();
  const plugin = await createWebGPUPlugin(
    { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
    { width: Size, height: Size },
  );
  const errors: string[] = [];
  await plugin.init();
  const canvas = plugin.canvas3d!;
  const device = (canvas.graphics as unknown as { device?: GPUDevice }).device;
  device?.addEventListener('uncapturederror', (e) => errors.push((e as GPUUncapturedErrorEvent).error.message));
  // by distance (orthographic: one level for all, by the zoom)
  canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
  const rows = readExample('particles/relion-subtomo.star').toString().split('\n');
  // the particles' rows: the first of nine columns on
  const first = rows.findIndex((row) => row.split('\t').length === 9);
  const star = await plugin.builders.data.rawData({
    data: particles === undefined ? rows.join('\n') : `${rows.slice(0, first + particles).join('\n')}\n`,
    label: 'star',
  });
  const { list } = await RelionStarParticlesProvider.parse(plugin, star);
  if (particles !== undefined) expect(list.cell!.obj!.data.count).toBe(particles);
  const targetId = list.cell!.obj!.data.targetInfo.keys().next().value!;
  const file = Asset.File(new File([readExample('1crn.cif')], '1crn.cif'));
  const withTargets = await plugin
    .build()
    .to(list)
    .apply(ParticleListWithTargets, {
      ...PD.getDefaultValues(ParticleListWithTargets.definition.params!(undefined, plugin)),
      targets: [{ targetId, source: { name: 'file', params: { file, format: 'auto' } } }],
    } as never)
    .commit();

  /** the list drawn: the particles with the structure as their target, or `usePack`'s */
  let source: { ref: string } = withTargets;
  /**
   * from here on the list as a pack read back, its target the structure's sites (their atoms, 1.7 Å each) with their
   * polymers' trace (`ParticleSites.trace`)
   */
  const usePack = async () => {
    const packed = await createPack();
    source = packed.list;
    return packed.count;
  };
  /**
   * the list as a pack read back, its target the structure's sites with their trace. `copies`: the sites `of` times
   * over, a copy `CopyStep` off the one before on a grid, and the trace of the copies `from` up to `to` (a trace longer
   * than a tube's one draw covers; the sites the same whatever the trace's copies: its points held alike)
   */
  const createPack = async (copies?: { from: number; to: number; of: number }, tiles?: number) => {
    const { from, to, of } = copies ?? { from: 0, to: 1, of: 1 };
    const data = withTargets.cell!.obj!.data as ParticleList;
    const target = data.targetMapping!.get(targetId)!;
    if (target.kind !== 'structure') throw new Error('a structure target expected');
    const { structure } = target;
    const n = structure.elementCount;
    const positions = new Float32Array(n * of * 3);
    const p = Vec3();
    let g = 0;
    for (const unit of structure.units) {
      for (let i = 0; i < unit.elements.length; ++i, ++g) {
        unit.conformation.position(unit.elements[i], p);
        Vec3.toArray(p, positions, g * 3);
      }
    }
    const step = (k: number, d: number) => (d === 0 ? k % 7 : d === 1 ? Math.floor(k / 7) : 0) * CopyStep;
    for (let k = 1; k < of; ++k) {
      for (let i = 0; i < n * 3; ++i) positions[k * n * 3 + i] = positions[i] + step(k, i % 3);
    }
    const one = await createStructureSiteTrace(SyncRuntimeContext, structure);
    const tile = <A extends Float32Array | Uint8Array>(a: A) => {
      const out = new (a.constructor as new (n: number) => A)(a.length * (to - from));
      for (let k = 0; k < to - from; ++k) out.set(a, k * a.length);
      return out;
    };
    const tracePositions = tile(one.positions);
    for (let k = from; k < to; ++k) {
      for (let i = 0; i < one.count * 3; ++i) tracePositions[(k - from) * one.count * 3 + i] += step(k, i % 3);
    }
    const trace = {
      count: one.count * (to - from),
      positions: tracePositions,
      directions: tile(one.directions),
      kinds: tile(one.kinds),
      caps: tile(one.caps),
      before: tile(one.before),
      after: tile(one.after),
    };
    const sites = { count: n * of, positions, radii: new Float32Array(n * of).fill(1.7), trace };
    const center = Vec3.clone(ParticleTarget.getCenter(target)!);
    const bytes = writeParticlePack(
      {
        ...data,
        targetMapping: new Map<number, ParticleTarget>([[targetId, { kind: 'sites', sites, center }]]),
      },
      tiles ? { tiles } : undefined,
    );
    const raw = await plugin.builders.data.rawData({ data: bytes, label: 'pack' });
    return { list: (await ParticlePackProvider.parse(plugin, raw)).list, count: trace.count };
  };

  let time = now();
  const ticks = async () => {
    for (let k = 0; k < 6; ++k) {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      await new Promise((resolve) => setTimeout(resolve, 2));
    }
  };
  // The image pass' samples (16 by default, the scene drawn once each): all of them for the image a test reads, one
  // for a frame drawn for what it makes alone. Every frame draws every copy, which a software renderer (CI's) does in
  // tenths of a second: with every frame at 16 samples a test took minutes there.
  const multiSample = defaultImagePassParams().multiSample!;
  const raw = (samples: boolean) => {
    plugin.renderer.imagePass.setProps({ multiSample: { ...multiSample, mode: samples ? 'on' : 'off' } });
    return plugin.getImageRaw({ width: Size, height: Size });
  };
  /** the view drawn by the canvas and the image pass, until what they make of it is made: no image read */
  const settle = async () => {
    await ticks();
    await raw(false);
    await raw(false);
  };
  const image = async () => {
    await ticks();
    await raw(false);
    return Array.from((await raw(true)).data);
  };
  /**
   * A view just set, drawn once and left for a while: a view that moved is told for its copies' levels once a while at
   * most, and again by a timer (`WantsByInstanceMs`, the list's `retellSoon`: real time, a quarter of a second
   * together), which the frames after it, a few ms each at one sample, would be through before
   */
  const arrive = async () => {
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    await canvas.graphics.resources.pending.whenReady();
    await new Promise((resolve) => setTimeout(resolve, 300));
  };
  let center: Vec3 | undefined;
  let radius = 0;
  /** the view from inside the copy at a particle: the near plane through it */
  const inside = (particle: number) => {
    setInside(particle);
    return image();
  };
  const setInside = (particle: number) => {
    const at = GridPositions.get(list.cell!.obj!.data.coordinates, particle, Vec3()) as Vec3;
    canvas.camera.setState({
      target: at,
      position: Vec3.add(Vec3(), at, Vec3.create(0, 0, 12)),
      up: Vec3.create(0, 1, 0),
      radius: 6,
      radiusMax: 6,
    });
  };
  /**
   * the targets drawn with `structure`: their meshes' levels, and the images from `distances` (of the list's radius),
   * or from inside the copies at `particles` in turn where no distance is given
   */
  const draw = async (
    structure: object,
    distances: number[],
    params: object = {},
    particles = [0],
    type = 'blob-surface',
    /** how often a view is drawn: what is made as it draws settled */
    rounds = 1,
    /** the time waited before each view after the first (ms) */
    pause = 0,
    /** a copy the view jumps inside after the views: the one frame drawn then (`first`), and one once settled */
    jump?: number,
    /** before the view of each distance is set: with the representation and the view's index */
    onView?: (
      representation: {
        setLevelsHeld(held: boolean): void;
        renderObjects: readonly unknown[];
        createOrUpdate(props: object): { run(): Promise<void> };
      },
      index: number,
    ) => void | Promise<void>,
  ) => {
    // from the first view on, once the list's bounds are known: no frame from the camera's reset (what is made as a
    // view draws made for that one too)
    if (center && distances.length > 0) {
      canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
      canvas.camera.setState({
        target: center,
        position: Vec3.add(Vec3(), center, Vec3.create(0, 0, radius * distances[0])),
        up: Vec3.create(0, 1, 0),
      });
    }
    const repr = await plugin
      .build()
      .to(source)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { ...params, structure: { type, ...Blob, ...structure } } },
        sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
      } as never)
      .commit();
    await settle();
    if (!center) {
      center = Vec3.clone(canvas.boundingSphere.center);
      radius = canvas.boundingSphere.radius;
    }
    const meshes = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[])
      .flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o) : [o]))
      .filter((o) => o.type === 'mesh');
    const types = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).map((o) => o.type);
    /** the kinds drawn: a merged object's members' */
    const kinds = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[])
      .flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o) : [o]))
      .map((o) => o.type);
    const levels = meshes.map(
      (o) => (o.values as { lodLevels: { ref: { value: LodLevelsValue } } }).lodLevels.ref.value,
    );
    const images: number[][] = [];
    if (distances.length === 0) {
      for (const particle of particles) {
        setInside(particle);
        if (rounds > 1) await arrive();
        for (let k = 1; k < rounds; ++k) await settle();
        images.push(await image());
      }
    }
    for (let i = 0; i < distances.length; ++i) {
      const d = distances[i];
      await onView?.(repr.cell!.obj!.data.repr as never, i);
      if (pause > 0 && d !== distances[0]) await new Promise((resolve) => setTimeout(resolve, pause));
      canvas.camera.setState({
        target: center,
        position: Vec3.add(Vec3(), center, Vec3.create(0, 0, radius * d)),
        up: Vec3.create(0, 1, 0),
      });
      if (rounds > 1) await arrive();
      for (let k = 1; k < rounds; ++k) await settle();
      images.push(await image());
    }
    let first: number[] | undefined;
    let settled: number[] | undefined;
    if (jump !== undefined) {
      const passes = plugin.renderer.canvas3dContext!.passes;
      const frame = async () => {
        canvas.commit(true);
        canvas.requestDraw();
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
      };
      // from outside it: not cut by the near plane (a cut copy is drawn at one level whatever its visuals hold)
      const at = GridPositions.get(list.cell!.obj!.data.coordinates, jump, Vec3()) as Vec3;
      const d = 60;
      canvas.camera.setState({
        target: at,
        position: Vec3.add(Vec3(), at, Vec3.create(0, 0, d)),
        up: Vec3.create(0, 1, 0),
        radius: d / 2,
        radiusMax: d / 2,
      });
      first = await frame();
      for (let k = 0; k < 4; ++k) await settle();
      settled = await frame();
    }
    // the objects drawn at the end: of a kind, as many
    const objects = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).map((o) => o.type);
    /** the instances of each object drawn at the end */
    const counts = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).map(
      (o) => (o.values as { instanceCount: { ref: { value: number } } }).instanceCount.ref.value,
    );
    await plugin.build().delete(repr.ref).commit();
    return { levels, images, types, objects, kinds, counts, first, settled };
  };
  /**
   * the canvas' own frames (its draw lists `drawLists`), one a view: from inside the copies at `particles` in turn, the
   * targets drawn with `structure`
   */
  const frames = async (structure: object, params: object, drawLists: boolean, particles: number[]) => {
    canvas.setProps({
      multiSample: { ...canvas.props.multiSample, mode: 'off' },
      renderer: { ...canvas.props.renderer, drawLists },
    });
    const repr = await plugin
      .build()
      .to(withTargets)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { ...params, structure: { type: 'blob-surface', ...Blob, ...structure } } },
        sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
      } as never)
      .commit();
    const passes = plugin.renderer.canvas3dContext!.passes;
    const frame = async () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
    };
    // settled at the first view (compiled, culled, recorded, replayed), then a frame a view
    setInside(particles[0]);
    for (let k = 0; k < 8; ++k) await frame();
    const images: number[][] = [];
    for (const particle of particles) {
      setInside(particle);
      images.push(await frame());
    }
    const { replayed } = canvas.graphics.stats.drawLists;
    await plugin.build().delete(repr.ref).commit();
    return { images, replayed };
  };
  /** the pixels of an image that are not of the color most are of (the background's) */
  const filled = (image: number[]) => {
    const counts = new Map<number, number>();
    for (let k = 0; k < image.length; k += 4) {
      const c = (image[k] << 16) | (image[k + 1] << 8) | image[k + 2];
      counts.set(c, (counts.get(c) ?? 0) + 1);
    }
    return image.length / 4 - Math.max(...counts.values());
  };
  /**
   * The targets drawn as `type` with `structure`, seen from outside the copy at `particle`, then with `change` of the
   * structure's params: the pixels filled before, by each of the canvas' frames while the update runs, and after
   */
  const updating = async (type: string, structure: object, change: object, particle: number) => {
    const typeParams = (s: object) => ({ name: 'target', params: { structure: { type, ...Blob, ...s } } });
    const sizeTheme = { name: 'particle-size', params: { scale: 1, defaultSize: 50 } };
    const repr = await plugin
      .build()
      .to(source)
      .apply(ParticlesRepresentation3D, { type: typeParams(structure), sizeTheme } as never)
      .commit();
    await settle();
    const at = GridPositions.get(list.cell!.obj!.data.coordinates, particle, Vec3()) as Vec3;
    canvas.camera.setState({
      target: at,
      position: Vec3.add(Vec3(), at, Vec3.create(0, 0, 60)),
      up: Vec3.create(0, 1, 0),
      radius: 30,
      radiusMax: 30,
    });
    for (let k = 0; k < 4; ++k) await settle();
    const passes = plugin.renderer.canvas3dContext!.passes;
    const frame = async () => {
      // what is compiled for a frame: one waiting for it draws nothing, the canvas showing the one before
      await canvas.graphics.resources.pending.whenReady();
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      return filled(Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size)));
    };
    const before = await frame();
    let done = false;
    const update = plugin
      .build()
      .to(repr.ref)
      .update({ type: typeParams({ ...structure, ...change }), sizeTheme } as never)
      .commit()
      .then(() => {
        done = true;
      });
    const during: number[] = [];
    for (let k = 0; k < 400 && !done; ++k) during.push(await frame());
    await update;
    for (let k = 0; k < 4; ++k) await settle();
    const after = await frame();
    await plugin.build().delete(repr.ref).commit();
    return { before, during, after };
  };
  /**
   * The targets drawn as `type` with `structure`, the copy at `particle` seen from outside: the picks over a grid of
   * its pixels (their group, the copy picked and where)
   */
  const picking = async (type: string, structure: object, particle: number) => {
    const repr = await plugin
      .build()
      .to(source)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { structure: { type, ...Blob, lodTolerance: 0, ...structure } } },
        sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
      } as never)
      .commit();
    await settle();
    const at = GridPositions.get(list.cell!.obj!.data.coordinates, particle, Vec3()) as Vec3;
    canvas.camera.setState({
      target: at,
      position: Vec3.add(Vec3(), at, Vec3.create(0, 0, 60)),
      up: Vec3.create(0, 1, 0),
      radius: 30,
      radiusMax: 30,
    });
    for (let k = 0; k < 4; ++k) await settle();
    const picks: { group: number; loci: unknown; position: Vec3 }[] = [];
    const data = repr.cell!.obj!.data.repr as { getLoci(id: unknown): unknown };
    for (let y = 4; y < Size; y += 8) {
      for (let x = 4; x < Size; x += 8) {
        const point = Vec2.create(x, y);
        let hit = canvas.identify(point);
        // a pick read back: tens of ms on a software renderer
        for (let i = 0; i < 500 && hit === 'pending'; ++i) {
          await new Promise((resolve) => setTimeout(resolve, 10));
          hit = canvas.identify(point);
        }
        if (!hit || hit === 'pending') continue;
        picks.push({ group: hit.id.groupId, loci: data.getLoci(hit.id), position: Vec3.clone(hit.position) });
      }
    }
    await plugin.build().delete(repr.ref).commit();
    return picks;
  };
  const firstTarget = (withTargets.cell!.obj!.data as ParticleList).targetMapping!.get(targetId)!;
  if (firstTarget.kind !== 'structure') throw new Error('a structure target expected');
  const { structure } = firstTarget;
  return { plugin, errors, draw, frames, usePack, createPack, image, list, filled, updating, picking, structure };
}

const differing = (a: number[], b: number[]) => {
  let n = 0;
  for (let i = 0; i < a.length; i += 4) {
    if (Math.abs(a[i] - b[i]) > 12 || Math.abs(a[i + 1] - b[i + 1]) > 12 || Math.abs(a[i + 2] - b[i + 2]) > 12) n += 1;
  }
  return n;
};
const covered = (a: number[]) => {
  let n = 0;
  for (let i = 0; i < a.length; i += 4) if (a[i] !== a[0] || a[i + 1] !== a[1] || a[i + 2] !== a[2]) n += 1;
  return n;
};

const grids = BlobSurfaceTargetLevelGrids;
// crambin's coarsest level: the grid after it leaves too little of it, and is the one before's
const Coarsest = 10;

describe.skipIf(!WebGPU.module)("a particle target's blob surface with levels of detail on WebGPU", () => {
  it(
    'draws a Gaussian surface target made on the GPU as the one made on the CPU',
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw } = await createScene(Part);
      try {
        const views = [2.5, 0.25];
        const structure = { quality: 'custom', resolution: 1, lodTolerance: 0 };
        for (const gpuCulling of [false, true]) {
          plugin.canvas3d!.setProps({ renderer: { ...plugin.canvas3d!.props.renderer, gpuCulling } } as never);
          const cpu = await draw({ ...structure, tryUseGpu: false }, views, {}, [0], 'gaussian-surface');
          const gpu = await draw({ ...structure, tryUseGpu: true }, views, {}, [0], 'gaussian-surface');
          expect(cpu.types).toEqual(['mesh']);
          // a surface in the vertex arena, at its copies
          expect(gpu.types).toEqual(['texture-mesh']);
          views.forEach((_, v) => {
            let drawn = 0;
            let differing = 0;
            for (let k = 0; k < cpu.images[v].length; ++k) {
              if (cpu.images[v][k] < 250) drawn++;
              if (Math.abs(cpu.images[v][k] - gpu.images[v][k]) > 16) differing++;
            }
            expect(drawn).toBeGreaterThan(500);
            // the same surface but for its edges (the density of the kernels, the vertices not shared)
            expect(differing).toBeLessThan(drawn * 0.05);
          });
        }
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );
  it(
    'makes the finer levels of a Gaussian surface target made on the GPU as a view comes near a copy',
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw } = await createScene();
      try {
        const gaussian = (structure: object, distances: number[], rounds = 1, pause = 0) =>
          draw(
            { tryUseGpu: true, quality: 'custom', resolution: 1, ...structure },
            distances,
            {},
            [0],
            'gaussian-surface',
            rounds,
            pause,
          );
        const far = 8;
        const near = 0.15;
        const grids = GaussianSurfaceTargetGpuLevelGrids;
        const coarse = (await gaussian({ lodTolerance: 0, resolution: grids[grids.length - 1] }, [far, near])).images;
        const fine = (await gaussian({ lodTolerance: 0 }, [far, near])).images;
        // far: the coarsest level alone, no finer one made
        const off = await gaussian({ lodTolerance: Tolerance }, [far], 4);
        expect(off.objects).toEqual(['texture-mesh']);
        expect(differing(off.images[0], coarse[0])).toBeLessThan(differing(fine[0], coarse[0]) / 4 + 20);
        // nearer: the levels of the nearest copy's distance on made (a surface each), the copies near at the finer
        // ones; far again as before
        const { images, objects } = await gaussian({ lodTolerance: Tolerance }, [far, near, far], 6);
        expect(objects.length).toBeGreaterThan(1);
        expect(objects.every((o) => o === 'texture-mesh')).toBe(true);
        expect(differing(images[1], coarse[1])).toBeGreaterThan(200);
        expect(differing(images[1], fine[1])).toBeLessThan(differing(coarse[1], fine[1]) / 2);
        expect(differing(images[2], images[0])).toBeLessThan(20);
        // over the memory to keep: the finer levels let go once no view drew them for a while, the image as before
        const kept = await gaussian({ lodTolerance: Tolerance, gaussianLodMemory: 0.001 }, [near, far], 6, 1300);
        expect(kept.objects).toEqual(['texture-mesh']);
        expect(differing(kept.images[1], images[0])).toBeLessThan(20);
        // at a copy: every level made, the copy as at the finest grid alone
        const at = await gaussian({ lodTolerance: Tolerance }, [], 6);
        const atFine = await gaussian({ lodTolerance: 0 }, []);
        const atCoarse = await gaussian({ lodTolerance: 0, resolution: grids[grids.length - 1] }, []);
        expect(at.objects).toEqual(grids.map(() => 'texture-mesh'));
        expect(differing(at.images[0], atFine.images[0])).toBeLessThan(
          differing(atCoarse.images[0], atFine.images[0]) / 4,
        );
        // with the quality by the targets' size: not to the finest grid
        const auto = await gaussian({ lodTolerance: Tolerance, quality: 'auto' }, [], 6);
        expect(auto.objects.length).toBe(grids.length - grids.indexOf(GaussianSurfaceTargetGpuAutoGrid));
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it(
    'makes a finer level with the clip of now, a clip object moved since the coarsest was made',
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw } = await createScene();
      try {
        // a plane far off the list (nothing cut), moved: the clip alone set on what is drawn then
        const clipAt = (x: number) => ({
          variant: 'pixel',
          objects: [
            {
              type: 'plane',
              invert: false,
              position: Vec3.create(x, 0, 0),
              rotation: { axis: Vec3.create(0, 0, 1), angle: 90 },
              scale: Vec3.create(1, 1, 1),
              transform: Mat4.identity(),
            },
          ],
        });
        const clips: number[][] = [];
        const { objects } = await draw(
          { tryUseGpu: true, quality: 'custom', resolution: 1, lodTolerance: Tolerance },
          [8, 0.15, 0.15],
          { clip: clipAt(-1e5) },
          [0],
          'gaussian-surface',
          6,
          0,
          undefined,
          async (representation, i) => {
            clips.push(
              representation.renderObjects.map(
                (o) =>
                  (o as { values: { clipObjects: { ref: { value: { position: number[] } } } } }).values.clipObjects.ref
                    .value.position[0],
              ),
            );
            if (i === 1) await representation.createOrUpdate({ clip: clipAt(-2e5) }).run();
          },
        );
        // far: the coarsest alone, of the clip it was made with; near: every level, the ones made since of the moved clip
        expect(clips[1]).toEqual([-1e5]);
        expect(clips[2].length).toBeGreaterThan(1);
        expect(objects.length).toBeGreaterThan(1);
        expect(clips[2]).toEqual(clips[2].map(() => -2e5));
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it(
    'makes no level while a host holds them, the coarser drawn; as the view wants them once released',
    {
      tags: ['medium'],
    },
    async () => {
      const { plugin, errors, draw, filled } = await createScene();
      try {
        const structure = { tryUseGpu: true, quality: 'custom', resolution: 1, lodTolerance: Tolerance };
        const grids = GaussianSurfaceTargetGpuLevelGrids;
        const far = 8;
        const near = 0.15;
        const coarse = await draw(
          { ...structure, lodTolerance: 0, resolution: grids[grids.length - 1] },
          [far, near],
          {},
          [0],
          'gaussian-surface',
        );
        const counts: number[] = [];
        const { images, objects } = await draw(
          structure,
          [far, near, near],
          {},
          [0],
          'gaussian-surface',
          6,
          0,
          undefined,
          (representation, index) => {
            counts.push(representation.renderObjects.length);
            if (index === 0) representation.setLevelsHeld(true);
            if (index === 2) representation.setLevelsHeld(false);
          },
        );
        // held, near the copies: no finer level made (the coarsest's object alone), drawn as at the coarsest grid
        expect(counts).toEqual([1, 1, 1]);
        expect(filled(images[1])).toBeGreaterThan(1000);
        expect(differing(images[1], coarse.images[1])).toBeLessThan(filled(images[1]) / 20);
        // released: the finer levels made, the image another
        expect(objects.length).toBeGreaterThan(1);
        expect(differing(images[2], images[1])).toBeGreaterThan(200);
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it('is one mesh of its levels, drawn', async () => {
    const { plugin, errors, draw } = await createScene();
    try {
      const { levels, images } = await draw({ lodTolerance: Tolerance }, [1]);
      expect(levels.length).toBe(1);
      expect(levels[0].length).toBe(grids.length + 1);
      expect(levels[0].ranges).toBe(true);
      expect(covered(images[0])).toBeGreaterThan(0);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('draws a Gaussian surface target at the level of its distance', { tags: ['medium'] }, async () => {
    const { plugin, errors, draw } = await createScene(Part);
    try {
      const gaussian = (structure: object, distances: number[]) =>
        draw({ tryUseGpu: false, ...structure }, distances, {}, [0], 'gaussian-surface');
      const far = 8;
      const near = 0.15;
      const { levels, images } = await gaussian({ lodTolerance: Tolerance }, [far, near]);
      expect(levels.length).toBe(1);
      expect(levels[0].length).toBe(GaussianSurfaceTargetLevelGrids.length + 1);
      const coarsest = GaussianSurfaceTargetLevelGrids[GaussianSurfaceTargetLevelGrids.length - 1];
      const coarse = (await gaussian({ lodTolerance: 0, resolution: coarsest }, [far, near])).images;
      const fine = (await gaussian({ lodTolerance: 0 }, [far, near])).images;
      // far off the coarsest grid's surface, near a finer one
      expect(differing(images[0], coarse[0])).toBeLessThan(differing(fine[0], coarse[0]) + 50);
      expect(differing(images[1], coarse[1])).toBeGreaterThan(200);
      expect(differing(images[1], fine[1])).toBeLessThan(differing(coarse[1], fine[1]));
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('draws a molecular surface target at the level of its distance', { tags: ['medium'] }, async () => {
    const { plugin, errors, draw } = await createScene(Part);
    try {
      const molecular = (structure: object, distances: number[]) =>
        draw(
          { quality: 'custom', resolution: 1, tryUseGpu: false, ...structure },
          distances,
          {},
          [0],
          'molecular-surface',
        );
      const far = 8;
      const near = 0.15;
      const { levels, images, objects } = await molecular({ lodTolerance: Tolerance }, [far, near]);
      // a mesh of its levels
      expect(objects.every((o) => o === 'mesh')).toBe(true);
      expect(levels.length).toBe(1);
      expect(levels[0].length).toBe(MolecularSurfaceTargetLevelGrids.length + 1);
      const fine = (await molecular({ lodTolerance: 0 }, [far, near])).images;
      const coarse = (await molecular({ lodTolerance: 0, resolution: 4 }, [far, near])).images;
      // a surface drawn; near the finest grid's, far a coarser one's
      expect(covered(fine[1])).toBeGreaterThan(Size * Size * 0.05);
      expect(differing(images[1], fine[1])).toBeLessThan(differing(coarse[1], fine[1]));
      expect(differing(images[0], fine[0])).toBeGreaterThan(0);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it(
    'draws a molecular surface target made on the GPU as the one made on the CPU, its finer levels as a view comes near',
    { tags: ['medium'] },
    async () => {
      type Scene = Awaited<ReturnType<typeof createScene>>;
      const surface =
        ({ draw }: Scene) =>
        (structure: object, distances: number[], rounds = 1) =>
          draw({ quality: 'custom', resolution: 1, ...structure }, distances, {}, [0], 'molecular-surface', rounds);
      // made two ways, on a part of the list: the CPU's mesh at every copy is most of a frame
      const part = await createScene(Part);
      try {
        const molecular = surface(part);
        const views = [2.5, 0.25];
        const cpu = await molecular({ lodTolerance: 0, tryUseGpu: false }, views);
        const gpu = await molecular({ lodTolerance: 0, tryUseGpu: true }, views);
        expect(cpu.types).toEqual(['mesh']);
        // a surface in the vertex arena, at its copies
        expect(gpu.types).toEqual(['texture-mesh']);
        views.forEach((_, v) => {
          let drawn = 0;
          let apart = 0;
          for (let k = 0; k < cpu.images[v].length; ++k) {
            if (cpu.images[v][k] < 250) drawn++;
            if (Math.abs(cpu.images[v][k] - gpu.images[v][k]) > 16) apart++;
          }
          expect(drawn).toBeGreaterThan(500);
          // the same surface but for its edges (the vertices not shared)
          expect(apart).toBeLessThan(drawn * 0.05);
        });
        expect(part.errors).toEqual([]);
      } finally {
        part.plugin.dispose();
      }
      // the levels on the whole list: which of them a view makes goes by the copies around it
      const scene = await createScene();
      const { plugin, errors } = scene;
      try {
        const molecular = surface(scene);
        const far = 8;
        const grids = GaussianSurfaceTargetGpuLevelGrids;
        const coarse = (await molecular({ lodTolerance: 0, resolution: grids[grids.length - 1] }, [far])).images;
        const fine = (await molecular({ lodTolerance: 0 }, [far])).images;
        // the coarsest grid still a surface of the target
        expect(covered(coarse[0])).toBeGreaterThan(covered(fine[0]) * 0.5);
        // far: the coarsest level alone, no finer one made
        const off = await molecular({ lodTolerance: Tolerance }, [far], 4);
        expect(off.objects).toEqual(['texture-mesh']);
        expect(differing(off.images[0], coarse[0])).toBeLessThan(differing(fine[0], coarse[0]) / 4 + 20);
        // at a copy: every level made, the copy as at the finest grid alone
        const at = await molecular({ lodTolerance: Tolerance }, [], 6);
        const atFine = await molecular({ lodTolerance: 0 }, []);
        const atCoarse = await molecular({ lodTolerance: 0, resolution: grids[grids.length - 1] }, []);
        expect(at.objects).toEqual(grids.map(() => 'texture-mesh'));
        expect(differing(at.images[0], atFine.images[0])).toBeLessThan(
          differing(atCoarse.images[0], atFine.images[0]) / 4,
        );
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it(
    'makes a finer level of the copies near the view alone, of others as the view moves on: a copy as from there alone',
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw, list, filled } = await createScene();
      try {
        const count = list.cell!.obj!.data.count;
        const gaussian = (particles: number[], jump?: number) =>
          draw(
            { quality: 'custom', resolution: 1, lodTolerance: Tolerance, tryUseGpu: true },
            [],
            {},
            particles,
            'gaussian-surface',
            8,
            0,
            jump,
          );
        // from inside a copy, then from inside others (the last far off the first)
        const views = [0, Math.floor(count / 2), count - 1];
        const moved = await gaussian(views);
        // the coarsest level's object of every copy, a finer one's of fewer
        expect(moved.counts.length).toBeGreaterThan(1);
        expect(Math.max(...moved.counts)).toBe(count);
        expect(Math.min(...moved.counts)).toBeLessThan(count / 2);
        const covered = (image: number[]) => {
          let n = 0;
          for (let k = 0; k < image.length; k += 4) if (image[k] < 250) n++;
          return n;
        };
        for (let v = 0; v < views.length; ++v) {
          const alone = await gaussian([views[v]]);
          const drawn = covered(alone.images[0]);
          expect(drawn).toBeGreaterThan(500);
          expect(differing(moved.images[v], alone.images[0])).toBeLessThan(drawn * 0.02);
        }
        // the one frame after a jump from a settled view to a far copy: that copy drawn (coarser: its finest level's
        // visuals are not of it yet), not missing
        const jumped = await gaussian([views[0]], views[2]);
        expect(filled(jumped.settled!)).toBeGreaterThan(500);
        expect(filled(jumped.first!)).toBeGreaterThan(filled(jumped.settled!) * 0.9);
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it(
    'keeps a copy drawn in every frame while its levels are made again: other props, no levels, levels',
    {
      tags: ['medium'],
    },
    async () => {
      // a copy's frames while its target's levels are made again: a part of the list around it
      const { plugin, errors, updating } = await createScene(30);
      try {
        const gpu = { quality: 'custom', resolution: 1, lodTolerance: Tolerance, tryUseGpu: true };
        for (const [type, structure, change] of [
          ['gaussian-surface', gpu, { smoothness: 1.2 }],
          ['gaussian-surface', gpu, { lodTolerance: 0 }],
          ['gaussian-surface', { ...gpu, lodTolerance: 0 }, { lodTolerance: Tolerance }],
          ['molecular-surface', gpu, { probeRadius: 1.8 }],
          // another type in the visuals' allocations: another input to the same extraction
          ['gaussian-surface', gpu, { type: 'molecular-surface' }],
          ['molecular-surface', gpu, { type: 'gaussian-surface' }],
          ['blob-surface', { lodTolerance: Tolerance }, { blobSize: 6 }],
        ] as const) {
          const { before, during, after } = await updating(type, structure, change, 0);
          const label = `${type} ${JSON.stringify(change)}: ${before} ${during} ${after}`;
          expect(before, label).toBeGreaterThan(200);
          expect(during.length, label).toBeGreaterThan(0);
          expect(Math.min(...during), label).toBeGreaterThan(Math.min(before, after) * 0.75);
        }
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it('caps the copy the near plane cuts, with levels as without', { tags: ['medium'] }, async () => {
    const { plugin, errors, draw } = await createScene();
    try {
      // merged and culled on the GPU, as a list of many targets: the cap drawn by the copies the plane cuts
      const merged = { gpuCulling: true };
      const hollow = (await draw({ lodTolerance: 0, solidInterior: false }, [], merged)).images[0];
      const solid = (await draw({ lodTolerance: 0, solidInterior: true }, [], merged)).images[0];
      const leveled = (await draw({ lodTolerance: Tolerance, solidInterior: true }, [], merged)).images[0];
      // the cut filled where it was open
      const cap = differing(solid, hollow);
      expect(cap).toBeGreaterThan(200);
      // the copy at the plane is at its finest level: the cap as without levels
      expect(differing(leveled, solid)).toBeLessThan(cap / 10);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('caps the copies cut as the view moves, by draw lists as without', { tags: ['medium'] }, async () => {
    const { plugin, errors, frames } = await createScene();
    try {
      const merged = { gpuCulling: true };
      const levels = { lodTolerance: Tolerance, solidInterior: true };
      // from copy to copy of the one target: the members cut stay, the instances cut do not
      const views = [0, 7, 0, 31, 7];
      const listed = await frames(levels, merged, true, views);
      const direct = await frames(levels, merged, false, views);
      const open = await frames({ ...levels, solidInterior: false }, merged, false, views);
      for (let i = 0; i < views.length; ++i) {
        expect(differing(direct.images[i], open.images[i])).toBeGreaterThan(200);
        expect(differing(listed.images[i], direct.images[i])).toBe(0);
      }
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it("draws a copy at the level of its distance: far ones as the coarsest grid's, near ones finer", {
    tags: ['medium'],
  }, async () => {
    const { plugin, errors, draw } = await createScene();
    try {
      // from the list's middle (copies at every level) and from three radii off (all at the coarsest)
      const views = [0.3, 3];
      const plain = await draw({ lodTolerance: 0 }, views);
      const leveled = await draw({ lodTolerance: Tolerance }, views);
      const coarsest = await draw({ resolution: Coarsest, adjustResolution: false, lodTolerance: 0 }, views);
      expect(plain.levels[0].length).toBe(0);

      const apart = differing(plain.images[1], coarsest.images[1]);
      expect(apart).toBeGreaterThan(50);
      expect(differing(leveled.images[1], coarsest.images[1])).toBeLessThan(apart / 20);

      // near: neither the coarsest for all nor the finest for all (the copies behind the near ones are coarser)
      const near = differing(plain.images[0], coarsest.images[0]);
      expect(differing(leveled.images[0], coarsest.images[0])).toBeGreaterThan(near / 2);
      expect(differing(leveled.images[0], plain.images[0])).toBeGreaterThan(0);
      expect(differing(leveled.images[0], plain.images[0])).toBeLessThan(near / 2);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});

describe.skipIf(!WebGPU.module)("a particle target's cartoon on WebGPU", () => {
  it("draws a structure target's traces as a tube, a copy at the grid of its distance; a sites target's by its trace", {
    tags: ['medium'],
  }, async () => {
    const { plugin, errors, draw, usePack } = await createScene(Part);
    try {
      // the grids 16/32 and 2/4 for all, and from 16/32 on by the distance
      const settings = [
        { quality: 'medium', lodTolerance: 0 },
        { quality: 'lowest', lodTolerance: 0 },
        { quality: 'medium', lodTolerance: 2 },
      ];
      // from three radii off the list, then from inside a copy (the near plane through it; its view's radius stays)
      const far: number[][] = [];
      for (const structure of settings) {
        const drawn = await draw(structure, [3], {}, [0], 'cartoon');
        expect(drawn.kinds).toEqual(['tubes']);
        far.push(drawn.images[0]);
      }
      const near: number[][] = [];
      for (const structure of settings) near.push((await draw(structure, [], {}, [0], 'cartoon')).images[0]);
      const [fine, coarse, leveled] = settings.map((_, k) => [near[k], far[k]]);
      const spheres = await draw({ quality: 'medium' }, [], {}, [0], 'spacefill');
      expect(spheres.kinds).toEqual(['spheres']);

      // traces across the view, not the atoms' spheres
      expect(covered(fine[0])).toBeGreaterThan(Size * Size * 0.1);
      expect(covered(fine[0])).toBeLessThan(covered(spheres.images[0]) * 0.7);
      expect(covered(fine[1])).toBeGreaterThan(100);
      // the grids told apart close up; the copy a view is in at the finest
      const apart = differing(fine[0], coarse[0]);
      expect(apart).toBeGreaterThan(200);
      expect(differing(leveled[0], fine[0])).toBeLessThan(apart / 10);
      // far off: coarser grids, the copies still drawn
      expect(differing(leveled[1], fine[1])).toBeGreaterThan(0);
      expect(covered(leveled[1])).toBeGreaterThan(covered(fine[1]) * 0.5);

      // culled on the GPU: the same copies at the same grids
      plugin.canvas3d!.setProps({ renderer: { ...plugin.canvas3d!.props.renderer, gpuCulling: true } } as never);
      const culled = (await draw(settings[2], [], {}, [0], 'cartoon')).images[0];
      expect(differing(culled, leveled[0])).toBeLessThan(apart / 10);
      plugin.canvas3d!.setProps({ renderer: { ...plugin.canvas3d!.props.renderer, gpuCulling: false } } as never);

      // the target as sites of a pack, their trace with them: the same tubes (a point within the sites' grid)
      expect(await usePack()).toBe(46);
      const sites = await draw(settings[0], [], {}, [0], 'cartoon');
      expect(sites.kinds).toEqual(['tubes']);
      expect(differing(sites.images[0], fine[0])).toBeLessThan(apart / 10);
      const sitesLeveled = await draw(settings[2], [], {}, [0], 'cartoon');
      expect(differing(sitesLeveled.images[0], leveled[0])).toBeLessThan(apart / 10);
      // no cap where the near plane cuts a tube, whatever the targets' solid interior (on by default)
      const hollow = await draw({ ...settings[0], solidInterior: false }, [], {}, [0], 'cartoon');
      expect(differing(hollow.images[0], sites.images[0])).toBe(0);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it(
    "draws a target's copies within the object's distances alone, at their levels: two bands the whole",
    {
      tags: ['medium'],
    },
    async () => {
      const { plugin, errors, draw } = await createScene(Part);
      try {
        const canvas = plugin.canvas3d!;
        for (const [type, structure] of [
          ['blob-surface', { lodTolerance: Tolerance }],
          ['blob-surface', { lodTolerance: 0 }],
          ['gaussian-surface', { lodTolerance: Tolerance, tryUseGpu: true }],
          ['molecular-surface', { lodTolerance: Tolerance, tryUseGpu: true }],
          ['cartoon', { lodTolerance: Tolerance }],
        ] as const) {
          const label = `${type} ${JSON.stringify(structure)}`;
          const whole = (await draw(structure, [1], {}, [0], type, 3)).images[0];
          // the view's distance to the list's center: copies on both sides of it
          const split = canvas.boundingSphere.radius;
          const near = (await draw(structure, [1], { lod: Vec3.create(0, split, 0) }, [0], type, 3)).images[0];
          const far = (await draw(structure, [1], { lod: Vec3.create(split, 1e12, 0) }, [0], type, 3)).images[0];
          const mask = (image: number[]) => {
            const m = new Uint8Array(image.length / 4);
            for (let k = 0; k < m.length; ++k) {
              m[k] =
                image[k * 4] !== image[0] || image[k * 4 + 1] !== image[1] || image[k * 4 + 2] !== image[2] ? 1 : 0;
            }
            return m;
          };
          const [w, n, f] = [mask(whole), mask(near), mask(far)];
          let all = 0;
          let inNear = 0;
          let inFar = 0;
          let missing = 0;
          let extra = 0;
          for (let k = 0; k < w.length; ++k) {
            all += w[k];
            inNear += n[k];
            inFar += f[k];
            if (w[k] && !n[k] && !f[k]) missing += 1;
            if (!w[k] && (n[k] || f[k])) extra += 1;
          }
          // each band a part, nothing beyond the whole, and no copy in neither (a seam of a few pixels where a copy
          // is cut at the boundary without levels; with them a copy there is drawn by both)
          expect(inNear, label).toBeGreaterThan(all / 5);
          expect(inFar, label).toBeGreaterThan(all / 5);
          expect(inNear, label).toBeLessThan(all);
          expect(inFar, label).toBeLessThan(all);
          expect(extra, label).toBe(0);
          expect(missing, label).toBeLessThan(all / 100);
        }
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    180_000,
  );

  it(
    "names a copy and its atom by a pick on a target: a cartoon's the residue's trace atom",
    {
      tags: ['medium'],
    },
    async () => {
      // the picks on one copy: a part of the list around it
      const { plugin, errors, picking, list, structure } = await createScene(30);
      try {
        // an element's index in the structure (its units' elements one after the other): its atom's name
        const names: string[] = [];
        const location = StructureElement.Location.create(structure);
        for (const unit of structure.units) {
          location.unit = unit;
          for (let i = 0; i < unit.elements.length; ++i) {
            location.element = unit.elements[i];
            names.push(StructureProperties.atom.label_atom_id(location));
          }
        }
        for (const [type, extra] of [
          ['cartoon', {}],
          ['gaussian-surface', { tryUseGpu: true }],
          ['gaussian-surface', { tryUseGpu: false }],
          ['molecular-surface', { tryUseGpu: true }],
          ['molecular-surface', { tryUseGpu: false }],
          ['spacefill', {}],
        ] as const) {
          const picks = await picking(type, extra, 0);
          const label = `${type} ${JSON.stringify(extra)}`;
          expect(picks.length, label).toBeGreaterThan(10);
          const groups = new Set(picks.map((p) => p.group));
          // atoms across the copy, not one group for all
          expect(groups.size, label).toBeGreaterThan(8);
          for (const { group, loci } of picks) {
            expect(group, label).toBeLessThan(names.length);
            if (type === 'cartoon') expect(names[group], label).toBe('CA');
            // and the copy picked
            expect(Particle.isLoci(loci as never), label).toBe(true);
          }
        }
        expect(list.cell!.obj!.data.count).toBeGreaterThan(1);
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it(
    "draws a tile-ordered pack's targets as those of the pack by target",
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, createPack, image, list, filled } = await createScene();
      try {
        const canvas = plugin.canvas3d!;
        const byTarget = await createPack();
        const tiled = await createPack(undefined, 2);
        const at = GridPositions.get(list.cell!.obj!.data.coordinates, 0, Vec3()) as Vec3;
        const drawn = async (source: { ref: string }, type: string) => {
          const repr = await plugin
            .build()
            .to(source)
            .apply(ParticlesRepresentation3D, {
              type: { name: 'target', params: { structure: { type, ...Blob, lodTolerance: Tolerance } } },
              sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
            } as never)
            .commit();
          canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
          canvas.camera.setState({
            target: at,
            position: Vec3.add(Vec3(), at, Vec3.create(0, 0, 260)),
            up: Vec3.create(0, 1, 0),
            radius: 90,
            radiusMax: 90,
          });
          const pixels = await image();
          await plugin.build().delete(repr.ref).commit();
          return pixels;
        };
        for (const type of ['cartoon', 'gaussian-surface', 'molecular-surface', 'blob-surface']) {
          const a = await drawn(byTarget.list, type);
          const b = await drawn(tiled.list, type);
          expect(filled(a), type).toBeGreaterThan(200);
          // the same pixels covered but at edges (a tile-ordered pack's poses are packed otherwise): a copy's color
          // goes by its index, another in the tiles' order
          let apart = 0;
          const back = (image: number[], k: number) =>
            image[k] === image[0] && image[k + 1] === image[1] && image[k + 2] === image[2];
          for (let k = 0; k < a.length; k += 4) if (back(a, k) !== back(b, k)) apart++;
          expect(apart, `${type}: ${filled(a)} ${filled(b)}`).toBeLessThan(filled(a) * 0.03);
        }
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it('draws a sites target whose trace is over 2,048 points as one tube, as its chains in two traces', {
    tags: ['medium'],
  }, async () => {
    // a few copies: the trace is the target's, whatever the copies
    const { plugin, errors, createPack, image, list } = await createScene(2);
    try {
      const canvas = plugin.canvas3d!;
      // 48 chains of 46 points: one tube
      const of = 48;
      const whole = await createPack({ from: 0, to: of, of });
      expect(whole.count).toBe(46 * of);
      expect(whole.count).toBeGreaterThan(2048);
      // the same chains as two traces, a tube each
      const halves = [await createPack({ from: 0, to: of / 2, of }), await createPack({ from: of / 2, to: of, of })];
      const at = GridPositions.get(list.cell!.obj!.data.coordinates, 0, Vec3()) as Vec3;
      const drawn = async (lists: { list: { ref: string } }[]) => {
        const reprs = [];
        for (const { list } of lists) {
          reprs.push(
            await plugin
              .build()
              .to(list)
              .apply(ParticlesRepresentation3D, {
                type: {
                  name: 'target',
                  params: { structure: { type: 'cartoon', quality: 'medium', lodTolerance: 0 } },
                },
                sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
              } as never)
              .commit(),
          );
        }
        canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
        canvas.camera.setState({
          target: at,
          position: Vec3.add(Vec3(), at, Vec3.create(0, 0, 260)),
          up: Vec3.create(0, 1, 0),
          radius: 90,
          radiusMax: 90,
        });
        const pixels = await image();
        const tubes = reprs
          .flatMap((r) => r.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[])
          .flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o) : [o]))
          .filter((o) => o.type === 'tubes').length;
        for (const r of reprs) await plugin.build().delete(r.ref).commit();
        return { pixels, tubes };
      };
      const cut = await drawn([whole]);
      const uncut = await drawn(halves);
      // one tube of the one trace; a tube each of the two traces
      expect(cut.tubes).toBe(1);
      expect(uncut.tubes).toBe(2);
      expect(covered(cut.pixels)).toBeGreaterThan(Size * Size * 0.05);
      expect(differing(cut.pixels, uncut.pixels)).toBe(0);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});
