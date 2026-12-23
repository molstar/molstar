/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { getBlobShMaxDegree } from '@molstar/graphics/gl/compute/blob-surface';
import { getVertexArenas } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Asset } from '@molstar/core/util/assets';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { MergedWantsTimes } from '@molstar/graphics/gl/renderable/merged-wants';
import { AutoItemClass } from '@molstar/graphics/gl/compute/cell-cull';
import { MergedCullerCounts } from '@molstar/graphics/gl/renderable/merged-culler';
import { PagedShareCounts } from '@molstar/graphics/gl/renderable/merged-paged-culler';
import { LevelsOnDemandTimes } from '@molstar/graphics/repr/levels-on-demand';
import { getMergedMembers, type GraphicsRenderObject, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { BlobSurfaceTargetLevelGrids } from '@molstar/graphics/repr/particles/representation/target/blob-surface';
import { GaussianSurfaceTargetLevelGrids } from '@molstar/graphics/repr/particles/representation/target/gaussian-surface';
import {
  GaussianSurfaceTargetGpuAutoGrid,
  GaussianSurfaceTargetGpuLevelGrids,
} from '@molstar/graphics/repr/particles/representation/target/surface-gpu-levels';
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
import { ParticleTileSetFromList, ParticleTilesView } from '@molstar/engine/state/transforms/particles/tiles';
import { defaultImagePassParams } from '@molstar/engine-headless/screenshot';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';
import { png } from './png.js';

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
 * The wall clock's waits shorter (the defaults set back after the file): a moving view's wants told by instance once
 * in `ByInstanceMs` at most, a view not told told again after `RetellMs`, a level no view drew let go after `LetGoMs`
 */
const ByInstanceMs = 50;
const RetellMs = 75;
const LetGoMs = 500;
const defaultTimes = { ...MergedWantsTimes, letGo: LevelsOnDemandTimes.letGoCooldownMs };
beforeAll(() => {
  MergedWantsTimes.byInstanceMs = ByInstanceMs;
  MergedWantsTimes.retellMs = RetellMs;
  LevelsOnDemandTimes.letGoCooldownMs = LetGoMs;
});
afterAll(() => {
  MergedWantsTimes.byInstanceMs = defaultTimes.byInstanceMs;
  MergedWantsTimes.retellMs = defaultTimes.retellMs;
  LevelsOnDemandTimes.letGoCooldownMs = defaultTimes.letGo;
});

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
  /** `usePack`, every other particle of a second target: the first's mirrored, of half its trace's points */
  const useMirrored = async () => {
    const packed = await createPack(undefined, undefined, true);
    source = packed.list;
    return packed.count;
  };
  /** from here on the list with eight sites as its target, at the corners of a box `size` wide (Å) */
  const useCorners = async (size: number) => {
    const positions = Float32Array.from({ length: 24 }, (_, i) => ((Math.floor(i / 3) >> (i % 3)) & 1) * size);
    const sites = { count: 8, positions, radii: new Float32Array(8).fill(1.7) };
    const center = Vec3.create(size / 2, size / 2, size / 2);
    const data = {
      ...(withTargets.cell!.obj!.data as ParticleList),
      targetMapping: new Map<number, ParticleTarget>([[targetId, { kind: 'sites', sites, center }]]),
    };
    const raw = await plugin.builders.data.rawData({ data: writeParticlePack(data), label: 'pack' });
    source = (await ParticlePackProvider.parse(plugin, raw)).list;
  };
  /**
   * the list as a pack read back, its target the structure's sites with their trace. `copies`: the sites `of` times
   * over, a copy `CopyStep` off the one before on a grid, and the trace of the copies `from` up to `to` (a trace longer
   * than a tube's one draw covers; the sites the same whatever the trace's copies: its points held alike)
   */
  const createPack = async (copies?: { from: number; to: number; of: number }, tiles?: number, mirrored = false) => {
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
    const targetMapping = new Map<number, ParticleTarget>([[targetId, { kind: 'sites', sites, center }]]);
    let targets = data.targets;
    let targetInfo = data.targetInfo;
    if (mirrored) {
      // every other particle a second target: the first's sites and trace mirrored in x about its center, its first
      // trace point the first one's half
      const half = Math.floor(trace.count / 2);
      const flip = (a: Float32Array, at: number) => {
        const out = Float32Array.from(a);
        for (let i = 0; i < out.length; i += 3) out[i] = 2 * at - out[i];
        return out;
      };
      const pick = <A extends Float32Array | Uint8Array>(a: A, k: number) => a.slice(0, half * k) as A;
      const flipped = flip(pick(trace.positions, 3), center[0]);
      const directions = pick(trace.directions, 3).map((v, i) => (i % 3 === 0 ? -v : v));
      const second = {
        count: half,
        positions: flipped,
        directions,
        kinds: pick(trace.kinds, 1),
        caps: pick(trace.caps, 1),
        before: pick(trace.before, 1),
        after: pick(trace.after, 1),
      };
      const mirroredSites = { ...sites, positions: flip(sites.positions, center[0]), trace: second };
      targetMapping.set(targetId + 1, { kind: 'sites', sites: mirroredSites, center });
      targets = Int32Array.from({ length: data.count }, (_, i) => (i % 2 ? targetId + 1 : targetId));
      targetInfo = new Map([...data.targetInfo, [targetId + 1, { name: 'mirrored' }]]);
    }
    const bytes = writeParticlePack({ ...data, targets, targetInfo, targetMapping }, tiles ? { tiles } : undefined);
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
   * most, and again by a timer (`MergedWantsTimes`: real time, `ByInstanceMs` and `RetellMs` together), which the
   * frames after it, a few ms each at one sample, would be through before
   */
  const arrive = async () => {
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    await canvas.graphics.resources.pending.whenReady();
    await new Promise((resolve) => setTimeout(resolve, ByInstanceMs + RetellMs + 50));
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
    /**
     * before the view of each distance (or from inside each copy) is set: with the representation, the view's index and
     * what updates the state's `structure` params by `change`
     */
    onView?: (
      representation: {
        setLevelsHeld(held: boolean): void;
        renderObjects: readonly unknown[];
        createOrUpdate(props: object): { run(): Promise<void> };
      },
      index: number,
      update: (change: object) => Promise<void>,
    ) => void | Promise<void>,
    /** after the jump, the view back at this distance and kept there past the let-go cooldown, settled */
    leave?: number,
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
    const reprParams = (change: object) => ({
      type: { name: 'target', params: { ...params, structure: { type, ...Blob, ...structure, ...change } } },
      sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
    });
    const repr = await plugin
      .build()
      .to(source)
      .apply(ParticlesRepresentation3D, reprParams({}) as never)
      .commit();
    const update = async (change: object) => {
      await plugin
        .build()
        .to(repr.ref)
        .update(reprParams(change) as never)
        .commit();
    };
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
      for (let i = 0; i < particles.length; ++i) {
        const particle = particles[i];
        await onView?.(repr.cell!.obj!.data.repr as never, i, update);
        setInside(particle);
        if (rounds > 1) await arrive();
        for (let k = 1; k < rounds; ++k) await settle();
        images.push(await image());
      }
    }
    for (let i = 0; i < distances.length; ++i) {
      const d = distances[i];
      await onView?.(repr.cell!.obj!.data.repr as never, i, update);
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
    if (leave !== undefined) {
      canvas.camera.setState({
        target: center,
        position: Vec3.add(Vec3(), center, Vec3.create(0, 0, radius * leave)),
        up: Vec3.create(0, 1, 0),
        radius: radius * leave,
        radiusMax: radius * leave,
      });
      for (let k = 0; k < 2; ++k) await settle();
      await new Promise((resolve) => setTimeout(resolve, LevelsOnDemandTimes.letGoCooldownMs + 300));
      for (let k = 0; k < 4; ++k) await settle();
    }
    // the objects drawn at the end: of a kind, as many
    const objects = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).map((o) => o.type);
    /** the surfaces made of a target's levels at the end */
    const surfaces = getSurfaceCount(repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]);
    /** whether each object drawn at the end is a part of what another holds (a finer level: no camera reset by it) */
    const partial = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).map((o) => !!o.state.partial);
    /** the instances of each object drawn at the end */
    const counts = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).map(
      (o) => (o.values as { instanceCount: { ref: { value: number } } }).instanceCount.ref.value,
    );
    /** the vertices each object's members draw at the end (3 a triangle) */
    const drawn = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).map((o) =>
      (isMergedRenderObject(o) ? getMergedMembers(o) : [o]).map(
        (m) => (m.values as { drawCount: { ref: { value: number } } }).drawCount.ref.value,
      ),
    );
    await plugin.build().delete(repr.ref).commit();
    return { levels, images, types, objects, partial, kinds, counts, first, settled, drawn, surfaces };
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
    for (let k = 0; k < 8; ++k) {
      await frame();
      // the view set again once the objects are drawn (the first frame of a scene resets the camera)
      if (k === 0) setInside(particles[0]);
    }
    // what the view wants made made (a target's surface once a view draws it near): an image waits for it
    await plugin.getImageRaw({ width: Size, height: Size });
    await frame();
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
  const picking = async (type: string, structure: object, particle: number, params: object = {}) => {
    const repr = await plugin
      .build()
      .to(source)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { ...params, structure: { type, ...Blob, lodTolerance: 0, ...structure } } },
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
  /**
   * The targets drawn as `type` with `structure`, settled from the list's whole, then the image from inside the copy at
   * `particle` taken at once (no frame drawn since the view was set), and the one once the view settled
   */
  const atOnce = async (type: string, structure: object, particle: number) => {
    const repr = await plugin
      .build()
      .to(source)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { structure: { type, ...Blob, ...structure } } },
        sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
      } as never)
      .commit();
    await settle();
    setInside(particle);
    const first = Array.from((await raw(true)).data);
    for (let k = 0; k < 4; ++k) {
      await arrive();
      await settle();
    }
    const settled = await image();
    await plugin.build().delete(repr.ref).commit();
    return { first, settled };
  };
  const firstTarget = (withTargets.cell!.obj!.data as ParticleList).targetMapping!.get(targetId)!;
  if (firstTarget.kind !== 'structure') throw new Error('a structure target expected');
  const { structure } = firstTarget;
  return {
    plugin,
    errors,
    draw,
    frames,
    usePack,
    useMirrored,
    useCorners,
    createPack,
    image,
    list,
    withTargets,
    filled,
    updating,
    picking,
    atOnce,
    structure,
  };
}

/** the surfaces the vertex arenas hold once what was removed is let go (a timer's turn after) */
const getHeldSurfaces = async (plugin: { canvas3d?: { graphics: unknown } }) => {
  await new Promise((resolve) => setTimeout(resolve, 20));
  const { compute } = plugin.canvas3d!.graphics as GraphicsContext;
  return getVertexArenas(compute!).reduce((n, arena) => n + arena.surfaces, 0);
};
/** the surfaces the members of `objects` draw at their levels, at most: a finer level not made is the next coarser's */
const getSurfaceCount = (objects: readonly GraphicsRenderObject[]) => {
  let n = 0;
  for (const o of objects) {
    for (const m of isMergedRenderObject(o) ? getMergedMembers(o) : [o]) {
      const levels = (m.values as { lodLevels?: { ref: { value: LodLevelsValue } } }).lodLevels?.ref.value;
      n = Math.max(n, levels?.isoBases ? new Set(levels.isoBases).size : 1);
    }
  }
  return n;
};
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
/** the grids of its surface made on the GPU: to 8 Å, coarser ones capped to it (`capSurfaceLevels`), not made again */
const KeptGrids = GaussianSurfaceTargetGpuLevelGrids.indexOf(8) + 1;

/**
 * The list with targets drawn as `type` by each of `getCases`' options (with `base`): a structure (`isPacked`: a pack's
 * sites) off the page store, a pack's sites on it. From afar every copy drawn, near one the surface made on the CPU at its one grid (`coarse`: a grid too
 * coarse for the target, its octahedron near too; `reference`: the CPU's by other options), all let go at the end
 */
async function drawOverOptions(
  type: string,
  base: object,
  getCases: (graphics: GraphicsContext) => { structure: object; type: string; coarse?: boolean; reference?: object }[],
  isPacked = false,
) {
  const { plugin, errors, draw, list, usePack } = await createScene(Part);
  try {
    const { camera, graphics } = plugin.canvas3d!;
    const held = await getHeldSurfaces(plugin);
    // the list from afar, then jumped to a copy
    const drawCase = (structure: object, params = {}, jump?: number) =>
      draw(
        {
          quality: 'custom',
          resolution: 1,
          tryUseGpu: true,
          lodTolerance: Tolerance,
          lodFarPixels: 1,
          ...base,
          ...structure,
        },
        [2.6],
        params,
        [0],
        type,
        3,
        0,
        jump,
      );
    // the view's center by the first list drawn; its copies' places by the second's camera
    await drawCase({});
    await drawCase({});
    // set back before each list: the jump's clips the copies about its own
    const { radius, radiusMax } = camera.state;
    const { coordinates, count } = list.cell!.obj!.data;
    const centers = Array.from({ length: count }, (_, i) => {
      const [x, y] = camera.project(Vec4(), GridPositions.get(coordinates, i, Vec3()) as Vec3);
      return [Math.floor(x), Math.floor(y)];
    });
    /** the copies with the background alone about their center */
    const getMissing = (image: number[]) => {
      const isDrawn = (x: number, y: number) => {
        const k = 4 * (y * Size + x);
        return image[k] !== image[0] || image[k + 1] !== image[1] || image[k + 2] !== image[2];
      };
      const around = [-1, 0, 1];
      return centers.flatMap(([x, y], i) =>
        around.some((dx) => around.some((dy) => isDrawn(x + dx, y + dy))) ? [] : [i],
      );
    };
    // near views: not the background's shade
    const getDark = (image: number[]) => {
      let n = 0;
      for (let k = 0; k < image.length; k += 4) if (image[k] < 240) n++;
      return n;
    };
    const cases = getCases(graphics as GraphicsContext);
    // the surface near: the CPU's at its one grid
    const expected: number[] = [];
    for (const { structure, coarse, reference } of cases) {
      const cpu = coarse
        ? undefined
        : await drawCase({ ...(reference ?? structure), tryUseGpu: false, lodTolerance: 0 }, {}, 0);
      expected.push(cpu ? getDark(cpu.settled!) : 0);
    }
    if (isPacked) await usePack();
    for (const params of [{}, { pageStore: 'on' }]) {
      if ('pageStore' in params && !isPacked) await usePack();
      for (let i = 0; i < cases.length; ++i) {
        const { structure, coarse } = cases[i];
        camera.setState({ radius, radiusMax });
        const { objects, images, first, settled } = await drawCase(structure, params, 0);
        const label = JSON.stringify({ ...params, ...structure });
        expect([...new Set(objects)], label).toEqual([cases[i].type]);
        expect(getMissing(images[0]), label).toEqual([]);
        expect(getDark(first!), label).toBeGreaterThan(100);
        if (coarse) expect(getDark(settled!), label).toBeGreaterThan(1000);
        else expect(Math.abs(getDark(settled!) / expected[i] - 1), label).toBeLessThan(0.15);
      }
    }
    expect(await getHeldSurfaces(plugin)).toBe(held);
    expect(errors).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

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
        // (of another file's on the same device)
        const held = await getHeldSurfaces(plugin);
        const far = 8;
        const near = 0.15;
        const grids = GaussianSurfaceTargetGpuLevelGrids;
        const coarse = (await gaussian({ lodTolerance: 0, resolution: grids[grids.length - 1] }, [far, near])).images;
        const fine = (await gaussian({ lodTolerance: 0 }, [far, near])).images;
        // far: the coarsest level alone, each target's octahedron, no grid made
        const off = await gaussian({ lodTolerance: Tolerance }, [far], 4);
        expect(off.objects).toEqual(['texture-mesh']);
        expect(off.surfaces).toBe(1);
        // the copies a few pixels across: their octahedra from a pixel on (`lodFarPixels`), their grids before
        const leveled = { lodTolerance: Tolerance, lodFarPixels: 1 };
        // nearer: the levels of the nearest copy's distance on made (a surface each, drawn by the one object of every
        // copy), the copies near at the finer ones; far again as before
        const { images, objects, surfaces } = await gaussian(leveled, [far, near, far], 6);
        expect(objects).toEqual(['texture-mesh']);
        expect(surfaces).toBeGreaterThan(1);
        expect(differing(images[1], coarse[1])).toBeGreaterThan(200);
        expect(differing(images[1], fine[1])).toBeLessThan(differing(coarse[1], fine[1]) / 2);
        expect(differing(images[2], images[0])).toBeLessThan(20);
        // over the memory to keep: the finer levels let go once no view drew them for a while, the image as before
        const kept = await gaussian({ ...leveled, gaussianLodMemory: 0.001 }, [near, far], 6, LetGoMs + 300);
        expect(kept.surfaces).toBe(1);
        expect(differing(kept.images[1], images[0])).toBeLessThan(20);
        // at a copy: every level made, the copy as at the finest grid alone
        const at = await gaussian(leveled, [], 6);
        const atFine = await gaussian({ lodTolerance: 0 }, []);
        const atCoarse = await gaussian({ lodTolerance: 0, resolution: grids[grids.length - 1] }, []);
        expect(at.surfaces).toBe(KeptGrids + 1);
        // the object of every copy: its bounds the list's
        expect(at.partial).toEqual([false]);
        expect(differing(at.images[0], atFine.images[0])).toBeLessThan(
          differing(atCoarse.images[0], atFine.images[0]) / 4,
        );
        // with the quality by the targets' size: not to the finest grid
        const auto = await gaussian({ ...leveled, quality: 'auto' }, [], 6);
        expect(auto.surfaces).toBe(KeptGrids - grids.indexOf(GaussianSurfaceTargetGpuAutoGrid) + 1);
        // every level's surface returned once its list is removed
        expect(await getHeldSurfaces(plugin)).toBe(held);
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it(
    'draws blob surface targets made on the GPU as the CPU ones, finer near, on the page store as off it',
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw } = await createScene();
      try {
        const held = await getHeldSurfaces(plugin);
        const views = [8, 0.15];
        const blob = (structure: object, params = {}, rounds = 1) =>
          draw(
            { quality: 'custom', resolution: 1, blobSize: 12, ...structure },
            views,
            params,
            [0],
            'blob-surface',
            rounds,
          );
        // at one grid: the surface of the CPU's, but for its clusters (others to the atom) and its edges
        const cpu = await blob({ lodTolerance: 0, tryUseGpu: false });
        const gpu = await blob({ lodTolerance: 0, tryUseGpu: true });
        expect(cpu.types).toEqual(['mesh']);
        expect(gpu.types).toEqual(['texture-mesh']);
        views.forEach((_, v) => {
          const c = covered(cpu.images[v]);
          expect(c).toBeGreaterThan(200);
          expect(Math.abs(covered(gpu.images[v]) - c)).toBeLessThan(c * 0.05);
        });
        // in levels: one object of every copy, its octahedra far, its finest grid near
        const leveled = { lodTolerance: Tolerance, tryUseGpu: true, lodFarPixels: 1 };
        const off = await blob(leveled, {}, 6);
        expect(off.objects).toEqual(['texture-mesh']);
        expect(off.surfaces).toBeGreaterThan(1);
        expect(differing(off.images[1], gpu.images[1])).toBeLessThan(covered(gpu.images[1]) * 0.1);
        const on = await blob(leveled, { pageStore: 'on' }, 6);
        expect(on.objects).not.toContain('mesh');
        expect(Math.abs(covered(on.images[0]) - covered(off.images[0]))).toBeLessThan(covered(off.images[0]) * 0.1);
        expect(differing(on.images[1], off.images[1])).toBeLessThan(covered(off.images[1]) * 0.1);
        expect(await getHeldSurfaces(plugin)).toBe(held);
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  // in parts, a test each: a sweep whole is minutes on a software renderer (CI's), past a test's time there
  it.each([0, 1, 2, 3])(
    'draws every copy of blob surface targets over the range of their options, on the GPU where it can (part %i of 4)',
    { tags: ['medium'] },
    async (part) => {
      const method = (name: string, params: object) => ({ blobMethod: { name, params } });
      const sh = (degree: number, regularization: number) => ({
        blobShape: { name: 'sphericalHarmonics', params: { degree, regularization } },
      });
      const gpu = 'texture-mesh';
      await drawOverOptions('blob-surface', { blobSize: 12 }, (graphics) => {
        const maxDegree = getBlobShMaxDegree(graphics.compute!);
        return [
          { structure: { ...method('grid', {}), radiusOffset: 5, smoothness: 1 }, type: gpu },
          { structure: { ...method('emeans', { epochs: 10 }), smoothness: 3 }, type: gpu },
          { structure: { ...method('clustering', { iterations: 20 }), ...sh(0, 0.05) }, type: gpu },
          { structure: sh(maxDegree, 1), type: gpu },
          { structure: sh(maxDegree + 1, 0.05), type: 'mesh' },
          { structure: sh(4, 0), type: 'mesh' },
          { structure: { blobSize: 4 }, type: gpu },
          { structure: { blobSize: 200 }, type: gpu, coarse: true },
          { structure: { adjustResolution: false, resolution: 0.5 }, type: gpu },
          { structure: { quality: 'lowest' }, type: gpu, coarse: true },
          // the CPU's at the finest grid takes a software renderer minutes to draw
          { structure: { quality: 'highest' }, type: gpu, reference: { resolution: 0.5 } },
          { structure: { lodTolerance: 8 }, type: gpu },
        ].filter((_, i) => i % 4 === part);
      });
    },
    240_000,
  );

  it.each([0, 1, 2])(
    'draws every copy of molecular surface targets over the range of their options, on the GPU (part %i of 3)',
    { tags: ['medium'] },
    async (part) => {
      const type = 'texture-mesh';
      const getCases = () =>
        [
          { structure: { probeRadius: 0 }, type },
          { structure: { probeRadius: 10 }, type },
          { structure: { resolution: 0.5 }, type },
          { structure: { resolution: 4 }, type, coarse: true },
          { structure: { quality: 'lowest' }, type, coarse: true },
          // the CPU's at 0.1 Å takes a software renderer minutes to draw
          { structure: { quality: 'highest' }, type, reference: { resolution: 0.5 } },
          { structure: { lodTolerance: 0 }, type },
          { structure: { lodTolerance: 8 }, type },
        ].filter((_, i) => i % 3 === part);
      await drawOverOptions('molecular-surface', {}, getCases, true);
    },
    240_000,
  );

  it(
    'draws an untiled list of surfaces made on the GPU by the page store where it is on, as off it',
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw, picking, withTargets } = await createScene();
      try {
        const gaussian = (params: object) =>
          draw(
            { tryUseGpu: true, quality: 'custom', resolution: 1, lodTolerance: Tolerance, lodFarPixels: 1 },
            [8, 0.15],
            params,
            [0],
            'gaussian-surface',
            6,
          );
        const off = await gaussian({});
        const on = await gaussian({ pageStore: 'on' });
        // off the store: an object of every copy at all levels; on it: the store's objects alone
        expect(off.objects).toEqual(['texture-mesh']);
        expect(on.objects).not.toContain('mesh');
        expect(on.objects.length).toBeGreaterThan(0);
        // far, the copies a few pixels across: about as many covered (on the store its octahedron a surface of the arena)
        expect(covered(on.images[0])).toBeGreaterThan(covered(off.images[0]) * 0.9);
        expect(covered(on.images[0])).toBeLessThan(covered(off.images[0]) * 1.1);
        // near: the same surfaces but for their edges, and for a copy close to a level's start (the store by a sphere
        // about its particle and its factor of the particle's position, off it by its own and of its instance's)
        expect(covered(on.images[1])).toBeGreaterThan(covered(off.images[1]) * 0.95);
        expect(differing(on.images[1], off.images[1])).toBeLessThan(covered(off.images[1]) * 0.1);
        // a pick the given list's particle (the store draws a copy ordered by tile): the same as off the store
        const particles = withTargets.cell!.obj!.data as ParticleList;
        const picked = async (particle: number, params: object) => {
          const picks = await picking('gaussian-surface', { tryUseGpu: true }, particle, params);
          return picks.map(({ loci }) =>
            Particle.isLoci(loci as never) && (loci as Particle.Loci).particles === particles
              ? OrderedSet.toArray((loci as Particle.Loci).indices).join()
              : 'other',
          );
        };
        for (const particle of [5, particles.count - 3]) {
          const onStore = await picked(particle, { pageStore: 'on' });
          expect(onStore.length).toBeGreaterThan(10);
          expect(onStore).toContain(`${particle}`);
          expect(onStore).toEqual(await picked(particle, {}));
        }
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
        const { surfaces } = await draw(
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
        // far: the coarsest alone, of the clip it was made with; near: every level of the moved clip, the object's
        expect(clips[1]).toEqual([-1e5]);
        expect(surfaces).toBeGreaterThan(1);
        expect(clips[2]).toEqual([-2e5]);
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it(
    "makes a surface's levels as views want them by what the GPU culled, as by the CPU's search, at rest once made",
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw } = await createScene();
      const canvas = plugin.canvas3d!;
      try {
        const views = [8, 0.5, 0.15, 8];
        const made = async (gpuCulling: boolean | 'auto') => {
          const surfaces: number[] = [];
          const onGpu = new Set<boolean>();
          let idle = -1;
          const drawn = await draw(
            { tryUseGpu: true, quality: 'custom', resolution: 1, lodTolerance: Tolerance },
            views,
            { gpuCulling },
            [0],
            'gaussian-surface',
            6,
            0,
            undefined,
            async (representation, i) => {
              const objects = representation.renderObjects as GraphicsRenderObject[];
              for (const o of objects) {
                const { gpuCulling: culled } = o.values as { gpuCulling?: ValueCell<boolean> };
                onGpu.add(!!culled?.ref.value);
              }
              if (i > 0) surfaces.push(getSurfaceCount(objects));
              if (i !== 3) return;
              // left alone in real time, longer than a view is told again after: no frame asked for
              let frames = 0;
              const sub = canvas.didDraw.subscribe(() => (frames += 1));
              const run = async (ms: number) => {
                const end = now() + ms;
                while (now() < end) {
                  canvas.tick(now(), { isSynchronous: true });
                  await new Promise((resolve) => setTimeout(resolve, 10));
                }
              };
              await run(10 * RetellMs);
              frames = 0;
              await run(10 * RetellMs);
              idle = frames;
              sub.unsubscribe();
            },
          );
          return { surfaces, idle, images: drawn.images, onGpu: [...onGpu] };
        };
        // by default too, whatever the count of its copies
        const read = await made('auto');
        const searched = await made(false);
        expect(read.onGpu).toEqual([true]);
        expect(searched.onGpu).toEqual([false]);
        // far: its octahedron alone; nearer: finer levels
        expect(searched.surfaces[0]).toBe(1);
        expect(searched.surfaces[2]).toBeGreaterThan(1);
        expect(read.surfaces).toEqual(searched.surfaces);
        expect(read.idle).toBe(0);
        views.forEach((_, v) => expect(differing(read.images[v], searched.images[v])).toBeLessThan(50));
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
        // the copies a few pixels across: their octahedra from a pixel on (`lodFarPixels`), their grids before
        const structure = {
          tryUseGpu: true,
          quality: 'custom',
          resolution: 1,
          lodTolerance: Tolerance,
          lodFarPixels: 1,
        };
        const far = 8;
        // close enough for most copies in view at a finer level whatever their factor (`LevelSpread`)
        const near = 0.05;
        const counts: number[] = [];
        const { images, surfaces } = await draw(
          structure,
          [far, near, near],
          {},
          [0],
          'gaussian-surface',
          6,
          0,
          undefined,
          (representation, index) => {
            counts.push(getSurfaceCount(representation.renderObjects as GraphicsRenderObject[]));
            if (index === 0) representation.setLevelsHeld(true);
            if (index === 2) representation.setLevelsHeld(false);
          },
        );
        // held, near the copies: no level made since (the coarser ones drawn in their place)
        expect(counts).toEqual([counts[0], counts[0], counts[0]]);
        expect(filled(images[1])).toBeGreaterThan(1000);
        // released: the finer levels made, the image another
        expect(surfaces).toBeGreaterThan(counts[0]);
        expect(differing(images[2], images[1])).toBeGreaterThan(200);
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it("is its far octahedron, and a mesh of its surface's levels once a view drew it near", async () => {
    const { plugin, errors, draw } = await createScene();
    try {
      // the far start nearer than by default (more pixels): the region of the near copies smaller than the list
      const { levels, images, objects, settled, counts } = await draw(
        { tryUseGpu: false, lodTolerance: Tolerance, lodFarPixels: 24 },
        [1],
        {},
        [0],
        'blob-surface',
        1,
        0,
        0,
      );
      // far: its far octahedron alone, standing in before its far level (its own start)
      expect(levels.length).toBe(1);
      expect(levels[0].length).toBe(2);
      expect(levels[0].own).toBe(true);
      // its far level from its own start on; before it no longer standing in once its surface is made (in place)
      expect(levels[0][1][0]).toBeGreaterThan(0);
      expect(levels[0][0][2]).toBe(0);
      // a view near a copy: its surface made, an object of its own, of the copies about the view alone
      expect(objects).toEqual(['mesh', 'mesh']);
      expect(counts[1]).toBeGreaterThan(0);
      expect(counts[1]).toBeLessThan(counts[0] * 0.75);
      expect(settled).toBeDefined();
      expect(covered(images[0])).toBeGreaterThan(0);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('lets its surface go again over its memory once no view drew it near for a while, its octahedron back', async () => {
    const { plugin, errors, draw } = await createScene();
    try {
      // a byte's memory: every surface made over it
      const { levels, objects, settled } = await draw(
        { tryUseGpu: false, lodTolerance: Tolerance, lodNearMemory: 1 / (1024 * 1024) },
        [1],
        {},
        [0],
        'blob-surface',
        1,
        0,
        0,
        undefined,
        // far enough out for no copy drawn near
        40,
      );
      expect(settled).toBeDefined();
      // back far: its surface let go, its octahedron standing in again (in place)
      expect(objects).toEqual(['mesh']);
      expect(levels[0][0][2]).toBeGreaterThan(0);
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
      const coarsest = GaussianSurfaceTargetLevelGrids[GaussianSurfaceTargetLevelGrids.length - 1];
      // first: the leveled one's first view then the far one, not the camera's reset (a copy near enough by its factor)
      const coarse = (await gaussian({ lodTolerance: 0, resolution: coarsest }, [far, near])).images;
      const { levels, images } = await gaussian({ lodTolerance: Tolerance }, [far, near]);
      // far: its far octahedron alone
      expect(levels.length).toBe(1);
      expect(levels[0].length).toBe(2);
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
      // first: the leveled one's first view then the far one, not the camera's reset (a copy near enough by its factor)
      const fine = (await molecular({ lodTolerance: 0 }, [far, near])).images;
      const { levels, images, objects } = await molecular({ lodTolerance: Tolerance }, [far, near]);
      // a mesh of its levels
      expect(objects.every((o) => o === 'mesh')).toBe(true);
      expect(levels.length).toBe(1);
      expect(levels[0].length).toBe(2);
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
        // the coarsest grid the target keeps: coarser ones are capped to it (1crn at 32 Å: no surface drawn)
        // (`capSurfaceLevels`)
        const coarsest = await molecular({ lodTolerance: 0, resolution: grids[grids.indexOf(8)] }, [far]);
        const finest = await molecular({ lodTolerance: 0 }, [far]);
        const [coarse, fine] = [coarsest.images, finest.images];
        // the coarsest grid still a surface of the target
        expect(covered(coarse[0])).toBeGreaterThan(covered(fine[0]) * 0.5);
        // far, the copies under a pixel across: their octahedra alone (the coarsest level), no grid made
        const off = await molecular({ lodTolerance: Tolerance, lodFarPixels: 1 }, [far], 4);
        expect(off.objects).toEqual(['texture-mesh']);
        expect(off.surfaces).toBe(1);
        expect(covered(off.images[0])).toBeGreaterThan(0);
        // at a copy: every level made, the copy as at the finest grid alone
        const at = await molecular({ lodTolerance: Tolerance, lodFarPixels: 1 }, [], 6);
        const atFine = await molecular({ lodTolerance: 0 }, []);
        const atCoarse = await molecular({ lodTolerance: 0, resolution: grids[grids.length - 1] }, []);
        expect(at.surfaces).toBe(KeptGrids + 1);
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
        // one object of every copy, each resident once whatever the levels made
        expect(moved.counts).toEqual([count]);
        expect(moved.surfaces).toBeGreaterThan(1);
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
    'in an image taken at once from inside a copy, waits for the levels its view wants: as once settled',
    { tags: ['medium'] },
    async () => {
      // (a surface made on the GPU is often in the image without the wait too: the image is drawn again while the work
      // a render started is pending, the extraction among it)
      const { plugin, errors, atOnce, list } = await createScene();
      try {
        const particle = Math.floor(list.cell!.obj!.data.count / 2);
        const structure = { quality: 'custom', resolution: 1, lodTolerance: Tolerance, tryUseGpu: true };
        const waited = await atOnce('gaussian-surface', structure, particle);
        let drawn = 0;
        for (let k = 0; k < waited.settled.length; k += 4) if (waited.settled[k] < 250) drawn++;
        expect(drawn).toBeGreaterThan(500);
        expect(differing(waited.first, waited.settled)).toBeLessThan(drawn * 0.02);
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it('draws the same with larger surfaces drawn together by size, none made again', { tags: ['medium'] }, async () => {
    const { plugin, errors, draw } = await createScene();
    try {
      const read = (objects: readonly GraphicsRenderObject[]) =>
        objects
          .flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o) : [o]))
          .map((m) => {
            const { lodLevels, drawIndirect } = m.values as {
              lodLevels: { ref: { value: LodLevelsValue } };
              drawIndirect: { ref: { version: number } };
            };
            const { isoBases, classTriangles } = lodLevels.ref.value;
            return { surfaces: [m.id, drawIndirect.ref.version, isoBases], classTriangles };
          });
      const at: ReturnType<typeof read>[] = [];
      const particles = [0, 0, 0, 0, 0];
      const { images } = await draw(
        { quality: 'custom', resolution: 2, lodTolerance: Tolerance, tryUseGpu: true },
        [],
        {},
        particles,
        'gaussian-surface',
        6,
        0,
        undefined,
        async (representation, index, update) => {
          // the view before as it was drawn, then another limit
          if (index > 0) at.push(read(representation.renderObjects as GraphicsRenderObject[]));
          if (index > 0) await update({ lodClassTriangles: [2048, 0, 128, 'auto'][index - 1] });
        },
      );
      expect(at.map((a) => [...new Set(a.map((m) => m.classTriangles))])).toEqual([['auto'], [2048], [0], [128]]);
      expect(at[0].some((m) => new Set(m.surfaces[2] as number[]).size > 1)).toBe(true);
      for (const a of at) expect(a.map((m) => m.surfaces)).toEqual(at[0].map((m) => m.surfaces));
      for (const image of images) expect(differing(image, images[0])).toBe(0);
      expect(images[0].some((v, k) => k % 4 === 0 && v < 250)).toBe(true);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('draws the same on the page store with its small surfaces drawn together by size', {
    tags: ['medium'],
  }, async () => {
    const { plugin, errors, draw } = await createScene();
    try {
      const at = async (lodClassTriangles: number) => {
        let classed = 0;
        const { images } = await draw(
          { quality: 'custom', resolution: 2, lodTolerance: Tolerance, tryUseGpu: true, lodClassTriangles },
          [3, 3],
          { pageStore: 'on' },
          [0],
          'gaussian-surface',
          6,
          0,
          undefined,
          (_, index) => {
            // the stages of the first view's rows, settled, drawn by class
            if (index === 1) classed = PagedShareCounts.classed;
          },
        );
        return { image: images[1], classed };
      };
      const alone = await at(0);
      const together = await at(2048);
      expect(alone.classed).toBe(0);
      expect(together.classed).toBeGreaterThan(0);
      // the copies of the stages drawn by class all drawn: the same image
      expect(differing(together.image, alone.image)).toBe(0);
      expect(alone.image.some((v, k) => k % 4 === 0 && v < 250)).toBe(true);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('draws the same on the page store and off it with its spheres drawn together by size', {
    tags: ['medium'],
  }, async () => {
    const { plugin, errors, draw } = await createScene();
    const before = AutoItemClass.members;
    try {
      const at = async (classes: boolean, params: { pageStore: string }) => {
        // of too few members for classes, but where they are lowered
        AutoItemClass.members = classes ? 1 : before;
        let classed = 0;
        const { images } = await draw({}, [3, 3], params, [0], 'spacefill', 6, 0, undefined, (_, index) => {
          if (index === 1) classed = params.pageStore === 'on' ? PagedShareCounts.classed : MergedCullerCounts.classes;
        });
        return { image: images[1], classed };
      };
      for (const params of [{ pageStore: 'on' }, { pageStore: 'off', gpuCulling: true }]) {
        MergedCullerCounts.classes = 0;
        const alone = await at(false, params);
        const together = await at(true, params);
        expect(alone.classed).toBe(0);
        expect(together.classed).toBeGreaterThan(0);
        // every copy's spheres drawn by its class's draw, past its own count none, and the raster's as before (its
        // chunks by the members' levels, not their records a class draw takes): the same image
        expect(differing(together.image, alone.image)).toBe(0);
        expect(alone.image.some((v, k) => k % 4 === 0 && v < 250)).toBe(true);
      }
      expect(errors).toEqual([]);
    } finally {
      AutoItemClass.members = before;
      plugin.dispose();
    }
  });

  it('draws the same on the page store and off it with its tubes drawn together by size', {
    tags: ['medium'],
  }, async () => {
    const { plugin, errors, draw, useMirrored } = await createScene();
    // two targets, the second's trace shorter: a copy's points from its own target's first
    await useMirrored();
    const before = AutoItemClass.members;
    try {
      const at = async (classes: boolean, params: { pageStore: string }) => {
        // of too few members for classes, but where they are lowered
        AutoItemClass.members = classes ? 1 : before;
        let classed = 0;
        const { images } = await draw({}, [3, 3], params, [0], 'cartoon', 6, 0, undefined, (_, index) => {
          if (index === 1) classed = params.pageStore === 'on' ? PagedShareCounts.classed : MergedCullerCounts.classes;
        });
        return { image: images[1], classed };
      };
      for (const params of [{ pageStore: 'on' }, { pageStore: 'off', gpuCulling: true }]) {
        MergedCullerCounts.classes = 0;
        const alone = await at(false, params);
        const together = await at(true, params);
        expect(alone.classed).toBe(0);
        expect(together.classed).toBeGreaterThan(0);
        // every copy's points drawn by its class's draw, past its own count none: the same image
        expect(differing(together.image, alone.image)).toBe(0);
        expect(alone.image.some((v, k) => k % 4 === 0 && v < 250)).toBe(true);
      }
      expect(errors).toEqual([]);
    } finally {
      AutoItemClass.members = before;
      plugin.dispose();
    }
  });

  it('lets go of the finer levels a lowered quality no longer makes', { tags: ['medium'] }, async () => {
    // a view inside a copy makes every level: the whole list
    const { plugin, errors, draw } = await createScene();
    try {
      const grids = GaussianSurfaceTargetGpuLevelGrids;
      let before: number | undefined;
      // from inside a copy at the finest grid, then the quality's grid lowered to the third level's and the same view
      const { surfaces } = await draw(
        { quality: 'custom', resolution: grids[0], lodTolerance: Tolerance, tryUseGpu: true },
        [],
        {},
        [0, 0],
        'gaussian-surface',
        6,
        0,
        undefined,
        async (representation, index, update) => {
          if (index !== 1) return;
          before = getSurfaceCount(representation.renderObjects as GraphicsRenderObject[]);
          await update({ resolution: grids[2] });
        },
      );
      // a level a surface: every level and the octahedra, then those from the new finest on
      expect(before).toBe(KeptGrids + 1);
      expect(surfaces).toBe(KeptGrids - 2 + 1);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it(
    'has no level finer than its quality makes, on the page store and off it: drawn as made so by a change of it',
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw } = await createScene();
      try {
        const grids = GaussianSurfaceTargetGpuLevelGrids;
        const read = (objects: readonly GraphicsRenderObject[]) => {
          // the members' records (a store's: of no objects of their own)
          const counts = objects.flatMap((o) => {
            const { merged } = o as {
              merged?: { lodLevels?: readonly ({ ref: { value: LodLevelsValue } } | undefined)[] };
            };
            return (merged?.lodLevels ?? []).map((l) => l?.ref.value.length);
          });
          return Math.max(...counts.map((n) => n ?? 0));
        };
        for (const params of [{}, { pageStore: 'on' }]) {
          const label = JSON.stringify(params);
          const levels: number[] = [];
          const gaussian = (qualities: object[]) =>
            draw(
              { lodTolerance: Tolerance, tryUseGpu: true, quality: 'custom', ...qualities[0] },
              [],
              params,
              qualities.map(() => 0),
              'gaussian-surface',
              6,
              0,
              undefined,
              async (representation, index, update) => {
                if (index > 0) await update(qualities[index]);
                levels.push(read(representation.renderObjects as GraphicsRenderObject[]));
              },
            );
          // the grids from the quality's on and the octahedra
          const qualities = [{ resolution: 4 }, { resolution: 1 }, { resolution: 4 }, { quality: 'auto' }];
          const { images } = await gaussian(qualities);
          const counts = [grids.length - 1, grids.length + 1, grids.length - 1, grids.length];
          expect(levels.splice(0), label).toEqual(counts);
          expect(differing(images[1], images[0]), label).toBeGreaterThan(200);
          expect(differing(images[2], images[0]), label).toBe(0);
          for (const j of [1, 3]) {
            const made = (await gaussian([qualities[j]])).images[0];
            expect(differing(images[j], made), `${label} ${j}`).toBe(0);
          }
        }
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it('makes a surface that had no room beside its octahedron again once there is', { tags: ['medium'] }, async () => {
    const { plugin, errors, draw } = await createScene(Part);
    try {
      const { compute } = plugin.canvas3d!.graphics as GraphicsContext;
      const structure = { quality: 'custom', resolution: 1, lodTolerance: Tolerance, tryUseGpu: true };
      const run = (distances: number[], onView?: (index: number) => void) =>
        draw(structure, distances, {}, undefined, 'gaussian-surface', 6, 0, undefined, (_, i) => onView?.(i));
      // far: nothing finer than the octahedra made
      await run([20]);
      const [far, near] = (await run([20, 0.2])).images;
      // the arenas full, as of other surfaces, while the view nears
      const full = 2 ** 30;
      let blocked: { reserved: number; maxPages: number }[] = [];
      const held: number[] = [];
      const { images } = await run([20, 0.2, 0.2], (i) => {
        if (i === 1) {
          blocked = [...getVertexArenas(compute!)];
          for (const arena of blocked) {
            arena.reserved += full;
            arena.maxPages -= full;
          }
        } else if (i === 2) {
          held.push(getVertexArenas(compute!).reduce((n, arena) => n + arena.surfaces, 0));
          for (const arena of blocked) {
            arena.reserved -= full;
            arena.maxPages += full;
          }
        }
      });
      expect(differing(images[1], near)).toBeGreaterThan(50);
      // none kept that nothing draws: the octahedron's alone
      expect(held).toEqual([1]);
      expect(differing(images[2], near)).toBe(0);
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it(
    'draws the octahedron over the range of a grid the surface is empty at, on the page store and off it',
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw, useCorners, filled } = await createScene(Part);
      try {
        // as thick as the coarsest grid, of points too far apart for a surface at it
        await useCorners(80);
        for (const params of [{}, { pageStore: 'on' }]) {
          const label = JSON.stringify(params);
          const held: number[] = [];
          const { images } = await draw(
            { lodTolerance: 4, lodFarPixels: 1, tryUseGpu: true },
            [1.5, 0.75],
            params,
            undefined,
            'gaussian-surface',
            6,
            0,
            undefined,
            async () => {
              held.push(await getHeldSurfaces(plugin));
            },
          );
          // a surface made beside the octahedron
          expect(held[1], label).toBe(2);
          for (const image of images) expect(filled(image), label).toBeGreaterThan(0);
        }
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
        const held = await getHeldSurfaces(plugin);
        const gpu = { quality: 'custom', resolution: 1, lodTolerance: Tolerance, tryUseGpu: true };
        for (const [type, structure, change] of [
          ['gaussian-surface', gpu, { smoothness: 1.2 }],
          // fewer levels, and more of them
          ['gaussian-surface', gpu, { resolution: 4 }],
          ['gaussian-surface', { ...gpu, resolution: 4 }, { resolution: 1 }],
          ['gaussian-surface', gpu, { lodTolerance: 0 }],
          ['gaussian-surface', { ...gpu, lodTolerance: 0 }, { lodTolerance: Tolerance }],
          ['molecular-surface', gpu, { probeRadius: 1.8 }],
          // another type in the visuals' allocations: another input to the same extraction
          ['gaussian-surface', gpu, { type: 'molecular-surface' }],
          ['molecular-surface', gpu, { type: 'gaussian-surface' }],
          ['blob-surface', { tryUseGpu: false, lodTolerance: Tolerance }, { blobSize: 6 }],
          ['blob-surface', gpu, { blobSize: 6 }],
        ] as const) {
          const { before, during, after } = await updating(type, structure, change, 0);
          const label = `${type} ${JSON.stringify(change)}: ${before} ${during} ${after}`;
          expect(before, label).toBeGreaterThan(200);
          expect(during.length, label).toBeGreaterThan(0);
          expect(Math.min(...during), label).toBeGreaterThan(Math.min(before, after) * 0.75);
          expect(await getHeldSurfaces(plugin), label).toBe(held);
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
        expect(differing(listed.images[i], direct.images[i]), `view ${i}`).toBe(0);
      }
      expect(errors).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it("draws a copy at the level of its distance: far ones at the coarsest grid's, near ones finer", {
    tags: ['medium'],
  }, async () => {
    const { plugin, errors, draw } = await createScene();
    try {
      // from the list's middle (copies at every level) and from three radii off (all at the coarsest)
      const views = [0.3, 3];
      const plain = await draw({ tryUseGpu: false, lodTolerance: 0 }, views);
      const leveled = await draw({ tryUseGpu: false, lodTolerance: Tolerance }, views);
      const coarsest = await draw(
        { tryUseGpu: false, resolution: Coarsest, adjustResolution: false, lodTolerance: 0 },
        views,
      );
      expect(plain.levels[0].length).toBe(0);

      const apart = differing(plain.images[1], coarsest.images[1]);
      expect(apart).toBeGreaterThan(50);
      // far: the coarsest level (its grid offset to the finest's volume) drawn alone, every mesh's levels its range
      // from 0 on: as the coarsest drawn for all
      const forceCoarsest = (representation: { renderObjects: readonly unknown[] }) => {
        for (const o of representation.renderObjects as GraphicsRenderObject[]) {
          for (const m of isMergedRenderObject(o) ? getMergedMembers(o) : [o]) {
            const cell = (m.values as { lodLevels?: ValueCell<LodLevelsValue> }).lodLevels;
            const levels = cell?.ref.value;
            if (!cell || !levels || levels.length < 2) continue;
            const last = levels.length - 1;
            const value = levels.map((l, i) => (i === last ? [0, Infinity, ...l.slice(2)] : [0, 0, ...l.slice(2)]));
            ValueCell.update(
              cell,
              Object.assign(value, { pixelSize: levels.pixelSize, ranges: levels.ranges, fade: 0 }) as LodLevelsValue,
            );
          }
        }
      };
      const forced = await draw(
        { tryUseGpu: false, lodTolerance: Tolerance },
        [3],
        {},
        [0],
        'blob-surface',
        1,
        0,
        undefined,
        (r) => forceCoarsest(r),
      );
      expect(differing(leveled.images[1], forced.images[0])).toBeLessThan(apart / 20);
      // its offset: as large on screen as the finest, the coarsest grid alone not
      const size = (image: number[]) => covered(image) / covered(plain.images[1]);
      expect(Math.abs(size(coarsest.images[1]) - 1)).toBeGreaterThan(0.1);
      expect(Math.abs(size(forced.images[0]) - 1)).toBeLessThan(0.05);

      // near: neither the coarsest grid for all nor the finest for all (the copies behind the near ones are coarser,
      // those of a few dozen pixels one octahedron: as far from the finest as the coarsest grid)
      const near = differing(plain.images[0], coarsest.images[0]);
      expect(differing(leveled.images[0], coarsest.images[0])).toBeGreaterThan(near / 2);
      expect(differing(leveled.images[0], plain.images[0])).toBeGreaterThan(0);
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
        // the surfaces on the GPU make their finer levels as a view wants them (drawn three times to settle); the CPU's
        // and the cartoon make theirs with the visual (drawn once)
        for (const [type, structure, rounds] of [
          ['blob-surface', { lodTolerance: Tolerance, tryUseGpu: false }, 1],
          ['blob-surface', { lodTolerance: 0, tryUseGpu: false }, 1],
          ['blob-surface', { lodTolerance: Tolerance, tryUseGpu: true }, 3],
          ['gaussian-surface', { lodTolerance: Tolerance, tryUseGpu: true }, 3],
          ['molecular-surface', { lodTolerance: Tolerance, tryUseGpu: true }, 3],
          ['cartoon', { lodTolerance: Tolerance }, 1],
        ] as const) {
          const label = `${type} ${JSON.stringify(structure)}`;
          const whole = (await draw(structure, [1], {}, [0], type, rounds)).images[0];
          // the view's distance to the list's center: copies on both sides of it
          const split = canvas.boundingSphere.radius;
          const near = (await draw(structure, [1], { lod: Vec3.create(0, split, 0) }, [0], type, rounds)).images[0];
          const far = (await draw(structure, [1], { lod: Vec3.create(split, 1e12, 0) }, [0], type, rounds)).images[0];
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
            // (a value off at an edge the samples' rounding)
            const isOff = (image: number[]) => [0, 1, 2].some((c) => Math.abs(image[k * 4 + c] - image[c]) > 2);
            if (!w[k] && (isOff(near) || isOff(far))) extra += 1;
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
    "draws blob surfaces past the GPU's limits at a coarser grid, or by the CPU, no copy missing",
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, draw } = await createScene(Part);
      const compute = plugin.canvas3d!.graphics.compute! as { maxStorageBufferSize: number };
      const limit = compute.maxStorageBufferSize;
      try {
        const held = await getHeldSurfaces(plugin);
        // from afar, near, then jumped to a copy: the frame drawn at once, and once settled
        const blob = (structure: object, params = {}) =>
          draw(
            { quality: 'custom', resolution: 0.5, blobSize: 12, tryUseGpu: true, ...structure },
            [2.5, 0.25],
            params,
            [0],
            'blob-surface',
            6,
            0,
            0,
          );
        const leveled = { lodTolerance: Tolerance, lodFarPixels: 1 };
        // the vertex arena made at the device's limit, the view's center by the first list drawn
        await blob(leveled);
        const full = await blob(leveled);
        const fullCpu = await blob({ ...leveled, tryUseGpu: false });
        expect(full.objects).toEqual(['texture-mesh']);
        type Drawn = Awaited<ReturnType<typeof blob>>;
        const same = (drawn: Drawn, as: Drawn, label: string) => {
          const pairs = [...as.images, as.first!, as.settled!].map((image, i) => [
            image,
            [...drawn.images, drawn.first!, drawn.settled!][i],
          ]);
          pairs.forEach(([a, b], i) => {
            expect(covered(a), `${label} ${i}`).toBeGreaterThan(200);
            expect(covered(b), `${label} ${i}`).toBeGreaterThan(covered(a) * 0.95);
            expect(covered(b), `${label} ${i}`).toBeLessThan(covered(a) * 1.05);
          });
        };
        // the finest grids' bricks past it, a coarser one's not: every level on the GPU still, near no octahedron
        compute.maxStorageBufferSize = 1024 * 1024;
        const coarser = await blob(leveled);
        expect(coarser.objects).toEqual(['texture-mesh']);
        expect(coarser.surfaces).toBeGreaterThan(1);
        same(coarser, full, 'coarser');
        // the grid asked for alone: the CPU's at that grid
        expect((await blob({ lodTolerance: 0 })).types).toEqual(['mesh']);
        // its atoms' grouping past it: the CPU's at any grid, on the page store too
        compute.maxStorageBufferSize = 4 * 1024;
        const cpu = await blob(leveled);
        expect(new Set(cpu.objects)).toEqual(new Set(['mesh']));
        same(cpu, fullCpu, 'cpu');
        const stored = await blob(leveled, { pageStore: 'on' });
        expect(stored.kinds).not.toContain('texture-mesh');
        expect(covered(stored.settled!)).toBeGreaterThan(covered(full.settled!) * 0.85);
        // the limit as it was: the GPU's again
        compute.maxStorageBufferSize = limit;
        expect((await blob(leveled)).objects).toEqual(['texture-mesh']);
        expect(await getHeldSurfaces(plugin)).toBe(held);
        expect(errors).toEqual([]);
      } finally {
        compute.maxStorageBufferSize = limit;
        plugin.dispose();
      }
    },
    120_000,
  );

  // a level's field past the limits at its grid, or its triangles
  const pastLimits = [
    ['molecular-surface', 64],
    ['gaussian-surface', 4],
  ] as const;
  it.each(pastLimits)(
    "draws the levels of a %s past the GPU's limits by coarser ones, no copy missing",
    { tags: ['medium'] },
    async (type, limitKb) => {
      const { plugin, errors, draw } = await createScene(Part);
      const compute = plugin.canvas3d!.graphics.compute! as { maxStorageBufferSize: number };
      const limit = compute.maxStorageBufferSize;
      try {
        const held = await getHeldSurfaces(plugin);
        // from afar, near, then jumped to a copy: the frame drawn at once, and once settled
        const surface = (params = {}) =>
          draw(
            {
              quality: 'custom',
              resolution: 1,
              tryUseGpu: true,
              lodTolerance: Tolerance,
              lodFarPixels: 1,
            },
            [2.5, 1],
            params,
            [0],
            type,
            6,
            0,
            0,
          );
        // the pixels of the copies, not of the background's shade
        const drawnPixels = (image: number[]) => {
          let n = 0;
          for (let k = 0; k < image.length; k += 4) if (image[k] < 240) n++;
          return n;
        };
        for (const params of [{}, { pageStore: 'on' }]) {
          compute.maxStorageBufferSize = limit;
          // the vertex arena made at the device's limit, the view's center by the first list drawn
          await surface(params);
          const full = await surface(params);
          compute.maxStorageBufferSize = limitKb * 1024;
          const limited = await surface(params);
          const label = JSON.stringify(params);
          // surfaces of the arena, the grids' too: a mesh of the CPU's among them would not be drawn
          expect(limited.kinds, label).toEqual(full.kinds);
          // (the store's surfaces are not a merged object's: not counted)
          if (!('pageStore' in params)) {
            expect(limited.surfaces, label).toBeGreaterThan(1);
            // a molecular surface's every level made, its field at a grid that fits
            if (type === 'molecular-surface') expect(limited.surfaces, label).toBe(full.surfaces);
          }
          // nor the CPU's once its limits are known
          expect((await surface(params)).kinds, label).toEqual(full.kinds);
          const images = [...limited.images, limited.first!, limited.settled!];
          [...full.images, full.first!, full.settled!].forEach((image, i) => {
            expect(drawnPixels(image), `${label} ${i}`).toBeGreaterThan(50);
            // coarser, so thinner
            expect(drawnPixels(images[i]), `${label} ${i}`).toBeGreaterThan(drawnPixels(image) * 0.65);
            expect(drawnPixels(images[i]), `${label} ${i}`).toBeLessThan(drawnPixels(image) * 1.3);
          });
        }
        compute.maxStorageBufferSize = limit;
        expect(await getHeldSurfaces(plugin)).toBe(held);
        expect(errors).toEqual([]);
      } finally {
        compute.maxStorageBufferSize = limit;
        plugin.dispose();
      }
    },
    120_000,
  );

  it(
    'draws a molecular surface the GPU cannot draw by the CPU, then and from then on',
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, image, list, withTargets, filled } = await createScene(1);
      const canvas = plugin.canvas3d!;
      const compute = canvas.graphics.compute! as { maxStorageBufferSize: number };
      const limit = compute.maxStorageBufferSize;
      const reports: string[] = [];
      const sub = canvas.graphics.resources.outOfMemory.subscribe((m) => reports.push(m));
      try {
        const at = GridPositions.get(list.cell!.obj!.data.coordinates, 0, Vec3()) as Vec3;
        canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
        canvas.camera.setState({
          target: at,
          position: Vec3.add(Vec3(), at, Vec3.create(0, 0, 120)),
          up: Vec3.create(0, 1, 0),
          radius: 40,
          radiusMax: 40,
        });
        const drawn = async (type: string) => {
          const repr = await plugin
            .build()
            .to(withTargets)
            .apply(ParticlesRepresentation3D, {
              type: {
                name: 'target',
                params: {
                  structure: { type, quality: 'custom', resolution: 1, tryUseGpu: true, lodTolerance: 0 },
                },
              },
              sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
            } as never)
            .commit();
          const pixels = await image();
          const types = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).map((o) => o.type);
          await plugin.build().delete(repr.ref).commit();
          return { pixels, types };
        };
        // the vertex arena made at the device's limit (a surface on the GPU)
        const gpu = await drawn('gaussian-surface');
        expect(gpu.types).toEqual(['texture-mesh']);
        // the limit below the field's band on the GPU and the CPU's bricks alike
        compute.maxStorageBufferSize = 16 * 1024;
        const unfit = await drawn('molecular-surface');
        expect(reports.some((m) => /too large for the GPU's storage buffers/.test(m))).toBe(true);
        expect(unfit.types).toEqual(['mesh']);
        expect(filled(unfit.pixels)).toBeGreaterThan(100);
        // the limit as it was: the target's marked, the CPU's mesh again
        compute.maxStorageBufferSize = limit;
        const again = await drawn('molecular-surface');
        expect(again.types).toEqual(['mesh']);
        expect(errors).toEqual([]);
      } finally {
        compute.maxStorageBufferSize = limit;
        sub.unsubscribe();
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

/**
 * The level of each pixel of `data` (RGBA) by the levels' debug tint (`RendererProps.debugLevels`: its hue from red for
 * level 0 to blue for level 5), -1 where none reads (the background, an edge's shading)
 */
function getTintLevels(data: ArrayLike<number>) {
  const levels = new Int8Array(data.length / 4).fill(-1);
  for (let k = 0; k < data.length; k += 4) {
    const [r, g, b] = [data[k] / 255, data[k + 1] / 255, data[k + 2] / 255];
    const hi = Math.max(r, g, b);
    const d = hi - Math.min(r, g, b);
    if (hi < 0.15 || d < 0.5 * hi) continue;
    let h = hi === r ? ((g - b) / d) % 6 : hi === g ? (b - r) / d + 2 : (r - g) / d + 4;
    h = (h < 0 ? h + 6 : h) / 6;
    if (h > 0.75) continue;
    levels[k / 4] = Math.min(5, Math.round((h / (2 / 3)) * 5));
  }
  return levels;
}

/**
 * The 2 by 2 blocks of pixels of `levels` (`Size` square) showing two neighbouring levels at once: a band's dither
 * (its pixels split between the copy's two levels) or an edge between copies of either
 */
function countMixedBlocks(levels: Int8Array) {
  let n = 0;
  for (let y = 0; y < Size - 1; y += 2) {
    for (let x = 0; x < Size - 1; x += 2) {
      const o = y * Size + x;
      const seen = [levels[o], levels[o + 1], levels[o + Size], levels[o + Size + 1]].filter((l) => l >= 0);
      const lo = Math.min(...seen);
      const hi = Math.max(...seen);
      if (seen.length === 4 && hi === lo + 1) n++;
    }
  }
  return n;
}

/**
 * The pixels of `image` (RGBA, `Size` square) drawn (not the white background's), and its holes: background pixels
 * with drawn ones on all four sides (where a band's two levels' dithers would leave a pixel to neither)
 */
function getCoverage(image: number[]) {
  const drawn = (x: number, y: number) => {
    const k = (y * Size + x) * 4;
    return image[k] !== 255 || image[k + 1] !== 255 || image[k + 2] !== 255;
  };
  let filled = 0;
  let holes = 0;
  for (let y = 0; y < Size; ++y) {
    for (let x = 0; x < Size; ++x) {
      if (drawn(x, y)) filled++;
      else if (x > 0 && y > 0 && x < Size - 1 && y < Size - 1) {
        if (drawn(x - 1, y) && drawn(x + 1, y) && drawn(x, y - 1) && drawn(x, y + 1)) holes++;
      }
    }
  }
  return { filled, holes };
}

// The images: `MOLSTAR_BAND_OUT=<folder> pnpm test:native -- webgpu <this file> -t band`
const BandOut = process.env.MOLSTAR_BAND_OUT;

describe.skipIf(!WebGPU.module)("a band between a page store copy's levels on WebGPU", () => {
  it(
    "splits a band copy's pixels between its two levels by the dither, none of them dropped",
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, withTargets } = await createScene();
      try {
        const canvas = plugin.canvas3d!;
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          renderer: { ...canvas.props.renderer, debugLevels: true },
        });
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        // the copies in a page store: a slot view of their tiles (every tile)
        const tiles = await plugin.build().to(withTargets).apply(ParticleTileSetFromList, { cells: 2 }).commit();
        const slots = await plugin
          .build()
          .to(tiles.ref)
          .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids: '0-7' } }, frame: 0, slots: true })
          .commit();
        /**
         * the copies as Gaussian surfaces made on the GPU with levels, their band `lodFade` taken by `lodFadeBy`: the
         * images at `views`
         */
        const draw = async (lodFade: number, views: number[], lodFadeBy = 'instance') => {
          const structure = {
            type: 'gaussian-surface',
            quality: 'custom',
            resolution: 1,
            lodTolerance: Tolerance,
            tryUseGpu: true,
            lodFade,
            // the copies a few pixels across: their octahedra from a pixel on, their grids' band before
            lodFarPixels: 1,
          };
          const repr = await plugin
            .build()
            .to(slots)
            .apply(ParticlesRepresentation3D, {
              type: { name: 'target', params: { lodFadeBy, structure } },
              sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
            } as never)
            .commit();
          for (let k = 0; k < 4; ++k) await frame();
          const { center, radius } = canvas.boundingSphere;
          const objects = repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[];
          const paged = objects.filter(
            (o) =>
              isMergedRenderObject(o) && !!(o as { merged?: { source?: { paged?: unknown } } }).merged?.source?.paged,
          ).length;
          const images: number[][] = [];
          for (const d of views) {
            // from the side and above: the copies over a range of distances, across their levels' boundaries
            canvas.camera.setState({
              target: Vec3.clone(center),
              position: Vec3.add(Vec3(), center, Vec3.create(0, -radius * d, radius * d * 0.6)),
              up: Vec3.create(0, 0, 1),
            });
            // the finer levels its copies want made (told once a while, `MergedWantsTimes`), then drawn alike twice
            let last: number[] = [];
            for (let k = 0; k < 20; ++k) {
              await frame();
              await new Promise((r) => setTimeout(r, ByInstanceMs + RetellMs + 50));
              const next = await frame();
              if (k > 2 && next.every((v, i) => v === last[i])) break;
              last = next;
            }
            images.push(last);
          }
          await plugin.build().delete(repr.ref).commit();
          return { images, paged };
        };
        const views = [0.5, 1];
        const sharp = await draw(0, views);
        const band = await draw(0.3, views);
        // the band by each fragment's distance (`levelBandAt`): the change sweeping through a copy
        const byFragment = await draw(0.3, views, 'fragment');
        // a page store's surfaces (the cull writes the band), not objects of their own
        expect(band.paged).toBeGreaterThan(0);
        expect(byFragment.paged).toBeGreaterThan(0);
        const sums = { mixed: [0, 0, 0], filled: [0, 0, 0], holes: [0, 0, 0] };
        for (let v = 0; v < views.length; ++v) {
          for (const [k, image] of [sharp.images[v], band.images[v], byFragment.images[v]].entries()) {
            sums.mixed[k] += countMixedBlocks(getTintLevels(image));
            const { filled, holes } = getCoverage(image);
            sums.filled[k] += filled;
            sums.holes[k] += holes;
          }
          if (BandOut) {
            mkdirSync(BandOut, { recursive: true });
            writeFileSync(join(BandOut, `band-0-view${v}.png`), png(new Uint8Array(sharp.images[v]), Size, Size));
            writeFileSync(join(BandOut, `band-0.3-view${v}.png`), png(new Uint8Array(band.images[v]), Size, Size));
            writeFileSync(
              join(BandOut, `band-0.3-fragment-view${v}.png`),
              png(new Uint8Array(byFragment.images[v]), Size, Size),
            );
          }
        }
        // the band's dither: many more blocks of two levels' pixels than the edges between copies alone (8 to 70 here)
        expect(sums.mixed[1]).toBeGreaterThan(2 * sums.mixed[0] + 20);
        // its pixels split, none dropped: no more holes than without (3 and 8 of 4,500 pixels here), about as much
        // drawn (a band's copy partly at its coarser level's surface, a bit smaller: 3 % less here)
        expect(sums.holes[1]).toBeLessThanOrEqual(sums.holes[0] + 5);
        expect(Math.abs(sums.filled[1] / sums.filled[0] - 1)).toBeLessThan(0.1);
        // by each fragment's distance alike: a dither of two levels, none dropped
        expect(sums.mixed[2]).toBeGreaterThan(2 * sums.mixed[0] + 20);
        expect(sums.holes[2]).toBeLessThanOrEqual(sums.holes[0] + 5);
        expect(Math.abs(sums.filled[2] / sums.filled[0] - 1)).toBeLessThan(0.1);
        console.log('band mixed, holes, filled', JSON.stringify(sums));
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    180_000,
  );

  it(
    "takes a large copy's band by its fragments: its near part at one level while its far part is at the other",
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, withTargets } = await createScene(1);
      try {
        const canvas = plugin.canvas3d!;
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          renderer: { ...canvas.props.renderer, debugLevels: true },
        });
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        const tiles = await plugin.build().to(withTargets).apply(ParticleTileSetFromList, { cells: 2 }).commit();
        const slots = await plugin
          .build()
          .to(tiles.ref)
          .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids: '0-7' } }, frame: 0, slots: true })
          .commit();
        /**
         * the copy as a Gaussian surface with levels nearer than the other tests' (a tolerance of 4: the copy large on
         * screen at a boundary) and a wide band taken by `lodFadeBy`: its images at `views`
         */
        const draw = async (views: number[], lodFadeBy: string) => {
          const structure = {
            type: 'gaussian-surface',
            quality: 'custom',
            resolution: 1,
            lodTolerance: 4,
            tryUseGpu: true,
            lodFade: 0.9,
          };
          const repr = await plugin
            .build()
            .to(slots)
            .apply(ParticlesRepresentation3D, {
              type: { name: 'target', params: { lodFadeBy, structure } },
              sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
            } as never)
            .commit();
          for (let k = 0; k < 4; ++k) await frame();
          const { center, radius } = canvas.boundingSphere;
          const images: number[][] = [];
          for (const d of views) {
            // from the side and above: the copy's rows over its depth
            canvas.camera.setState({
              target: Vec3.clone(center),
              position: Vec3.add(Vec3(), center, Vec3.create(0, -radius * d, radius * d * 0.6)),
              up: Vec3.create(0, 0, 1),
            });
            let last: number[] = [];
            for (let k = 0; k < 20; ++k) {
              await frame();
              await new Promise((r) => setTimeout(r, ByInstanceMs + RetellMs + 50));
              const next = await frame();
              if (k > 2 && next.every((v, i) => v === last[i])) break;
              last = next;
            }
            images.push(last);
          }
          await plugin.build().delete(repr.ref).commit();
          return images;
        };
        const views = [0.75, 1, 1.25, 1.5, 2, 2.5, 3];
        const byInstance = await draw(views, 'instance');
        const byFragment = await draw(views, 'fragment');
        const split = (image: number[]) => getRowSplit(getTintLevels(image));
        const instanceSplits = byInstance.map(split);
        const fragmentSplits = byFragment.map(split);
        const holes = [byInstance, byFragment].map((images) => images.reduce((n, i) => n + getCoverage(i).holes, 0));
        const gap = (r: { top: number; bottom: number }) => Math.abs(r.top - r.bottom);
        // by the copy one share over all of it: its near and far rows split alike (within 0.04 here)
        for (const r of instanceSplits) expect(gap(r)).toBeLessThan(0.08);
        // by each fragment's distance the change sweeps through it: its far rows more at the coarser level (0.16 to
        // 0.27 apart where the copy is in the band here)
        expect(fragmentSplits.filter((r) => gap(r) > 0.12).length).toBeGreaterThanOrEqual(2);
        // none dropped by both sides: a few pixels where the coarser surface's fragments are a little deeper (8 of
        // 26,000 here)
        expect(holes[1]).toBeLessThanOrEqual(holes[0] + 20);
        console.log('large copy splits, holes', JSON.stringify({ instanceSplits, fragmentSplits, holes }));
        if (BandOut) {
          mkdirSync(BandOut, { recursive: true });
          views.forEach((_, v) => {
            writeFileSync(join(BandOut, `large-instance-view${v}.png`), png(new Uint8Array(byInstance[v]), Size, Size));
            writeFileSync(join(BandOut, `large-fragment-view${v}.png`), png(new Uint8Array(byFragment[v]), Size, Size));
          });
        }
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    180_000,
  );
});

/**
 * Of the pixels of `levels` (`Size` square) at the lowest level drawn and the one above it: the coarser's share in
 * the image's top half of those rows and in its bottom half, and how many pixels
 */
function getRowSplit(levels: Int8Array) {
  let lo = 6;
  for (const l of levels) if (l >= 0 && l < lo) lo = l;
  let first = Size;
  let last = -1;
  for (let k = 0; k < levels.length; ++k) {
    if (levels[k] !== lo && levels[k] !== lo + 1) continue;
    const y = Math.floor(k / Size);
    first = Math.min(first, y);
    last = Math.max(last, y);
  }
  const mid = (first + last) / 2;
  const n = [0, 0];
  const coarse = [0, 0];
  for (let k = 0; k < levels.length; ++k) {
    if (levels[k] !== lo && levels[k] !== lo + 1) continue;
    const h = Math.floor(k / Size) < mid ? 0 : 1;
    n[h]++;
    if (levels[k] === lo + 1) coarse[h]++;
  }
  return {
    lo,
    top: n[0] ? +(coarse[0] / n[0]).toFixed(2) : 0,
    bottom: n[1] ? +(coarse[1] / n[1]).toFixed(2) : 0,
    n: n[0] + n[1],
  };
}
