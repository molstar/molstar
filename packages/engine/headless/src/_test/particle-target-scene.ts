/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// each a file of its own: CI's shards are by file, and one file of them all took longer than a whole shard of the others.

import { getVertexArenas } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { readFileSync } from 'node:fs';
import { expect } from 'vitest';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { StateSelection } from '@molstar/core/state';
import { Asset } from '@molstar/core/util/assets';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { LevelsOnDemandTimes } from '@molstar/graphics/repr/levels-on-demand';
import { getMergedMembers, type GraphicsRenderObject, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { BlobSurfaceTargetLevelGrids } from '@molstar/graphics/repr/particles/representation/target/blob-surface';
import { GaussianSurfaceTargetGpuLevelGrids } from '@molstar/graphics/repr/particles/representation/target/surface-gpu-levels';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlePackProvider } from '@molstar/engine/state/formats/particles/pack';
import { writeParticlePack } from '@molstar/model/formats/particles/pack';
import { type ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { createStructureSiteTrace } from '@molstar/model/formats/particles/site-trace';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { RelionStarParticlesProvider } from '@molstar/engine/state/formats/particles/star';
import { ParticleListWithTargets } from '@molstar/engine/state/transforms/particles/ops';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { defaultImagePassParams } from '@molstar/engine-headless/screenshot';
import { stepClock } from './step-clock.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

const readExample = (name: string) => readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url));

export const Size = 128;
// small blobs: crambin still a surface at the coarsest grid
export const Blob = { quality: 'custom', resolution: 1, blobSize: 8 };
// a level from where it is off by half a pixel: the levels spread over the list's own size at the image's
export const Tolerance = 0.5;
/**
 * The particles of a test whose views are by the list's own size (its radius, a copy in it) and that holds on a part of
 * the list as on the whole: every frame draws every copy, and CI's software renderer took a minute or two a test with
 * the 300 (a mesh made on the CPU at each). The tests that count the copies of a level, or the levels a view inside a
 * copy makes, keep the whole list: on CI a view made the coarsest level alone on the part.
 */
export const Part = 60;
/** how far a copy of a target's sites is off the one before (Å): `createPack` */
const CopyStep = 12;

/** frames a view settles in, at most (`settle`): from making to drawing its levels about ten */
const SettleFrames = 60;

export interface DrawOptions {
  /** the time passed before each view after the first (ms) */
  readonly pause?: number;
  /** a copy the view jumps inside after the views: the one frame drawn then (`first`), and one once settled */
  readonly jump?: number;
  /** after the jump, the view back at this distance and kept there past the let-go cooldown, settled */
  readonly leave?: number;
  /** images from this distance on are of 16 samples: copies under a pixel across there, most missed by one sample */
  readonly samplesFrom?: number;
  /**
   * before the view of each distance (or from inside each copy) is set: with the representation, the view's index and
   * what updates the state's `structure` params by `change`
   */
  onView?(
    representation: {
      setLevelsHeld(held: boolean): void;
      renderObjects: readonly unknown[];
      createOrUpdate(props: object): { run(): Promise<void> };
    },
    index: number,
    update: (change: object) => Promise<void>,
  ): void | Promise<void>;
}

/**
 * 300 particles with crambin as their target, drawn as blob surfaces of `structure` (the target params); the list's
 * first `particles` alone where a test is about a target, not the copies: every frame draws every copy (a tube of 48
 * chains at 300 particles is seconds a frame on a software renderer, as CI's). Its time passes as told (`stepClock`);
 * `close` at the end
 */
export async function createScene(particles?: number) {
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
  // a frame its one sample: a view at rest draws no more of them
  canvas.setProps({
    camera: { ...canvas.props.camera, mode: 'perspective' },
    multiSample: { ...canvas.props.multiSample, mode: 'off' },
  });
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
  let packed: ReturnType<typeof createPack> | undefined;
  const usePack = async () => {
    packed ??= createPack();
    const { list, count } = await packed;
    source = list;
    return count;
  };
  /** the list with the structure as its target again */
  const useStructure = () => {
    source = withTargets;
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

  const clock = stepClock();
  const close = async () => {
    plugin.dispose();
    await clock.stop();
  };
  let time: number = now();
  const { pending } = canvas.graphics.resources;
  /** one frame of the canvas, drawn whatever changed */
  const drawFrame = () => {
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
  };
  /** one frame of the canvas, whatever it makes: its pixels */
  const frame = async () => {
    drawFrame();
    const { drawTarget } = plugin.renderer.canvas3dContext!.passes.draw;
    return Array.from(await canvas.graphics.readRenderTarget(drawTarget, 0, 0, Size, Size));
  };
  /**
   * The view drawn by the canvas as it asks for frames, till it asks for none: what the view wants made and drawn. A
   * view that moved is told for its copies' levels once a while at most, one left at once as the work is waited for
   */
  const settle = async () => {
    drawFrame();
    let drew = true;
    const sub = canvas.didDraw.subscribe(() => (drew = true));
    try {
      // (a level made in a turn after the frame: two without a draw)
      for (let k = 0, still = 0; still < 2; ++k) {
        if (k === SettleFrames) throw new Error(`the view not at rest after ${SettleFrames} frames`);
        await pending.whenReady();
        await clock.pass(16);
        drew = false;
        canvas.commit(true);
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        still = drew ? 0 : still + 1;
      }
    } finally {
      sub.unsubscribe();
    }
  };
  /** the image pass' image: waits for the levels its view wants */
  const raw = async (samples = false) => {
    const multiSample = defaultImagePassParams().multiSample!;
    plugin.renderer.imagePass.setProps({ multiSample: { ...multiSample, mode: samples ? 'on' : 'off' } });
    return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
  };
  const image = async (samples = false) => {
    await settle();
    return raw(samples);
  };
  let center: Vec3 | undefined;
  let radius = 0;
  /** the view from inside the copy at a particle: the near plane through it */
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
    { pause = 0, jump, onView, leave, samplesFrom = Infinity }: DrawOptions = {},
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
        images.push(await image());
      }
    }
    for (let i = 0; i < distances.length; ++i) {
      const d = distances[i];
      await onView?.(repr.cell!.obj!.data.repr as never, i, update);
      if (pause > 0 && d !== distances[0]) await clock.pass(pause);
      canvas.camera.setState({
        target: center,
        position: Vec3.add(Vec3(), center, Vec3.create(0, 0, radius * d)),
        up: Vec3.create(0, 1, 0),
      });
      images.push(await image(d >= samplesFrom));
    }
    let first: number[] | undefined;
    let settled: number[] | undefined;
    if (jump !== undefined) {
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
      await settle();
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
      await settle();
      await clock.pass(LevelsOnDemandTimes.letGoCooldownMs + 100);
      await settle();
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
    canvas.setProps({ renderer: { ...canvas.props.renderer, drawLists } });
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
      drawFrame();
      await pending.whenReady();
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
   * structure's params: the pixels filled before, by each of the canvas' frames while the update runs, and after, in the
   * middle of the image (half its width and height), that copy's alone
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
    await settle();
    const passes = plugin.renderer.canvas3dContext!.passes;
    const frame = async () => {
      // what is compiled for a frame: one waiting for it draws nothing, the canvas showing the one before
      await pending.whenReady();
      drawFrame();
      const { drawTarget } = passes.draw;
      return filled(
        Array.from(await canvas.graphics.readRenderTarget(drawTarget, Size / 4, Size / 4, Size / 2, Size / 2)),
      );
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
    await settle();
    const after = await frame();
    await plugin.build().delete(repr.ref).commit();
    return { before, during, after };
  };
  /**
   * The targets drawn as `type` with `structure`, the copy at `particle` seen from outside: the picks over a grid of
   * its pixels (their group and the copy picked)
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
    await settle();
    const points: Vec2[] = [];
    for (let y = 2; y < Size; y += 4) for (let x = 2; x < Size; x += 4) points.push(Vec2.create(x, y));
    const data = repr.cell!.obj!.data.repr as { getLoci(id: PickingId): unknown };
    const ids = (await canvas.queryIds(points)).filter((id) => id !== undefined);
    const picks = ids.map((id) => ({ group: id.groupId, loci: data.getLoci(id) }));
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
    const first = await raw();
    const settled = await image();
    await plugin.build().delete(repr.ref).commit();
    return { first, settled };
  };
  const firstTarget = (withTargets.cell!.obj!.data as ParticleList).targetMapping!.get(targetId)!;
  if (firstTarget.kind !== 'structure') throw new Error('a structure target expected');
  const { structure } = firstTarget;
  return {
    plugin,
    clock,
    close,
    settle,
    frame,
    errors,
    draw,
    frames,
    usePack,
    useStructure,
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
export const getHeldSurfaces = async (plugin: { canvas3d?: { graphics: unknown } }) => {
  for (let i = 0; i < 2; ++i) await new Promise((resolve) => setTimeout(resolve, 0));
  const { compute } = plugin.canvas3d!.graphics as GraphicsContext;
  return getVertexArenas(compute!).reduce((n, arena) => n + arena.surfaces, 0);
};
/** the surfaces the members of `objects` draw at their levels, at most: a finer level not made is the next coarser's */
export const getSurfaceCount = (objects: readonly GraphicsRenderObject[]) => {
  let n = 0;
  for (const o of objects) {
    for (const m of isMergedRenderObject(o) ? getMergedMembers(o) : [o]) {
      const levels = (m.values as { lodLevels?: { ref: { value: LodLevelsValue } } }).lodLevels?.ref.value;
      n = Math.max(n, levels?.isoBases ? new Set(levels.isoBases).size : 1);
    }
  }
  return n;
};
export const differing = (a: number[], b: number[]) => {
  let n = 0;
  for (let i = 0; i < a.length; i += 4) {
    if (Math.abs(a[i] - b[i]) > 12 || Math.abs(a[i + 1] - b[i + 1]) > 12 || Math.abs(a[i + 2] - b[i + 2]) > 12) n += 1;
  }
  return n;
};
export const covered = (a: number[]) => {
  let n = 0;
  for (let i = 0; i < a.length; i += 4) if (a[i] !== a[0] || a[i + 1] !== a[1] || a[i + 2] !== a[2]) n += 1;
  return n;
};

export const grids = BlobSurfaceTargetLevelGrids;
// crambin's coarsest level: the grid after it leaves too little of it, and is the one before's
export const Coarsest = 10;
/** the grids of its surface made on the GPU: to 8 Å, coarser ones capped to it (`capSurfaceLevels`), not made again */
export const KeptGrids = GaussianSurfaceTargetGpuLevelGrids.indexOf(8) + 1;

/** Options of a target's surface to be drawn over (`createOptionsScene`) */
export interface OptionsCase {
  readonly name: string;
  readonly structure: object | ((graphics: GraphicsContext) => object);
  /** of the objects drawn */
  readonly type: string;
  /** coarse for the target, its octahedron near too */
  readonly coarse?: boolean;
  /** the CPU's by other options */
  readonly reference?: object;
}

/**
 * The list with targets drawn as `type` by a case's options (with `base`): a structure (`isPacked`: a pack's sites) off
 * the page store, a pack's sites on it. `expectDrawn`: from afar every copy drawn, near one the surface made on the CPU
 * at its one grid, all let go at the end. One scene for the cases of a file
 */
export async function createOptionsScene(type: string, base: object, isPacked = false) {
  const { plugin, close, errors, draw, list, usePack, useStructure } = await createScene(Part);
  const { camera, graphics } = plugin.canvas3d!;
  // the view's center by the first list drawn; its copies' places by the second's camera
  await draw({}, [2.6], {}, [0], 'spacefill');
  await draw({}, [2.6], {}, [0], 'spacefill');
  // set back before each list: the jump's clips the copies about its own
  const { radius, radiusMax } = camera.state;
  const { coordinates, count } = list.cell!.obj!.data;
  const centers = Array.from({ length: count }, (_, i) => {
    const [x, y] = camera.project(Vec4(), GridPositions.get(coordinates, i, Vec3()) as Vec3);
    return [Math.floor(x), Math.floor(y)];
  });
  /** the list from afar, then jumped to a copy */
  const drawCase = (structure: object, params = {}) => {
    camera.setState({ radius, radiusMax });
    const custom = { quality: 'custom', resolution: 1, tryUseGpu: true, lodTolerance: Tolerance, lodFarPixels: 1 };
    return draw({ ...custom, ...base, ...structure }, [2.6], params, [0], type, { jump: 0, samplesFrom: 2 });
  };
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
  /** what a case that failed left, not the next one's: its list drawn, its errors */
  const clearFailed = async () => {
    const drawn = plugin.state.data.select(StateSelection.Generators.ofTransformer(ParticlesRepresentation3D));
    for (const { transform } of drawn) await plugin.build().delete(transform.ref).commit();
    errors.length = 0;
  };
  let failed = false;
  const expectDrawn = async (c: OptionsCase) => {
    // after a failed case alone: else what comes late, the scene's errors and the last case's, fails this one
    if (failed) await clearFailed();
    failed = true;
    const held = await getHeldSurfaces(plugin);
    const structure = typeof c.structure === 'function' ? c.structure(graphics as GraphicsContext) : c.structure;
    useStructure();
    // the surface near: the CPU's at its one grid
    const cpu = c.coarse
      ? undefined
      : await drawCase({ ...(c.reference ?? structure), tryUseGpu: false, lodTolerance: 0 });
    const expected = cpu && getDark(cpu.settled!);
    if (isPacked) await usePack();
    for (const params of [{}, { pageStore: 'on' }]) {
      if ('pageStore' in params) await usePack();
      const { objects, images, first, settled } = await drawCase(structure, params);
      const label = JSON.stringify({ ...params, ...structure });
      expect([...new Set(objects)], label).toEqual([c.type]);
      expect(getMissing(images[0]), label).toEqual([]);
      expect(getDark(first!), label).toBeGreaterThan(100);
      if (expected === undefined) expect(getDark(settled!), label).toBeGreaterThan(1000);
      else expect(Math.abs(getDark(settled!) / expected - 1), label).toBeLessThan(0.15);
    }
    expect(await getHeldSurfaces(plugin)).toBe(held);
    expect(errors).toEqual([]);
    failed = false;
  };
  return { expectDrawn, close };
}
