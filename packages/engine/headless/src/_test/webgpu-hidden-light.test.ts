/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { arraySum } from '@molstar/core/util/array';
import { Clip } from '@molstar/core/util/clip';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { HiZPass } from '@molstar/graphics/canvas3d/passes/hi-z';
import type { IlluminationProps } from '@molstar/graphics/canvas3d/passes/params';
import type { TracingPass } from '@molstar/graphics/canvas3d/passes/tracing';
import type { ClipStorageValues } from '@molstar/graphics/gl/clip-storage';
import { type OccluderGrid, type SceneOccluder, setOccluderGrid } from '@molstar/graphics/gl/occluder-grid';
import { ParticleDensityGrid } from '@molstar/model/model/particles/particle-tile-opaque';
import { Particle } from '@molstar/model/model/particles/particle-list';
import { createAtomRays, spherePoint } from './exact-light.js';
import { createMolecule, isOnStore, readImage, stubImageData, withTargetRepr } from './target-sheet.js';
import {
  type Atom,
  type AtomDrawing,
  Coarse,
  comeCloser,
  createTicks,
  getTracingPass,
  showAtoms,
  traceAtoms,
} from './traced-light.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// Illumination where a density grid tells how crowded the space behind the fronts is (`effects.md §4`): the rays that run
// there are stopped as by what the grid says, in place of by all that is behind a front.

const Size = { width: 128, height: 128 };

/** One atom seen through a hole in a layer before it: rays from it to the sides run behind the layer */
const Hole: readonly Atom[] = [
  { position: [0, 0, -15], color: Color(0xffffff) },
  ...Array.from({ length: 25 }, (_, i) => [((i % 5) - 2) * 4.6, (Math.floor(i / 5) - 2) * 4.6] as const)
    .filter(([x, y]) => Math.abs(x) > 1 || Math.abs(y) > 1)
    .map(([x, y], i): Atom => ({ position: [x, y, 0], color: Color.fromRgb(20 + 9 * i, 0, 90) })),
];

/** How far behind its front a surface blocks every ray: spacefill, of a density of 0.5 */
const FrontThickness = 5;

/** What the shader takes a density times (`HiddenDensity`) */
const Factor = 3;

/** A grid around `Hole`, its cells' density `get`'s of their place */
function createGrid(get: (x: number, y: number, z: number) => number, dimensions: OccluderGrid['dimensions']) {
  const [nx, ny, nz] = dimensions;
  const density = new Float32Array(nx * ny * nz);
  for (let i = 0; i < density.length; ++i) {
    density[i] = get(i % nx, Math.floor(i / nx) % ny, Math.floor(i / nx / ny));
  }
  return { min: Vec3.create(-16, -16, -25), max: Vec3.create(16, 16, 5), dimensions, density } satisfies OccluderGrid;
}

const createEven = (density: number) => createGrid(() => density, [1, 1, 1]);

/** The density at `p`, between the centers of the cells */
function sampleGrid({ min, max, dimensions, density }: OccluderGrid, p: Vec3) {
  const at = [0, 1, 2].map((k) => ((p[k] - min[k]) / (max[k] - min[k])) * dimensions[k] - 0.5);
  if (at.some((v, k) => v < -0.5 || v > dimensions[k] - 0.5)) return 0;
  let sum = 0;
  for (let i = 0; i < 8; ++i) {
    let weight = 1;
    const [x, y, z] = at.map((v, k) => {
      const next = (i >> k) & 1;
      const f = v - Math.floor(v);
      weight *= next ? f : 1 - f;
      return Math.min(Math.max(Math.floor(v) + next, 0), dimensions[k] - 1);
    });
    sum += weight * density[(z * dimensions[1] + y) * dimensions[0] + x];
  }
  return sum;
}

/**
 * The share of an even light from all around that reaches the pixels of `Hole`'s first atom, where what a pixel shows is
 * as thick as `FrontThickness` and the space behind it is as dense as `grid` says, by each pixel
 */
function castThrough(plugin: HeadlessPluginContext, grid: OccluderGrid, pixels: readonly { x: number; y: number }[]) {
  const { camera } = plugin.canvas3d!;
  const { viewport, projection } = camera;
  const rays = createAtomRays(camera, Hole);
  const toWorld = Mat4.invert(Mat4(), camera.view);
  const [direction, p, world] = [Vec3(), Vec3(), Vec3()];
  const [count, step] = [96, 0.5];
  const toView = (v: number, size: number) => Math.min(Math.max(v * size - 0.5, 0), size - 1);
  return pixels.map(({ x, y }) => {
    const point = rays.getPoint(x, y)!;
    let open = 0;
    for (let i = 0; i < count; ++i) {
      Vec3.normalize(direction, Vec3.add(direction, point.normal, spherePoint(direction, i, count)));
      let depth = 0;
      for (let t = step; t < 60 && depth < 20; t += step) {
        Vec3.scaleAndAdd(p, point.position, direction, t);
        // (past the border what the border shows)
        const u = ((p[0] * projection[0]) / -p[2] - projection[8]) * 0.5 + 0.5;
        const v = 0.5 - ((p[1] * projection[5]) / -p[2] - projection[9]) * 0.5;
        const front = rays.getPoint(toView(u, viewport.width), toView(v, viewport.height));
        const behind = front ? front.position[2] - p[2] : 0;
        if (behind <= 0.2) continue;
        if (behind < FrontThickness) depth = Infinity;
        else depth += Factor * step * sampleGrid(grid, Vec3.transformMat4(world, p, toWorld));
      }
      open += Math.exp(-depth) / count;
    }
    return open;
  });
}

const mean = (a: readonly number[]) => arraySum(a as number[]) / a.length;

describe.skipIf(!WebGPU.module)('light by a density grid on WebGPU', () => {
  afterEach(() => void vi.restoreAllMocks());

  /** what `f` draws has `occluder`, whatever the scene's objects have */
  async function withOccluder<T>(occluder: SceneOccluder, f: () => Promise<T>) {
    const { setOccluder } = HiZPass.prototype;
    const spy = vi.spyOn(HiZPass.prototype, 'setOccluder').mockImplementation(function (this: HiZPass) {
      setOccluder.call(this, occluder.grid, occluder.clip, occluder.range);
    });
    try {
      return await f();
    } finally {
      spy.mockRestore();
    }
  }

  /** `Hole` by an even light from all around, `rays` a pixel; its first atom's pixels */
  async function traceHole(
    plugin: HeadlessPluginContext,
    occluder: SceneOccluder,
    props: Partial<IlluminationProps> & Pick<AtomDrawing, 'typeParams'>,
  ) {
    await plugin.clear();
    const lighting = { lights: [], ambientIntensity: 1, shadowEnable: false };
    const options = { ...lighting, closer: 0.5, rays: 32, frontThickness: FrontThickness, ...props };
    const [pixels] = (await withOccluder(occluder, () => traceAtoms(plugin, Hole, options)))!;
    expect(pixels.length).toBeGreaterThan(100);
    return pixels;
  }

  const Always = [0, Infinity] as const;

  it('stops the rays behind a front as the density along their way does', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const shares: number[] = [];
      for (const density of [0, 0.02, 1]) {
        const grid = createEven(density);
        const pixels = await traceHole(plugin, { grid, range: Always }, {});
        const some = pixels.filter((_, i) => i % 4 === 0);
        const open = mean(some.map((q) => q.open));
        const exact = mean(castThrough(plugin, grid, some));
        shares.push(open);
        // 0.03 at most
        expect(Math.abs(open - exact), `density ${density}`).toBeLessThan(0.04);
      }
      expect(shares[0] - shares[1]).toBeGreaterThan(0.1);
      expect(shares[1] - shares[2]).toBeGreaterThan(0.1);
    } finally {
      plugin.dispose();
    }
  });

  it('takes a surface for as thick as its material is dense', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const trace = async (frontThickness: number, density: number) => {
        const occluder = { grid: createEven(0.02), range: Always };
        const pixels = await traceHole(plugin, occluder, { frontThickness, typeParams: { density } });
        return mean(pixels.map((q) => q.open));
      };
      // (the layer seen through itself where it is thin)
      const [thick, thin] = [await trace(10, 1), await trace(10, 0.2)];
      expect(thin - thick).toBeGreaterThan(0.05);
      expect(await trace(50, 0.2)).toBeCloseTo(thick, 4);
    } finally {
      plugin.dispose();
    }
  });

  it('takes each place for as dense as its cell', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      // the right side dense, the upper back too: all axes told apart, the slices in rows of three
      const grid = createGrid((x, y, z) => (x === 1 ? 0.06 : 0) + (y === 2 && z < 3 ? 0.06 : 0), [2, 3, 5]);
      const pixels = await traceHole(plugin, { grid, range: Always }, { rays: 64 });
      const [cx, cy] = [mean(pixels.map((q) => q.x)), mean(pixels.map((q) => q.y))];
      const exact = castThrough(plugin, grid, pixels);
      const quarters = [0, 1, 2, 3].map((k) => {
        const of = pixels.flatMap((q, i) => (+(q.x > cx) + 2 * +(q.y > cy) === k ? [i] : []));
        return [mean(of.map((i) => pixels[i].open)), mean(of.map((i) => exact[i]))];
      });
      for (const [open, cast] of quarters) expect(Math.abs(open - cast)).toBeLessThan(0.05);
      const cast = quarters.map((q) => q[1]);
      expect(Math.max(...cast) - Math.min(...cast), cast.join()).toBeGreaterThan(0.08);
    } finally {
      plugin.dispose();
    }
  });

  /** the clip values of an object cut by a sphere `size` across at `x` */
  function clipBySphere(x: number, size: number): ClipStorageValues {
    const defaults = PD.getDefaultValues(Clip.Params.objects.element);
    const sphere = { type: 'sphere', position: Vec3.create(x, 0, 0), scale: Vec3.create(size, size, size) } as const;
    const { objects } = Clip.getClip({ variant: 'pixel', objects: [{ ...defaults, ...sphere }] });
    return {
      dClipObjects: ValueCell.create(true),
      dClipVariant: ValueCell.create('pixel'),
      dClipping: ValueCell.create(false),
      uClipObjectCount: ValueCell.create(objects.count),
      uClipObjectFrame: ValueCell.create(objects.frame),
      uClipObjectShape: ValueCell.create(objects.shape),
    };
  }

  it('stops no ray by what is cut away or not drawn at its distance', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const trace = (density: number, o: Partial<SceneOccluder> = {}) =>
        traceHole(plugin, { grid: createEven(density), range: Always, ...o }, { rays: 4 });
      const [none, all] = [await trace(0), await trace(1)];
      expect(all).not.toEqual(none);
      expect(await trace(1, { clip: clipBySphere(0, 300) })).toEqual(none);
      expect(await trace(1, { clip: clipBySphere(500, 300) })).toEqual(all);
      expect(await trace(1, { range: [0, 1] })).toEqual(none);
      expect(await trace(1, { range: [1000, Infinity] })).toEqual(none);
      expect(await trace(1, { range: [1, 1000] })).toEqual(all);
    } finally {
      plugin.dispose();
    }
  });

  /** The light after four iterations, and how often how far back everything reaches was drawn for it */
  async function traceFrames(plugin: HeadlessPluginContext, frame: (anew?: boolean) => Promise<void>) {
    const tracing = getTracingPass(plugin)!;
    const thickness = vi.spyOn(tracing as unknown as { renderThickness: TracingPass['render'] }, 'renderThickness');
    await frame(true);
    for (let i = 1; i < 4; ++i) await frame();
    // (what is only prepared aside)
    const drawn = thickness.mock.calls.filter(([b]) => b.drawing).length;
    thickness.mockRestore();
    const { array } = await plugin.canvas3d!.graphics.readTextureData(tracing.accumulateTarget.texture);
    return { light: Array.from(array), drawn };
  }

  const Lighting = { rendersPerFrame: [1, 1] as [number, number], targetFps: 0, denoise: false, maxIterations: 3 };

  /** `Hole` shown, `density` around it told by its object itself */
  async function showCrowded(plugin: HeadlessPluginContext, density = 0.05) {
    await showAtoms(plugin, Hole, { ...Lighting, frontThickness: FrontThickness });
    const canvas = plugin.canvas3d!;
    canvas.commit(true);
    const [{ state }] = canvas.getRenderObjects();
    return { canvas, setCrowded: (is: boolean) => setOccluderGrid(state, is ? createEven(density) : undefined) };
  }

  it('draws no thickness then, and all as before where `occluderGrid` is off', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const { canvas, setCrowded } = await showCrowded(plugin);
      const { frame, warmUp } = createTicks(plugin);
      const trace = async () => {
        await warmUp();
        return traceFrames(plugin, frame);
      };
      const plain = await trace();
      expect(plain.drawn).toBe(1);
      setCrowded(true);
      const crowded = await trace();
      expect(crowded.drawn).toBe(0);
      expect(crowded.light).not.toEqual(plain.light);
      canvas.setProps({ hiZ: { ...canvas.props.hiZ, occluderGrid: false } });
      expect(await trace()).toEqual(plain);
      canvas.setProps({ hiZ: { ...canvas.props.hiZ, occluderGrid: true } });
      expect(await trace()).toEqual(crowded);
      // as thick as set, whatever is hidden
      canvas.setProps({ illumination: { ...canvas.props.illumination, thicknessMode: 'fixed' } });
      const fixed = await trace();
      expect(fixed.drawn).toBe(0);
      setCrowded(false);
      expect(await trace()).toEqual(fixed);
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('goes back to the thickness without a pipeline to compile', { tags: ['medium'] }, async () => {
    // a context of its own: what it compiles
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size, { own: true });
    try {
      const { canvas, setCrowded } = await showCrowded(plugin);
      canvas.setAttribs({ warmUp: false });
      setCrowded(true);
      await createTicks(plugin).warmUp();
      await canvas.prepare();
      const { pending } = canvas.graphics.resources;
      const before = pending.trackedCount;
      setCrowded(false);
      await createTicks(plugin).frame(true);
      expect(pending.trackedSince(before).filter((l) => l.startsWith('pipeline '))).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('lights an image as the canvas, whole and in tiles', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const { canvas, setCrowded } = await showCrowded(plugin, 1);
      comeCloser(plugin);
      const { imagePass } = plugin.renderer;
      const { illumination, multiSample, postprocessing } = canvas.props;
      imagePass.setProps({ illumination, multiSample, postprocessing });
      stubImageData();
      const { frame, warmUp } = createTicks(plugin);
      const { width, height } = Size;
      /** the light of the canvas, of an image and of one in tiles: the pixels' mean */
      const read = async () => {
        await warmUp();
        await frame(true);
        for (let i = 1; i < 8; ++i) await frame();
        const images = [await readImage(canvas)];
        for (const maxTargetSize of [undefined, 96]) {
          const { data, grid } = await imagePass.getPixels(SyncRuntimeContext, width, height, { maxTargetSize });
          expect(grid.tiles.length > 1).toBe(!!maxTargetSize);
          images.push(data);
        }
        return images.map((data) => mean(Array.from(data).filter((_, i) => i % 4 === 0)));
      };
      const plain = await read();
      setCrowded(true);
      const crowded = await read();
      const change = crowded.map((light, i) => light - plain[i]);
      expect(Math.abs(change[0]), change.join()).toBeGreaterThan(0.4);
      for (const c of change) expect(Math.abs(c / change[0] - 1), change.join()).toBeLessThan(0.15);
    } finally {
      plugin.dispose();
    }
  });

  it('lights an image by what was there as it began, whatever the canvas draws', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const { canvas, setCrowded } = await showCrowded(plugin, 1);
      comeCloser(plugin);
      const { imagePass } = plugin.renderer;
      const { illumination, multiSample, postprocessing } = canvas.props;
      imagePass.setProps({ illumination, multiSample, postprocessing });
      const { graphics } = canvas;
      /** the image in tiles, the canvas drawn between their iterations, `change` before each */
      const read = async (change: (k: number) => void) => {
        setCrowded(true);
        const { tick, warmUp } = createTicks(plugin);
        await warmUp();
        const wait = graphics.waitForGpuCommandsComplete;
        let k = 0;
        const spy = vi.spyOn(graphics, 'waitForGpuCommandsComplete').mockImplementation(async () => {
          change(k++);
          canvas.requestDraw();
          tick();
          await wait.call(graphics);
        });
        try {
          const options = { maxTargetSize: 96 };
          const { data } = await imagePass.getPixels(SyncRuntimeContext, Size.width, Size.height, options);
          expect(k).toBeGreaterThan(8);
          return Array.from(data);
        } finally {
          spy.mockRestore();
        }
      };
      const still = await read(() => {});
      const [{ state }] = canvas.getRenderObjects();
      expect(await read((k) => setOccluderGrid(state, createEven(k % 2)))).toEqual(still);
      expect(await read((k) => setCrowded(k % 2 === 1))).toEqual(still);
    } finally {
      plugin.dispose();
    }
  });

  it("counts nothing hidden along a shadow ray's way beneath the facets it leaves", async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const atom: Atom = { position: [0, 0, 0], color: Color(0xffffff) };
      // from the side: along many of its facets
      const lights = [{ inclination: 90, azimuth: 20, color: Color(0xffffff), intensity: 1 }];
      const light = async (density: number) => {
        await plugin.clear();
        // (as thick as the atom: past that no ray is behind it)
        const options = { closer: 0.3, rays: 8, frontThickness: 32, shadowEnable: true, typeParams: Coarse, lights };
        const occluder = { grid: createEven(density), range: Always };
        return (await withOccluder(occluder, () => traceAtoms(plugin, [atom], options)))!;
      };
      expect(await light(1)).toEqual(await light(0));
    } finally {
      plugin.dispose();
    }
  });

  it('has each target as dense as what it is drawn as, on the page store as off it', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      await plugin.init();
      const canvas = plugin.canvas3d!;
      canvas.setProps({
        multiSample: { ...canvas.props.multiSample, mode: 'off' },
        illumination: { ...canvas.props.illumination, ...Lighting, enabled: true },
      });
      // a molecule, and beside it one of no known elements and no trace
      const [molecule, other] = [createMolecule(0), createMolecule(1)];
      if (other.kind !== 'sites') throw new Error('sites expected');
      const { elements: _, trace: __, ...sites } = other.sites;
      const list = Particle.create({
        label: 'two',
        coordinates: Float32Array.of(0, 0, 0, 0, 40, 0),
        rotations: Float32Array.of(0, 0, 0, 1, 0, 0, 0, 1) as never,
        targets: Int32Array.of(0, 1),
        targetMapping: new Map([
          [0, molecule],
          [1, { ...other, sites }],
        ]),
      } as never);
      const target = Vec3.create(0, 20, 0);
      /** how many pixels are of each material density */
      const count = (structure: object, pageStore: 'on' | 'auto') =>
        withTargetRepr(
          canvas,
          { list, type: 'cartoon', structure, pageStore, target, radius: 40, props: { density: 1 } },
          async (repr) => {
            await canvas.whenLevelsMade();
            expect(isOnStore(repr)).toBe(pageStore === 'on');
            const { frame, warmUp } = createTicks(plugin);
            await warmUp();
            await traceFrames(plugin, frame);
            const { array } = await canvas.graphics.readTextureData(getTracingPass(plugin)!.colorTextureOpaque);
            const counts = { thin: 0, solid: 0, other: 0 };
            for (let i = 0; i < array.length; i += 4) {
              // the background: the first pixel's
              if ([0, 1, 2].every((k) => array[i + k] === array[k])) continue;
              const alpha = array[i + 3] / 255;
              counts[Math.abs(alpha - 0.2) < 0.01 ? 'thin' : Math.abs(alpha - 1) < 0.01 ? 'solid' : 'other'] += 1;
            }
            return counts;
          },
        );
      for (const structure of [
        { type: 'cartoon' },
        { type: 'cartoon', tryUseImpostor: false },
        { type: 'ball-and-stick', ballSize: 0.5 },
        { type: 'ball-and-stick', ballSize: 1 },
      ]) {
        for (const pageStore of ['auto', 'on'] as const) {
          const { thin, solid } = await count(structure, pageStore);
          const name = `${JSON.stringify(structure)}, page store ${pageStore}: ${thin}, ${solid}`;
          expect(thin, name).toBeGreaterThan(50);
          expect(solid, name).toBeGreaterThan(50);
        }
      }
    } finally {
      plugin.dispose();
    }
  });

  it('lights particles by their own densities, on the page store as off it', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      await plugin.init();
      const canvas = plugin.canvas3d!;
      canvas.setProps({
        multiSample: { ...canvas.props.multiSample, mode: 'off' },
        illumination: { ...canvas.props.illumination, ...Lighting, enabled: true },
      });
      // 8 x 8 x 8 molecules, seen through the gaps between them (their rows out of line)
      const side = 8;
      const count = side ** 3;
      const list = Particle.create({
        label: 'crowd',
        coordinates: Float32Array.from(
          { length: count * 3 },
          (_, v) => (Math.floor(Math.floor(v / 3) / side ** (v % 3)) % side) * 40 + 9 * Math.sin(v * 1.7),
        ),
        rotations: Float32Array.from({ length: count * 4 }, (_, i) => (i % 4 === 3 ? 1 : 0)) as never,
        targets: Int32Array.from({ length: count }, (_, i) => i % 2),
        targetMapping: new Map([0, 1].map((k) => [k, createMolecule(k, 200)] as const)),
      } as never);
      const target = Vec3.create(140, 140, 140);
      const grid = await ParticleDensityGrid.computeTask(list).run();
      expect(grid).toBeDefined();
      const trace = (pageStore: 'on' | 'auto', isCrowded: boolean) =>
        withTargetRepr(canvas, { list, type: 'spacefill', pageStore, target, radius: 120 }, async (repr) => {
          await canvas.whenLevelsMade();
          expect(isOnStore(repr)).toBe(pageStore === 'on');
          // (as a pack's objects have it)
          if (isCrowded) for (const { state } of repr.renderObjects) setOccluderGrid(state, grid);
          const { frame, warmUp } = createTicks(plugin);
          await warmUp();
          const { light, drawn } = await traceFrames(plugin, frame);
          return { light: mean(light.filter((_, i) => i % 4 === 3)), drawn };
        });
      const [plain, off, on] = [await trace('auto', false), await trace('auto', true), await trace('on', true)];
      expect([plain.drawn, off.drawn, on.drawn]).toEqual([1, 0, 0]);
      expect(Math.abs(off.light - plain.light), [plain, off, on].map((t) => t.light).join()).toBeGreaterThan(0.01);
      expect(Math.abs(on.light - off.light)).toBeLessThan(0.002);
    } finally {
      plugin.dispose();
    }
  });
});
