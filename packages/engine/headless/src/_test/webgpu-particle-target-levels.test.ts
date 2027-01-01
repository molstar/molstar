/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { getVertexArenas } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { MergedWantsTimes } from '@molstar/graphics/gl/renderable/merged-wants';
import { AutoItemClass } from '@molstar/graphics/gl/compute/cell-cull';
import { MergedCullerCounts, MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import { PagedShareCounts } from '@molstar/graphics/gl/renderable/merged-paged-culler';
import { getMergedMembers, type GraphicsRenderObject, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { GaussianSurfaceTargetLevelGrids } from '@molstar/graphics/repr/particles/representation/target/gaussian-surface';
import {
  GaussianSurfaceTargetGpuAutoGrid,
  GaussianSurfaceTargetGpuLevelGrids,
} from '@molstar/graphics/repr/particles/representation/target/surface-gpu-levels';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import { LevelsOnDemandTimes } from '@molstar/graphics/repr/levels-on-demand';
import { WebGPU } from './webgpu-module.js';
import {
  Size,
  Tolerance,
  Part,
  createScene,
  getHeldSurfaces,
  getSurfaceCount,
  differing,
  covered,
  Coarsest,
  KeptGrids,
} from './particle-target-scene.js';

/** past the time a level no view drew is let go after, and the turn it is let go in */
const LetGoMs = LevelsOnDemandTimes.letGoCooldownMs + 100;

describe.skipIf(!WebGPU.module)("a particle target's blob surface with levels of detail on WebGPU", () => {
  it(
    'draws a Gaussian surface target made on the GPU as the one made on the CPU',
    { tags: ['medium'] },
    async () => {
      const { plugin, close, errors, draw } = await createScene(Part);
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
        await close();
      }
    },
    120_000,
  );
  it(
    'makes the finer levels of a Gaussian surface target made on the GPU as a view comes near a copy',
    { tags: ['medium'] },
    async () => {
      const { plugin, close, errors, draw } = await createScene();
      try {
        const gaussian = (structure: object, distances: number[], pause = 0) =>
          draw(
            { tryUseGpu: true, quality: 'custom', resolution: 1, ...structure },
            distances,
            {},
            [0],
            'gaussian-surface',
            { pause },
          );
        // (of another file's on the same device)
        const held = await getHeldSurfaces(plugin);
        const far = 8;
        const near = 0.15;
        const grids = GaussianSurfaceTargetGpuLevelGrids;
        const coarse = (await gaussian({ lodTolerance: 0, resolution: grids[grids.length - 1] }, [far, near])).images;
        const fine = (await gaussian({ lodTolerance: 0 }, [far, near])).images;
        // far: the coarsest level alone, each target's octahedron, no grid made
        const off = await gaussian({ lodTolerance: Tolerance }, [far]);
        expect(off.objects).toEqual(['texture-mesh']);
        expect(off.surfaces).toBe(1);
        // the copies a few pixels across: their octahedra from a pixel on (`lodFarPixels`), their grids before
        const leveled = { lodTolerance: Tolerance, lodFarPixels: 1 };
        // nearer: the levels of the nearest copy's distance on made (a surface each, drawn by the one object of every
        // copy), the copies near at the finer ones; far again as before
        const { images, objects, surfaces } = await gaussian(leveled, [far, near, far]);
        expect(objects).toEqual(['texture-mesh']);
        expect(surfaces).toBeGreaterThan(1);
        expect(differing(images[1], coarse[1])).toBeGreaterThan(200);
        expect(differing(images[1], fine[1])).toBeLessThan(differing(coarse[1], fine[1]) / 2);
        expect(differing(images[2], images[0])).toBeLessThan(20);
        // over the memory to keep: the finer levels let go once no view drew them for a while, the image as before
        const kept = await gaussian({ ...leveled, gaussianLodMemory: 0.001 }, [near, far], LetGoMs);
        expect(kept.surfaces).toBe(1);
        expect(differing(kept.images[1], images[0])).toBeLessThan(20);
        // at a copy: every level made, the copy as at the finest grid alone
        const at = await gaussian(leveled, []);
        const atFine = await gaussian({ lodTolerance: 0 }, []);
        const atCoarse = await gaussian({ lodTolerance: 0, resolution: grids[grids.length - 1] }, []);
        expect(at.surfaces).toBe(KeptGrids + 1);
        // the object of every copy: its bounds the list's
        expect(at.partial).toEqual([false]);
        expect(differing(at.images[0], atFine.images[0])).toBeLessThan(
          differing(atCoarse.images[0], atFine.images[0]) / 4,
        );
        // with the quality by the targets' size: not to the finest grid
        const auto = await gaussian({ ...leveled, quality: 'auto' }, []);
        expect(auto.surfaces).toBe(KeptGrids - grids.indexOf(GaussianSurfaceTargetGpuAutoGrid) + 1);
        // every level's surface returned once its list is removed
        expect(await getHeldSurfaces(plugin)).toBe(held);
        expect(errors).toEqual([]);
      } finally {
        await close();
      }
    },
    120_000,
  );

  it(
    'draws blob surface targets made on the GPU as the CPU ones, finer near, on the page store as off it',
    { tags: ['medium'] },
    async () => {
      const { plugin, close, errors, draw } = await createScene();
      try {
        const held = await getHeldSurfaces(plugin);
        const views = [8, 0.15];
        const blob = (structure: object, params = {}) =>
          draw({ quality: 'custom', resolution: 1, blobSize: 12, ...structure }, views, params, [0], 'blob-surface', {
            samplesFrom: 8,
          });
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
        const off = await blob(leveled);
        expect(off.objects).toEqual(['texture-mesh']);
        expect(off.surfaces).toBeGreaterThan(1);
        expect(differing(off.images[1], gpu.images[1])).toBeLessThan(covered(gpu.images[1]) * 0.1);
        const on = await blob(leveled, { pageStore: 'on' });
        expect(on.objects).not.toContain('mesh');
        expect(Math.abs(covered(on.images[0]) - covered(off.images[0]))).toBeLessThan(covered(off.images[0]) * 0.1);
        expect(differing(on.images[1], off.images[1])).toBeLessThan(covered(off.images[1]) * 0.1);
        expect(await getHeldSurfaces(plugin)).toBe(held);
        expect(errors).toEqual([]);
      } finally {
        await close();
      }
    },
    120_000,
  );

  it(
    'draws an untiled list of surfaces made on the GPU by the page store where it is on, as off it',
    { tags: ['medium'] },
    async () => {
      const { close, errors, draw, picking, withTargets } = await createScene();
      try {
        const gaussian = (params: object) =>
          draw(
            { tryUseGpu: true, quality: 'custom', resolution: 1, lodTolerance: Tolerance, lodFarPixels: 1 },
            [8, 0.15],
            params,
            [0],
            'gaussian-surface',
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
        await close();
      }
    },
    120_000,
  );

  it(
    'makes a finer level with the clip of now, a clip object moved since the coarsest was made',
    { tags: ['medium'] },
    async () => {
      const { close, errors, draw } = await createScene();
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
          {
            onView: async (representation, i) => {
              clips.push(
                representation.renderObjects.map(
                  (o) =>
                    (o as { values: { clipObjects: { ref: { value: { position: number[] } } } } }).values.clipObjects
                      .ref.value.position[0],
                ),
              );
              if (i === 1) await representation.createOrUpdate({ clip: clipAt(-2e5) }).run();
            },
          },
        );
        // far: the coarsest alone, of the clip it was made with; near: every level of the moved clip, the object's
        expect(clips[1]).toEqual([-1e5]);
        expect(surfaces).toBeGreaterThan(1);
        expect(clips[2]).toEqual([-2e5]);
        expect(errors).toEqual([]);
      } finally {
        await close();
      }
    },
    120_000,
  );

  it(
    "makes a surface's levels as views want them by what the GPU culled, as by the CPU's search, at rest once made",
    { tags: ['medium'] },
    async () => {
      const { plugin, clock, close, errors, draw } = await createScene();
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
            {
              onView: async (representation, i) => {
                const objects = representation.renderObjects as GraphicsRenderObject[];
                for (const o of objects) {
                  const { gpuCulling: culled } = o.values as { gpuCulling?: ValueCell<boolean> };
                  onGpu.add(!!culled?.ref.value);
                }
                if (i > 0) surfaces.push(getSurfaceCount(objects));
                if (i !== 3) return;
                // left alone, longer than a view is told again after: no frame asked for
                let frames = 0;
                const sub = canvas.didDraw.subscribe(() => (frames += 1));
                const run = async (ms: number) => {
                  for (let t = 0; t < ms; t += 10) {
                    canvas.tick(now(), { isSynchronous: true });
                    await clock.pass(10);
                  }
                };
                await run(10 * MergedWantsTimes.retellMs);
                frames = 0;
                await run(10 * MergedWantsTimes.retellMs);
                idle = frames;
                sub.unsubscribe();
              },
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
        await close();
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
      const { close, errors, draw, filled } = await createScene();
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
        const { images, surfaces } = await draw(structure, [far, near, near], {}, [0], 'gaussian-surface', {
          onView: (representation, index) => {
            counts.push(getSurfaceCount(representation.renderObjects as GraphicsRenderObject[]));
            if (index === 0) representation.setLevelsHeld(true);
            if (index === 2) representation.setLevelsHeld(false);
          },
        });
        // held, near the copies: no level made since (the coarser ones drawn in their place)
        expect(counts).toEqual([counts[0], counts[0], counts[0]]);
        expect(filled(images[1])).toBeGreaterThan(1000);
        // released: the finer levels made, the image another
        expect(surfaces).toBeGreaterThan(counts[0]);
        expect(differing(images[2], images[1])).toBeGreaterThan(200);
        expect(errors).toEqual([]);
      } finally {
        await close();
      }
    },
    120_000,
  );

  it("is its far octahedron, and a mesh of its surface's levels once a view drew it near", async () => {
    const { close, errors, draw } = await createScene();
    try {
      // the far start nearer than by default (more pixels): the region of the near copies smaller than the list
      const { levels, images, objects, settled, counts } = await draw(
        { tryUseGpu: false, lodTolerance: Tolerance, lodFarPixels: 24 },
        [1],
        {},
        [0],
        'blob-surface',
        { jump: 0 },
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
      await close();
    }
  });

  it('lets its surface go again over its memory once no view drew it near for a while, its octahedron back', async () => {
    const { close, errors, draw } = await createScene();
    try {
      // a byte's memory: every surface made over it
      const { levels, objects, settled } = await draw(
        { tryUseGpu: false, lodTolerance: Tolerance, lodNearMemory: 1 / (1024 * 1024) },
        [1],
        {},
        [0],
        'blob-surface',
        {
          jump: 0,
          leave: 40, // far enough out for no copy drawn near
        },
      );
      expect(settled).toBeDefined();
      // back far: its surface let go, its octahedron standing in again (in place)
      expect(objects).toEqual(['mesh']);
      expect(levels[0][0][2]).toBeGreaterThan(0);
      expect(errors).toEqual([]);
    } finally {
      await close();
    }
  });

  it('draws a Gaussian surface target at the level of its distance', { tags: ['medium'] }, async () => {
    const { close, errors, draw } = await createScene(Part);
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
      await close();
    }
  });

  it('draws a molecular surface target at the level of its distance', { tags: ['medium'] }, async () => {
    const { close, errors, draw } = await createScene(Part);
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
      await close();
    }
  });

  it(
    'draws a molecular surface target made on the GPU as the one made on the CPU, its finer levels as a view comes near',
    { tags: ['medium'] },
    async () => {
      type Scene = Awaited<ReturnType<typeof createScene>>;
      const surface =
        ({ draw }: Scene) =>
        (structure: object, distances: number[]) =>
          draw({ quality: 'custom', resolution: 1, ...structure }, distances, {}, [0], 'molecular-surface');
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
        await part.close();
      }
      // the levels on the whole list: which of them a view makes goes by the copies around it
      const scene = await createScene();
      const { close, errors } = scene;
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
        const off = await molecular({ lodTolerance: Tolerance, lodFarPixels: 1 }, [far]);
        expect(off.objects).toEqual(['texture-mesh']);
        expect(off.surfaces).toBe(1);
        expect(covered(off.images[0])).toBeGreaterThan(0);
        // at a copy: every level made, the copy as at the finest grid alone
        const at = await molecular({ lodTolerance: Tolerance, lodFarPixels: 1 }, []);
        const atFine = await molecular({ lodTolerance: 0 }, []);
        const atCoarse = await molecular({ lodTolerance: 0, resolution: grids[grids.length - 1] }, []);
        expect(at.surfaces).toBe(KeptGrids + 1);
        expect(differing(at.images[0], atFine.images[0])).toBeLessThan(
          differing(atCoarse.images[0], atFine.images[0]) / 4,
        );
        expect(errors).toEqual([]);
      } finally {
        await close();
      }
    },
    120_000,
  );

  it(
    'makes a finer level of the copies near the view alone, of others as the view moves on: a copy as from there alone',
    { tags: ['medium'] },
    async () => {
      const { close, errors, draw, list, filled } = await createScene();
      try {
        const count = list.cell!.obj!.data.count;
        const gaussian = (particles: number[], jump?: number) =>
          draw(
            { quality: 'custom', resolution: 1, lodTolerance: Tolerance, tryUseGpu: true },
            [],
            {},
            particles,
            'gaussian-surface',
            { jump },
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
        await close();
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
      const { close, errors, atOnce, list } = await createScene();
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
        await close();
      }
    },
    120_000,
  );

  it('draws the same with larger surfaces drawn together by size, none made again', { tags: ['medium'] }, async () => {
    const { close, errors, draw } = await createScene();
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
        {
          onView: async (representation, index, update) => {
            // the view before as it was drawn, then another limit
            if (index > 0) at.push(read(representation.renderObjects as GraphicsRenderObject[]));
            if (index > 0) await update({ lodClassTriangles: [2048, 0, 128, 'auto'][index - 1] });
          },
        },
      );
      expect(at.map((a) => [...new Set(a.map((m) => m.classTriangles))])).toEqual([['auto'], [2048], [0], [128]]);
      expect(at[0].some((m) => new Set(m.surfaces[2] as number[]).size > 1)).toBe(true);
      for (const a of at) expect(a.map((m) => m.surfaces)).toEqual(at[0].map((m) => m.surfaces));
      for (const image of images) expect(differing(image, images[0])).toBe(0);
      expect(images[0].some((v, k) => k % 4 === 0 && v < 250)).toBe(true);
      expect(errors).toEqual([]);
    } finally {
      await close();
    }
  });

  it('draws the same on the page store with its small surfaces drawn together by size', {
    tags: ['medium'],
  }, async () => {
    const { close, errors, draw } = await createScene();
    try {
      const at = async (lodClassTriangles: number) => {
        let classed = 0;
        const { images } = await draw(
          { quality: 'custom', resolution: 2, lodTolerance: Tolerance, tryUseGpu: true, lodClassTriangles },
          [3, 3],
          { pageStore: 'on' },
          [0],
          'gaussian-surface',
          {
            onView: (_, index) => {
              // the stages of the first view's rows, settled, drawn by class
              if (index === 1) classed = PagedShareCounts.classed;
            },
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
      await close();
    }
  });

  it('draws the same on the page store and off it with its spheres drawn together by size', {
    tags: ['medium'],
  }, async () => {
    const { close, errors, draw } = await createScene();
    const before = AutoItemClass.members;
    try {
      const at = async (classes: boolean, params: { pageStore: string }) => {
        // of too few members for classes, but where they are lowered
        AutoItemClass.members = classes ? 1 : before;
        let classed = 0;
        const { images } = await draw({}, [3, 3], params, [0], 'spacefill', {
          onView: (_, index) => {
            if (index === 1)
              classed = params.pageStore === 'on' ? PagedShareCounts.classed : MergedCullerCounts.classes;
          },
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
      await close();
    }
  });

  it('draws the same on the page store and off it with its tubes drawn together by size', {
    tags: ['medium'],
  }, async () => {
    const { close, errors, draw, useMirrored } = await createScene();
    // two targets, the second's trace shorter: a copy's points from its own target's first
    await useMirrored();
    const before = AutoItemClass.members;
    try {
      const at = async (classes: boolean, params: { pageStore: string }) => {
        // of too few members for classes, but where they are lowered
        AutoItemClass.members = classes ? 1 : before;
        let classed = 0;
        const { images } = await draw({}, [3, 3], params, [0], 'cartoon', {
          onView: (_, index) => {
            if (index === 1)
              classed = params.pageStore === 'on' ? PagedShareCounts.classed : MergedCullerCounts.classes;
          },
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
      await close();
    }
  });

  it('lets go of the finer levels a lowered quality no longer makes', { tags: ['medium'] }, async () => {
    // a view inside a copy makes every level: the whole list
    const { close, errors, draw } = await createScene();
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
        {
          onView: async (representation, index, update) => {
            if (index !== 1) return;
            before = getSurfaceCount(representation.renderObjects as GraphicsRenderObject[]);
            await update({ resolution: grids[2] });
          },
        },
      );
      // a level a surface: every level and the octahedra, then those from the new finest on
      expect(before).toBe(KeptGrids + 1);
      expect(surfaces).toBe(KeptGrids - 2 + 1);
      expect(errors).toEqual([]);
    } finally {
      await close();
    }
  });

  it(
    'has no level finer than its quality makes, on the page store and off it: drawn as made so by a change of it',
    { tags: ['medium'] },
    async () => {
      const { close, errors, draw } = await createScene();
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
              {
                onView: async (representation, index, update) => {
                  if (index > 0) await update(qualities[index]);
                  levels.push(read(representation.renderObjects as GraphicsRenderObject[]));
                },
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
        await close();
      }
    },
    120_000,
  );

  it('makes a surface that had no room beside its octahedron again once there is', { tags: ['medium'] }, async () => {
    const { plugin, close, errors, draw } = await createScene(Part);
    try {
      const { compute } = plugin.canvas3d!.graphics as GraphicsContext;
      const structure = { quality: 'custom', resolution: 1, lodTolerance: Tolerance, tryUseGpu: true };
      const run = (distances: number[], onView?: (index: number) => void) =>
        draw(structure, distances, {}, undefined, 'gaussian-surface', { onView: (_, i) => onView?.(i) });
      // far: nothing finer than the octahedra made
      await run([20]);
      const [far, near] = (await run([20, 0.2])).images;
      // the arenas full, as of other surfaces, while the view nears
      const full = 2 ** 30;
      let blocked: { reserved: number; maxPages: number }[] = [];
      const held: number[] = [];
      const getHeld = () => getVertexArenas(compute!).reduce((n, arena) => n + arena.surfaces, 0);
      // (others' in the worker's context)
      const before = getHeld();
      const { images } = await run([20, 0.2, 0.2], (i) => {
        if (i === 1) {
          blocked = [...getVertexArenas(compute!)];
          for (const arena of blocked) {
            arena.reserved += full;
            arena.maxPages -= full;
          }
        } else if (i === 2) {
          held.push(getHeld() - before);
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
      await close();
    }
  });

  it(
    'draws the octahedron over the range of a grid the surface is empty at, on the page store and off it',
    { tags: ['medium'] },
    async () => {
      const { plugin, close, errors, draw, useCorners, filled } = await createScene(Part);
      try {
        // as thick as the coarsest grid, of points too far apart for a surface at it
        await useCorners(80);
        for (const params of [{}, { pageStore: 'on' }]) {
          const label = JSON.stringify(params);
          const held: number[] = [];
          const before = await getHeldSurfaces(plugin);
          const { images } = await draw(
            { lodTolerance: 4, lodFarPixels: 1, tryUseGpu: true },
            [1.5, 0.75],
            params,
            undefined,
            'gaussian-surface',
            {
              onView: async () => {
                held.push((await getHeldSurfaces(plugin)) - before);
              },
            },
          );
          // a surface made beside the octahedron
          expect(held[1], label).toBe(2);
          for (const image of images) expect(filled(image), label).toBeGreaterThan(0);
        }
        expect(errors).toEqual([]);
      } finally {
        await close();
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
      const { plugin, close, errors, updating } = await createScene(30);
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
          // of a coarser level its shape differs (67% at the second coarsest, the least seen); 0: not drawn
          expect(Math.min(...during), label).toBeGreaterThan(Math.min(before, after) * 0.5);
          expect(await getHeldSurfaces(plugin), label).toBe(held);
        }
        expect(errors).toEqual([]);
      } finally {
        await close();
      }
    },
    120_000,
  );

  it('caps the copy the near plane cuts, with levels as without', { tags: ['medium'] }, async () => {
    const { close, errors, draw } = await createScene();
    try {
      // merged and culled on the GPU, as a list of many targets: the cap drawn by the copies the cull draws
      const merged = { gpuCulling: true };
      const hollow = (await draw({ lodTolerance: 0, solidInterior: false }, [], merged)).images[0];
      const solid = (await draw({ lodTolerance: 0, solidInterior: true }, [], merged)).images[0];
      const leveled = (await draw({ lodTolerance: Tolerance, solidInterior: true }, [], merged)).images[0];
      // the cut filled where it was open
      const cap = differing(solid, hollow);
      expect(cap).toBeGreaterThan(200);
      // the copy at the plane is at its finest level: the cap as without levels
      expect(differing(leveled, solid)).toBeLessThan(cap / 10);
      // of the copies the plane cuts as the CPU finds them, as of those the GPU's cull tells apart
      const byCut = (await draw({ lodTolerance: 0, solidInterior: true }, [], { gpuCulling: false })).images[0];
      expect(differing(byCut, solid)).toBe(0);
      expect(errors).toEqual([]);
    } finally {
      await close();
    }
  });

  it(
    'caps the copies cut alone, by levels and classes, as of all drawn',
    { tags: ['medium'] },
    async () => {
      const { close, errors, draw } = await createScene();
      const before = { ...MergedCullerLimits };
      try {
        for (const [type, tryUseGpu] of [
          ['blob-surface', false],
          ['gaussian-surface', true],
        ] as const) {
          const structure = { quality: 'custom', resolution: 1, lodTolerance: Tolerance, tryUseGpu };
          const image = async (limits: Partial<typeof MergedCullerLimits>, props: object = {}) => {
            Object.assign(MergedCullerLimits, before, limits);
            // from inside copies: the near plane through them
            const solid = { ...structure, solidInterior: true, ...props };
            return (await draw(solid, [], { gpuCulling: true }, [0, 31], type, 6)).images;
          };
          const all = await image({ cutRegions: false });
          const open = await image({ cutRegions: false }, { solidInterior: false });
          all.forEach((_, i) => expect(differing(all[i], open[i]), type).toBeGreaterThan(100));
          for (const limits of [
            {},
            // the levels' regions smaller than their instances, the cut ones of an eighth of those
            { regionSlots: 0, regionLeast: 1, cutLeast: 1 },
            // a draw a surface
            { isoClasses: false },
          ]) {
            MergedCullerCounts.classes = 0;
            const cut = await image(limits);
            const label = `${type} ${JSON.stringify(limits)}`;
            expect(MergedCullerCounts.classes > 0, label).toBe(tryUseGpu && !('isoClasses' in limits));
            cut.forEach((_, i) => expect(differing(cut[i], all[i]), label).toBe(0));
          }
        }
        expect(errors).toEqual([]);
      } finally {
        Object.assign(MergedCullerLimits, before);
        await close();
      }
    },
    120_000,
  );

  it('caps the copies cut as the view moves, by draw lists as without', { tags: ['medium'] }, async () => {
    const { close, errors, frames } = await createScene();
    const { cutRegions } = MergedCullerLimits;
    try {
      const merged = { gpuCulling: true };
      const levels = { lodTolerance: Tolerance, solidInterior: true };
      // from copy to copy of the one target: the members cut stay, the instances cut do not
      const views = [0, 7, 0, 31, 7];
      const listed = await frames(levels, merged, true, views);
      const direct = await frames(levels, merged, false, views);
      const open = await frames({ ...levels, solidInterior: false }, merged, false, views);
      MergedCullerLimits.cutRegions = false;
      const all = await frames(levels, merged, false, views);
      for (let i = 0; i < views.length; ++i) {
        expect(differing(direct.images[i], open.images[i])).toBeGreaterThan(200);
        expect(differing(direct.images[i], all.images[i]), `view ${i}, the caps of every copy`).toBe(0);
        expect(differing(listed.images[i], direct.images[i]), `view ${i}`).toBe(0);
      }
      expect(errors).toEqual([]);
    } finally {
      MergedCullerLimits.cutRegions = cutRegions;
      await close();
    }
  });

  it("draws a copy at the level of its distance: far ones at the coarsest grid's, near ones finer", {
    tags: ['medium'],
  }, async () => {
    const { close, errors, draw } = await createScene();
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
      const forced = await draw({ tryUseGpu: false, lodTolerance: Tolerance }, [3], {}, [0], 'blob-surface', {
        onView: (r) => forceCoarsest(r),
      });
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
      await close();
    }
  });
});
