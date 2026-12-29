/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { now } from '@molstar/core/util/now';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ArenaTimes, getVertexArenas } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { LevelsOnDemandTimes } from '@molstar/graphics/repr/levels-on-demand';
import type { Representation } from '@molstar/graphics/repr/representation';
import {
  getSurfaceLevelOffset,
  getSurfaceLevels,
  SurfaceLevelError,
  type SurfaceLevelsProps,
} from '@molstar/graphics/repr/structure/visual/util/surface-levels';
import { BlobSurfaceLevels, BlobSurfaceMeshParams } from '@molstar/graphics/repr/structure/visual/blob-surface-mesh';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Structure } from '@molstar/model/model/structure';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin, type WebGPUPluginOptions } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 128;
const Resolution = 1;
const Tolerance = 2;
const Crambin = fs.readFileSync(path.resolve(import.meta.dirname, '../../../../../data/examples/1crn.cif'), 'utf8');
const P53 = new Uint8Array(
  fs.readFileSync(path.resolve(import.meta.dirname, '../../../../../data/examples/1tup.bcif')),
);

type SurfaceType = 'gaussian-surface' | 'molecular-surface' | 'blob-surface';

/**
 * The wall clock's waits shorter: a level no view drew let go after `LetGoMs`, an arena's buffer made smaller after
 * `ArenaIdleMs` without a range freed (the defaults set back after the file)
 */
const LetGoMs = 500;
const ArenaIdleMs = 1000;
/** a wait for what is let go: the cooldown and a turn's frames */
const letGoWait = () => new Promise((resolve) => setTimeout(resolve, LetGoMs + 300));
const defaultTimes = { letGo: LevelsOnDemandTimes.letGoCooldownMs, arenaIdle: ArenaTimes.idleMs };
beforeAll(() => {
  LevelsOnDemandTimes.letGoCooldownMs = LetGoMs;
  ArenaTimes.idleMs = ArenaIdleMs;
});
afterAll(() => {
  LevelsOnDemandTimes.letGoCooldownMs = defaultTimes.letGo;
  ArenaTimes.idleMs = defaultTimes.arenaIdle;
});

/** A structure in a plugin drawn by distance, and what the tests of a Gaussian surface's levels read of it */
async function withSurfaces(
  type: SurfaceType,
  source: string | Uint8Array,
  run: (scene: Awaited<ReturnType<typeof createScene>>) => Promise<void>,
  options: WebGPUPluginOptions = {},
) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, options);
  try {
    const scene = await createScene(plugin, type, source);
    await run(scene);
    expect(scene.errors).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

async function createScene(
  plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>,
  type: SurfaceType,
  source: string | Uint8Array,
) {
  const errors: string[] = [];
  await plugin.init();
  const canvas = plugin.canvas3d!;
  const device = (canvas.graphics as unknown as { device?: GPUDevice }).device;
  device?.addEventListener('uncapturederror', (e) => errors.push((e as GPUUncapturedErrorEvent).error.message));
  // by distance (orthographic: one level for all, by the zoom)
  canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
  const data = await plugin.builders.data.rawData({ data: source, label: 'structure' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const bounds = (structure.data as Structure).boundary.sphere;
  const center = Vec3.clone(bounds.center);

  let time = now();
  /**
   * frames till the view's levels are made and drawn: a level is made in turns between frames as a view draws its
   * units, a surface extracted over frames (its count read back)
   */
  const frames = async (count: number) => {
    for (let k = 0; k < count; ++k) {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      await new Promise((resolve) => setTimeout(resolve, 2));
    }
  };
  const image = async () => {
    await frames(12);
    await plugin.getImageRaw({ width: Size, height: Size });
    await canvas.graphics.resources.pending.whenReady();
    return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
  };
  const add = async (typeParams: object) => {
    const surface = await plugin.builders.structure.representation.addRepresentation(structure, {
      type,
      // no levels unless asked for
      typeParams: { quality: 'custom', resolution: Resolution, lodTolerance: 0, ...typeParams },
    } as never);
    // the camera's reset on what was added over, before a test places it
    await frames(2);
    return { ref: surface.ref, repr: surface.cell!.obj!.data.repr as Representation<Structure> };
  };
  const remove = (ref: string) => plugin.build().delete(ref).commit();
  const look = (position: Vec3) => {
    canvas.camera.setState({ target: center, position: Vec3.add(Vec3(), center, position), up: Vec3.create(0, 1, 0) });
  };
  // pixels apart by more than a few steps of a channel (the fog and the occlusion are by the scene's bounds, the
  // levels' wider)
  const differing = (a: number[], b: number[]) => {
    let n = 0;
    for (let i = 0; i < a.length; i += 4) {
      if (Math.abs(a[i] - b[i]) > 12 || Math.abs(a[i + 1] - b[i + 1]) > 12 || Math.abs(a[i + 2] - b[i + 2]) > 12) {
        n += 1;
      }
    }
    return n;
  };
  const covered = (a: number[]) => {
    let n = 0;
    for (let i = 0; i < a.length; i += 4) if (a[i] !== a[0] || a[i + 1] !== a[1] || a[i + 2] !== a[2]) n += 1;
    return n;
  };
  /** the pixels the canvas' own next frame covers: one frame, drawn as things stand */
  const frameCovered = async () => {
    // what is compiled for a frame: one waiting for it draws nothing, the canvas showing the one before
    await canvas.graphics.resources.pending.whenReady();
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    const target = plugin.renderer.canvas3dContext!.passes.draw.drawTarget;
    return covered(Array.from(await canvas.graphics.readRenderTarget(target, 0, 0, Size, Size)));
  };
  /** the pixels covered by each frame drawn while `run` is pending, or by `count` frames */
  const coveredWhile = async (run: Promise<unknown> | number) => {
    const out: number[] = [];
    if (typeof run === 'number') {
      for (let k = 0; k < run; ++k) {
        out.push(await frameCovered());
        await new Promise((resolve) => setTimeout(resolve, 2));
      }
      return out;
    }
    let done = false;
    const settled = run.then(
      () => {
        done = true;
      },
      () => {
        done = true;
      },
    );
    for (let k = 0; k < 400 && !done; ++k) out.push(await frameCovered());
    await settled;
    return out;
  };
  /** the representation's type params changed */
  const update = (ref: string, typeParams: object) =>
    plugin
      .build()
      .to(ref)
      .update((old: { type: { params: object } }) => ({
        ...old,
        type: { ...old.type, params: { ...old.type.params, ...typeParams } },
      }))
      .commit();
  /** the units each of a representation's objects is of: an object a level that has any */
  const members = (repr: Representation<Structure>) =>
    repr.renderObjects.map((o) => (isMergedRenderObject(o) ? getMergedMembers(o).length : 1));
  // the Å a CSS pixel covers at a distance of 1
  const pixel = (2 * Math.tan(canvas.camera.state.fov / 2)) / (Size / canvas.graphics.pixelRatio);
  const ranges = getSurfaceLevels({
    resolution: Resolution,
    lodTolerance: Tolerance,
    lodMemory: 0,
    lodRange: undefined,
  } as SurfaceLevelsProps & { resolution: number }).map((l) => l.lodRange!);
  // from the middle of a level's range, short of the band at its end where two levels are drawn
  const distances = ranges.map((r) => {
    const start = r[0] / pixel;
    return Number.isFinite(r[1]) ? (start + (r[1] * 0.85) / pixel) / 2 : start * 1.3;
  });
  const arenas = () => getVertexArenas(canvas.graphics.compute!);
  return {
    plugin,
    errors,
    arenas,
    structure: structure.data as Structure,
    center,
    bounds,
    image,
    add,
    remove,
    look,
    differing,
    covered,
    coveredWhile,
    update,
    members,
    distances,
    pixel,
  };
}

type LevelGrid = { resolution: number; lodRange: readonly [number, number] };

/** The vertices each surface of a representation draws (3 a triangle), its objects' members' */
function drawCounts(repr: Representation<Structure>) {
  return repr.renderObjects.flatMap((o) =>
    (isMergedRenderObject(o) ? getMergedMembers(o) : [o]).map(
      (m) => (m.values as { drawCount: { ref: { value: number } } }).drawCount.ref.value,
    ),
  );
}

/**
 * A surface of `props` with the levels `levels` (their grids and ranges), seen from far off and from within its
 * finest level's range, is the surface made at the coarsest and at the finest grid alone (`alone`: the props a
 * grid is made as it is with)
 */
async function expectLevelGrids(type: SurfaceType, props: object, levels: readonly LevelGrid[], alone: object) {
  await withSurfaces(type, Crambin, async (scene) => {
    const { image, add, remove, look, differing, covered, members, pixel } = scene;
    const last = levels.length - 1;
    const leveled = await add(props);
    const first = leveled.repr.renderObjects[0];
    const sphere = (isMergedRenderObject(first) ? getMergedMembers(first)[0] : first).values.boundingSphere.ref.value;
    Vec3.copy(scene.center, sphere.center);
    const far = sphere.radius + (levels[last].lodRange[0] / pixel) * 1.3;
    const near = sphere.radius + (levels[0].lodRange[1] * 0.85) / pixel / 2;
    const distances = [far, near];
    const seen: number[][] = [];
    for (const distance of distances) {
      look(Vec3.create(0, 0, distance));
      seen.push(await image());
      expect(covered(seen[seen.length - 1]), `drawn from ${distance.toFixed(0)} Å`).toBeGreaterThan(20);
      // the finer levels made as the view comes near, no new content: the camera stays
      const { position, target } = scene.plugin.canvas3d!.camera.state;
      expect(Vec3.distance(position, target), 'the camera where it was put').toBeCloseTo(distance, 2);
    }
    expect(members(leveled.repr).length).toBe(levels.length);
    expect(leveled.repr.renderObjects.map((o) => !!o.state.partial)).toEqual(levels.map((_, j) => j < last));
    await remove(leveled.ref);

    const grids = [levels[last].resolution, levels[0].resolution];
    for (let i = 0; i < 2; ++i) {
      const single = await add({ ...props, ...alone, quality: 'custom', resolution: grids[i], lodTolerance: 0 });
      look(Vec3.create(0, 0, distances[i]));
      expect(differing(seen[i], await image()), `at ${grids[i]} Å`).toBe(0);
      await remove(single.ref);
    }
    // the two grids not alike: the levels told apart
    expect(differing(seen[0], seen[1])).toBeGreaterThan(0);
  });
}

/**
 * Seen from where it is in level `j`'s range (each of `levels`, in that order), a surface with levels of detail is
 * the surface made at that level's grid alone
 */
async function expectSurfaceLevels(type: SurfaceType, levels: readonly number[]) {
  await withSurfaces(type, Crambin, async (scene) => {
    const { image, add, remove, look, differing, covered, members, distances } = scene;
    const leveled = await add({ lodTolerance: Tolerance });
    // one chain: its own bounds (out by the atoms' radii), the nearest point of which a level is by
    const first = leveled.repr.renderObjects[0];
    const sphere = (isMergedRenderObject(first) ? getMergedMembers(first)[0] : first).values.boundingSphere.ref.value;
    Vec3.copy(scene.center, sphere.center);
    const radius = sphere.radius;

    const seen: number[][] = [];
    /** the vertices the levels' surfaces draw (3 a triangle), all made by then */
    const made = new Set<number>();
    for (const j of levels) {
      look(Vec3.create(0, 0, radius + distances[j]));
      const pixels = await image();
      for (const c of drawCounts(leveled.repr)) made.add(c);
      expect(covered(pixels), `level ${j} drawn`).toBeGreaterThan(20);
      // the unit's level and every coarser one made
      expect(members(leveled.repr).length, `levels made for level ${j}`).toBeGreaterThanOrEqual(4 - j);
      seen.push(pixels);
    }
    await remove(leveled.ref);

    // each against the surface at its grid, without levels; a level offset (`getSurfaceLevelOffset`) its grid's
    // triangles, moved out: more pixels
    const kind = type === 'molecular-surface' ? 'molecular' : 'gaussian';
    for (let i = 0; i < levels.length; ++i) {
      const j = levels[i];
      const grid = Resolution * 2 ** j;
      const alone = await add({ resolution: grid });
      look(Vec3.create(0, 0, radius + distances[j]));
      const pixels = await image();
      if (getSurfaceLevelOffset(kind, grid, Resolution) === 0) {
        expect(differing(seen[i], pixels), `level ${j}`).toBe(0);
      } else {
        expect(made.has(drawCounts(alone.repr)[0]), `level ${j}: its grid's triangles`).toBe(true);
        expect(covered(seen[i]), `level ${j}: out`).toBeGreaterThan(covered(pixels));
      }
      await remove(alone.ref);
    }
  });
}

/**
 * The pixels a surface's coarser level `j` covers in its range (near its start, at the most tolerance: the most
 * pixels), against the surface at the finest grid alone and at level `j`'s grid alone (not offset) from there:
 * `[level, finest, grid]`
 */
async function measureLevelCoverage(type: SurfaceType, j: number) {
  const out: number[] = [];
  const lodTolerance = 8;
  await withSurfaces(type, Crambin, async ({ image, add, remove, look, covered, center, pixel }) => {
    const leveled = await add({ lodTolerance });
    const first = leveled.repr.renderObjects[0];
    const sphere = (isMergedRenderObject(first) ? getMergedMembers(first)[0] : first).values.boundingSphere.ref.value;
    Vec3.copy(center, sphere.center);
    const grid = Resolution * 2 ** j;
    const at = Vec3.create(0, 0, sphere.radius + ((SurfaceLevelError * grid) / lodTolerance / pixel) * 1.2);
    look(at);
    out.push(covered(await image()));
    await remove(leveled.ref);
    for (const resolution of [Resolution, grid]) {
      const alone = await add({ resolution });
      look(at);
      out.push(covered(await image()));
      await remove(alone.ref);
    }
  });
  return out;
}

describe.skipIf(!WebGPU.module)("a surface's coarser levels", () => {
  it("are a molecular surface's offset to about the finest's pixels, at most half as far off as their grid", {
    tags: ['medium'],
  }, async () => {
    // crambin at 2, 4 and 8 Å, against 1 Å: −5, −22, −30 % at the grid, −0.3, −10, +6 % offset
    for (const j of [1, 2, 3]) {
      const [level, finest, grid] = await measureLevelCoverage('molecular-surface', j);
      expect(Math.abs(level / finest - 1), `level ${j}`).toBeLessThan(Math.abs(grid / finest - 1) / 2);
    }
  });
});

describe.skipIf(!WebGPU.module)("a Gaussian surface's levels of detail", () => {
  it('far off is the surface at the coarsest grid', async () => {
    await expectSurfaceLevels('gaussian-surface', [3]);
  });

  it('draws a chain at the level of its distance, as that grid alone', { tags: ['medium'] }, async () => {
    // from far to near (a level made after the coarser ones) and back out (the finer ones kept, not drawn)
    await expectSurfaceLevels('gaussian-surface', [3, 2, 1, 0, 2]);
  });

  it("takes its grids from the quality: a level the surface at that quality's grid alone", {
    tags: ['medium'],
  }, async () => {
    // a quality by name (3 Å), the grid given not its: the levels at 3 and 8 Å
    const props = { quality: 'lower', resolution: Resolution, lodTolerance: Tolerance };
    const levels = getSurfaceLevels({ ...props, lodMemory: 0, lodRange: undefined } as never) as LevelGrid[];
    expect(levels.map((l) => l.resolution)).toEqual([3, 8]);
    await expectLevelGrids('gaussian-surface', props, levels, {});
  });

  it('makes the finer grids of the chains a view is near alone', { tags: ['medium'] }, async () => {
    await withSurfaces(
      'gaussian-surface',
      P53,
      async ({ image, add, remove, look, differing, members, structure, bounds }) => {
        const leveled = await add({ lodTolerance: Tolerance });
        const unitCount = structure.units.length;
        // from a side, inside the bounds: the chains there near, the others far
        const side = Vec3.create(bounds.radius * 0.9, 0, 0);
        look(side);
        const mixed = await image();
        const made = members(leveled.repr);
        // the coarsest of every unit (the last object), the finest of some
        expect(made[made.length - 1]).toBe(unitCount);
        expect(made.length).toBeGreaterThan(1);
        expect(made[0]).toBeLessThan(unitCount);
        await remove(leveled.ref);

        // neither the coarsest nor the finest grid for all
        for (const resolution of [Resolution * 8, Resolution]) {
          const alone = await add({ resolution });
          look(side);
          expect(differing(mixed, await image()), `against ${resolution} Å`).toBeGreaterThan(0);
          await remove(alone.ref);
        }
      },
    );
  });

  it('lets the finer grids go over the memory to keep, marks a grid made later', { tags: ['medium'] }, async () => {
    await withSurfaces('gaussian-surface', Crambin, async (scene) => {
      const { image, add, remove, look, differing, members, distances, structure } = scene;
      // over it with any finer level
      const leveled = await add({ lodTolerance: Tolerance, lodMemory: 0.001 });
      const first = leveled.repr.renderObjects[0];
      const sphere = (isMergedRenderObject(first) ? getMergedMembers(first)[0] : first).values.boundingSphere.ref.value;
      Vec3.copy(scene.center, sphere.center);
      const near = Vec3.create(0, 0, sphere.radius + distances[0]);
      const far = Vec3.create(0, 0, sphere.radius + distances[3]);

      look(near);
      const fine = await image();
      expect(members(leveled.repr).length).toBe(4);

      // moved off: let go once no view drew them for a while (the wall clock's)
      look(far);
      await image();
      await letGoWait();
      await image();
      expect(members(leveled.repr)).toEqual([1]);

      // marked while the coarsest alone is made: the finer ones made marked
      leveled.repr.mark(Structure.toStructureElementLoci(structure), MarkerAction.Select);
      look(near);
      const marked = await image();
      expect(members(leveled.repr).length).toBe(4);
      expect(differing(marked, fine)).toBeGreaterThan(100);
      await remove(leveled.ref);

      const alone = await add({});
      look(near);
      expect(differing(fine, await image()), 'made again').toBe(0);
      alone.repr.mark(Structure.toStructureElementLoci(structure), MarkerAction.Select);
      expect(differing(marked, await image()), 'marked').toBe(0);
      await remove(alone.ref);
    });
  });
});

describe.skipIf(!WebGPU.module)("a surface's levels of detail made again", () => {
  /** a chain seen from within its finest level's range, its levels made */
  const near = async (scene: Awaited<ReturnType<typeof createScene>>, typeParams: object) => {
    const { image, add, look, covered, distances } = scene;
    const leveled = await add({ lodTolerance: Tolerance, ...typeParams });
    const first = leveled.repr.renderObjects[0];
    const sphere = (isMergedRenderObject(first) ? getMergedMembers(first)[0] : first).values.boundingSphere.ref.value;
    Vec3.copy(scene.center, sphere.center);
    const at = (level: number) => Vec3.create(0, 0, sphere.radius + distances[level]);
    look(at(0));
    const before = covered(await image());
    expect(before).toBeGreaterThan(500);
    return { leveled, before, at };
  };

  it('keep a chain drawn in every frame while its props change', { tags: ['medium'] }, async () => {
    await withSurfaces('gaussian-surface', Crambin, async (scene) => {
      const { image, remove, covered, coveredWhile, update, members } = scene;
      const { leveled, before } = await near(scene, {});
      expect(members(leveled.repr).length).toBe(4);
      // every level's surface made again, frames drawn meanwhile
      const during = await coveredWhile(update(leveled.ref, { smoothness: 1.2 }));
      const after = covered(await image());
      expect(during.length).toBeGreaterThan(0);
      // the coarsest grid's surface in the finer ones' place: a little less covered, not nothing
      expect(Math.min(...during)).toBeGreaterThan(Math.min(before, after) * 0.75);
      await remove(leveled.ref);
    });
  });

  it('keep a chain drawn in every frame while the levels become others, fewer or more', {
    tags: ['medium'],
  }, async () => {
    await withSurfaces('gaussian-surface', Crambin, async (scene) => {
      const { image, remove, covered, coveredWhile, update, members } = scene;
      const { leveled, before } = await near(scene, {});
      const counts = [members(leveled.repr).length];
      let least = before;
      // no levels, levels again, a coarser finest grid (a level fewer), the finest again
      for (const typeParams of [
        { lodTolerance: 0 },
        { lodTolerance: Tolerance },
        { resolution: Resolution * 2 },
        { resolution: Resolution },
      ]) {
        const during = await coveredWhile(update(leveled.ref, typeParams));
        const after = covered(await image());
        counts.push(members(leveled.repr).length);
        expect(during.length, JSON.stringify(typeParams)).toBeGreaterThan(0);
        expect(Math.min(...during), JSON.stringify(typeParams)).toBeGreaterThan(Math.min(least, after) * 0.75);
        least = Math.min(least, after);
      }
      // the count of levels changed along the way
      expect(new Set(counts).size).toBeGreaterThan(1);
      await remove(leveled.ref);
    });
  });

  it('keep a chain drawn in every frame while its finer levels are let go and made again', {
    tags: ['medium'],
  }, async () => {
    await withSurfaces('gaussian-surface', Crambin, async (scene) => {
      const { image, remove, look, covered, coveredWhile, members } = scene;
      // over the memory to keep with any finer level
      const { leveled, before, at } = await near(scene, { lodMemory: 0.001 });
      expect(members(leveled.repr).length).toBe(4);
      look(at(3));
      const far = covered(await image());
      expect(far).toBeGreaterThan(20);
      // let go once no view drew them for a while (the wall clock's), frames drawn meanwhile
      const going = await coveredWhile(new Promise((resolve) => setTimeout(resolve, LetGoMs + 500)));
      await image();
      expect(members(leveled.repr)).toEqual([1]);
      expect(Math.min(...going)).toBeGreaterThan(far * 0.75);
      // back: made again as the view draws the chain
      look(at(0));
      const back = await coveredWhile(40);
      expect(covered(await image())).toBeGreaterThan(before * 0.9);
      expect(members(leveled.repr).length).toBe(4);
      expect(Math.min(...back)).toBeGreaterThan(before * 0.75);
      await remove(leveled.ref);
    });
  });
});

describe.skipIf(!WebGPU.module)("a blob surface's levels of detail", () => {
  it("are grids by the blobs' size: a level the surface at that grid alone", { tags: ['medium'] }, async () => {
    const props = { blobSize: 8, lodTolerance: Tolerance };
    const levels = BlobSurfaceLevels.getLevels({
      ...PD.getDefaultValues(BlobSurfaceMeshParams),
      quality: 'custom',
      resolution: Resolution,
      ...props,
    }) as LevelGrid[];
    // the grid of 1 Å coarsened to the blobs', to the lowest quality's so coarsened
    expect(levels.map((l) => l.resolution)).toEqual([1.75, 3.5, 7, 14]);
    await expectLevelGrids('blob-surface', props, levels, { adjustResolution: false });
  });
});

describe.skipIf(!WebGPU.module)("a surface's levels of detail let go", () => {
  it('give the triangles they held back: the buffers smaller, the surfaces left as they were', {
    tags: ['medium'],
  }, async () => {
    // a context of its own: a surface another file left past the middle of a buffer would hold its room
    await withSurfaces(
      'gaussian-surface',
      P53,
      async (scene) => {
        const { image, add, remove, look, differing, covered, members, bounds, arenas, structure } = scene;
        const far = Vec3.create(0, 0, bounds.radius * 40);
        const near = Vec3.create(bounds.radius * 0.9, 0, 0);
        // what stays, made first: at the start of the buffers (the chains' coarsest levels alone are made on the CPU,
        // and an arena all surfaces left is released, not trimmed)
        const stays = await add({});
        look(near);
        const alone = await image();
        expect(covered(alone)).toBeGreaterThan(500);
        // each drawn without the other: where they meet, a pixel is by the order of their triangles, another each time
        stays.repr.setState({ visible: false });
        const kept = arenas().map((arena) => ({ arena, end: arena.triangleRanges.end }));
        expect(kept.length).toBeGreaterThan(0);

        const leveled = await add({ lodTolerance: Tolerance, lodMemory: 0.001, resolution: Resolution / 2 });
        look(far);
        const coarse = await image();
        look(near);
        const fine = await image();
        const sum = (counts: number[]) => counts.reduce((a, b) => a + b, 0);
        const made = sum(members(leveled.repr));
        expect(made).toBeGreaterThan(structure.units.length + 4);
        const held = kept.map(({ arena }) => arena.triangleRanges.capacity);

        // moved off: the finer levels let go, then (no range freed for a while) the buffers made smaller
        look(far);
        await image();
        // the levels made last a turn later than the others
        for (let k = 0; k < 2; ++k) {
          await letGoWait();
          await image();
        }
        // all but what holds next to nothing (an ion's surface: under the memory to keep)
        expect(sum(members(leveled.repr))).toBeLessThan(structure.units.length + 4);
        expect(sum(members(leveled.repr))).toBeLessThan(made);
        const smaller = () => kept.filter(({ arena }, i) => arena.triangleRanges.capacity < held[i]);
        // what a trim is by, told where none came
        const state = () =>
          JSON.stringify(
            arenas().map(({ triangleRanges: { end, capacity }, reserved, trimTimer }) => ({
              end,
              capacity,
              reserved,
              timer: trimTimer !== undefined,
            })),
          );
        await vi.waitFor(() => expect(smaller().length, state()).toBeGreaterThan(0), { timeout: 20_000, interval: 50 });
        for (const { arena, end } of smaller()) {
          expect(arenas()).toContain(arena);
          expect(arena.triangleRanges.end).toBeLessThanOrEqual(end);
        }
        expect(differing(coarse, await image()), 'the coarsest').toBe(0);
        // made again
        look(near);
        expect(differing(fine, await image()), 'made again').toBe(0);
        await remove(leveled.ref);
        stays.repr.setState({ visible: true });
        expect(differing(alone, await image()), 'what stayed').toBe(0);
      },
      { own: true },
    );
  });
});

describe.skipIf(!WebGPU.module)("a molecular surface's levels of detail", () => {
  it('draws a chain at the level of its distance, as that grid alone', { tags: ['medium'] }, async () => {
    await expectSurfaceLevels('molecular-surface', [3, 2, 1, 0, 2]);
  });

  it('makes the finer grids of the chains a view is near alone', { tags: ['medium'] }, async () => {
    await withSurfaces('molecular-surface', P53, async ({ image, add, look, members, structure, bounds }) => {
      const leveled = await add({ lodTolerance: Tolerance });
      look(Vec3.create(bounds.radius * 0.9, 0, 0));
      await image();
      const made = members(leveled.repr);
      const coarsest = made.slice(-2).reduce((a, b) => Math.max(a, b), 0);
      // the coarsest of the units (some on the CPU: an object of their own), the finest of fewer
      expect(coarsest).toBeGreaterThan(0);
      expect(coarsest).toBeLessThanOrEqual(structure.units.length);
      expect(made.length).toBeGreaterThan(1);
      expect(made[0]).toBeLessThan(structure.units.length);
    });
  });
});

describe.skipIf(!WebGPU.module)("a surface's levels of detail about a boundary between two", () => {
  // a molecular surface's coarser levels are drawn out farther, a blob's bounds are by its grid
  const sweep = async (type: SurfaceType, tryUseGpu: boolean) => {
    await withSurfaces(type, Crambin, async (scene) => {
      const { plugin, image, add, look, covered, coveredWhile, pixel } = scene;
      const canvas = plugin.canvas3d!;
      // the boundary at one distance
      canvas.setProps({ renderer: { ...canvas.props.renderer, levelSpread: 0 } });
      // (blobs small enough for a surface at each grid)
      const { repr } = await add({
        lodTolerance: Tolerance,
        tryUseGpu,
        ...(type === 'blob-surface' && { blobSize: 8 }),
      });
      const first = repr.renderObjects[0];
      const sphere = (isMergedRenderObject(first) ? getMergedMembers(first)[0] : first).values.boundingSphere.ref.value;
      Vec3.copy(scene.center, sphere.center);
      // every level made
      look(Vec3.create(0, 0, sphere.radius + 2));
      await image();
      const levels = repr.renderObjects.flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o) : [o]));
      expect(levels.length).toBeGreaterThan(1);
      const spheres = levels.map((o) => o.values.invariantBoundingSphere.ref.value);
      for (const s of spheres) {
        expect(s.radius).toBeCloseTo(spheres[0].radius, 4);
        expect(Vec3.distance(s.center, spheres[0].center)).toBeLessThan(1e-4);
      }
      const starts = levels
        .map((o) => (o.values.lodLevels.ref.value as unknown as readonly (readonly number[])[])[0][0])
        .filter((start) => start > 0);
      const boundary = sphere.radius + Math.max(...starts) / pixel;
      look(Vec3.create(0, 0, boundary));
      const at = covered(await image());
      expect(at).toBeGreaterThan(20);
      for (let d = -5; d <= 5; d += 0.5) {
        look(Vec3.create(0, 0, boundary + d));
        // the culls' and the frame after
        const [, seen] = await coveredWhile(2);
        expect(seen, `${type} ${d} Å from the boundary`).toBeGreaterThan(at * 0.6);
      }
    });
  };

  it('draw a chain at every distance: a molecular surface', async () => {
    await sweep('molecular-surface', true);
  });

  it('draw a chain at every distance: every kind, made on the GPU and on the CPU', { tags: ['medium'] }, async () => {
    await sweep('molecular-surface', false);
    for (const type of ['gaussian-surface', 'blob-surface'] as const) {
      await sweep(type, true);
      await sweep(type, false);
    }
  });
});
