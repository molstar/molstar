/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { stripTypeScriptTypes } from 'node:module';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { arraySum } from '@molstar/core/util/array';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Mat4, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import type { DrawnLevels } from '@molstar/graphics/gl/drawn-levels';
import { ParticleTargetRepresentationProvider } from '@molstar/graphics/repr/particles/representation/target/representation';
import { MeshLevelsOnDemand } from '@molstar/graphics/repr/structure/units-visual';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Particle, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { now } from '@molstar/core/util/now';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import { drawSettled, getLuma } from './level-change.js';
import { watchPoseSets } from './pose-set-stats.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// a small structure's levels made as a view wants them too
const { minResidues } = MeshLevelsOnDemand;
beforeAll(() => {
  MeshLevelsOnDemand.minResidues = 0;
});
afterAll(() => {
  MeshLevelsOnDemand.minResidues = minResidues;
});

const Side = 40;
const Step = 60;

/** A sheet of `Side`² copies of three made-up molecules, 200 loose sites each within 12 Å */
function createSheet() {
  const pcg = new PCG(1);
  const count = Side * Side;
  const coordinates = new Float32Array(count * 3);
  const targets = new Int32Array(count);
  for (let i = 0; i < count; ++i) {
    coordinates.set([(i % Side) * Step, Math.floor(i / Side) * Step, 0], i * 3);
    targets[i] = i % 3;
  }
  const molecule = (): ParticleTarget => ({
    kind: 'sites',
    sites: {
      count: 200,
      positions: Float32Array.from({ length: 600 }, () => (pcg.float() - 0.5) * 24),
      radii: new Float32Array(200).fill(1.7),
    },
    center: Vec3(),
  });
  const targetMapping = new Map([0, 1, 2].map((id) => [id, molecule()]));
  return Particle.create({ label: 'Sheet', coordinates, targets, targetMapping });
}

/** what a frame is read into */
function stubImageData() {
  if (typeof ImageData !== 'undefined') return;
  const data = class {
    constructor(
      readonly data: Uint8ClampedArray,
      readonly width: number,
      readonly height: number,
    ) {}
  };
  vi.stubGlobal('ImageData', data);
}

const getTotal = (levels: DrawnLevels) => Object.values(levels).reduce((s, copies) => s + arraySum(copies), 0);

type Plugin = Awaited<ReturnType<typeof createWebGPUPlugin>>;

describe.skipIf(!WebGPU.module)("a view's copies by level", () => {
  let plugin: Plugin;
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 256, height: 256 });
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective', manualReset: true } });
  });
  afterAll(() => plugin?.dispose());

  const sheet = createSheet();
  const middle = Vec3.create((Side * Step) / 2, (Side * Step) / 2, 0);

  async function withSheet(
    props: object,
    structure: object,
    f: (sheet: { hold: (held: boolean) => void; update: (list: Particle) => Promise<void> }) => Promise<void>,
    list = sheet,
  ) {
    const canvas = plugin.canvas3d!;
    const provider = ParticleTargetRepresentationProvider;
    const themes = { colorThemeRegistry: ColorTheme.createRegistry(), sizeThemeRegistry: SizeTheme.createRegistry() };
    const repr = provider.factory({ graphics: canvas.graphics, ...themes }, provider.getParams);
    const defaults = PD.getDefaultValues(provider.getParams(themes, list));
    const values = { ...defaults, ...props, structure: { ...defaults.structure, ...structure } };
    await repr.createOrUpdate(values, list).run();
    canvas.add(repr);
    try {
      await f({
        hold: (held) => (repr as unknown as { setLevelsHeld(held: boolean): void }).setLevelsHeld(held),
        update: (to) => repr.createOrUpdate(values, to).run(),
      });
    } finally {
      canvas.remove(repr);
      canvas.commit(true);
      repr.destroy();
    }
  }
  const look = (radius: number) => {
    const { camera } = plugin.canvas3d!;
    camera.setState(camera.getFocus(middle, radius));
  };
  /** the copies whose centers are in view (`reach` 0), or that reach into it */
  const getInView = (reach = 0) => {
    const frustum = Frustum3D.fromProjectionMatrix(Frustum3D(), plugin.canvas3d!.camera.projectionView);
    const sphere = Sphere3D.create(Vec3(), reach);
    let n = 0;
    for (let i = 0; i < sheet.count; ++i) {
      Vec3.fromArray(sphere.center, sheet.coordinates as Float32Array, i * 3);
      if (Frustum3D.intersectsSphere3D(frustum, sphere)) n += 1;
    }
    return n;
  };
  const getErrors = () =>
    (plugin.canvas3d!.graphics as unknown as { takeErrors?: () => string[] }).takeErrors?.() ?? [];

  /**
   * the images of the frames drawn while the view's levels are made anew: one with what was made let go, then one
   * before each timer set (the turns that make them)
   */
  const drawMadeAnew = async () => {
    const canvas = plugin.canvas3d!;
    const images: Promise<{ data: ArrayLike<number> }>[] = [];
    let time = now();
    const draw = () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
      // not waited for: the work would go on meanwhile
      images.push((canvas.graphics as WebGPUContext).readDrawingBuffer());
    };
    const { setTimeout } = globalThis;
    // a timer set meanwhile may go off after (a scratch buffer's, let go once idle), the canvas gone by then
    let isWatching = true;
    const spy = vi.spyOn(globalThis, 'setTimeout').mockImplementation(((f: () => void, ms?: number) =>
      setTimeout(() => {
        if (isWatching) draw();
        f();
      }, ms)) as typeof setTimeout);
    try {
      // let go without waiting for it: some are made again within the task, no frame between
      await canvas.whenLevelsMade({ anew: true, maxMs: 0 });
      await new Promise((resolve) => setImmediate(resolve));
      draw();
      expect(await canvas.whenLevelsMade()).toBe(true);
    } finally {
      isWatching = false;
      spy.mockRestore();
    }
    return (await Promise.all(images)).map(({ data }) => getLuma(data));
  };
  const isSameImage = (a: Float32Array, b: Float32Array) => a.every((v, i) => v === b[i]);

  /** `byCopy`: each listed at its own level, at two in a band alone; else at those the levels of all targets reach */
  const cases: [string, object, object, { byCopy: boolean }][] = [
    ['spheres culled on the CPU', { gpuCulling: false }, { type: 'spacefill' }, { byCopy: false }],
    ['spheres culled on the GPU', { gpuCulling: true }, { type: 'spacefill' }, { byCopy: false }],
    ['spheres of the page store', { pageStore: 'on' }, { type: 'spacefill' }, { byCopy: true }],
    ['Gaussian surfaces', {}, { type: 'gaussian-surface' }, { byCopy: true }],
    ['Gaussian surfaces of the page store', { pageStore: 'on' }, { type: 'gaussian-surface' }, { byCopy: true }],
    ['Gaussian surfaces of the CPU', {}, { type: 'gaussian-surface', tryUseGpu: false }, { byCopy: false }],
  ];
  // on a canvas of its own: the others' drew already
  it('waits for the levels a view wants before anything was drawn, on and off the page store', {
    tags: ['medium'],
  }, async () => {
    const shared = plugin;
    try {
      for (const pageStore of ['off', 'on']) {
        plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 256, height: 256 }, { own: true });
        try {
          await plugin.init();
          const canvas = plugin.canvas3d!;
          canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective', manualReset: true } });
          await withSheet({ pageStore }, { type: 'gaussian-surface' }, async () => {
            look(100);
            expect(await canvas.whenLevelsMade()).toBe(true);
            const { textureMesh } = await canvas.readDrawnLevels();
            expect(textureMesh.at(-1), pageStore).toBe(0);
            expect(arraySum(textureMesh), pageStore).toBeGreaterThanOrEqual(getInView());
          });
          // the same view told while its levels are held, then released: its levels waited for
          await withSheet({ pageStore }, { type: 'gaussian-surface' }, async ({ hold }) => {
            hold(true);
            // (nothing read or drawn between: either makes the lists)
            await canvas.whenLevelsMade();
            hold(false);
            expect(await canvas.whenLevelsMade()).toBe(true);
            expect((await canvas.readDrawnLevels()).textureMesh.at(-1), pageStore).toBe(0);
          });
        } finally {
          plugin.dispose();
        }
      }
    } finally {
      plugin = shared;
    }
  });

  it('counts none of a page store once its list has no copies left', async () => {
    const canvas = plugin.canvas3d!;
    await withSheet({ pageStore: 'on' }, { type: 'gaussian-surface' }, async ({ update }) => {
      look(100);
      expect(await canvas.whenLevelsMade()).toBe(true);
      expect(getTotal(await canvas.readDrawnLevels())).toBeGreaterThan(0);
      const { targetMapping } = sheet;
      await update(Particle.create({ coordinates: new Float32Array(0), targets: new Int32Array(0), targetMapping }));
      canvas.commit(true);
      expect(getTotal(await canvas.readDrawnLevels())).toBe(0);
    });
  });

  it.each(cases)('counts %s: none of those in view left out', async (_, props, structure, { byCopy }) => {
    const canvas = plugin.canvas3d!;
    await withSheet(props, structure, async () => {
      const finest: number[] = [];
      for (const radius of [30, 100, 400, 2000]) {
        look(radius);
        expect(await canvas.whenLevelsMade()).toBe(true);
        const levels = await canvas.readDrawnLevels();
        const [copies] = Object.values(levels);
        expect(Object.keys(levels)).toHaveLength(1);
        expect(getTotal(levels)).toBeGreaterThanOrEqual(getInView());
        // a copy's bounds and where it may be turned to: 45 Å; a band's copies at both its levels
        if (byCopy) expect(getTotal(levels)).toBeLessThanOrEqual(getInView(45) * 1.25);
        finest.push(copies.findIndex((n) => n > 0));
      }
      // the whole sheet, at the coarsest level alone; nearer views finer
      expect(getInView()).toBe(sheet.count);
      expect(getTotal(await canvas.readDrawnLevels())).toBe(sheet.count);
      expect(finest).toEqual([...finest].sort((a, b) => a - b));
      expect(finest[0]).toBeLessThan(finest[3]);
    });
    expect(getErrors()).toEqual([]);
  });

  it.each([
    ['spheres', {}, { type: 'spacefill' }],
    ['spheres of the page store', { pageStore: 'on' }, { type: 'spacefill' }],
    ['Gaussian surfaces', {}, { type: 'gaussian-surface' }],
    ['Gaussian surfaces of the page store', { pageStore: 'on' }, { type: 'gaussian-surface' }],
  ])('draws the copies of %s within its distance range alone', async (_, props, structure) => {
    const canvas = plugin.canvas3d!;
    // the sheet seen at a slant: its copies over a range of distances, the boundary at the middle's
    const { camera } = canvas;
    const before = camera.getSnapshot();
    const focus = camera.getFocus(middle, (Side * Step) / 2, Vec3.create(0, 0, 1), Vec3.create(0, 1.4, -1));
    // the whole sheet between the clip planes (the camera reset by hand: its radii as set)
    camera.setState({ ...focus, radius: Side * Step, radiusMax: Side * Step }, 0);
    const at = Vec3.distance(camera.state.position, middle);
    const drawn = async (lod?: Vec3) => {
      let total = 0;
      await withSheet(lod ? { ...props, lod } : props, structure, async () => {
        expect(await canvas.whenLevelsMade()).toBe(true);
        total = getTotal(await canvas.readDrawnLevels());
      });
      return total;
    };
    try {
      const all = await drawn();
      const near = await drawn(Vec3.create(-1, at, 0));
      const far = await drawn(Vec3.create(at, 0, 0));
      // each about half; a copy across the boundary in both (by its sphere, not its center: some are)
      expect(near).toBeGreaterThan(0);
      expect(far).toBeGreaterThan(0);
      expect(near).toBeLessThan(all * 0.75);
      expect(far).toBeLessThan(all * 0.75);
      expect(near + far).toBeGreaterThan(all);
    } finally {
      // the later tests' camera as it was
      camera.setState(before, 0);
    }
    expect(getErrors()).toEqual([]);
  });

  it.each([
    ['off the page store', {}],
    ['of the page store', { pageStore: 'on' }],
  ])('draws a flat target near by its surface, not its octahedron, %s', async (_, props) => {
    const canvas = plugin.canvas3d!;
    // a ring in a plane: thinner than the grid the quality makes
    const positions = Float32Array.from({ length: 600 }, (_, i) => [Math.cos(i), Math.sin(i - 1), 0][i % 3] * 10);
    const ring: ParticleTarget = {
      kind: 'sites',
      sites: { count: 200, positions, radii: new Float32Array(200).fill(1.7) },
    };
    const list = Particle.create({ coordinates: sheet.coordinates, targetMapping: new Map([[0, ring]]) });
    await withSheet(
      props,
      { type: 'gaussian-surface' },
      async () => {
        look(60);
        expect(await canvas.whenLevelsMade()).toBe(true);
        const { textureMesh } = await canvas.readDrawnLevels();
        expect(textureMesh[0]).toBeGreaterThanOrEqual(getInView());
        expect(textureMesh.at(-1)).toBe(0);
      },
      list,
    );
  });

  /**
   * lists of copies of molecules of different sizes (a range of the distance drawn at a level of its own by each):
   * `counts` a molecule's, one after another over the sheet, `idOf` its target's number
   */
  const createMixedLists = () => {
    const pcg = new PCG(2);
    const molecules = [1500, 100, 30].map(
      (count): ParticleTarget => ({
        kind: 'sites',
        sites: {
          count,
          positions: Float32Array.from({ length: count * 3 }, () => (pcg.float() - 0.5) * 6 * Math.cbrt(count)),
          radii: new Float32Array(count).fill(1.7),
        },
        center: Vec3(),
      }),
    );
    const coordinates = Float32Array.from({ length: 1200 * 3 }, (_, v) => {
      const i = Math.floor(v / 3);
      return [(i % Side) * Step, Math.floor(i / Side) * Step, 0][v % 3];
    });
    return (counts: readonly number[], idOf = (k: number) => k) =>
      Particle.create({
        label: 'Sheet',
        coordinates,
        targets: Int32Array.from(counts.flatMap((n, k) => new Array<number>(n).fill(idOf(k)))),
        targetMapping: new Map(molecules.map((molecule, k) => [idOf(k), molecule])),
      });
  };

  it('counts the copies of a layer that shares their poses with another as with poses of its own', async () => {
    stubImageData();
    const createList = createMixedLists();
    const each = [400, 400, 400];
    const list = createList(each);
    // the same particles (as `Particle.withTargets` tells), their targets numbered (what a layer's objects are in the
    // order of) the other way
    const reversed = { ...createList(each, (k) => 2 - k), movedFrom: { particles: list, transform: Mat4.identity() } };
    const canvas = plugin.canvas3d!;
    const getPoseSets = watchPoseSets(canvas.graphics.compute!);
    const surface = { type: 'gaussian-surface' };
    /** what a layer of the second draws, `sets` the sets of poses there are then */
    const count = async (sets: object[]) => {
      let counts: readonly number[] = [];
      await withSheet(
        {},
        surface,
        async () => {
          look(600);
          expect(await canvas.whenLevelsMade()).toBe(true);
          await drawSettled(canvas, 5);
          expect(getPoseSets()).toMatchObject(sets);
          counts = (await canvas.readDrawnLevels()).textureMesh;
        },
        reversed,
      );
      return counts;
    };
    await withSheet(
      { gpuCulling: true },
      { type: 'spacefill' },
      async () => {
        const shared = await count([{ holders: 2, parts: 3 }]);
        MergedCullerLimits.sharePoses = false;
        const own = await count([{ holders: 1, parts: 3 }]).finally(() => {
          MergedCullerLimits.sharePoses = true;
        });
        expect(own.filter((n) => n > 0).length).toBeGreaterThan(1);
        expect(shared).toEqual(own);
      },
      list,
    );
  });

  it("counts each target's copies by the poses it has now, once another has more of them", {
    tags: ['medium'],
  }, async () => {
    stubImageData();
    const createList = createMixedLists();
    // each its poses one after another in the order of the targets: as many above a copy's number before and after
    const [few, many] = [createList([200, 300, 700]), createList([700, 300, 200])];
    const canvas = plugin.canvas3d!;
    const count = async () => {
      look(600);
      expect(await canvas.whenLevelsMade()).toBe(true);
      await drawSettled(canvas, 5);
      return (await canvas.readDrawnLevels()).textureMesh;
    };
    const surface = { type: 'gaussian-surface' };
    const alone: (readonly number[])[] = [];
    for (const list of [few, many]) {
      await withSheet({ gpuCulling: true }, surface, async () => void alone.push(await count()), list);
    }
    expect(alone[0]).not.toEqual(alone[1]);
    await withSheet(
      { gpuCulling: true },
      surface,
      async ({ update }) => {
        expect(await count()).toEqual(alone[0]);
        await update(many);
        expect(await count()).toEqual(alone[1]);
        await update(few);
        expect(await count()).toEqual(alone[0]);
      },
      few,
    );
  });

  it('waits for the levels a view wants, within its time', async () => {
    const canvas = plugin.canvas3d!;
    await withSheet({}, { type: 'gaussian-surface' }, async () => {
      look(100);
      // the coarsest level alone is made before a view told what it wants
      const before = (await canvas.readDrawnLevels()).textureMesh;
      expect(before.slice(0, -1).every((n) => n === 0)).toBe(true);
      expect(await canvas.whenLevelsMade({ maxMs: 0 })).toBe(false);
      expect(await canvas.whenLevelsMade()).toBe(true);
      const after = (await canvas.readDrawnLevels()).textureMesh;
      expect(after[after.length - 1]).toBe(0);
      expect(getTotal({ after })).toBeGreaterThanOrEqual(getInView());
    });
  });

  it.each([
    ...cases.slice(2).map(([name, props, structure]) => [name, props, structure] as const),
    ['blob surfaces of the CPU', {}, { type: 'blob-surface', tryUseGpu: false }] as const,
    ['molecular surfaces', {}, { type: 'molecular-surface' }] as const,
  ])('draws a view of %s the same however the camera came to it, its levels made anew', async (_, props, structure) => {
    stubImageData();
    const canvas = plugin.canvas3d!;
    await withSheet(props, structure, async () => {
      const draw = async (radius: number) => {
        look(radius);
        expect(await canvas.whenLevelsMade({ anew: true })).toBe(true);
        return { levels: await canvas.readDrawnLevels(), image: await drawSettled(canvas, 4) };
      };
      // come to with nothing made yet, then from near, then through both
      const first = await draw(100);
      const radii = [[30], [2000, 400, 30]];
      for (const route of radii) {
        for (const radius of route) {
          look(radius);
          await canvas.whenLevelsMade();
        }
        const again = await draw(100);
        expect(again.levels).toEqual(first.levels);
        expect(again.image).toEqual(first.image);
      }
      // the levels the view wants, not the coarsest alone
      expect(Object.values(first.levels)[0].at(-1)).toBe(0);
    });
    expect(getErrors()).toEqual([]);
  });

  it.each([
    ...cases.slice(3).map(([name, props, structure]) => [name, props, structure] as const),
    ['blob surfaces of the CPU', {}, { type: 'blob-surface', tryUseGpu: false }] as const,
    ['molecular surfaces', {}, { type: 'molecular-surface' }] as const,
  ])('leaves no copy of %s out of a frame while its levels are made anew', async (_, props, structure) => {
    stubImageData();
    const canvas = plugin.canvas3d!;
    const { width, height } = canvas.camera.viewport;
    const getMissing = (image: Float32Array) => {
      const missing: number[] = [];
      for (let i = 0; i < sheet.count; ++i) {
        const center = Vec3.fromArray(Vec3(), sheet.coordinates as Float32Array, i * 3);
        const [x, y] = canvas.camera.project(Vec4(), center).map(Math.floor);
        // the pixels of a molecule's inner part (the sites are a few: one pixel may be a hole)
        const reach = Math.ceil(canvas.camera.project(Vec4(), Vec3.add(Vec3(), center, Vec3.create(8, 0, 0)))[0] - x);
        if (x < reach || y < reach || x >= width - reach || y >= height - reach) continue;
        let isDrawn = false;
        for (let dy = -reach; dy <= reach; ++dy) {
          for (let dx = -reach; dx <= reach; ++dx) isDrawn ||= image[(y + dy) * width + x + dx] !== image[0];
        }
        if (!isDrawn) missing.push(i);
      }
      return missing;
    };
    await withSheet(props, structure, async () => {
      look(100);
      await canvas.whenLevelsMade({ anew: true });
      const settled = await drawSettled(canvas, 4);
      expect(getMissing(settled)).toEqual([]);
      const images = await drawMadeAnew();
      for (const image of images) expect(getMissing(image)).toEqual([]);
      // the coarser levels in their place were drawn meanwhile
      expect(images.some((image) => !isSameImage(image, settled))).toBe(true);
      expect(isSameImage(await drawSettled(canvas, 4), settled)).toBe(true);
    });
    // a copy not drawn is seen
    expect(getMissing(await drawSettled(canvas, 1)).length).toBeGreaterThan(5);
    expect(getErrors()).toEqual([]);
  });

  it.each(['cartoon', 'gaussian-surface'])(
    "draws a structure's %s the same however the camera came to it, its levels made anew",
    async (type) => {
      stubImageData();
      const canvas = plugin.canvas3d!;
      const data = await plugin.builders.data.rawData({
        data: readFileSync(new URL('../../../../../data/examples/1crn.cif', import.meta.url), 'utf8'),
      });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
      const structure = await plugin.builders.structure.createStructure(
        await plugin.builders.structure.createModel(trajectory),
      );
      const levels = { lodTolerance: 2, lodOnDemand: true };
      const typeParams = {
        quality: 'custom',
        linearSegments: 8,
        radialSegments: 16,
        resolution: 1,
        // the built trace: one drawn from control points has no levels to make
        ...(type === 'cartoon' ? { tryUseGpu: false } : {}),
        ...levels,
      };
      await plugin.builders.structure.representation.addRepresentation(structure, { type, typeParams } as never);
      canvas.commit(true);
      const { center } = structure.data!.boundary.sphere;
      const lookAt = (radius: number) => canvas.camera.setState(canvas.camera.getFocus(center, radius));
      const getVertexCount = () =>
        canvas.getRenderObjects().reduce((s, o) => s + (o.values.uVertexCount.ref.value as number), 0);
      const draw = async () => {
        lookAt(400);
        expect(await canvas.whenLevelsMade({ anew: true })).toBe(true);
        return { count: getVertexCount(), image: await drawSettled(canvas, 4) };
      };
      const first = await draw();
      lookAt(20);
      expect(await canvas.whenLevelsMade()).toBe(true);
      const near = getVertexCount();
      // never without it: coarser or finer, about as much of the image
      const getCovered = (image: Float32Array) => image.reduce((n, v) => n + (v !== image[0] ? 1 : 0), 0);
      const nearCovered = getCovered(await drawSettled(canvas, 4));
      for (const image of await drawMadeAnew()) {
        expect(getCovered(image)).toBeGreaterThan(nearCovered / 2);
      }
      const again = await draw();
      expect(again.image).toEqual(first.image);
      // a mesh's finer levels made near, then gone
      if (type === 'cartoon') {
        expect(near).toBeGreaterThan(first.count);
        expect(again.count).toBe(first.count);
      }
      await plugin.build().delete(data.ref).commit();
      canvas.commit(true);
      expect(getErrors()).toEqual([]);
    },
  );

  it('changes nothing of the frames', async () => {
    stubImageData();
    const canvas = plugin.canvas3d!;
    await withSheet({ gpuCulling: true }, { type: 'gaussian-surface' }, async () => {
      look(400);
      await canvas.whenLevelsMade();
      const before = await drawSettled(canvas);
      await canvas.readDrawnLevels();
      expect(await drawSettled(canvas, 1)).toEqual(before);
    });
  });

  it("draws the spec's example, as it is written there", async () => {
    const spec = readFileSync(new URL('../../../../graphics/_spec/levels-of-detail.md', import.meta.url), 'utf8');
    const [, code] = /```ts\r?\n([\s\S]*?)```/.exec(spec.slice(spec.indexOf('## 9.')))!;
    const canvas = plugin.canvas3d!;
    const scope = { canvas, Particle, ParticleTargetRepresentationProvider, ColorTheme, SizeTheme, PD, Vec3 };
    const body = `return (async () => {${stripTypeScriptTypes(code)}\nreturn { near, far, repr }; })()`;
    // biome-ignore lint/nursery/noImpliedEval: the example run is the test
    const { near, far, repr } = await new Function(...Object.keys(scope), body)(...Object.values(scope));
    expect(getTotal(near)).toBeGreaterThan(0);
    expect(getTotal(near)).toBeLessThan(1000);
    expect(near.textureMesh.at(-1)).toBe(0);
    expect(getTotal(far)).toBe(10_000);
    expect(far.textureMesh.at(-1)).toBe(10_000);
    canvas.remove(repr);
    canvas.commit(true);
    repr.destroy();
    expect(getErrors()).toEqual([]);
  });
});
