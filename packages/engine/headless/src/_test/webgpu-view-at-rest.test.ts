/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StereoCameraParams } from '@molstar/graphics/canvas3d/camera/stereo';
import type { Canvas3D, Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { EveryLoci } from '@molstar/model/model/loci';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import {
  countDiffering,
  createNested,
  createSheet,
  drawToRest,
  getSheetCenter,
  isOnStore,
  readImage,
  stubImageData,
  type TargetRepr,
  type TargetReprOptions,
  withTargetRepr,
} from './target-sheet.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { type StepClock, stepClock } from './step-clock.js';

// A still view keeps what its last cull on the GPU found: it draws no frames of its own and culls nothing again, but
// where what is drawn changes. What hid others goes with the camera still: they are drawn, as with nothing before them.

const Size = 200;
const Medium = { timeout: 120_000, tags: ['medium'] };

/** more copies of a target than its first room on the store: what a cull counts is read back */
const Side = 36;
const sheet = createSheet(20, Side);
const Center = getSheetCenter(Side);

/** the pixels of an image drawn, not of its white background */
function countLit(data: Uint8Array) {
  let n = 0;
  for (let i = 0; i < data.length; i += 4) if (Math.min(data[i], data[i + 1], data[i + 2]) < 240) n += 1;
  return n;
}

/** a wall of spheres before the sheet, which hides all of it */
function createWall(): ParticleList {
  const n = 90;
  const positions = Float32Array.from({ length: n * n * 3 }, (_, v) => {
    const i = Math.floor(v / 3);
    return [((i % n) - (n - 1) / 2) * 25, (Math.floor(i / n) - (n - 1) / 2) * 25, 0][v % 3];
  });
  const wall = {
    kind: 'sites',
    sites: { count: n * n, positions, radii: new Float32Array(n * n).fill(40) },
    center: Vec3.create(0, 0, 0),
  } as ParticleTarget;
  return Particle.create({
    label: 'wall',
    coordinates: Float32Array.of(Center[0], Center[1], 200),
    targets: Int32Array.of(0),
    targetMapping: new Map([[0, wall]]),
  } as never);
}

/** How far above the sheet its copies are seen as each kind, and what of the kind makes them large enough for it */
const Looks = {
  // all of them
  spacefill: { distance: 1600, structure: { sizeFactor: 10 } },
  'gaussian-surface': { distance: 350, structure: {} },
  cartoon: { distance: 350, structure: {} },
  'ball-and-stick': { distance: 280, structure: { ballSize: 2 } },
};
type Kind = keyof typeof Looks;

/** The ways a frame culls its views */
const Modes = {
  'as by default': () => ({}),
  // each sample's view moved within a pixel
  samples: (p) => ({ multiSample: { ...p.multiSample, mode: 'temporal', sampleLevel: 3 } }),
  // no second phase: what comes into view is drawn by the next frame
  stereo: (p) => ({
    camera: { ...p.camera, stereo: { name: 'on', params: PD.getDefaultValues(StereoCameraParams) } },
    multiSample: { ...p.multiSample, mode: 'temporal', sampleLevel: 3 },
  }),
  'one phase': (p) => ({ hiZ: { ...p.hiZ, twoPhase: false } }),
  // the thickness culled apart
  illumination: (p) => ({
    illumination: {
      ...p.illumination,
      enabled: true,
      maxIterations: 1,
      rendersPerFrame: [1, 1],
      targetFps: 0,
      thicknessMode: 'auto',
    },
  }),
  // levels read back frames later
  'the CPU': (p) => ({
    hiZ: { ...p.hiZ, enabled: true },
    renderer: { ...p.renderer, gpuCulling: 'off' },
  }),
} satisfies { [name: string]: (p: Canvas3DProps) => object };
type Mode = keyof typeof Modes;

/** What may become of the wall, none of it before the sheet after */
const Changes = {
  hidden: (canvas, repr) => {
    repr.setState({ visible: false });
    canvas.syncVisibility();
  },
  moved: (canvas, repr) => {
    repr.setState({ transform: Mat4.fromTranslation(Mat4(), Vec3.create(20000, 0, 0)) });
    canvas.update(repr);
  },
  dragged: (canvas, repr) => {
    repr.setState({ previewTransform: Mat4.fromTranslation(Mat4(), Vec3.create(20000, 0, 0)) });
    canvas.requestDraw();
  },
  clipped: async (canvas, repr, wall) => {
    const all = {
      type: 'sphere',
      invert: false,
      position: Vec3.create(Center[0], Center[1], 200),
      rotation: { axis: Vec3.create(1, 0, 0), angle: 0 },
      scale: Vec3.create(9000, 9000, 9000),
      transform: Mat4.identity(),
    };
    await repr.createOrUpdate({ clip: { variant: 'pixel', objects: [all] } } as never, wall).run();
    canvas.update(repr);
  },
  'made transparent': async (canvas, repr, wall) => {
    await repr.createOrUpdate({ alpha: 0 } as never, wall).run();
    canvas.update(repr);
  },
  removed: (canvas, repr) => {
    canvas.remove(repr);
    canvas.commit(true);
  },
} satisfies { [name: string]: (canvas: Canvas3D, repr: TargetRepr, wall: ParticleList) => unknown };
type Change = keyof typeof Changes;
type Expected = { readonly idleMs?: number; readonly noise?: number };

describe.skipIf(!WebGPU.module)('a view at rest on WebGPU', () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  let canvas: Canvas3D;
  let clock: StepClock;
  beforeAll(async () => {
    stubImageData();
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
    clock = stepClock();
    canvas = plugin.canvas3d!;
    const { camera, multiSample, postprocessing } = canvas.props;
    canvas.setProps({
      userInteractionReleaseMs: 0,
      camera: { ...camera, manualReset: true, mode: 'perspective' },
      multiSample: { ...multiSample, mode: 'off' },
      postprocessing: {
        ...postprocessing,
        occlusion: { name: 'off', params: {} },
        outline: { name: 'off', params: {} },
      },
    });
  });
  afterAll(async () => {
    plugin?.dispose();
    await clock?.stop();
  });

  async function withMode<T>(mode: Mode, f: () => Promise<T>) {
    const { camera, hiZ, illumination, multiSample, renderer } = canvas.props;
    canvas.setProps(Modes[mode](canvas.props) as never);
    try {
      return await f();
    } finally {
      canvas.setProps({ camera, hiZ, illumination, multiSample, renderer });
    }
  }
  /** `f` with regions of little room: a copy without is drawn elsewhere until its own has grown, by the counts read */
  async function withLittleRoom<T>(f: () => Promise<T>) {
    const limits = { ...MergedCullerLimits };
    Object.assign(MergedCullerLimits, { regionSlots: 0, regionLeast: 1 });
    try {
      return await f();
    } finally {
      Object.assign(MergedCullerLimits, limits);
    }
  }
  /** the canvas drawn to rest from a frame asked for; the frames it drew */
  const draw = async (idleMs?: number) => {
    canvas.requestDraw();
    const frames = await drawToRest(canvas, clock, idleMs);
    expect(frames, 'comes to rest').toBeDefined();
    return frames!;
  };
  /**
   * drawn until its last cull stands: first with no depths yet, then twice against those of its own view, at last to rest
   */
  const settle = async (idleMs?: number) => {
    for (let i = 0; i < 3; ++i) await draw(0);
    await draw(idleMs);
  };
  const Stores = ['auto', 'on'] as const;
  type Store = (typeof Stores)[number];
  /** the stores a mode draws: a page store is culled on the GPU alone */
  const getStores = (mode: Mode) => (mode === 'the CPU' ? Stores.slice(0, 1) : Stores);
  const ofSheet = (type: Kind, pageStore: Store): TargetReprOptions => ({
    list: sheet,
    type,
    structure: Looks[type].structure,
    // off the store too: of few copies, by default on the CPU
    props: { gpuCulling: true },
    levels: true,
    pageStore,
    target: Center,
    radius: 900,
  });

  /**
   * The sheet drawn with nothing before it, behind the wall, and once `change` is made of that, each to rest from above.
   * No frame is seen from between the two: one culled against its depths leaves out nothing
   */
  async function uncover(type: Kind, pageStore: Store, change: Change, idleMs?: number) {
    const look = () => {
      const position = Vec3.create(Center[0], Center[1], Looks[type].distance);
      const view = { target: Center, position, up: Vec3.create(0, 1, 0), radius: 700, radiusMax: 700 };
      canvas.camera.setState(view, 0);
    };
    const o = ofSheet(type, pageStore);
    const bare = await withTargetRepr(canvas, o, async (repr) => {
      expect(isOnStore(repr)).toBe(pageStore === 'on');
      look();
      await draw(idleMs);
      return readImage(canvas);
    });
    const list = createWall();
    const wall: TargetReprOptions = {
      list,
      type: 'spacefill',
      structure: { sizeFactor: 40 },
      pageStore: 'auto',
      target: Center,
      radius: 900,
    };
    return withTargetRepr(canvas, wall, (wallRepr) =>
      withTargetRepr(canvas, o, async () => {
        look();
        await settle(idleMs);
        const covered = await readImage(canvas);
        await Changes[change](canvas, wallRepr, list);
        const frames = await drawToRest(canvas, clock, idleMs);
        return { bare, covered, uncovered: await readImage(canvas), frames };
      }),
    );
  }
  /** `noise`: the most of its pixels in which two images of the same differ */
  async function expectUncovered(type: Kind, pageStore: Store, change: Change, { idleMs, noise = 0 }: Expected = {}) {
    const { bare, covered, uncovered, frames } = await uncover(type, pageStore, change, idleMs);
    const name = `${type}, ${pageStore}`;
    const lit = countLit(bare);
    expect(lit, name).toBeGreaterThan(500);
    expect(countDiffering(bare, covered), name).toBeGreaterThan(10_000);
    expect.soft(countDiffering(bare, uncovered), name).toBeLessThanOrEqual(noise * lit);
    expect.soft(frames, name).toBeLessThan(20);
  }

  it('draws copies whole once what hid them is hidden', async () => {
    for (const pageStore of Stores) await expectUncovered('spacefill', pageStore, 'hidden', { idleMs: 0 });
  }, 120_000);

  it.each(Object.keys(Changes) as Change[])('draws copies whole once what hid them is %s', Medium, async (change) => {
    await withLittleRoom(async () => {
      for (const pageStore of Stores) await expectUncovered('spacefill', pageStore, change);
    });
  });

  // the levels of what comes into view made then: tinted by them
  it.each(['gaussian-surface', 'cartoon', 'ball-and-stick'] as const)(
    'draws copies whole and at their levels once what hid them is hidden: a %s',
    Medium,
    async (type) => {
      const { renderer } = canvas.props;
      canvas.setProps({ renderer: { ...renderer, debugLevels: true } });
      try {
        await withLittleRoom(async () => {
          for (const pageStore of Stores) await expectUncovered(type, pageStore, 'hidden');
        });
      } finally {
        canvas.setProps({ renderer });
      }
    },
  );

  it.each((Object.keys(Modes) as Mode[]).slice(1))(
    'draws copies whole once what hid them is hidden, culled by %s',
    Medium,
    async (mode) =>
      withMode(mode, async () => {
        const noise = mode === 'illumination' ? 0.1 : 0;
        for (const type of ['spacefill', 'gaussian-surface'] as const) {
          for (const pageStore of getStores(mode)) await expectUncovered(type, pageStore, 'hidden', { noise });
        }
      }),
  );

  it.each([
    ['samples', 'spacefill', undefined],
    ['samples', 'gaussian-surface', undefined],
    ['stereo', 'spacefill', undefined],
    ['stereo', 'gaussian-surface', undefined],
    ['one phase', 'spacefill', undefined],
    ['the CPU', 'spacefill', undefined],
    ['illumination', 'spacefill', undefined],
    ['illumination', 'gaussian-surface', undefined],
    // culled, never drawn: all of it nearer than its range
    ['illumination', 'gaussian-surface', Vec3.create(5000, 6000, 0)],
  ] as const)('comes to rest, its frames culled by %s: a %s, in range %s', Medium, async (mode, type, lod) =>
    withMode(mode, async () => {
      for (const pageStore of getStores(mode)) {
        const sheetO = ofSheet(type, pageStore);
        const o = { ...sheetO, props: { ...sheetO.props, ...(lod && { lod }) } };
        await withTargetRepr(canvas, o, async (repr) => {
          expect(isOnStore(repr)).toBe(pageStore === 'on');
          await canvas.whenLevelsMade();
          await draw();
          // drawn anew a few times at most, not once a tick
          expect(await draw()).toBeLessThan(20);
        });
      }
    }),
  );

  // a template's particles themselves have coarser levels, wanted by the view (`ParticleNesting.getTemplateLevels`)
  it('comes to rest with a template of many particles, its thickness culled apart', Medium, async () =>
    withMode('illumination', async () => {
      const list = createNested(createSheet(6, 64), getSheetCenter(64));
      const o = { ...ofSheet('spacefill', 'on'), structure: {}, list, radius: 2500 };
      await withTargetRepr(canvas, o, async (repr) => {
        expect(isOnStore(repr)).toBe(true);
        await draw();
        expect(await draw()).toBeLessThan(20);
      });
    }),
  );

  it('culls nothing again for a frame asked for or a mark, but where what is drawn changes', Medium, async () => {
    const compute = (canvas.graphics as WebGPUContext).compute!;
    const passes = vi.spyOn(compute, 'beginComputePass');
    const takeCulls = () => {
      const labels = passes.mock.calls.map(([{ label }]) => label);
      passes.mockClear();
      return labels.filter((label) => label.includes('cull'));
    };
    const { marking } = canvas.props;
    canvas.setProps({ marking: { ...marking, enabled: true } });
    try {
      for (const type of ['spacefill', 'gaussian-surface'] as const) {
        for (const pageStore of Stores) {
          await withTargetRepr(canvas, ofSheet(type, pageStore), async (repr) => {
            await settle();
            takeCulls();
            await draw();
            expect(takeCulls(), `${type}, ${pageStore}`).toEqual([]);
            canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
            await drawToRest(canvas, clock);
            await draw();
            expect(takeCulls(), `${type}, ${pageStore}, marked`).toEqual([]);
            repr.setState({ transform: Mat4.fromTranslation(Mat4(), Vec3.create(1, 0, 0)) });
            canvas.update(repr);
            await drawToRest(canvas, clock);
            expect(takeCulls().length, `${type}, ${pageStore}, moved`).toBeGreaterThan(0);
            canvas.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);
          });
        }
      }
    } finally {
      passes.mockRestore();
      canvas.setProps({ marking });
    }
  });
});
