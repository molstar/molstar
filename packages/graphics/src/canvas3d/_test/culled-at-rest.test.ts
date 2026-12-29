/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What a canvas that came to rest was last culled by, and what of it was read back (`_spec/canvas.md` §1), on a device
// that accepts every call: which culls, passes and submissions a frame has, not its pixels

import { afterEach, describe, expect, it, vi } from 'vitest';
import { Interval } from '@molstar/core/data/int/interval';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Mat4, Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { ColorNames } from '@molstar/core/util/color/names';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { EveryLoci } from '@molstar/model/model/loci';
import { BaseGeometry } from '../../geo/geometry/base.js';
import { getLodPixelLevelsValue, LodNominalRadius } from '../../geo/geometry/lod-levels.js';
import { Spheres } from '../../geo/geometry/spheres/spheres.js';
import { createTransform } from '../../geo/geometry/transform-data.js';
import { createStubDevice } from '../../gl/_test/stub-gpu.js';
import type { RenderCamera } from '../../gl/camera.js';
import type { OcclusionPyramid } from '../../gl/compute/cell-cull.js';
import { setOccluderGrid } from '../../gl/occluder-grid.js';
import { createMergedRenderObject, createRenderObject, type GraphicsRenderObject } from '../../gl/render-object.js';
import type { GraphicsRenderable } from '../../gl/renderable.js';
import type { MergedInstanceSource } from '../../gl/renderable/merged-source.js';
import { createDataArray } from '../../gl/renderable/util.js';
import { Scene } from '../../gl/scene.js';
import { createWebGPUContext } from '../../gl/webgpu/context.js';
import { ParticlePageStore, StorePageSize } from '../../repr/particles/representation/target/page-store.js';
import { ShapeRepresentation } from '../../repr/shape/representation.js';
import { Visual } from '../../repr/visual.js';
import { StereoCamera } from '../camera/stereo.js';
import { Canvas3D, Canvas3DContext, Canvas3DParams, type PartialCanvas3DProps } from '../canvas3d.js';
import { DefaultCanvasEffects } from '../effects/default.js';
import { ScaleLine } from '../helper/scale-line.js';
import { DefaultPasses } from '../passes/default-passes.js';
import { HiZPass } from '../passes/hi-z.js';
import { IlluminationPass } from '../passes/illumination.js';
import { getJitterOffsets } from '../passes/jitter.js';

type Shown = Parameters<Canvas3D['add']>[0];

/** a representation of the render objects given */
function createRepr(renderObjects: readonly GraphicsRenderObject[]) {
  const base = ShapeRepresentation((_: unknown, s: never) => s, Spheres.Utils);
  return Object.create(base, { renderObjects: { value: renderObjects } }) as Shown;
}

const sphere = () => Spheres.create(new Float32Array([0, 0, 0]), new Float32Array([0]), 1);

/** a sheet of copies at `z`, culled on the CPU */
function createPlainSheet(z = 0, alpha = 1) {
  const props = { ...PD.getDefaultValues(Spheres.Params), cellSize: 8, batchSize: 32, alpha };
  const n = SheetCount;
  const transforms = new Float32Array(n * 16);
  for (let i = 0; i < n; ++i) {
    const at = Mat4.fromTranslation(Mat4(), Vec3.create((i % 6) * 8, Math.floor(i / 6) * 8, z));
    Mat4.toArray(at, transforms, i * 16);
  }
  const transform = createTransform(transforms, n, Sphere3D.create(Vec3(), 2.5), props.cellSize, props.batchSize);
  const simple = BaseGeometry.createSimple(ColorNames.orange, 1, transform);
  const values = Spheres.Utils.createValues(sphere(), simple.transform, simple.locationIterator, simple.theme, props);
  return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1);
}

/** one merged and culled on the GPU */
const createSheet = (z = 0, alpha = 1) => createMergedRenderObject([createPlainSheet(z, alpha)], { gpuCulling: true });

/**
 * two objects culled as one, of a page store of two targets, a target each: `told` gets an object's name as what its
 * records hold is told (`wants`)
 */
function createStoreObjects(names: readonly [string, string], told: string[]) {
  const n = 100;
  const list: ParticleList = {
    count: n,
    targets: Int32Array.from({ length: n }, (_, i) => 1 + (i % 2)),
    targetInfo: new Map(),
    coordinates: Float32Array.from({ length: n * 3 }, (_, i) => [(i / 3) % 5, (i / 15) % 5, 0][i % 3]),
    rotations: Float32Array.from({ length: n * 4 }, (_, i) => (i % 4 === 3 ? 1 : 0)),
    radii: new Float32Array(n).fill(1),
    getParticleLabel: (i) => `${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
  const store = new ParticlePageStore();
  store.add(1, list, 0, { centerOf: () => Vec3(), scaleByRadius: () => false, accepts: () => true });
  const count = store.pool.count;
  const levels = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
  const none = (): ReturnType<ParticlePageStore['takeChanges']> => ({
    written: [],
    released: [],
    copies: [],
    members: new Set(),
    freed: [],
    grown: false,
  });
  const changes = store.takeChanges();
  const once = () => {
    let next = changes;
    return () => {
      const taken = next;
      next = none();
      return taken;
    };
  };
  const shared = { takeChanges: once(), reaches: Array.from({ length: count }, () => 1) };
  return names.map((name, k) => {
    const members = Array.from({ length: count }, (_, m) => {
      const props = PD.getDefaultValues(Spheres.Params);
      const values = Spheres.Utils.createValuesSimple(sphere(), props, ColorNames.orange, 1);
      ValueCell.update(values.colorType, 'instance');
      ValueCell.update(values.markerType, 'instance');
      if (m === k) ValueCell.update(values.lodLevels, levels);
      return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1);
    });
    const layer = (itemSize: 1 | 4) =>
      ValueCell.create(createDataArray(store.pageCapacity * StorePageSize, itemSize, Uint8Array));
    const source = {
      layers: new Map([
        ['tColor', layer(4)],
        ['tMarker', layer(1)],
      ]),
      paged: {
        source: store,
        takeChanges: once(),
        reaches: Array.from({ length: count }, (_, m) => (m === k ? 1 : -1)),
        shared,
        wants: { version: 1, mapping: 1, tell: () => void told.push(name) },
      },
    } as unknown as MergedInstanceSource;
    return createMergedRenderObject(members, { gpuCulling: true, source });
  });
}

/** the copies of `createPlainSheet`, and those at its left */
const SheetCount = 36;
const isLeft = ({ center, radius }: Sphere3D) => radius < 30 && center[0] < 20 && center[2] < 10;

const Corners = [-1, 1].flatMap((x) => [-1, 1].flatMap((y) => [-1, 1].map((z) => Vec3.create(x, y, z))));
/** how far a corner of what `camera` draws lies outside of what its frames are culled for (`RenderCamera.cullView`) */
function getPastCull(camera: RenderCamera) {
  if (!camera.cullView) return 0;
  const { frustum } = camera.cullView;
  const inverse = Mat4.invert(Mat4(), camera.projectionView);
  const past = Corners.flatMap((corner) => {
    const p = Vec3.transformMat4(Vec3(), corner, inverse);
    return [0, 1, 2, 3, 4, 5].map((i) => -Plane3D.distanceToPoint(frustum[i as Frustum3D.PlaneIndex], p));
  });
  return Math.max(...past);
}

const Off = { name: 'off' as const, params: {} };
const Defaults = PD.getDefaultValues(Canvas3DParams);
const stereoOn = {
  name: 'on' as const,
  params: PD.getDefaultValues(Canvas3DParams.camera.params.stereo.map('on').params),
};
/** an effect, so that the scene is not drawn straight to the drawing buffer */
const outlineOn = {
  name: 'on' as const,
  params: PD.getDefaultValues(Canvas3DParams.postprocessing.params.outline.map('on').params),
};

/** how the frames of a canvas are culled */
const Views: { [name: string]: PartialCanvas3DProps } = {
  'in two phases': {},
  'in one phase': { hiZ: { ...Defaults.hiZ, twoPhase: false } },
  'as stereo eyes': { camera: { ...Defaults.camera, helper: { axes: Off, scale: Off }, stereo: stereoOn } },
};

/** tested on the CPU too, by levels read back */
const CpuTested: PartialCanvas3DProps = { hiZ: { ...Defaults.hiZ, enabled: true } };

const disposables: (() => void)[] = [];
afterEach(() => {
  vi.restoreAllMocks();
  for (const dispose of disposables.splice(0)) dispose();
});

function setup(props: PartialCanvas3DProps = {}, features: readonly string[] = []) {
  const scenes: Scene[] = [];
  const createScene = Scene.create;
  vi.spyOn(Scene, 'create').mockImplementation((...args) => {
    const scene = createScene(...args);
    scenes.push(scene);
    return scene;
  });
  const device = createStubDevice();
  for (const f of ['indirect-first-instance', ...features]) (device.features as unknown as Set<string>).add(f);
  const graphics = createWebGPUContext(device, {
    width: 256,
    height: 256,
    // the device probes these by drawing and reading back, which a stub can't
    drawsInBundles: true,
    fragDepthInBundles: true,
    viewportOutsideTarget: true,
  });
  const context = Canvas3DContext.fromGraphicsWithoutCanvas(
    graphics,
    new DefaultAssetManager(),
    { transparency: 'blended' },
    { passes: DefaultPasses },
  );
  const canvas = Canvas3D.create(
    context,
    {
      camera: { ...Defaults.camera, helper: { axes: Off, scale: Off } },
      multiSample: { ...Defaults.multiSample, mode: 'off' },
      illumination: { ...Defaults.illumination, enabled: false },
      postprocessing: { ...Defaults.postprocessing, enabled: true, outline: outlineOn },
      cameraResetDurationMs: 0,
      // `rest` waits by turns, not by the clock
      userInteractionReleaseMs: 0,
      ...props,
    },
    {},
    { effects: DefaultCanvasEffects },
  );
  disposables.push(() => {
    canvas.dispose();
    context.dispose();
  });

  /** what a frame did, in order */
  const events: string[] = [];
  let pyramid: OcclusionPyramid | undefined;
  const getPyramid = Object.getOwnPropertyDescriptor(HiZPass.prototype, 'gpuPyramid')!.get!;
  vi.spyOn(HiZPass.prototype, 'gpuPyramid', 'get').mockImplementation(function (this: HiZPass) {
    return (pyramid = getPyramid.call(this));
  });
  /** what the CPU's test hides once it has levels (all zeros here); none: what it makes of those */
  const cpu: { isOccluded?: (s: Sphere3D) => boolean } = {};
  const getTest = Object.getOwnPropertyDescriptor(HiZPass.prototype, 'occlusionTest')!.get!;
  vi.spyOn(HiZPass.prototype, 'occlusionTest', 'get').mockImplementation(function (this: HiZPass) {
    const test = getTest.call(this);
    if (test) events.push('tested on the CPU');
    return test && (cpu.isOccluded ?? test);
  });
  const compute = graphics.compute!;
  const beginCompute = compute.beginComputePass.bind(compute);
  vi.spyOn(compute, 'beginComputePass').mockImplementation((options) => {
    const label = options?.label ?? '';
    if (label.endsWith('second phase')) events.push('second phase');
    else if (label === 'merged cell culling' || label === 'paged cell culling') {
      const isOwn = !pyramid || pyramid.of === pyramid.now;
      events.push(!pyramid ? 'culled by none' : isOwn ? 'culled' : 'culled by what was drawn before');
    }
    beginCompute(options);
  });
  /** called as an opaque pass begins */
  const opaque = { begun: () => {} };
  const beginRender = graphics.beginRenderPass.bind(graphics);
  vi.spyOn(graphics, 'beginRenderPass').mockImplementation((...args) => {
    events.push('pass');
    if (args[1]?.label === 'opaque') opaque.begun();
    return beginRender(...args);
  });
  const submit = device.queue.submit.bind(device.queue);
  vi.spyOn(device.queue, 'submit').mockImplementation((buffers) => {
    events.push('submit');
    submit(buffers);
  });

  let time = 0;
  let drawn = 0;
  canvas.didDraw.subscribe(() => void (drawn += 1));
  /** what `run` did */
  const during = (run: () => void) => {
    events.length = 0;
    pyramid = undefined;
    run();
    return [...events];
  };
  /** what the next tick did, where it drew */
  const tick = () => {
    const before = drawn;
    const did = during(() => void canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true }));
    return drawn > before ? did : undefined;
  };
  /** ticked until nothing is wanted: what each frame drawn meanwhile did */
  const rest = async () => {
    const frames: string[][] = [];
    for (let i = 0, still = 0; still < 3; ++i) {
      if (i > 60) throw new Error('no rest');
      const frame = tick();
      if (frame) frames.push(frame);
      await graphics.resources.pending.whenReady();
      // what lands is told in a microtask of its own
      await new Promise((resolve) => setTimeout(resolve, 0));
      still = frame || canvas.wantsFrames ? 0 : still + 1;
    }
    return frames;
  };
  const add = (repr: Shown) => {
    canvas.add(repr);
    canvas.commit(true);
    canvas.requestCameraReset({ durationMs: 0 });
  };
  const getLists = ({ values }: GraphicsRenderObject) => {
    const renderables = scenes.flatMap((s) => s.renderables as readonly GraphicsRenderable[]);
    return renderables.find((r) => r.values.aTransform === values.aTransform)!.getDrawnLists!()!;
  };
  /** the instances of an object culled on the CPU that its last lists draw */
  const getDrawnCount = (o: GraphicsRenderObject) =>
    getLists(o).reduce(
      (n, { count, instanceCounts }) => n + instanceCounts.slice(0, count).reduce((a, b) => a + b, 0),
      0,
    );
  /** the draws of its last lists, on the GPU's records too */
  const getDrawCount = (o: GraphicsRenderObject) => getLists(o).reduce((n, { count }) => n + count, 0);
  return { canvas, graphics, add, during, tick, rest, opaque, cpu, getDrawnCount, getDrawCount };
}

describe('a canvas at rest', () => {
  /** whether the last frame drew what came into view: culled by levels of what it draws, or in a second phase */
  const isWhole = (frame: readonly string[]) =>
    frame.includes('second phase') || !frame.includes('culled by what was drawn before');

  it.each(Object.keys(Views))('drew what a host moves in `frameStarted`, culled %s', async (view) => {
    const { canvas, add, rest } = setup(Views[view]);
    const repr = createRepr([createSheet()]);
    add(repr);
    await rest();

    // a move in each of three frames, the last asking for no frame after it
    let moves = 3;
    const sub = canvas.frameStarted.subscribe(({ kind }) => {
      if (kind !== 'scene' || moves === 0) return;
      moves -= 1;
      canvas.update(repr, true);
      if (moves > 0) canvas.requestDraw();
    });
    canvas.requestDraw();
    const frames = await rest();
    sub.unsubscribe();
    expect(moves).toBe(0);
    expect(frames.length).toBeGreaterThanOrEqual(3);
    expect(isWhole(frames.at(-1)!), JSON.stringify(frames)).toBe(true);
  });

  it.each([...Object.keys(Views), 'on the CPU'])(
    'comes to rest where a host writes in each frame, culled %s',
    async (view) => {
      const { canvas, add, rest, cpu, getDrawnCount } = setup(Views[view] ?? CpuTested);
      const sheet = view in Views ? createSheet() : createPlainSheet();
      const repr = createRepr([sheet]);
      add(repr);
      await rest();
      cpu.isOccluded = isLeft;

      // each write another content than what the frame before hid by
      let writes = 0;
      const sub = canvas.frameStarted.subscribe(({ kind }) => {
        if (kind !== 'scene') return;
        writes += 1;
        canvas.update(repr, true);
      });
      canvas.requestDraw();
      const frames = await rest();
      sub.unsubscribe();
      expect(writes).toBe(frames.length);
      expect(frames.length).toBeLessThanOrEqual(5);
      expect(isWhole(frames.at(-1)!), JSON.stringify(frames)).toBe(true);
      // nor by the levels read back, always a frame's before
      if (!(view in Views)) {
        expect(frames.map((f) => f.includes('tested on the CPU'))).toEqual([true, true, true, true, false]);
        expect(getDrawnCount(sheet)).toBe(SheetCount);
      }
      // (and one asked for by nothing else goes on asking after it)
      canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
      expect(isWhole((await rest()).at(-1)!)).toBe(true);
    },
  );

  const Untested: { [how: string]: (canvas: Canvas3D) => void } = {
    'the effects off, so straight to the drawing buffer': (canvas) =>
      canvas.setProps({ postprocessing: { ...canvas.props.postprocessing, enabled: false } }),
    'the test turned off': (canvas) => canvas.setProps({ hiZ: { ...canvas.props.hiZ, enabled: false } }),
    'no opaque object left': () => {},
  };
  it.each(
    Object.keys(Untested).flatMap((how) => [
      [how, 'instanced'],
      [how, 'merged'],
    ]),
  )("draws all of what the CPU's test hid once none is made: %s, %s", async (how, kind) => {
    const { canvas, add, rest, cpu, getDrawnCount } = setup(CpuTested);
    const plain = createPlainSheet(0, how === 'no opaque object left' ? 0.5 : 1);
    const sheet = kind === 'merged' ? createMergedRenderObject([plain], { gpuCulling: false }) : plain;
    const front = createRepr([createPlainSheet(20)]);
    add(createRepr([sheet]));
    add(front);
    await rest();
    cpu.isOccluded = isLeft;
    canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
    await rest();
    // (the case: lists that lack what is hidden)
    expect(getDrawnCount(sheet)).toBeGreaterThan(0);
    expect(getDrawnCount(sheet)).toBeLessThan(SheetCount);

    Untested[how](canvas);
    front.renderObjects[0].state.visible = false;
    canvas.update(front, true);
    await rest();
    expect(getDrawnCount(sheet)).toBe(SheetCount);
  });

  const Cameras: { [name: string]: PartialCanvas3DProps } = {
    'a camera': {},
    'stereo eyes': Views['as stereo eyes'],
  };
  it.each(
    Object.keys(Cameras).flatMap((name) =>
      ['its state alone', 'and updates it'].flatMap((how) => [
        [name, how, 'off'],
        [name, how, 'on'],
      ]),
    ),
  )(
    'culls for what it draws, and ends at the new view, where a host moves %s in `frameStarted`: %s, samples %s',
    async (name, how, mode) => {
      let stereo: StereoCamera | undefined;
      const update = StereoCamera.prototype.update;
      vi.spyOn(StereoCamera.prototype, 'update').mockImplementation(function (this: StereoCamera, ...args) {
        stereo = this;
        update.apply(this, args);
      });
      const { canvas, add, rest, opaque } = setup({
        ...Cameras[name],
        multiSample: { ...Defaults.multiSample, mode: mode as 'off' | 'on', sampleLevel: 1 },
      });
      add(createRepr([createSheet()]));
      await rest();

      const views = () => (name === 'a camera' ? [canvas.camera] : [stereo!.left, stereo!.right]);
      /** how far each opaque pass draws past what it was culled for: a jitter's half a pixel at most */
      const past: number[] = [];
      const drawnView = Mat4();
      opaque.begun = () => {
        past.push(Math.max(...views().map(getPastCull)));
        Mat4.copy(drawnView, views()[0].view);
      };
      let told: Mat4 | undefined;
      canvas.frameDrawn.subscribe(({ views: [v] }) => void (told = Mat4.clone(v.view)));
      let moves = 1;
      const sub = canvas.frameStarted.subscribe(({ kind }) => {
        if (kind !== 'scene' || moves === 0) return;
        moves -= 1;
        canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
        if (how === 'and updates it') canvas.camera.update();
      });
      canvas.requestDraw();
      const frames = await rest();
      sub.unsubscribe();
      expect(Math.max(...past)).toBeLessThan(1);
      expect(isWhole(frames.at(-1)!)).toBe(true);
      expect(Vec3.distance(canvas.camera.position, Vec3.create(60, 40, 90))).toBeLessThan(1e-3);
      const eyes = new StereoCamera(canvas.camera, stereoOn.params);
      eyes.update();
      const { view } = name === 'a camera' ? canvas.camera : eyes.left;
      expect(Mat4.areEqual(drawnView, view, 1e-6)).toBe(true);
      expect(Mat4.areEqual(told!, view, 1e-6)).toBe(true);
    },
  );

  it('begins its samples again where a host moves and updates the camera at a later one', async () => {
    const { canvas, add, rest, opaque } = setup({
      multiSample: { ...Defaults.multiSample, mode: 'temporal', sampleLevel: 2 },
    });
    add(createRepr([createSheet()]));
    await rest();
    const move = (x: number) => canvas.camera.setState({ position: Vec3.create(x, 40, 90) }, 0);
    move(60);
    const samples = (await rest()).length;
    expect(samples).toBeGreaterThan(2);
    let frame = 0;
    canvas.frameStarted.subscribe(({ kind }) => {
      if (kind !== 'scene' || ++frame !== 2) return;
      move(-60);
      canvas.camera.update();
    });
    const past: number[] = [];
    opaque.begun = () => void past.push(getPastCull(canvas.camera));
    move(50);
    expect((await rest()).length).toBe(2 + samples);
    // that one too, though it is over others of the view before
    expect(Math.max(...past)).toBeLessThan(1);
  });

  it.each(['on', 'temporal'] as const)('draws no more frames for less than a move of the camera: %s', async (mode) => {
    const { canvas, add, rest } = setup({
      hiZ: { ...Defaults.hiZ, twoPhase: false },
      multiSample: { ...Defaults.multiSample, mode, sampleLevel: 2 },
    });
    add(createRepr([createSheet()]));
    await rest();
    canvas.requestDraw();
    const { length } = await rest();
    canvas.camera.state.position[0] += 1e-9;
    canvas.requestDraw();
    expect((await rest()).length).toBe(length);
  });

  it('draws the view a host moves and updates the camera to in `frameStarted`, picked for the one before in it', async () => {
    const { canvas, add, rest, getDrawnCount } = setup();
    const sheet = createPlainSheet();
    add(createRepr([sheet]));
    await rest();
    const move = (x: number, z: number) =>
      canvas.camera.setState({ position: Vec3.create(x, x, z), target: Vec3.create(x, x, 0) }, 0);
    move(20, 40);
    await rest();
    const count = getDrawnCount(sheet);
    move(4, 14);
    await rest();
    expect(getDrawnCount(sheet)).toBeLessThan(count);

    let zoom = 0;
    const update = ScaleLine.prototype.update;
    vi.spyOn(ScaleLine.prototype, 'update').mockImplementation(function (this: ScaleLine, camera, ...args) {
      zoom = (camera as Canvas3D['camera']).zoom;
      update.call(this, camera, ...args);
    });
    let drawnZoom = 0;
    canvas.frameDrawn.subscribe(() => void (drawnZoom = zoom));
    const sub = canvas.frameStarted.subscribe(() => {
      sub.unsubscribe();
      canvas.identify(Vec2.create(128, 128));
      move(20, 40);
      canvas.camera.update();
    });
    canvas.requestDraw();
    await rest();
    expect(getDrawnCount(sheet)).toBe(count);
    expect(drawnZoom).toBe(canvas.camera.zoom);
  });

  it('primes its levels by what is shown as a host leaves `frameStarted`', async () => {
    const { canvas, add, rest } = setup();
    const front = createPlainSheet(20);
    const [min, max] = [Vec3.create(-2, -2, 18), Vec3.create(42, 42, 22)];
    setOccluderGrid(front.state, { min, max, dimensions: Vec3.create(2, 2, 2), density: new Float32Array(8).fill(10) });
    const repr = createRepr([front]);
    add(createRepr([createSheet()]));
    let isPrimed = false;
    const setOccluder = HiZPass.prototype.setOccluder;
    vi.spyOn(HiZPass.prototype, 'setOccluder').mockImplementation(function (this: HiZPass, ...args) {
      isPrimed = !!args[0];
      setOccluder.apply(this, args);
    });
    let wasPrimed = false;
    canvas.frameDrawn.subscribe(() => void (wasPrimed = isPrimed));
    add(repr);
    await rest();
    expect(wasPrimed).toBe(true);
    const sub = canvas.frameStarted.subscribe(() => {
      sub.unsubscribe();
      front.state.visible = false;
      canvas.update(repr, true);
    });
    canvas.requestDraw();
    await rest();
    expect(wasPrimed).toBe(false);
  });

  it("culls a ray's pick by no test of the canvas's view", async () => {
    const { canvas, add, rest, cpu, getDrawnCount } = setup(CpuTested);
    const sheet = createPlainSheet();
    add(createRepr([sheet]));
    await rest();
    cpu.isOccluded = isLeft;
    canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
    await rest();
    expect(getDrawnCount(sheet)).toBeGreaterThan(1);
    // from behind, at one alone that the canvas's view hides
    canvas.asyncIdentify(Ray3D.create(Vec3.create(8, 8, -100), Vec3.create(0, 0, 1)));
    expect(getDrawnCount(sheet)).toBe(1);
  });

  it.each(['the scene', 'the overlay'])(
    'draws and picks an object whose transient transform alone was written, in %s',
    async (layer) => {
      const { canvas, add, rest, tick, getDrawCount } = setup();
      const sheet = createSheet();
      const repr = createRepr([sheet]);
      if (layer === 'the overlay') repr.setState({ layer: 'overlay' });
      add(createRepr([createPlainSheet(-20)]));
      add(repr);
      await rest();
      const move = (x: number) =>
        ValueCell.update(sheet.values.uObjectTransform, Mat4.fromTranslation(Mat4(), Vec3.create(x, 0, 0)));
      canvas.requestDraw();
      tick();
      move(1);
      canvas.identify(Vec2.create(128, 128));
      expect(getDrawCount(sheet)).toBeGreaterThan(0);
      move(2);
      canvas.requestDraw();
      tick();
      expect(getDrawCount(sheet)).toBeGreaterThan(0);
    },
  );

  it.each(['instanced', 'merged'])(
    'picks what came into view of an object culled on the CPU, no frame drawn since the camera moved: %s',
    async (kind) => {
      const { canvas, add, rest, getDrawnCount } = setup();
      const plain = createPlainSheet();
      const sheet = kind === 'merged' ? createMergedRenderObject([plain], { gpuCulling: false }) : plain;
      add(createRepr([sheet]));
      await rest();
      // a corner of it alone, then all of it
      canvas.camera.setState({ position: Vec3.create(0, 0, 10), target: Vec3.create(0, 0, 0) }, 0);
      await rest();
      expect(getDrawnCount(sheet)).toBeLessThan(SheetCount / 2);
      canvas.camera.setState({ position: Vec3.create(20, 20, 120), target: Vec3.create(20, 20, 0) }, 0);
      canvas.camera.update();
      canvas.identify(Vec2.create(128, 128));
      expect(getDrawnCount(sheet)).toBe(SheetCount);
    },
  );

  it.each(['in two phases', 'in one phase'])(
    "marks after a ray's pick by the levels of the frame it marks, culled %s",
    async (view) => {
      const { canvas, add, rest, tick } = setup({
        ...Views[view],
        marking: { ...Defaults.marking, enabled: true },
        renderer: { ...Defaults.renderer, colorMarker: false },
      });
      const member = createPlainSheet();
      const repr = Object.assign(createRepr([createMergedRenderObject([member], { gpuCulling: true })]), {
        mark: (_: unknown, action: MarkerAction) =>
          Visual.mark(member, EveryLoci, action, (_l, apply) => apply(Interval.ofBounds(0, 3))),
      });
      add(repr);
      await rest();
      const kinds: string[] = [];
      canvas.frameDrawn.subscribe(({ kind }) => void kinds.push(kind));
      const mark = (action: MarkerAction) => {
        canvas.mark({ loci: EveryLoci }, action);
        return tick()?.filter((e) => e.startsWith('culled'));
      };
      // the first with a frame of its own, further ones over it
      mark(MarkerAction.Highlight);
      await rest();
      kinds.length = 0;
      canvas.asyncIdentify(Ray3D.create(Vec3.create(8, 8, -100), Vec3.create(0, 0, 1)));
      expect(mark(MarkerAction.Select)).toEqual(['culled']);
      expect(mark(MarkerAction.RemoveHighlight)).toEqual([]);
      expect(kinds).toEqual(['marking', 'marking']);
    },
  );

  it('culls each iteration of an illuminated image by no levels, the canvas drawing between them', async () => {
    const { canvas, graphics, add, during, tick, rest } = setup({}, ['float32-blendable', 'float32-filterable']);
    add(createRepr([createSheet()]));
    canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
    await rest();
    const image = canvas.getImagePass({
      illumination: { ...Defaults.illumination, enabled: true, maxIterations: 2 },
      multiSample: { ...Defaults.multiSample, mode: 'on', sampleLevel: 1 },
      cameraHelper: { axes: Off, scale: Off },
    });
    image.setSize(256, 256);
    await image.prepare();
    const culls: string[][] = [];
    const render = IlluminationPass.prototype.render;
    vi.spyOn(IlluminationPass.prototype, 'render').mockImplementation(function (this: IlluminationPass, ...args) {
      let result: ReturnType<typeof render>;
      culls.push(during(() => void (result = render.apply(this, args))).filter((e) => e.startsWith('culled')));
      return result!;
    });
    let x = 60;
    vi.spyOn(graphics, 'waitForGpuCommandsComplete').mockImplementation(async () => {
      canvas.camera.setState({ position: Vec3.create((x -= 10), 40, 90) }, 0);
      expect(tick()).toContain('second phase');
    });
    await image.render(SyncRuntimeContext);
    expect(culls.length).toBeGreaterThan(1);
    expect(culls[1].length).toBeGreaterThan(0);
    expect(new Set(culls.flat())).toEqual(new Set(['culled by none']));
  });

  it('draws a move of the camera that a view prepared outside of a frame took', async () => {
    const { canvas, add, rest } = setup(Views['as stereo eyes']);
    add(createRepr([createSheet()]));
    await rest();
    canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
    await canvas.prepare();
    expect((await rest()).length).toBeGreaterThan(0);
  });

  const Gone: { [how: string]: (canvas: Canvas3D, front: Shown) => void } = {
    hidden: (canvas, front) => {
      front.renderObjects[0].state.visible = false;
      canvas.update(front, true);
    },
    removed: (canvas, front) => canvas.remove(front),
    transparent: (canvas, front) => {
      const { values, state } = front.renderObjects[0];
      ValueCell.update(values.uAlpha, 0.3);
      ValueCell.update(values.alpha, 0.3);
      state.opaque = false;
      state.writeDepth = false;
      canvas.update(front, true);
    },
  };
  it.each(Object.keys(Gone))('draws what the only opaque object hid, that one %s', async (how) => {
    const { canvas, add, rest } = setup();
    const front = createRepr([createPlainSheet(20)]);
    add(createRepr([createSheet(0, 0.5)]));
    add(front);
    await rest();
    // (the case: levels there are, two phases against them)
    canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
    expect((await rest())[0]).toContain('second phase');
    Gone[how](canvas, front);
    expect(isWhole((await rest()).at(-1)!)).toBe(true);
  });

  it('culls by no levels where it draws straight to the drawing buffer: none of its own depth follow', async () => {
    const { canvas, add, rest } = setup();
    add(createRepr([createSheet()]));
    await rest();
    canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
    // (the case: levels there are, two phases against them)
    expect((await rest())[0]).toContain('second phase');

    canvas.camera.setState({ position: Vec3.create(-60, 40, 90) }, 0);
    canvas.setProps({ postprocessing: { ...canvas.props.postprocessing, enabled: false } });
    const frames = await rest();
    expect(frames[0]).toContain('culled by none');
    const others = ['culled', 'culled by what was drawn before', 'second phase'];
    expect(frames.flat().filter((e) => others.includes(e))).toEqual([]);
  });

  it("told what each object of a store wants, also where another's cull of the frame came after its own", async () => {
    const told: string[] = [];
    const { add, rest } = setup();
    add(createRepr(createStoreObjects(['a', 'b'], told)));
    await rest();
    expect(new Set(told)).toEqual(new Set(['a', 'b']));

    // the kernels there by now: the first object's dispatch culls, and the second's, its room laid out in it
    told.length = 0;
    add(createRepr(createStoreObjects(['c', 'd'], told)));
    await rest();
    expect([...new Set(told)].filter((name) => name === 'c' || name === 'd').sort()).toEqual(['c', 'd']);
  });
});

it('submits what a frame culls before its passes are recorded, once', async () => {
  const { canvas, add, rest } = setup();
  add(createRepr([createSheet()]));
  await rest();
  canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
  const [frame] = await rest();
  const culled = frame.findIndex((e) => e.startsWith('culled'));
  expect(culled).toBeGreaterThanOrEqual(0);
  expect(frame[culled + 1]).toBe('submit');
  expect(frame.indexOf('pass')).toBeGreaterThan(culled);
  expect(frame.filter((e) => e === 'submit')).toHaveLength(2);
});

it("submits nothing for the samples that take the first one's cull", async () => {
  const { canvas, add, rest } = setup({ multiSample: { ...Defaults.multiSample, mode: 'on', sampleLevel: 2 } });
  add(createRepr([createSheet()]));
  await rest();
  canvas.camera.setState({ position: Vec3.create(60, 40, 90) }, 0);
  const [frame] = await rest();
  // the cull's, and one a sample drawn
  expect(frame.filter((e) => e === 'submit')).toHaveLength(1 + getJitterOffsets(2).length);
});
