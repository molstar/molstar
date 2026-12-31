/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { OrderedSet, type SortedArray } from '@molstar/core/data/int';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { HiZPass } from '@molstar/graphics/canvas3d/passes/hi-z';
import { BloomParams } from '@molstar/graphics/canvas3d/passes/params';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { SpheresBuilder } from '@molstar/graphics/geo/geometry/spheres/spheres-builder';
import * as Shape from '@molstar/graphics/geo/shape/shape';
import type { RendererProps } from '@molstar/graphics/gl/renderer';
import type { GraphicsRenderable } from '@molstar/graphics/gl/renderable';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { Texture } from '@molstar/graphics/gl/texture';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import { Clipping } from '@molstar/graphics/theme/clipping';
import { StructureElement } from '@molstar/model/model/structure';
import { watchRasterPixels } from './raster-pixels.js';
import { countDiffering, createSheet, getSheetCenter, isOnStore, withTargetRepr } from './target-sheet.js';
import { createTicks, getTracingPass, PartOfCanvas } from './traced-light.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// What illumination traces (its input's color, normal and shading, and how far back everything reaches) with the sphere
// raster, held against the same drawn by the impostors.

const Size = 96;

/**
 * A grid of 4 x 4 x 4 carbon atoms 2.6 Å apart, atoms behind atoms along every view, as `copies` copies one behind the
 * other
 */
function gridPdb(copies = 1) {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const lines: string[] = ['REMARK 350 BIOMOLECULE: 1', 'REMARK 350 APPLY THE FOLLOWING TO CHAINS: A'];
  for (let k = 0; k < copies; ++k) {
    const n = String(k + 1).padStart(4);
    lines.push(
      `REMARK 350   BIOMT1 ${n}  1.000000  0.000000  0.000000        0.00000`,
      `REMARK 350   BIOMT2 ${n}  0.000000  1.000000  0.000000        0.00000`,
      `REMARK 350   BIOMT3 ${n}  0.000000  0.000000  1.000000 ${f(-13 * k)}`,
    );
  }
  for (let n = 0; n < 64; ++n) {
    const [x, y, z] = [n >> 4, (n >> 2) & 3, n & 3].map((v) => (v - 1.5) * 2.6);
    lines.push(
      `ATOM  ${String(n + 1).padStart(5)}  CA  ALA A${String(n + 1).padStart(4)}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`,
    );
  }
  return `${lines.join('\n')}\nEND\n`;
}

/** The structure's spheres as one plain object, split by the raster per sphere */
const Plain = { visuals: ['structure-element-sphere'] };
/** As one merged object culled on the GPU, split by its culler per instance */
const Merged = { gpuCulling: true, cellSize: 3, batchSize: 12 };

const clipBy = (type: 'plane' | 'sphere', position: Vec3, scale: number, angle: number, invert = false) => ({
  clip: {
    variant: 'pixel',
    objects: [
      {
        type,
        invert,
        position,
        rotation: { axis: Vec3.create(1, 0.3, 0), angle },
        scale: Vec3.create(scale, scale, scale),
        transform: Mat4.identity(),
      },
    ],
  },
});
const Cut = clipBy('plane', Vec3.create(1.5, 1.4, 0), 4, 70);
/** what `Cut` leaves removed: the far side, as seen */
const CutBehind = clipBy('plane', Vec3.create(1.5, 1.4, 0), 4, 70, true);

interface View {
  readonly typeParams: object;
  readonly copies?: number;
  readonly inPart?: boolean;
  readonly orthographic?: boolean;
  /** of the representation as a whole */
  readonly scale?: number;
  /** behind the structure this many of its copies, as the instances of a plain object */
  readonly behind?: number;
  /** the raster's largest radius in pixels, above which the impostors draw; none: the raster draws all */
  readonly radius?: number;
  /** every second atom not clipped, by a layer */
  readonly exempt?: boolean;
  /** culled on the GPU without occlusion, in one phase */
  readonly onePhase?: boolean;
}

/** (larger: the texels of the pyramid of its depth covered whole, against which the hidden are tested) */
const Hidden: View = { typeParams: { ...Merged, sizeFactor: 2.2 }, behind: 5 };

const Views: readonly (readonly [name: string, view: View])[] = [
  ['atoms', { typeParams: Plain }],
  ['instances hidden by a copy culled on the GPU', Hidden],
  ['copies culled on the GPU in two phases', { typeParams: Merged, copies: 6 }],
  ['copies culled on the GPU in one phase', { typeParams: Merged, copies: 6, onePhase: true }],
  // (smaller, so the copies behind, the raster's, show beside those in front)
  ['copies, the larger as impostors', { typeParams: { ...Merged, sizeFactor: 0.5 }, copies: 6, radius: 2.5 }],
  ['atoms, the larger as impostors', { typeParams: { ...Plain, sizeFactor: 0.5 }, copies: 6, radius: 2.5 }],
  ['copies, orthographic', { typeParams: Merged, copies: 6, orthographic: true }],
  ['atoms, orthographic', { typeParams: Plain, orthographic: true }],
  ['copies in part of the canvas', { typeParams: Merged, copies: 6, inPart: true }],
  ['copies, scaled', { typeParams: Merged, copies: 6, scale: 0.7 }],
  ['cut atoms, capped', { typeParams: { ...Plain, ...Cut } }],
  ['cut atoms, their backs', { typeParams: { ...Plain, ...Cut, solidInterior: false, doubleSided: true } }],
  ['cut atoms, open', { typeParams: { ...Plain, ...Cut, solidInterior: false } }],
  ['atoms cut behind, capped', { typeParams: { ...Plain, ...CutBehind } }],
  ['atoms cut behind, open', { typeParams: { ...Plain, ...CutBehind, solidInterior: false } }],
  ['atoms cut behind, some exempt', { typeParams: { ...Plain, ...CutBehind }, exempt: true }],
  ['holed atoms', { typeParams: { ...Plain, ...clipBy('sphere', Vec3.create(0, 0, 3.9), 8, 0) } }],
];

/**
 * The most pixels of an input that may differ: those whose centers lie on an edge, where the raster's rounding is not the
 * fragments' (at most 2 do, of 724 to 5,883 drawn)
 */
const Differing = 12;

/** The normal of pixel `i` (`packNormalToRGBA`) */
function unpackNormal(packed: ArrayLike<number>, i: number) {
  const [r, g, b] = [packed[i * 4], packed[i * 4 + 1], packed[i * 4 + 2]];
  const high = Math.floor(g / 16);
  const x = ((r * 16 + high) / 4095) * 2 - 1;
  const y = (((g - high * 16) * 256 + b) / 4095) * 2 - 1;
  const z = 1 - Math.abs(x) - Math.abs(y);
  const t = Math.max(-z, 0);
  const n = Vec3.create(x + (x >= 0 ? -t : t), y + (y >= 0 ? -t : t), z);
  return Vec3.normalize(n, n);
}

/** The depth of pixel `i` (`packDepthToRGBA`): 1 at the near plane to 0 at the far one */
const unpackDepth = (packed: ArrayLike<number>, i: number) =>
  [0, 1, 2, 3].reduce((d, c) => d + packed[i * 4 + c] / 256 ** (4 - c), 0);

describe.skipIf(!WebGPU.module)('illumination by the sphere raster on WebGPU', () => {
  let plugin: HeadlessPluginContext;
  let pixels: ReturnType<typeof watchRasterPixels>;
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
    pixels = watchRasterPixels(plugin.canvas3d!.graphics);
  });
  afterAll(() => {
    pixels?.stop();
    plugin?.dispose();
  });

  const setRaster = (sphereRaster: RendererProps['sphereRaster'], sphereRasterRadius = 64) => {
    const canvas = plugin.canvas3d!;
    // (spheres of any size up to 64 pixels: all of these)
    canvas.setProps({ renderer: { ...canvas.props.renderer, sphereRaster, sphereRasterRadius } });
  };

  /** What a view's input holds, how often the raster was resolved in its frame and the pixels it wrote last */
  async function drawInput(sphereRaster: RendererProps['sphereRaster'], radius?: number) {
    setRaster(sphereRaster, radius);
    await createTicks(plugin).warmUp();
    return readInput();
  }

  /** As `drawInput`, of one frame of the view as it is now */
  async function readInput() {
    const { graphics } = plugin.canvas3d!;
    const { frame } = createTicks(plugin);
    const before = graphics.stats.sphereRasterResolves;
    await pixels.count();
    await frame(true);
    const resolves = graphics.stats.sphereRasterResolves - before;
    const tracing = getTracingPass(plugin)!;
    const read = async (texture: Texture) => (await graphics.readTextureData(texture)).array;
    return {
      resolves,
      rastered: await pixels.count(),
      color: await read(tracing.colorTextureOpaque),
      normal: await read(tracing.normalTextureOpaque),
      shaded: await read(tracing.shadedTextureOpaque),
      thickness: await read(tracing.thicknessTexture),
    };
  }

  /**
   * The input of `objects` by the raster (alone, or up to `radius`) is the impostors', the thickness and then its color
   * drawn in `phases` each
   */
  async function expectSameInput(phases: number, objects = 1, radius?: number) {
    const impostors = await drawInput('off');
    const raster = await drawInput(radius ? 'on' : 'only', radius);
    expect(plugin.canvas3d!.graphics.takeErrors()).toEqual([]);
    expect(impostors.resolves).toBe(0);
    expect(raster.resolves).toBe(2 * phases * objects);
    expect(raster.rastered).toBeGreaterThan(0);

    const { near, far, state } = plugin.canvas3d!.camera;
    /** the distance of the farthest back face of pixel `i` */
    const getBack = ({ thickness }: typeof impostors, i: number) => {
      const depth = unpackDepth(thickness, i);
      return state.mode === 'orthographic' ? far - depth * (far - near) : (near * far) / (near + depth * (far - near));
    };
    /** the farthest back of all */
    let back = 0;
    const count = { drawn: 0, color: 0, shaded: 0, normal: 0, thickness: 0 };
    for (let i = 0, il = impostors.color.length / 4; i < il; ++i) {
      const isOff = (k: 'color' | 'shaded') =>
        [0, 1, 2, 3].some((c) => Math.abs(impostors[k][i * 4 + c] - raster[k][i * 4 + c]) > 8);
      if (isOff('color')) count.color += 1;
      if (isOff('shaded')) count.shaded += 1;
      // (cleared to ones)
      const isDrawn = [0, 1, 2, 3].some((c) => impostors.thickness[i * 4 + c] < 255);
      if (isDrawn) count.drawn += 1;
      // (0.05 radians: of a sphere of 9 pixels less than half of one)
      if (Vec3.angle(unpackNormal(impostors.normal, i), unpackNormal(raster.normal, i)) > 0.05) count.normal += 1;
      if (isDrawn) back = Math.max(back, getBack(impostors, i));
      if (Math.abs(getBack(impostors, i) - getBack(raster, i)) > 0.1) count.thickness += 1;
    }
    expect(count.drawn, JSON.stringify(count)).toBeGreaterThan(400);
    expect(count.drawn, JSON.stringify(count)).toBeLessThan(Size * Size);
    // some left to the impostors
    if (radius) expect(raster.rastered).toBeLessThan(count.drawn * 0.9);
    for (const k of ['color', 'shaded', 'normal', 'thickness'] as const) {
      expect(count[k], JSON.stringify(count)).toBeLessThanOrEqual(Differing);
    }
    return back;
  }

  /** what `show` added beside the state's (`View.behind`) */
  let behind: ReturnType<typeof ShapeRepresentation> | undefined;

  /** An empty canvas that draws illumination as `view` */
  async function clear(view: Omit<View, 'typeParams'> = {}) {
    const canvas = plugin.canvas3d!;
    const { props } = canvas;
    await plugin.clear();
    if (behind) {
      canvas.remove(behind);
      behind.destroy();
      behind = undefined;
    }
    canvas.commit(true);
    canvas.setProps({
      multiSample: { ...props.multiSample, mode: 'off' },
      camera: { ...props.camera, mode: view.orthographic ? 'orthographic' : 'perspective' },
      // nothing cut by the far plane, beyond which an impostor's quad is gone with its center (the near one: see below)
      cameraClipping: { ...props.cameraClipping, far: false },
      viewport: view.inPart ? { name: 'relative-frame', params: PartOfCanvas } : { name: 'canvas', params: {} },
      hiZ: { ...props.hiZ, enabled: false, gpu: !view.onePhase, twoPhase: true },
      illumination: { ...props.illumination, enabled: true, rendersPerFrame: [1, 1], targetFps: 0 },
    });
    canvas.handleResize();
  }

  async function show(view: View) {
    const canvas = plugin.canvas3d!;
    const { camera } = canvas;
    await clear(view);
    const data = await plugin.builders.data.rawData({ data: gridPdb(view.copies), label: 'test' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const assembly = { name: 'assembly', params: { id: '1' } } as const;
    const structure = await plugin.builders.structure.createStructure(model, assembly);
    const { cell } = await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'spacefill',
      typeParams: view.typeParams as never,
      color: 'element-index',
    });
    if (view.behind) {
      const builder = SpheresBuilder.create(64, 64);
      for (let n = 0; n < 64; ++n) {
        const [x, y, z] = [n >> 4, (n >> 2) & 3, n & 3].map((v) => (v - 1.5) * 2.6);
        builder.add(x, y, z, n);
      }
      const transforms = Array.from({ length: view.behind }, (_, k) =>
        Mat4.fromTranslation(Mat4(), Vec3.create(0, 0, -13 * (k + 1))),
      );
      const shape = Shape.create(
        'behind',
        {},
        builder.getSpheres(),
        (group) => Color(0x101010 + group * 0x030201),
        () => 1.7,
        () => 'behind',
        transforms,
      );
      behind = ShapeRepresentation(() => shape, Spheres.Utils, { graphics: canvas.graphics });
      await behind.createOrUpdate({ ...PD.getDefaultValues(Spheres.Params), gpuCulling: false }, {}).run();
      canvas.add(behind);
    }
    if (view.exempt) {
      const { repr } = cell!.obj!.data;
      const { units } = structure.data!;
      const elements = units.map((unit) => {
        const odd = Array.from({ length: unit.elements.length / 2 }, (_, i) => i * 2 + 1);
        return { unit, indices: OrderedSet.ofSortedArray(odd as unknown as SortedArray<StructureElement.UnitIndex>) };
      });
      const loci = StructureElement.Loci(structure.data!, elements);
      const groups = Clipping.Groups.create(Clipping.Groups.Flag.One);
      repr.setState({ clipping: Clipping('element-loci', [{ loci, groups }]) });
      canvas.update(repr);
    }
    if (view.scale) {
      const { repr } = cell!.obj!.data;
      repr.setState({ transform: Mat4.fromUniformScaling(Mat4(), view.scale) });
      canvas.update(repr);
    }
    canvas.commit(true);
    // far enough for nothing to reach the near plane, where the raster alone lacks spheres ('only')
    camera.setState(camera.getFocus(Vec3(), 11, Vec3.create(0, 1, 0), Vec3.create(0.2, 0.1, -1)), 0);
  }

  for (const [i, [name, view]] of Views.entries()) {
    it(`draws what the impostors draw: ${name}`, i === 0 ? {} : { tags: ['medium'] }, async () => {
      if (!plugin.canvas3d!.graphics.capabilities.atomicMinMax64) return;
      await show(view);
      // (of copies culled on the GPU a second time, for what the first phase left out)
      const phases = 'gpuCulling' in view.typeParams && !view.onePhase ? 2 : 1;
      const back = await expectSameInput(phases, view.behind ? 2 : 1, view.radius);
      // that of the fifth copy or the last, hidden behind others
      if (view.copies || view.behind) expect(back).toBeGreaterThan(4 * 13 * (view.scale ?? 1));
    });
  }

  // the store's objects are culled together, by the first of them that asks: a cull the raster is not told of is one
  // whose counts it never reads, and its room for the backs would stay that for the fronts
  it.each([
    ['the balls first', false],
    ['the sticks first', true],
  ])(
    'is told of the culls of the fronts and of the backs of a page store, %s',
    {
      tags: ['medium'],
    },
    async (_, isReversed) => {
      const canvas = plugin.canvas3d!;
      if (!canvas.graphics.capabilities.atomicMinMax64) return;
      await clear();
      setRaster('only');
      const o = { list: createSheet(), type: 'ball-and-stick', pageStore: 'on', target: getSheetCenter(4) } as const;
      await withTargetRepr(canvas, o, async (repr) => {
        await canvas.whenLevelsMade();
        expect(isOnStore(repr)).toBe(true);
        await createTicks(plugin).warmUp();
        const { renderables } = (plugin.renderer.imagePass as unknown as { scene: Scene }).scene.primitives;
        expect(renderables.length).toBe(2);
        const spheres = renderables.find((r) => 'dSphereResolve' in r.values)!;
        if (isReversed === (renderables[0] === spheres)) (renderables as GraphicsRenderable[]).reverse();
        const inputs = vi.spyOn(spheres, 'getRasterInput');
        await createTicks(plugin).frame(true);
        const versions = inputs.mock.results.map(({ value }) => value?.dispatchVersion);
        inputs.mockRestore();
        expect(new Set(versions).size).toBe(2);
      });
    },
  );

  // the image accumulates it: what an earlier frame hid, tested against its depth, stayed missing (299 pixels)
  it('draws what a jump of the camera reveals in the frame that shows it', { tags: ['medium'] }, async () => {
    const canvas = plugin.canvas3d!;
    if (!canvas.graphics.capabilities.atomicMinMax64) return;
    const { camera } = canvas;
    const { typeParams, behind } = Hidden;
    /** the input's color in the first frame after the copies come out from behind the one in front */
    const reveal = async (sphereRaster: RendererProps['sphereRaster']) => {
      await show({ typeParams, behind });
      await drawInput(sphereRaster);
      camera.setState(camera.getFocus(Vec3.create(0, 0, -39), 40, Vec3.unitY, Vec3.create(-1, 0.1, -0.2)), 0);
      const { color } = await readInput();
      return color;
    };
    const impostors = await reveal('off');
    const raster = await reveal('only');
    expect(countDiffering(impostors, raster)).toBeLessThanOrEqual(Differing);
  });

  it('draws none of what the frame leaves to the CPU culling', { tags: ['medium'] }, async () => {
    if (!plugin.canvas3d!.graphics.capabilities.atomicMinMax64) return;
    // merged to be culled for the raster alone, of fewer spheres than `auto` takes
    await show({ typeParams: {}, copies: 6 });
    const auto = await drawInput('auto');
    expect(auto.resolves).toBe(0);
    // nor is it split for the raster in the first frames that have it, its thickness culled before the frame leaves it,
    // nor are levels built for its thickness
    await show({ typeParams: {}, copies: 6 });
    setRaster('auto');
    const { scene } = plugin.renderer.imagePass as unknown as { scene: Scene };
    const [spheres] = scene.primitives.renderables;
    const cull = vi.spyOn(spheres, 'prepareCullView');
    const levels = vi.spyOn(HiZPass.prototype, 'planBacks');
    for (let i = 0; i < 4; ++i) await createTicks(plugin).frame(true);
    const splits = cull.mock.calls.map((args) => args[5]);
    const built = levels.mock.calls.length;
    cull.mockRestore();
    levels.mockRestore();
    expect(built).toBe(0);
    expect(splits.length).toBeGreaterThan(0);
    expect(splits.filter((raster) => raster)).toEqual([]);
    expect((await drawInput('on')).resolves).toBeGreaterThan(1);
  });

  it.each([
    ['on the page store', 'on'],
    ['off the page store', 'auto'],
  ] as const)('draws what the impostors draw: particles %s', { tags: ['medium'] }, async (_, pageStore) => {
    const canvas = plugin.canvas3d!;
    if (!canvas.graphics.capabilities.atomicMinMax64) return;
    await clear();
    const { renderer } = canvas.props;
    // (each sphere in the color of its level)
    canvas.setProps({ renderer: { ...renderer, debugLevels: true } });
    const list = createSheet();
    await withTargetRepr(
      canvas,
      { list, type: 'spacefill', pageStore, target: getSheetCenter(4), radius: 40, levels: true },
      async (repr) => {
        await canvas.whenLevelsMade();
        expect(isOnStore(repr)).toBe(pageStore === 'on');
        await expectSameInput(2);
      },
    );
    canvas.setProps({ renderer: { ...renderer, debugLevels: false } });
  });

  // the passes after draw by the lists the raster's pass was culled into, with all it drew, and test with its depth: 733
  // pixels lack their glow where it is still left out of those, 164 with the depth of the quads' rays, 151 of backs
  it.each([
    ['traced', true, 'fixed'],
    ['traced, cut and capped', true, 'fixed', { ...Merged, ...Cut }],
    ['traced, cut, their backs', true, 'fixed', { ...Merged, ...Cut, solidInterior: false, doubleSided: true }],
    // (split per sphere, let go by the raster with the pass)
    ['not merged, cut and capped', true, 'fixed', { ...Plain, ...Cut }],
    ['not merged, cut, their backs', true, 'fixed', { ...Plain, ...Cut, solidInterior: false, doubleSided: true }],
    // (which culls again for itself)
    ['traced with the thickness', true, 'auto'],
    ['as without illumination', false, 'fixed'],
  ] as const)(
    'leaves nothing out of the glow of what it drew, %s',
    {
      tags: ['medium'],
    },
    async (_, enabled, thicknessMode, typeParams: object = Merged) => {
      const canvas = plugin.canvas3d!;
      if (!canvas.graphics.capabilities.atomicMinMax64) return;
      await show({ typeParams: { ...typeParams, emissive: 0.5 }, copies: 6, onePhase: true, scale: 0.5 });
      const { illumination, postprocessing } = canvas.props;
      canvas.setProps({ illumination: { ...illumination, enabled, thicknessMode } });
      const draw = async (sphereRaster: RendererProps['sphereRaster'], isGlowing: boolean) => {
        setRaster(sphereRaster);
        const bloom = isGlowing
          ? ({ name: 'on', params: PD.getDefaultValues(BloomParams) } as const)
          : ({ name: 'off', params: {} } as const);
        canvas.setProps({ postprocessing: { ...postprocessing, bloom } });
        const { frame, warmUp } = createTicks(plugin);
        await warmUp();
        await frame(true);
        return canvas.graphics.readRenderTarget(canvas.graphics.createDrawTarget(), 0, 0, Size, Size);
      };
      const without = await draw('off', false);
      const impostors = await draw('off', true);
      const raster = await draw('only', true);
      canvas.setProps({ illumination, postprocessing });
      expect(countDiffering(without, impostors)).toBeGreaterThan(400);
      expect(countDiffering(impostors, raster)).toBeLessThanOrEqual(Differing);
    },
  );

  it('draws what the impostors draw: the tiles of an image', { tags: ['medium'] }, async () => {
    if (!plugin.canvas3d!.graphics.capabilities.atomicMinMax64) return;
    await show({ typeParams: Merged, copies: 6 });
    const { imagePass } = plugin.renderer;
    const { multiSample, illumination } = imagePass.props;
    imagePass.setProps({
      multiSample: { ...multiSample, mode: 'off' },
      illumination: { ...illumination, enabled: true, maxIterations: 1 },
    });
    const draw = async (sphereRaster: RendererProps['sphereRaster']) => {
      setRaster(sphereRaster);
      const { stats } = plugin.canvas3d!.graphics;
      const before = stats.sphereRasterResolves;
      const { data, grid } = await imagePass.getPixels(SyncRuntimeContext, 160, 160, { maxTargetSize: 128 });
      return { data, tiles: grid.tiles.length, resolves: stats.sphereRasterResolves - before };
    };
    const impostors = await draw('off');
    const raster = await draw('only');
    imagePass.setProps({ multiSample, illumination });
    expect(new Set(impostors.data).size).toBeGreaterThan(20);
    expect(impostors.resolves).toBe(0);
    // each tile's input and thickness, and those of the frame's context
    expect(raster.resolves).toBeGreaterThanOrEqual(2 * (raster.tiles + 1));
    expect(raster.tiles).toBeGreaterThan(1);
    expect(countDiffering(impostors.data, raster.data)).toBeLessThanOrEqual(Differing);
  });
});
