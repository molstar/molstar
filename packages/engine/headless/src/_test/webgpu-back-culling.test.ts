/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { HiZPass } from '@molstar/graphics/canvas3d/passes/hi-z';
import type { StorageBuffer } from '@molstar/graphics/gl/compute';
import { IndirectRecordBytes } from '@molstar/graphics/gl/render-item';
import type { GraphicsRenderable } from '@molstar/graphics/gl/renderable';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { Particle } from '@molstar/model/model/particles/particle-list';
import { createMolecule, createNestedGrid, drawToRest, isOnStore, withTargetRepr } from './target-sheet.js';
import { createTicks, getTracingPass, PartOfCanvas } from './traced-light.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';
import { stepClock } from './step-clock.js';

// Illumination's thickness, the farthest back faces of everything in view, culled on the GPU by what the view hides seen
// from behind, held against the same drawn whole.

const Size = 128;
const Copies = 12;
/**
 * Where the copies are: a spiral `z` before a wall at z = 0 (wider than the view), which hides them seen from behind it.
 * Small in the view, as a copy is tested by a sphere larger than it against levels of a few texels
 */
const getCopy = (k: number, step: number, z: number) =>
  Vec3.create(Math.cos(k * 0.9) * k * step, Math.sin(k * 0.9) * k * step, z + 0.3 * k);

/** A wall of atoms no view sees through (chain A, 9 tiles), a small cube of atoms (chain B) as `Copies` copies */
function wallPdb() {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const identity = (n: number, t: Vec3) =>
    [0, 1, 2].map((i) => {
      const row = [0, 1, 2].map((j) => (i === j ? 1 : 0).toFixed(6).padStart(10)).join('');
      return `REMARK 350   BIOMT${i + 1} ${String(n).padStart(3)}${row}  ${t[i].toFixed(5).padStart(13)}`;
    });
  const lines: string[] = ['REMARK 350 BIOMOLECULE: 1', 'REMARK 350 APPLY THE FOLLOWING TO CHAINS: A'];
  for (let k = 0; k < 9; ++k) {
    lines.push(...identity(k + 1, Vec3.create(((k % 3) - 1) * 48, (Math.floor(k / 3) - 1) * 48, 0)));
  }
  lines.push('REMARK 350 APPLY THE FOLLOWING TO CHAINS: B');
  for (let k = 0; k < Copies; ++k) lines.push(...identity(k + 10, getCopy(k, 1.5, 8)));
  let count = 0;
  const atom = (chain: string, j: number, x: number, y: number, z: number) => {
    count += 1;
    lines.push(
      `ATOM  ${String(count).padStart(5)}  CA  ALA ${chain}${String(j + 1).padStart(4)}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`,
    );
  };
  for (let j = 0; j < 400; ++j) atom('A', j, ((j % 20) - 9.5) * 2.4, (Math.floor(j / 20) - 9.5) * 2.4, 0);
  for (let j = 0; j < 8; ++j) atom('B', j, (j & 1) * 1.6, ((j >> 1) & 1) * 1.6, (j >> 2) * 1.6);
  return `${lines.join('\n')}\nEND\n`;
}

/** As `wallPdb`, of particles: a wall of copies of two targets close by each other, `Copies` in front of it */
function createWall() {
  const [columns, rows] = [24, 42];
  const wall = columns * rows;
  const count = wall + Copies;
  const coordinates = new Float32Array(count * 3);
  for (let i = 0; i < count; ++i) {
    const [x, y] = [i % columns, Math.floor(i / columns)];
    const at =
      i < wall ? Vec3.create((x - (columns - 1) / 2) * 14, (y - (rows - 1) / 2) * 8, 0) : getCopy(i - wall, 6, 45);
    Vec3.toArray(at, coordinates, i * 3);
  }
  const rotations = Float32Array.from({ length: count * 4 }, (_, i) => (i % 4 === 3 ? 1 : 0));
  return Particle.create({
    label: 'wall',
    coordinates,
    rotations: rotations as never,
    targets: Int32Array.from({ length: count }, (_, i) => i % 2),
    targetMapping: new Map([0, 1].map((k) => [k, createMolecule(k, 500)] as const)),
  } as never);
}

describe.skipIf(!WebGPU.module)('the thickness culled from behind on WebGPU', () => {
  let plugin: HeadlessPluginContext;
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
  });
  afterAll(() => plugin?.dispose());

  interface Options {
    readonly raster?: 'off' | 'only';
    readonly mode?: 'perspective' | 'orthographic';
    readonly inPart?: boolean;
  }

  function setUp({ raster = 'only', mode = 'perspective', inPart }: Options) {
    const canvas = plugin.canvas3d!;
    const { props } = canvas;
    canvas.setProps({
      multiSample: { ...props.multiSample, mode: 'off' },
      camera: { ...props.camera, mode },
      // nothing cut by the far plane, before which the wall hides the copies
      cameraClipping: { ...props.cameraClipping, far: false },
      viewport: inPart ? { name: 'relative-frame', params: PartOfCanvas } : { name: 'canvas', params: {} },
      hiZ: { ...props.hiZ, enabled: false, gpu: true, twoPhase: true },
      illumination: { ...props.illumination, enabled: true, rendersPerFrame: [1, 1], targetFps: 0 },
      renderer: { ...props.renderer, sphereRaster: raster, sphereRasterRadius: 64 },
    });
    canvas.handleResize();
  }

  /** (the levels of before go with it) */
  const setHiZ = (hiZ: object) => plugin.canvas3d!.setProps({ hiZ: { ...plugin.canvas3d!.props.hiZ, ...hiZ } });

  /** The scene's spheres, one object culled on the GPU */
  function getSpheres() {
    const { scene } = plugin.renderer.imagePass as unknown as { scene: Scene };
    return scene.primitives.renderables.find((r) => 'dSphereResolve' in r.values) as GraphicsRenderable;
  }

  /**
   * What one frame of the view traces (the thickness; the input's color and normal, drawn after it), and the instances
   * the first phase drew of the thickness, by the levels of the frame before (0 where nothing is culled from behind)
   */
  async function readFrame() {
    const { graphics } = plugin.canvas3d!;
    const inputs = vi.spyOn(getSpheres(), 'getRasterInput');
    const { planBacks } = HiZPass.prototype;
    let records: Promise<{ words: Uint32Array; size: number }> | undefined;
    const spy = vi.spyOn(HiZPass.prototype, 'planBacks').mockImplementation(function (this: HiZPass, ...args) {
      // the raster's draws where it asked for them, else the impostors'
      const input = inputs.mock.results.at(-1)?.value;
      const { buffer, indexed } = getSpheres().getDrawnLists!()![0].indirect!;
      const size = input ? input.recordWords : IndirectRecordBytes[indexed ? 'indexed' : 'vertex'] / 4;
      records = (input?.records ?? (buffer as StorageBuffer))
        .readAsync()
        .then((a: ArrayBuffer) => ({ words: new Uint32Array(a), size }));
      return planBacks.apply(this, args);
    });
    try {
      await createTicks(plugin).frame(true);
      const tracing = getTracingPass(plugin)!;
      const textures = [tracing.thicknessTexture, tracing.colorTextureOpaque, tracing.normalTextureOpaque];
      const input: number[][] = [];
      for (const t of textures) input.push(Array.from((await graphics.readTextureData(t)).array));
      let first = 0;
      if (records) {
        const { words, size } = await records;
        for (let i = 1; i < words.length; i += size) first += words[i];
      }
      return { input, first };
    } finally {
      spy.mockRestore();
      inputs.mockRestore();
    }
  }

  const countDrawn = (packed: readonly number[]) => {
    let n = 0;
    // (cleared to ones)
    for (let i = 0; i < packed.length; i += 4) if ([0, 1, 2, 3].some((c) => packed[i + c] < 255)) n += 1;
    return n;
  };

  /**
   * Moves through `count` views of `look`: each frame, culled by the levels of the one before and its own, draws what is
   * drawn with nothing left out, and leaves some out
   */
  async function expectWhole(look: (k: number) => void, count: number) {
    look(0);
    await createTicks(plugin).warmUp();
    let hidden = 0;
    for (let k = 1; k <= count; ++k) {
      look(k);
      const culled = await readFrame();
      setHiZ({ gpu: false });
      const whole = await readFrame();
      expect(whole.first).toBe(0);
      expect(countDrawn(whole.input[0])).toBeGreaterThan(200);
      expect(culled.input[0], `view ${k}`).toEqual(whole.input[0]);
      // (where two copies' atoms meet at one depth, the one drawn first is seen)
      for (const i of [1, 2]) {
        const others = new Set(culled.input[i].flatMap((v, j) => (v === whole.input[i][j] ? [] : [j >> 2])));
        expect(others.size, `view ${k}, input ${i}`).toBeLessThanOrEqual(2);
      }
      setHiZ({ gpu: true });
      // without levels from before all are drawn; the next view starts from those of this one
      const all = await readFrame();
      expect(culled.first, `view ${k}`).toBeLessThanOrEqual(all.first);
      hidden += all.first - culled.first;
    }
    expect(hidden).toBeGreaterThan(0);
    expect(plugin.canvas3d!.graphics.takeErrors()).toEqual([]);
  }

  async function showCopies(options: Options, transparent = false) {
    await plugin.clear();
    setUp(options);
    const data = await plugin.builders.data.rawData({ data: wallPdb(), label: 'test' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model, { name: 'assembly', params: { id: '1' } });
    const typeParams = { gpuCulling: true, cellSize: 3, batchSize: 12, sizeFactor: 1.6 };
    const { representation } = plugin.builders.structure;
    await representation.addRepresentation(structure, { type: 'spacefill', typeParams, color: 'element-index' });
    if (transparent) {
      const params = { gpuCulling: true, alpha: 0.4, sizeFactor: 0.5 };
      await representation.addRepresentation(structure, { type: 'spacefill', typeParams: params, color: 'uniform' });
    }
    plugin.canvas3d!.commit(true);
  }

  /** toward the wall, its copies hidden, and from its side, the background behind them, by turns; `d`: how wide */
  const lookAt = (k: number, d = 1) => {
    const { camera } = plugin.canvas3d!;
    const dir = k % 3 === 2 ? Vec3.create(-1, 0.1 * k, -0.3) : Vec3.create(0.1 - 0.03 * k, 0.02 * k, -1);
    camera.setState(camera.getFocus(Vec3.create(k * d, 0, 4 * d), (24 + (k % 4)) * d, Vec3.unitY, dir), 0);
  };

  const Shown: readonly (readonly [name: string, options: Options, count: number, transparent?: boolean])[] = [
    ['by the raster', {}, 2],
    ['as impostors', { raster: 'off' }, 8],
    ['orthographic', { mode: 'orthographic' }, 8],
    ['in part of the canvas', { inPart: true }, 8],
    ['beside what is transparent', {}, 8, true],
  ];
  for (const [i, [name, options, count, transparent]] of Shown.entries()) {
    it(`is that of everything in view: ${name}`, i === 0 ? {} : { tags: ['medium'] }, async () => {
      const { graphics } = plugin.canvas3d!;
      if (options.raster !== 'off' && !graphics.capabilities.atomicMinMax64) return;
      await showCopies(options, transparent);
      await expectWhole(lookAt, count);
    });
  }

  it('is that of everything in view of a page store', { tags: ['medium'] }, async () => {
    const canvas = plugin.canvas3d!;
    await plugin.clear();
    setUp({ raster: canvas.graphics.capabilities.atomicMinMax64 ? 'only' : 'off' });
    const o = { list: createWall(), type: 'spacefill', pageStore: 'on', target: Vec3() } as const;
    await withTargetRepr(canvas, o, async (repr) => {
      await canvas.whenLevelsMade();
      expect(isOnStore(repr)).toBe(true);
      await expectWhole((k) => lookAt(k, 4), 4);
    });
  });

  const readThickness = async () =>
    Array.from((await plugin.canvas3d!.graphics.readTextureData(getTracingPass(plugin)!.thicknessTexture)).array);

  // levels left undrawn hid all: most of the thickness was missing until their programs were compiled
  it('hides nothing by levels whose programs still compile', { tags: ['medium'] }, async () => {
    // none compiled for another test
    const others = plugin;
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { own: true });
    try {
      await plugin.init();
      await expectWholeCompiling();
    } finally {
      plugin.dispose();
      plugin = others;
    }
  });

  async function expectWholeCompiling() {
    await showCopies({ raster: 'off' });
    const ticks = createTicks(plugin);
    // (all else compiled)
    setHiZ({ gpu: false });
    lookAt(0);
    await ticks.warmUp();
    const draw = async () => {
      const drawn: number[][] = [];
      for (let k = 1; k <= 6; ++k) {
        lookAt(k);
        plugin.canvas3d!.requestDraw();
        ticks.tick();
        drawn.push(await readThickness());
      }
      return drawn;
    };
    const whole = await draw();
    setHiZ({ gpu: true });
    const { device } = plugin.canvas3d!.graphics as WebGPUContext;
    const create = device.createRenderPipelineAsync;
    let release = () => {};
    const compiling = new Promise<void>((resolve) => (release = resolve));
    let held = 0;
    device.createRenderPipelineAsync = (descriptor) => {
      if (!descriptor.label?.startsWith('hi-z-back')) return create.call(device, descriptor);
      held += 1;
      return compiling.then(() => create.call(device, descriptor));
    };
    try {
      expect(await draw()).toEqual(whole);
      expect(held).toBeGreaterThan(0);
    } finally {
      device.createRenderPipelineAsync = create;
      release();
    }
  }

  // the leaf pages a view needs are asked for by a frame's cull, not by the thickness', which comes first
  it('draws the pages a view at rest needs after a commit', { tags: ['medium'] }, async () => {
    const canvas = plugin.canvas3d!;
    await showCopies({});
    // (a list of templates has a density grid, by which no thickness is drawn)
    setHiZ({ occluderGrid: false });
    const { camera } = canvas;
    const look = (radius: number) =>
      camera.setState(camera.getFocus(Vec3(), radius, Vec3.unitY, Vec3.create(0, 0, -1)), 0);
    const o = { list: createNestedGrid(), type: 'spacefill', pageStore: 'on', target: Vec3(), levels: true } as const;
    const clock = stepClock();
    await withTargetRepr(canvas, o, async (repr) => {
      expect(isOnStore(repr)).toBe(true);
      look(1500);
      expect(await drawToRest(canvas, clock)).toBeDefined();
      // (what a commit clears: the levels of both sides)
      await plugin.clear();
      look(26);
      expect(await drawToRest(canvas, clock)).toBeDefined();
      const still = await readThickness();
      await createTicks(plugin).warmUp();
      await createTicks(plugin).frame(true);
      expect(countDrawn(still)).toBeGreaterThan(200);
      expect(countDrawn(still)).toBe(countDrawn(await readThickness()));
    }).finally(() => clock.stop());
  });
});
