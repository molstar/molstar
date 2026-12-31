/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { describe, expect, it, vi } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { Color } from '@molstar/core/util/color';
import { Canvas3D, type Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { BloomParams } from '@molstar/graphics/canvas3d/passes/bloom';
import { CasParams } from '@molstar/graphics/canvas3d/passes/cas';
import { DofParams } from '@molstar/graphics/canvas3d/passes/dof';
import { OutlineParams } from '@molstar/graphics/canvas3d/passes/outline';
import { ShadowParams } from '@molstar/graphics/canvas3d/passes/shadow';
import { TraceQuality } from '@molstar/graphics/canvas3d/passes/trace-quality';
import { AntialiasingEffect } from '@molstar/graphics/canvas3d/effects/antialiasing';
import { OcclusionProducer } from '@molstar/graphics/canvas3d/effects/occlusion';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { BufferUsage, MapMode, TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import type { Representation } from '@molstar/graphics/repr/representation';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';
import { EveryLoci } from '@molstar/model/model/loci';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';

/** two chains of a grid of atoms, side by side */
const TwoChainsPdb = `${Array.from({ length: 48 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const chain = i < 24 ? 'A' : 'B';
  const residue = String((i % 24) + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5 + (i < 24 ? 0 : 12), (Math.floor(i / 4) % 6) * 2.5, (i % 3) * 1.5];
  return `ATOM  ${serial}  CA  ALA ${chain}${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

// 64 texels of 4 bytes: rows of 256 bytes, as buffer copies align them
const Size = 64;

async function readTexture(graphics: WebGPUContext, texture: GPUTexture) {
  const { device } = graphics;
  const buffer = device.createBuffer({ size: Size * Size * 4, usage: BufferUsage.COPY_DST | BufferUsage.MAP_READ });
  const encoder = device.createCommandEncoder();
  encoder.copyTextureToBuffer({ texture }, { buffer, bytesPerRow: Size * 4 }, [Size, Size]);
  device.queue.submit([encoder.finish()]);
  await buffer.mapAsync(MapMode.READ);
  const bytes = new Uint8Array(buffer.getMappedRange().slice(0));
  buffer.destroy();
  return bytes;
}

/** the bytes differing between `a` and `b`, and the largest difference */
function compare(a: Uint8Array, b: Uint8Array) {
  let differ = 0;
  let max = 0;
  for (let i = 0; i < a.length; ++i) {
    const d = Math.abs(a[i] - b[i]);
    if (d > 0) differ += 1;
    if (d > max) max = d;
  }
  return { differ, max };
}

/** A plugin with the two chains as spacefill, on its own WebGPU context */
async function createPlugin() {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: Size, height: Size },
    { backend: 'webgpu' },
  );
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: TwoChainsPdb, label: 'test' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const added = await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
  plugin.canvas3d!.commit(true);
  const repr: Representation.Any = added.cell!.obj!.data.repr;
  return { plugin, structure, repr, graphics: plugin.canvas3d!.graphics as WebGPUContext };
}

/** The views: the plugin's canvas, and a second one turned and on another background (`b`), each into a texture */
type View = 'a' | 'b';

/**
 * A view of `repr` on `canvas`, its frames into a texture of its own: `b` turned about the y axis and on another
 * background, so that a view drawing over or reading the other's history shows
 */
function setupView(canvas: Canvas3D, graphics: WebGPUContext, view: View) {
  const texture = graphics.device.createTexture({
    size: [Size, Size],
    format: 'rgba8unorm',
    usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC,
  });
  canvas.setOutput(graphics.wrapTarget({ color: texture }));
  canvas.requestCameraReset({ durationMs: 0 });
  if (view === 'b') {
    const { position, target, up } = canvas.camera.getSnapshot();
    const turn = Mat4.fromRotation(Mat4(), Math.PI / 3, Vec3.unitY);
    const offset = Vec3.transformMat4(Vec3(), Vec3.sub(Vec3(), position, target), turn);
    canvas.camera.setState({ position: Vec3.add(Vec3(), target, offset), up: Vec3.clone(up) }, 0);
  }
  return texture;
}

/** Props of `view` in a case: the case's, `b` on a dark background */
function viewProps(p: Canvas3DProps, view: View, props: (p: Canvas3DProps) => Partial<Canvas3DProps>) {
  const next = props(p);
  if (view === 'a') return next;
  return { ...next, renderer: { ...p.renderer, ...next.renderer, backgroundColor: Color(0x202040) } };
}

const Frames = 12;

/**
 * Draws `Frames` frames of each of `views` (in turns: a, b, a, b, ...) from a restart, after warm-up frames (every
 * pipeline ready), and reads each view's texture
 */
async function drawInTurns(
  graphics: WebGPUContext,
  views: { view: View; canvas: Canvas3D; texture: GPUTexture }[],
  props: (p: Canvas3DProps) => Partial<Canvas3DProps>,
) {
  let time = now();
  const tick = async (canvas: Canvas3D) => {
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    await graphics.resources.pending.whenReady();
  };
  for (const { view, canvas } of views) canvas.setProps(viewProps(canvas.props, view, props));
  // warm up: every pipeline of the case ready
  for (let i = 0; i < 6; ++i) {
    for (const { canvas } of views) {
      canvas.requestDraw();
      await tick(canvas);
    }
  }
  // a requested frame starts the accumulation (multi-sampling, illumination) over; the frames after it go on with it
  for (let i = 0; i < Frames; ++i) {
    for (const { canvas } of views) {
      if (i === 0) canvas.requestDraw();
      await tick(canvas);
    }
  }
  expect(graphics.takeErrors()).toEqual([]);
  const images: Record<string, Uint8Array> = {};
  for (const { view, texture } of views) images[view] = await readTexture(graphics, texture);
  return images;
}

const Cases: { name: string; props: (p: Canvas3DProps) => Partial<Canvas3DProps> }[] = [
  { name: 'no accumulation', props: (p) => ({ multiSample: { ...p.multiSample, mode: 'off' } }) },
  { name: 'temporal multi-sampling', props: (p) => ({ multiSample: { ...p.multiSample, mode: 'temporal' } }) },
  {
    // its quality not adapted to the frame times (`targetFps` 0): the clock's, not the ticks', so a view drawn in turns
    // and one alone traced with different steps on a slow adapter (CI's)
    name: 'illumination',
    props: (p) => ({ illumination: { ...p.illumination, enabled: true, targetFps: 0 } }),
  },
  {
    // the effects and compose producers besides the defaults' (SMAA, SSAO), bloom of the bright parts (its default
    // mode draws only where something is emissive), under temporal multi-sampling (the samples reuse the occlusion)
    name: 'every effect, temporal multi-sampling',
    props: (p) => ({
      multiSample: { ...p.multiSample, mode: 'temporal' },
      postprocessing: {
        ...p.postprocessing,
        outline: { name: 'on', params: PD.getDefaultValues(OutlineParams) },
        shadow: { name: 'on', params: PD.getDefaultValues(ShadowParams) },
        dof: { name: 'on', params: PD.getDefaultValues(DofParams) },
        bloom: { name: 'on', params: { ...PD.getDefaultValues(BloomParams), mode: 'luminosity' } },
        sharpening: { name: 'on', params: PD.getDefaultValues(CasParams) },
      },
    }),
  },
];

describe.skipIf(!WebGPU.module)('two canvases on one context', () => {
  it.each(Cases)('draw what each draws alone: $name', { tags: ['medium'], timeout: 120_000 }, async ({ props }) => {
    // shared: the plugin's canvas (a) and a second canvas on its context (b), with the plugin canvas's props (its
    // helpers drawing no text: Node has no 2d canvas)
    const shared = await createPlugin();
    const sharedB = Canvas3D.create(
      shared.plugin.canvas3dContext!,
      shared.plugin.canvas3d!.props,
      {},
      {
        effects: DefaultCanvasEffects,
      },
    );
    sharedB.add(shared.repr);
    sharedB.commit(true);
    // alone: each view on a context of its own
    const aloneA = await createPlugin();
    const aloneB = await createPlugin();
    const canvasAloneB = Canvas3D.create(
      aloneB.plugin.canvas3dContext!,
      aloneB.plugin.canvas3d!.props,
      {},
      {
        effects: DefaultCanvasEffects,
      },
    );
    canvasAloneB.add(aloneB.repr);
    canvasAloneB.commit(true);
    // the plugin's own canvas of the context of b alone draws nothing: its representation removed
    aloneB.plugin.canvas3d!.remove(aloneB.repr);
    aloneB.plugin.canvas3d!.commit(true);
    const textures: GPUTexture[] = [];
    try {
      const view = (view: View, canvas: Canvas3D, graphics: WebGPUContext) => {
        const texture = setupView(canvas, graphics, view);
        textures.push(texture);
        return { view, canvas, texture };
      };
      const together = await drawInTurns(
        shared.graphics,
        [view('a', shared.plugin.canvas3d!, shared.graphics), view('b', sharedB, shared.graphics)],
        props,
      );
      const a = await drawInTurns(aloneA.graphics, [view('a', aloneA.plugin.canvas3d!, aloneA.graphics)], props);
      const b = await drawInTurns(aloneB.graphics, [view('b', canvasAloneB, aloneB.graphics)], props);
      expect(compare(a.a, b.b).differ, 'the views differ').toBeGreaterThan(1000);
      expect(compare(together.a, a.a), 'a').toEqual({ differ: 0, max: 0 });
      expect(compare(together.b, b.b), 'b').toEqual({ differ: 0, max: 0 });
    } finally {
      for (const texture of textures) texture.destroy();
      sharedB.dispose();
      canvasAloneB.dispose();
      shared.plugin.dispose();
      aloneA.plugin.dispose();
      aloneB.plugin.dispose();
    }
  });

  it('trace each at the quality its iterations have time for', async () => {
    const shared = await createPlugin();
    const { canvas3d, canvas3dContext } = shared.plugin;
    const sharedB = Canvas3D.create(canvas3dContext!, canvas3d!.props, {}, { effects: DefaultCanvasEffects });
    sharedB.add(shared.repr);
    sharedB.commit(true);
    try {
      const canvases = [canvas3d!, sharedB];
      // (each iteration draws its input again, the pass's being the other's)
      for (const canvas of canvases) {
        const { illumination } = canvas.props;
        const props = { enabled: true, targetFps: 1e-3, rendersPerFrame: [1, 4] as [number, number], steps: 4 };
        canvas.setProps({ illumination: { ...illumination, ...props } });
        canvas.requestCameraReset({ durationMs: 0 });
      }
      const next = vi.spyOn(TraceQuality.prototype, 'next');
      let time = now();
      for (let i = 0; i < 24; ++i) {
        for (const canvas of canvases) {
          canvas.tick((time += 20) as now.Timestamp, { isSynchronous: true });
          await shared.graphics.resources.pending.whenReady();
          await shared.graphics.waitForGpuCommandsComplete();
          await new Promise((resolve) => setImmediate(resolve));
        }
      }
      const rays = next.mock.results.slice(-2).map((r) => r.value.rendersPerFrame);
      expect(new Set(next.mock.contexts.slice(-2)).size).toBe(2);
      expect(rays).toEqual([4, 4]);
    } finally {
      sharedB.dispose();
      shared.plugin.dispose();
    }
  });

  it("finish a view's marking before the other view draws", {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const shared = await createPlugin();
    const sharedB = Canvas3D.create(
      shared.plugin.canvas3dContext!,
      shared.plugin.canvas3d!.props,
      {},
      {
        effects: DefaultCanvasEffects,
      },
    );
    sharedB.add(shared.repr);
    sharedB.commit(true);
    const textures: GPUTexture[] = [];
    try {
      const { graphics } = shared;
      const view = (view: View, canvas: Canvas3D) => {
        const texture = setupView(canvas, graphics, view);
        textures.push(texture);
        return { view, canvas, texture };
      };
      const a = view('a', shared.plugin.canvas3d!);
      const b = view('b', sharedB);
      await drawInTurns(graphics, [a, b], (p) => ({ multiSample: { ...p.multiSample, mode: 'temporal' } }));
      let time = now() + 1e6;
      const tick = async (canvas: Canvas3D) => {
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await graphics.resources.pending.whenReady();
      };
      // `a` drawn last and settled, then `b` settled without drawing (`a` keeps the passes' targets)
      a.canvas.requestDraw();
      for (let i = 0; i < 30; ++i) await tick(a.canvas);
      const before = await readTexture(graphics, a.texture);
      // a hover of `a`, redrawn over its image: its first sample, more to add over its next frames
      a.canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      await tick(a.canvas);
      const hovered = await readTexture(graphics, a.texture);
      expect(compare(hovered, before).differ, 'the hover shows').toBeGreaterThan(100);
      // `b` drawing every frame (animated): `a`'s samples left drawn before `b`'s first frame
      for (let i = 0; i < Frames; ++i) {
        b.canvas.requestDraw();
        await tick(b.canvas);
        await tick(a.canvas);
      }
      const during = await readTexture(graphics, a.texture);
      expect(compare(during, hovered).differ, "a's samples added").toBeGreaterThan(0);
      // `b` still: nothing left to add to `a`
      for (let i = 0; i < Frames; ++i) {
        await tick(b.canvas);
        await tick(a.canvas);
      }
      expect(compare(await readTexture(graphics, a.texture), during), 'a finished').toEqual({ differ: 0, max: 0 });
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      for (const texture of textures) texture.destroy();
      sharedB.dispose();
      shared.plugin.dispose();
    }
  });

  it("resume a view's temporal samples with its own marking, the other view's drawn since", {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    // both views marked, each its own silhouette (turned): a resumed frame of one compositing the shared marking layer
    // as the other left it shows the other's. No ghost edges (no dimming either): the mask not tested against the
    // scene's depth, so this view's samples drawn again at once are the samples drawn over its frames
    const props = (p: Canvas3DProps): Partial<Canvas3DProps> => ({
      multiSample: { ...p.multiSample, mode: 'temporal', sampleLevel: 3 },
      marking: { ...p.marking, enabled: true, ghostEdgeStrength: 1 },
    });
    const shared = await createPlugin();
    const sharedB = Canvas3D.create(
      shared.plugin.canvas3dContext!,
      shared.plugin.canvas3d!.props,
      {},
      { effects: DefaultCanvasEffects },
    );
    // `b` a representation of its own: its marks its own, as each view alone has
    const addedB = await shared.plugin.builders.structure.representation.addRepresentation(shared.structure, {
      type: 'spacefill',
    });
    const reprB: Representation.Any = addedB.cell!.obj!.data.repr;
    shared.plugin.canvas3d!.remove(reprB);
    shared.plugin.canvas3d!.commit(true);
    sharedB.add(reprB);
    sharedB.commit(true);
    const aloneA = await createPlugin();
    const aloneB = await createPlugin();
    const canvasAloneB = Canvas3D.create(
      aloneB.plugin.canvas3dContext!,
      aloneB.plugin.canvas3d!.props,
      {},
      { effects: DefaultCanvasEffects },
    );
    canvasAloneB.add(aloneB.repr);
    canvasAloneB.commit(true);
    aloneB.plugin.canvas3d!.remove(aloneB.repr);
    aloneB.plugin.canvas3d!.commit(true);
    const textures: GPUTexture[] = [];
    try {
      const view = (view: View, canvas: Canvas3D, graphics: WebGPUContext) => {
        const texture = setupView(canvas, graphics, view);
        textures.push(texture);
        canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
        return { view, canvas, texture };
      };
      // in turns: every frame of `a` after the first of an accumulation resumes it, `b` drawn since
      const together = await drawInTurns(
        shared.graphics,
        [view('a', shared.plugin.canvas3d!, shared.graphics), view('b', sharedB, shared.graphics)],
        props,
      );
      const a = await drawInTurns(aloneA.graphics, [view('a', aloneA.plugin.canvas3d!, aloneA.graphics)], props);
      const b = await drawInTurns(aloneB.graphics, [view('b', canvasAloneB, aloneB.graphics)], props);
      // the marking shows: `a` unmarked differs
      aloneA.plugin.canvas3d!.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);
      const unmarked = await drawInTurns(
        aloneA.graphics,
        [{ view: 'a', canvas: aloneA.plugin.canvas3d!, texture: textures[2] }],
        props,
      );
      expect(compare(unmarked.a, a.a).differ, 'the marking shows').toBeGreaterThan(100);
      expect(compare(a.a, b.b).differ, 'the views differ').toBeGreaterThan(1000);
      expect(compare(together.a, a.a), 'a').toEqual({ differ: 0, max: 0 });
      expect(compare(together.b, b.b), 'b').toEqual({ differ: 0, max: 0 });
    } finally {
      for (const texture of textures) texture.destroy();
      sharedB.dispose();
      canvasAloneB.dispose();
      shared.plugin.dispose();
      aloneA.plugin.dispose();
      aloneB.plugin.dispose();
    }
  });

  it("redraw a view's marking with its own effects, another view having planned since", {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const shared = await createPlugin();
    // the mask antialiased by an effect of `a`'s only (the built-in one off): what the effect was given, the mask's
    // without products
    const masks: number[] = [];
    const Smooth: ScreenEffect = {
      id: 'smooth',
      param: PD.Boolean(true),
      stage: 'antialias',
      order: 0,
      reads: [],
      programs: [],
      isEnabled: (on: boolean) => on,
      create: () => ({
        plan(_b, io) {
          if (!io.products.get('depth')) masks.push(1);
        },
        setSize() {},
        getByteCount: () => 0,
        dispose() {},
      }),
    };
    shared.plugin.canvas3dEffects.add(Smooth);
    // `b` lists no effect
    const sharedB = Canvas3D.create(shared.plugin.canvas3dContext!, shared.plugin.canvas3d!.props, {}, { effects: [] });
    sharedB.add(shared.repr);
    sharedB.commit(true);
    const textures: GPUTexture[] = [];
    try {
      const { graphics } = shared;
      const a = shared.plugin.canvas3d!;
      textures.push(setupView(a, graphics, 'a'), setupView(sharedB, graphics, 'b'));
      a.setProps((p) => ({
        multiSample: { ...p.multiSample, mode: 'off' },
        marking: { ...p.marking, enabled: true },
        postprocessing: { ...p.postprocessing, antialiasing: { name: 'off', params: {} }, smooth: true } as never,
      }));
      let time = now();
      const tick = async (canvas: Canvas3D) => {
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await graphics.resources.pending.whenReady();
      };
      a.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      for (let i = 0; i < 6; ++i) {
        a.requestDraw();
        await tick(a);
      }
      // `b` plans on the shared draw pass with its (empty) list, drawing nothing: `a` keeps the passes' targets
      await sharedB.prepare();
      // a marking-only change of `a`: redrawn over its image, its mask antialiased with its effect
      masks.length = 0;
      const kinds: string[] = [];
      const sub = a.frameDrawn.subscribe((f) => kinds.push(f.kind));
      a.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);
      a.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      await tick(a);
      sub.unsubscribe();
      expect(kinds).toEqual(['marking']);
      expect(masks.length).toBeGreaterThan(0);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      for (const texture of textures) texture.destroy();
      sharedB.dispose();
      shared.plugin.canvas3dEffects.remove(Smooth);
      shared.plugin.dispose();
    }
  });

  it('draw each its own effects', { tags: ['medium'], timeout: 120_000 }, async () => {
    const every = Cases[Cases.length - 1].props;
    // b listing the defaults' effects only (SSAO, SMAA): the others' values on, kept, not drawn
    const listed = [OcclusionProducer, AntialiasingEffect];
    const notListed = ['outline', 'shadow', 'dof', 'bloom', 'sharpening'] as const;
    const withoutOthers = (p: Canvas3DProps) => {
      const next = every(p);
      const postprocessing = { ...next.postprocessing! };
      for (const id of notListed) postprocessing[id] = { name: 'off', params: {} };
      return { ...next, postprocessing };
    };
    const shared = await createPlugin();
    const sharedB = Canvas3D.create(
      shared.plugin.canvas3dContext!,
      shared.plugin.canvas3d!.props,
      {},
      {
        effects: listed,
      },
    );
    sharedB.add(shared.repr);
    sharedB.commit(true);
    const aloneA = await createPlugin();
    const aloneB = await createPlugin();
    const canvasAloneB = Canvas3D.create(
      aloneB.plugin.canvas3dContext!,
      aloneB.plugin.canvas3d!.props,
      {},
      {
        effects: DefaultCanvasEffects,
      },
    );
    canvasAloneB.add(aloneB.repr);
    canvasAloneB.commit(true);
    aloneB.plugin.canvas3d!.remove(aloneB.repr);
    aloneB.plugin.canvas3d!.commit(true);
    const textures: GPUTexture[] = [];
    try {
      const view = (view: View, canvas: Canvas3D, graphics: WebGPUContext) => {
        const texture = setupView(canvas, graphics, view);
        textures.push(texture);
        return { view, canvas, texture };
      };
      const together = await drawInTurns(
        shared.graphics,
        [view('a', shared.plugin.canvas3d!, shared.graphics), view('b', sharedB, shared.graphics)],
        every,
      );
      // the values of the effects not listed as given
      expect(sharedB.props.postprocessing.outline.name).toBe('on');
      expect(sharedB.props.postprocessing.dof.name).toBe('on');
      const a = await drawInTurns(aloneA.graphics, [view('a', aloneA.plugin.canvas3d!, aloneA.graphics)], every);
      const b = await drawInTurns(aloneB.graphics, [view('b', canvasAloneB, aloneB.graphics)], withoutOthers);
      const bEvery = await drawInTurns(aloneB.graphics, [view('b', canvasAloneB, aloneB.graphics)], every);
      expect(compare(b.b, bEvery.b).differ, 'the effects not listed show').toBeGreaterThan(100);
      expect(compare(together.a, a.a), 'a').toEqual({ differ: 0, max: 0 });
      expect(compare(together.b, b.b), 'b').toEqual({ differ: 0, max: 0 });
    } finally {
      for (const texture of textures) texture.destroy();
      sharedB.dispose();
      canvasAloneB.dispose();
      shared.plugin.dispose();
      aloneA.plugin.dispose();
      aloneB.plugin.dispose();
    }
  });
});
