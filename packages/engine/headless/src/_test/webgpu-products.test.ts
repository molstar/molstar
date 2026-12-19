/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { FrameProducts } from '@molstar/graphics/canvas3d/passes/products';
import { SsaoParams } from '@molstar/graphics/canvas3d/passes/ssao';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

/** a grid of atoms */
const GridPdb = `${Array.from({ length: 24 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5, Math.floor(i / 4) * 2.5, (i % 3) * 1.5];
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;

const Off = { name: 'off' as const, params: {} };
/** No post-processing: SSAO, outlines, bloom, DOF and antialiasing off */
const Plain = { occlusion: Off, outline: Off, bloom: Off, dof: Off, antialiasing: Off };
/** SSAO on at its defaults */
const Ssao = { ...Plain, occlusion: { name: 'on' as const, params: PD.getDefaultValues(SsaoParams) } };

/** A canvas with the grid as spacefill; `frame` draws one (its products after) */
async function setup() {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: Size, height: Size },
    { backend: 'webgpu' },
  );
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: GridPdb, label: 'test' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
  const canvas = plugin.canvas3d!;
  const graphics = canvas.graphics as WebGPUContext;
  const context = plugin.renderer.canvas3dContext!;
  // blended: the order-independent modes always draw offscreen
  context.setProps({ transparency: 'blended' });
  const { passes } = context;
  const changes: FrameProducts[] = [];
  const sub = canvas.productsChanged.subscribe((p) => changes.push(p));
  let time = now();
  /**
   * A few frames: after a props change, frames wait until what they draw with is ready. Not forced: ticks (what draws
   * without changes, as illumination's iterations)
   */
  const frame = async (force = true) => {
    for (let i = 0; i < 3; ++i) {
      await graphics.resources.pending.whenReady();
      if (force) canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    }
    return canvas.products!;
  };
  const set = (props: (p: Canvas3DProps) => Partial<Canvas3DProps>) => canvas.setProps(props(canvas.props));
  canvas.commit(true);
  const dispose = () => {
    sub.unsubscribe();
    plugin.dispose();
  };
  return { canvas, graphics, passes, frame, set, changes, dispose };
}

const keysOf = (products: FrameProducts) => {
  const keys: string[] = [];
  products.forEach((_, key) => keys.push(key));
  return keys.sort();
};

describe.skipIf(!WebGPU.module)('the products of a frame on WebGPU', () => {
  it('are what the frame drew', { timeout: 60_000 }, async () => {
    const { graphics, passes, frame, set, dispose } = await setup();
    try {
      const { draw } = passes;
      // straight to the drawing buffer: no image or depth in the passes' targets (the depth texture holds an earlier
      // frame's), so none
      set((p) => ({
        multiSample: { ...p.multiSample, mode: 'off' },
        illumination: { ...p.illumination, enabled: false },
        postprocessing: { ...p.postprocessing, ...Plain, enabled: false },
      }));
      await frame();
      let products = await frame();
      expect(draw.opaqueDepthDrawn).toBe(false);
      expect(keysOf(products)).toEqual([]);

      // SSAO: the image offscreen, the depth and the occlusion drawn
      set((p) => ({ postprocessing: { ...p.postprocessing, ...Ssao, enabled: true } }));
      await frame();
      products = await frame();
      expect(keysOf(products)).toEqual(['color', 'depth', 'ssao']);
      // without antialiasing and DOF, post-processing's target
      expect(products.get('color')!.texture).toBe(draw.postprocessing.target.texture);
      expect(products.get('color')!.encoding).toBe('premultiplied-rgba8');
      expect(products.get('depth')!.texture).toBe(draw.depthTextureOpaque);
      expect(products.get('depth')!.encoding).toBe('depth-float');
      expect(products.get('ssao')!.encoding).toBe('ssao-packed-rgba8');
      // each a product of this frame
      const frameId = products.frameId;
      expect(frameId).toBeGreaterThan(0);
      products.forEach((p) => expect(p.frameId).toBe(frameId));
      expect((await frame()).frameId).toBe(frameId + 3);

      // multi-sampled: the samples' average (in the pass's compose target, presented from there), the rest the last
      // sample's
      set((p) => ({ multiSample: { ...p.multiSample, mode: 'on' } }));
      products = await frame();
      expect(products).toBe(passes.multiSample!.products);
      expect(keysOf(products)).toEqual(['color', 'depth', 'ssao']);
      const color = products.get('color')!.texture;
      expect(color).not.toBe(draw.postprocessing.target.texture);
      expect(color).not.toBe(passes.multiSample!.colorTarget.texture);
      expect(products.get('depth')!.texture).toBe(draw.depthTextureOpaque);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('announce new textures and storage, not every frame', { timeout: 60_000 }, async () => {
    const { passes, frame, set, changes, dispose } = await setup();
    try {
      set((p) => ({
        multiSample: { ...p.multiSample, mode: 'off' },
        illumination: { ...p.illumination, enabled: false },
        postprocessing: { ...p.postprocessing, ...Ssao },
      }));
      const first = await frame();
      expect(first.has('ssao')).toBe(true);
      const before = changes.length;
      expect(before).toBeGreaterThan(0);
      // nothing changed: the same textures
      await frame();
      expect(changes.length).toBe(before);

      // the storage released (as after a second without the targets drawn): their generations changed
      const generation = first.get('depth')!.generation;
      passes.draw.targets.releaseAll();
      const released = await frame();
      expect(changes.length).toBe(before + 1);
      expect(released.get('depth')!.generation).toBeGreaterThan(generation);

      // other products: SSAO off
      set((p) => ({ postprocessing: { ...p.postprocessing, occlusion: Off } }));
      const plain = await frame();
      expect(plain.has('ssao')).toBe(false);
      expect(changes.length).toBe(before + 2);
    } finally {
      dispose();
    }
  });

  it('of illumination: the image of the iteration, the depth of the input it traces', { timeout: 60_000 }, async () => {
    const { graphics, passes, frame, set, dispose } = await setup();
    try {
      if (!passes.illumination!.supported) return;
      set((p) => ({
        multiSample: { ...p.multiSample, mode: 'off' },
        illumination: { ...p.illumination, enabled: true, rendersPerFrame: [1, 1], targetFps: 0 },
        postprocessing: { ...p.postprocessing, ...Plain },
      }));
      const first = await frame();
      expect(first).toBe(passes.illumination!.products);
      expect(keysOf(first)).toEqual(['color', 'depth']);
      const firstFrame = first.frameId;
      const inputFrame = first.get('depth')!.frameId;
      // more iterations (no change), the input kept
      const later = await frame(false);
      expect(later.frameId).toBeGreaterThan(firstFrame);
      expect(later.get('color')!.frameId).toBe(later.frameId);
      expect(later.get('depth')!.frameId).toBe(inputFrame);
      expect(later.get('depth')!.texture).toBe(passes.draw.depthTextureOpaque);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });
});
