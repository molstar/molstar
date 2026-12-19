/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { BloomProducer } from '@molstar/graphics/canvas3d/effects/bloom';
import type { ComposeProducer } from '@molstar/graphics/canvas3d/effects/compose';
import { GlowLightProducer } from '@molstar/graphics/canvas3d/effects/glow-light';
import { OcclusionProducer } from '@molstar/graphics/canvas3d/effects/occlusion';
import { OutlineProducer } from '@molstar/graphics/canvas3d/effects/outline';
import { ShadowProducer } from '@molstar/graphics/canvas3d/effects/shadow';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// the compose producers dropped (an effect list's `replace` or `remove`): their instances disposed with the targets
// they made, the compose programs' slots bound to placeholders, never to a destroyed target

const Size = 64;

/** a block of 3 × 3 × 3 carbons in the middle of the view */
const Pdb = `${Array.from({ length: 27 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const [x, y, z] = [(i % 3) - 1, (Math.floor(i / 3) % 3) - 1, Math.floor(i / 9) - 1].map((v) => v * 1.5);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  return `ATOM  ${serial}  C   ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Producers: readonly ComposeProducer<any>[] = [
  OcclusionProducer,
  ShadowProducer,
  OutlineProducer,
  BloomProducer,
  GlowLightProducer,
];

describe.skipIf(!WebGPU.module)('compose producers dropped on WebGPU', () => {
  it('free their targets, bind placeholders, and draw as before when replaced, as off when removed', {
    timeout: 120_000,
  }, async () => {
    // a context of its own: its texture count read
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { own: true });
    // Node has no `ImageData` (`readDrawingBuffer` returns one); the setup restores stubbed globals after the file
    if (typeof ImageData === 'undefined') {
      vi.stubGlobal(
        'ImageData',
        class {
          constructor(
            readonly data: Uint8ClampedArray,
            readonly width: number,
            readonly height: number,
          ) {}
        },
      );
    }
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'block' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      // emissive: bloom and the glow light draw
      await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'spacefill',
        typeParams: { emissive: 0.6 },
      });
      const canvas = plugin.canvas3d!;
      const { graphics } = canvas;
      canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: 'off' } }));
      canvas.requestCameraReset({ durationMs: 0 });
      let time = now();
      const frame = async (props?: (p: Canvas3DProps) => Partial<Canvas3DProps>) => {
        if (props) canvas.setProps(props(canvas.props));
        for (let i = 0; i < 4; ++i) {
          await graphics.resources.pending.whenReady();
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        }
        return Array.from(new Uint8Array((await graphics.readDrawingBuffer()).data));
      };
      const textures = () => graphics.stats.resourceCounts.texture;

      for (const producer of Producers) {
        const { id } = producer;
        const set = (value: unknown) => (p: Canvas3DProps) => ({
          postprocessing: { ...p.postprocessing, [id]: value },
        });
        const off = await frame(set({ name: 'off', params: {} }));
        const on = { name: 'on', params: PD.getDefaultValues((producer.param as PD.Mapped<any>).map('on').params) };
        // a copy of its own first: an instance is dropped where no list holds its descriptor, and the plugins of
        // earlier files in this worker (sharing its modules) may still hold the built-in one
        plugin.canvas3dEffects.replace({ ...producer });
        const drawn = await frame(set(on));
        expect(drawn, `${id}: draws`).not.toEqual(off);
        const count = textures();
        // replaced by a descriptor of its id (made again): the old instance disposed, its targets destroyed
        for (let i = 0; i < 3; ++i) {
          plugin.canvas3dEffects.replace({ ...producer });
          expect(await frame(), `${id}: replaced ${i}`).toEqual(drawn);
          expect(textures(), `${id}: replaced ${i}, no targets kept`).toBe(count);
        }
        expect(graphics.takeErrors(), `${id}: replaced`).toEqual([]);
        // removed: drawn as off, its slots on the placeholders
        plugin.canvas3dEffects.remove(id);
        expect(await frame(), `${id}: removed`).toEqual(off);
        expect(textures(), `${id}: removed, its targets destroyed`).toBeLessThan(count);
        expect(graphics.takeErrors(), `${id}: removed`).toEqual([]);
        plugin.canvas3dEffects.add(producer);
        await frame(set({ name: 'off', params: {} }));
      }
    } finally {
      plugin.dispose();
    }
  });
});
