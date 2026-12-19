/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { effectProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { ViewPlan } from '@molstar/graphics/canvas3d/passes/draw';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ShaderBackgroundEffect, type ShaderBackgroundValues } from '@molstar/shader-backgrounds-extension';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// A host's frame (`renderView` with a plan) draws into the context's targets: the view's next frame owns none of
// them, so it keeps no image of its own to draw the output effects over and draws the scene whole.

const Pdb = `${Array.from({ length: 16 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5, Math.floor(i / 4) * 2.5, (i % 3) - 1];
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 48;

/** The default frame composed of the draw pass's parts, as a host would (`renderView`'s `plan`) */
const plan: ViewPlan = (b, view, props, draw) => {
  const spec = draw.planFrame(view, props);
  const target = draw.planScene(b, view, spec, props);
  draw.planHelpers(b, view, spec, target);
  const image = draw.planOutput(b, view, spec, props);
  draw.planAfterChain(b, view, image);
  draw.presentMarking(b, view, spec, props, image);
};

describe.skipIf(!WebGPU.module)("a view's frame after a host's on WebGPU", () => {
  it('draws the scene again under a live background, not the output effects over the kept image', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
      const canvas = plugin.canvas3d!;
      // the background's frame timer, run by the ticks (restored after the file)
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      plugin.canvas3dEffects.add(ShaderBackgroundEffect);
      const defaults = PD.getDefaultValues(
        (ShaderBackgroundEffect.param as PD.Mapped<any>).map('on').params as PD.Params,
      ) as ShaderBackgroundValues;
      canvas.setProps({
        ...effectProps(ShaderBackgroundEffect, {
          name: 'on',
          params: { ...defaults, preset: { name: 'waves', params: {} }, frameRate: 100, speed: 50 },
        }),
        multiSample: { ...canvas.props.multiSample, mode: 'temporal', sampleLevel: 2 },
      });
      let time = now();
      /** the kinds of the frames of `ticks` ticks of 10 ms, the background's timer run as far */
      const run = async (ticks: number) => {
        const kinds: string[] = [];
        const sub = canvas.frameDrawn.subscribe((f) => kinds.push(f.kind));
        for (let i = 0; i < ticks; ++i) {
          vi.advanceTimersByTime(10);
          time += 10;
          canvas.tick(time as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        }
        sub.unsubscribe();
        return kinds;
      };
      // compiled, then the scene's samples done: output-only frames over the kept average
      for (let i = 0; i < 6; ++i) {
        canvas.requestDraw();
        await run(1);
      }
      expect(await run(20)).toContain('scene');
      expect(await run(3)).toEqual(['output', 'output', 'output']);

      // a host's frame into the context's targets
      const kinds: string[] = [];
      const sub = canvas.frameDrawn.subscribe((f) => kinds.push(f.kind));
      expect(canvas.renderView({ force: true, isSynchronous: true, plan })).toBe(true);
      sub.unsubscribe();
      expect(kinds).toEqual(['scene']);

      // the next output-only request: no image of the view's own kept, the scene drawn
      const after = await run(1);
      expect(after[0]).toBe('scene');
      // its samples accumulate again, then output-only frames
      expect(await run(20)).toContain('output');
      expect(await run(2)).toEqual(['output', 'output']);
      expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      vi.useRealTimers();
      plugin.canvas3dEffects.remove(ShaderBackgroundEffect);
      plugin.dispose();
    }
  });
});
