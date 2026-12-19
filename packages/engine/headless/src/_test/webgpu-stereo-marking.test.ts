/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StereoCamera } from '@molstar/graphics/canvas3d/camera/stereo';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { MarkingPass } from '@molstar/graphics/canvas3d/passes/marking';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

/** a block of 3 × 3 × 3 carbons: an object to highlight */
const Pdb = `${Array.from({ length: 27 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const [x, y, z] = [(i % 3) - 1, (Math.floor(i / 3) % 3) - 1, Math.floor(i / 9) - 1].map((v) => v * 1.5);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  return `ATOM  ${serial}  C   ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

describe.skipIf(!WebGPU.module)('marking of a stereo view under multi-sampling on WebGPU', () => {
  it("is presented per eye after the chain's output effects, not inside the samples", { timeout: 60_000 }, async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 64, height: 32 },
      { backend: 'webgpu' },
    );
    // what ran, in order: the output effect (per eye) and marking's presents (by their camera)
    const log: string[] = [];
    const Last: ScreenEffect = {
      id: 'last',
      param: PD.Boolean(true),
      stage: 'final',
      order: 0,
      phase: 'output',
      reads: [],
      programs: [],
      isEnabled: (on: boolean) => on,
      create: () => ({
        plan(b) {
          if (b.drawing) log.push('effect');
        },
        setSize() {},
        getByteCount: () => 0,
        dispose() {},
      }),
    };
    // the projections each eye's marking samples are drawn with: jittered, not one repeated
    const projections: string[] = [];
    const planSample = (MarkingPass.prototype as any).planSample;
    const sampleSpy = vi.spyOn(MarkingPass.prototype as any, 'planSample').mockImplementation(function (
      this: MarkingPass,
      b: any,
      ctx: any,
      ...a: unknown[]
    ) {
      if (b.drawing) projections.push(Array.from(ctx.camera.projection as ArrayLike<number>).join());
      return planSample.call(this, b, ctx, ...a);
    });
    const present = MarkingPass.prototype.present;
    const spy = vi.spyOn(MarkingPass.prototype, 'present').mockImplementation(function (
      this: MarkingPass,
      b,
      ctx,
      ...a
    ) {
      if (b.drawing) log.push(StereoCamera.is(ctx.camera) ? 'present stereo' : 'present eye');
      return present.call(this, b, ctx, ...a);
    });
    try {
      await plugin.init();
      plugin.canvas3dEffects.add(Last);
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'block' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      const repr = await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
      const canvas = plugin.canvas3d!;
      canvas.setProps((p) => ({
        multiSample: { ...p.multiSample, mode: 'on', sampleLevel: 1 },
        marking: { ...p.marking, enabled: true },
        camera: { ...p.camera, stereo: { name: 'on', params: {} } },
        postprocessing: { ...p.postprocessing, last: true } as never,
      }));
      const r = repr.cell!.obj!.data.repr;
      canvas.mark({ loci: r.getAllLoci()[0], repr: r }, MarkerAction.Highlight);
      const frame = async () => {
        for (let i = 0; i < 3; ++i) {
          canvas.requestDraw();
          canvas.tick(now(), { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        }
      };
      await frame();
      log.length = 0;
      projections.length = 0;
      canvas.requestDraw();
      canvas.tick(now(), { isSynchronous: true });
      // the samples draw no marking; after the effect of each eye, marking once per eye
      expect(log).toEqual(['effect', 'effect', 'present eye', 'present eye']);
      // each eye marked with all the samples, jittered through the stereo camera: as many projections as samples
      const perEye = projections.length / 2;
      expect(perEye).toBeGreaterThan(1);
      expect(new Set(projections.slice(0, perEye)).size).toBe(perEye);
      expect(new Set(projections.slice(perEye)).size).toBe(perEye);
      expect(canvas.graphics.takeErrors()).toEqual([]);
    } finally {
      spy.mockRestore();
      sampleSpy.mockRestore();
      plugin.canvas3dEffects.remove(Last);
      plugin.dispose();
    }
  });
});
