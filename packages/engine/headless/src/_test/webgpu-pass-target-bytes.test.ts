/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { PassTargets } from '@molstar/graphics/canvas3d/passes/pass-targets';
import { TraceQuality } from '@molstar/graphics/canvas3d/passes/trace-quality';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Pdb = `${Array.from({ length: 40 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(Math.cos(i) * 8)}${f(Math.sin(i) * 8)}${f(i * 1.5)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

/** every element (`EveryLoci` of the model package, which this package doesn't depend on) */
const EveryLoci = { kind: 'every-loci' as const };

const Size = 64;

/** spacefill of the structure on a new canvas, and the pass target bytes per pixel after its frames and the release */
async function createScene() {
  // the release a while after the last change run when the frames are done, not waited for
  const scheduleRelease = PassTargets.prototype.scheduleRelease;
  const releases = new Map<PassTargets, () => void>();
  const spy = vi.spyOn(PassTargets.prototype, 'scheduleRelease').mockImplementation(function (
    this: PassTargets,
    release,
  ) {
    releases.set(this, release);
    scheduleRelease.call(this, release, 600_000);
  });
  // no times of the GPU's told: one kept busy by others traces one pixel in four, into a target of its own (4 B/px)
  const timer = vi.spyOn(TraceQuality.prototype, 'takeTimer').mockReturnValue(undefined);
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  const dispose = () => {
    plugin.dispose();
    spy.mockRestore();
    timer.mockRestore();
  };
  try {
    await plugin.init();
    const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const representation = await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'spacefill',
    });
    const canvas = plugin.canvas3d!;
    const passes = plugin.renderer.canvas3dContext!.passes;

    /** pass target bytes per pixel after the frames of the current props and scene and the release */
    const measure = async (iterations = 4) => {
      canvas.commit(true);
      canvas.requestDraw();
      let time = now();
      // the first frame, then the ones accumulating (temporal multi-sampling, tracing) without a change
      for (let i = 0; i < iterations; ++i) {
        canvas.tick((time += 1000), { isSynchronous: true });
        await canvas.graphics.resources.pending.whenReady();
      }
      const release = releases.get(passes.targets);
      releases.delete(passes.targets);
      passes.targets.cancelRelease();
      release?.();
      return passes.targets.getByteCount() / (Size * Size);
    };
    return { plugin, canvas, representation: representation!, measure, dispose };
  } catch (e) {
    dispose();
    throw e;
  }
}

// the storage of the pass targets per pixel of the drawing buffer, once the targets the props and the scene don't draw
// into are released: a growth here is memory every viewer pays (at 1920×1080, 1 B/px is 2 MiB). The numbers are by
// design; a change that saves memory updates them. Quick: the defaults' opaque scene; medium: six scenes and their
// pipelines, a second or more
describe.skipIf(!WebGPU.module)('pass target bytes on WebGPU', () => {
  it('stay as planned: the defaults, opaque', async () => {
    const { measure, dispose } = await createScene();
    try {
      // opaque depth-stencil 8, draw color 4, FXAA 4, multi-sample compose (fp16, the running average) 8
      expect(await measure()).toBe(24);
    } finally {
      dispose();
    }
  }, 60_000);

  it(
    'stay as planned per scene',
    { tags: ['medium'] },
    async () => {
      const { plugin, canvas, representation, measure, dispose } = await createScene();
      try {
        const bytes: Record<string, number> = {};
        // defaults: temporal multi-sampling, FXAA, bloom (emissive, nothing emissive), WBOIT
        bytes.opaque = await measure();
        await plugin
          .build()
          .to(representation)
          .update((old: any) => {
            old.type.params.alpha = 0.5;
          })
          .commit();
        bytes.transparent = await measure();
        plugin.setCanvas3DContextProps({ transparency: 'dpoit' });
        bytes.dpoit = await measure();
        plugin.setCanvas3DContextProps({ transparency: 'wboit' });
        // marking stays once highlighted (hovering is planned)
        canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
        bytes.highlighted = await measure();
        canvas.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);
        canvas.setProps({ illumination: { ...canvas.props.illumination, enabled: true } });
        bytes.illumination = await measure();
        canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode: 'on' } });
        bytes.illuminationMultiSample = await measure();

        expect(bytes).toEqual({
          // opaque depth-stencil 8, draw color 4, FXAA 4, multi-sample compose (fp16, the running average) 8
          opaque: 24,
          // + WBOIT accumulation (fp16) 8 and weights (r32f) 4, transparency depth-stencil 8
          transparent: 44,
          // WBOIT's in place of: depth peeling's min/max depth (rg32f) 2 × 8, front colors (fp16) 2 × 8, back color 8
          dpoit: 72,
          // + marking layer (fp16) 8, depth, mask and antialiased mask 4 each
          highlighted: 64,
          // the tracing, denoise (fp16, 2 × 8) and illumination targets in place of the multi-sampled draw (marking kept),
          // and the cells its rays are looked at by (fp32, `TraceRanges`): 9, at 1920×1080 7.4
          illumination: 116 + 9,
          // + illumination's multi-sample compose (fp32, the running average) 16
          illuminationMultiSample: 132 + 9,
        });
      } finally {
        dispose();
      }
    },
    60_000,
  );
});
