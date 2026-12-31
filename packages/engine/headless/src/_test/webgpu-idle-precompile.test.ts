/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { IdleRestMs } from '@molstar/graphics/canvas3d/idle-precompile';
import { OutlineParams } from '@molstar/graphics/canvas3d/passes/params';
import type { CompileJob } from '@molstar/graphics/gl/compile-job';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BlackWhiteRed, createTicks, showAtoms } from './traced-light.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

const Size = { width: 64, height: 64 };

/** What the canvas compiles in idle time from here on */
function watchIdle(plugin: HeadlessPluginContext) {
  const { resources } = plugin.canvas3d!.graphics;
  const { collectCompiles } = resources;
  const jobs: CompileJob[] = [];
  let plans = 0;
  let begun = 0;
  let settled = 0;
  vi.spyOn(resources, 'collectCompiles').mockImplementation((plan) => {
    plans += 1;
    const collected = collectCompiles(plan);
    jobs.push(...collected);
    return collected.map((job) => ({
      label: job.label,
      drop: () => job.drop(),
      start: () => {
        begun += 1;
        return job.start().then(() => void (settled += 1));
      },
    }));
  });
  return {
    jobs,
    get plans() {
      return plans;
    },
    /** until nothing was planned, begun or settled for a while after the rest it waits for */
    whenDone: async () => {
      let last = '';
      let since = performance.now();
      while (performance.now() - since < 2 * IdleRestMs) {
        await new Promise((resolve) => setTimeout(resolve, 20));
        const state = [plans, begun, settled].join();
        if (state === last && begun === settled) continue;
        last = state;
        since = performance.now();
      }
    },
  };
}

// a context of its own: what it compiles
describe.skipIf(!WebGPU.module)('compiled in idle time on WebGPU', () => {
  beforeEach(() => {
    // Node has none, so a headless canvas compiles nothing ahead
    vi.stubGlobal('requestIdleCallback', (f: IdleRequestCallback) =>
      setTimeout(() => f({ didTimeout: false, timeRemaining: () => 50 }), 0),
    );
    vi.stubGlobal('cancelIdleCallback', clearTimeout);
  });
  afterEach(() => {
    vi.unstubAllGlobals();
    vi.restoreAllMocks();
  });

  it(
    'has what a changed prop draws with, which no frame waited for',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size, { own: true });
      try {
        const canvas = plugin.canvas3d!;
        canvas.setAttribs({ idlePrecompile: false });
        const off = watchIdle(plugin);
        // (its pass, which loads images, is made by planning alone)
        const antialiasing = { name: 'off' as const, params: {} };
        canvas.setProps({ postprocessing: { ...canvas.props.postprocessing, antialiasing } });
        await showAtoms(plugin, BlackWhiteRed, { enabled: false });
        const { frame, warmUp } = createTicks(plugin);
        await warmUp();
        await off.whenDone();
        expect(off.plans).toBe(0);
        vi.restoreAllMocks();

        const { pending } = canvas.graphics.resources;
        const { texture } = canvas.graphics.resources.getByteCounts();
        const before = pending.trackedCount;
        const drawn = vi.fn();
        const sub = canvas.didDraw.subscribe(drawn);
        // (it begins with the frame drawn last)
        drawn.mockClear();
        const idle = watchIdle(plugin);
        canvas.setAttribs({ idlePrecompile: true });
        await idle.whenDone();
        sub.unsubscribe();
        const labels = idle.jobs.map((j) => j.label).join();
        expect(labels).toContain('trace');
        expect(labels).toContain('outline');
        expect(labels).toContain('smaa-weights');
        // each once, of no frame's doing
        expect(new Set(idle.jobs).size).toBe(idle.jobs.length);
        expect(pending.trackedSince(before)).toEqual([]);
        expect(drawn).not.toHaveBeenCalled();
        // what is planned is not drawn: no pass takes its targets, only SMAA's has the two images it looks up
        const lookups = 4 * (160 * 560 + 66 * 33);
        expect(canvas.graphics.resources.getByteCounts().texture).toBe(texture + lookups);
        expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);

        // one change each, as a panel makes them: drawn whole in the first frame
        canvas.setAttribs({ warmUp: false, idlePrecompile: false });
        const { illumination, camera, postprocessing } = canvas.props;
        const outline = { name: 'on', params: PD.getDefaultValues(OutlineParams) };
        const changes: [string, Partial<Canvas3DProps>, Partial<Canvas3DProps>][] = [
          ['illumination', { illumination: { ...illumination, enabled: true } }, { illumination }],
          ['orthographic', { camera: { ...camera, mode: 'orthographic' } }, { camera }],
          ['outline', { postprocessing: { ...postprocessing, outline } as typeof postprocessing }, { postprocessing }],
        ];
        for (const [name, on, back] of changes) {
          const since = pending.trackedCount;
          canvas.setProps(on);
          await frame(true);
          await frame();
          const compiled = pending.trackedSince(since).filter((l) => /pipeline/.test(l));
          expect([name, ...compiled]).toEqual([name]);
          canvas.setProps(back);
          await frame(true);
        }
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );
});
