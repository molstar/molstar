/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The tiles behavior on a camera move with no tiled list (plugin › Particles): it runs every camera frame, so its
// listener allocates nothing and runs nothing. By hand, never in CI, by path (the particle suites' memory rule):
// `npx vitest run -c packages/struct/plugin/vitest.perf.config.ts packages/struct/plugin/src/features/particles`.

import { measureBytesPerStep, QUIET } from '@molstar/test-harness/alloc';
import { describe, expect, it } from 'vitest';
import type { StructBehaviorContext } from '../../../behaviors/types.js';
import { TilesFollowCamera } from '../tiles-follow-camera.js';

describe('tiles follow the camera', () => {
  it('a camera move with no tiled list allocates nothing of the behavior’s and runs nothing', () => {
    const listeners = new Map<string, (value: unknown) => void>();
    let runs = 0;
    const ctx = {
      state: (model: string, _select: unknown, fn: (value: unknown) => void) => listeners.set(model, fn),
      run: () => {
        runs++;
        return Promise.resolve({ ok: true });
      },
      hasCommand: () => true,
    } as unknown as StructBehaviorContext;
    TilesFollowCamera.register(ctx, {});
    listeners.get('particles')!([{ tiled: false }]);
    const moved = listeners.get('camera')!;
    const camera = {};
    const r = measureBytesPerStep(() => moved(camera));
    expect(r.bytesPerStep).toBeLessThan(QUIET);
    expect(runs).toBe(0);
    // a tiled list: a move runs it
    listeners.get('particles')!([{ tiled: true }]);
    moved(camera);
    expect(runs).toBe(1);
  });
});
