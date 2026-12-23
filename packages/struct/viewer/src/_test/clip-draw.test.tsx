/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Clipping's draw gesture, headless (viewer › Selection › Clipping, Draw): armed by the draw tool, a press and a drag
// make one `clipping.add` with `drawn` (the canvas's CSS px), then the cut's handles; a press without a drag makes
// nothing and stays armed; Esc cancels a drag only.

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ClipDrawModel } from '../views/selection/clip-draw-layer.js';

function host() {
  const tool = new State<{ id: string; args: Record<string, unknown> } | undefined>(undefined);
  const runs: { id: string; args?: object }[] = [];
  const plugin = {
    models: { tool },
    config: { interaction: { clickSlopPx: { pointer: 4 } } },
  } as unknown as StructPlugin;
  const run = async (id: string, args?: object) => {
    runs.push({ id, ...(args ? { args } : {}) });
    if (id === 'clipping.add') return { ok: true, value: { ref: 'clip-1' } } as never;
    return { ok: true } as never;
  };
  return { tool, runs, model: new ClipDrawModel({ plugin, run, canvas: () => undefined }) };
}

describe('the draw gesture (viewer › Selection › Clipping, Draw)', () => {
  it('disarmed: a press does nothing', async () => {
    const { model, runs } = host();
    model.press([10, 10]);
    expect(model.drag.value).toBeUndefined();
    expect(await model.release([50, 50])).toBeUndefined();
    expect(runs).toEqual([]);
  });

  it('armed: a drag is one clipping.add with drawn (the canvas’s px), then the cut’s handles', async () => {
    const { tool, model, runs } = host();
    tool.set({ id: 'clip-draw', args: { shape: 'cube', add: { target: 'selection', keepWhole: true } } });
    model.press([110, 120]);
    model.move([150, 160]);
    expect(model.drag.value).toEqual({ from: [110, 120], to: [150, 160] });
    await model.release([170, 180], [10, 20]);
    expect(runs).toEqual([
      {
        id: 'clipping.add',
        args: {
          target: 'selection',
          keepWhole: true,
          params: { shape: 'cube' },
          drawn: { from: [100, 100], to: [160, 160] },
        },
      },
      { id: 'tool.set', args: { tool: 'clip', args: { ref: 'clip-1' } } },
    ]);
    expect(model.drag.value).toBeUndefined();
  });

  it('a press without a drag makes nothing (armed still); Esc cancels a drag only', async () => {
    const { tool, model, runs } = host();
    tool.set({ id: 'clip-draw', args: { shape: 'sphere', add: { everything: true } } });
    model.press([10, 10]);
    expect(await model.release([12, 13])).toBeUndefined();
    expect(runs).toEqual([]);
    model.press([10, 10]);
    model.move([80, 80]);
    expect(model.cancel()).toBe(true);
    expect(model.cancel()).toBe(false);
    expect(await model.release([80, 80])).toBeUndefined();
    expect(runs).toEqual([]);
  });

  it('the tool ended or switched mid-drag: the drag goes; re-armed, nothing stale (no outline, no add on a lone release)', async () => {
    const { tool, model, runs } = host();
    tool.set({ id: 'clip-draw', args: { shape: 'sphere', add: { everything: true } } });
    model.press([10, 10]);
    model.move([80, 80]);
    tool.set({ id: 'measure', args: {} });
    expect(model.drag.value).toBeUndefined();
    tool.set({ id: 'clip-draw', args: { shape: 'sphere', add: { everything: true } } });
    expect(model.drag.value).toBeUndefined();
    model.move([90, 90]);
    expect(model.drag.value).toBeUndefined();
    expect(await model.release([120, 120])).toBeUndefined();
    expect(runs).toEqual([]);
  });

  it('a box dragged as a line (one side within the slop) is a click: no cut, armed still', async () => {
    const { tool, model, runs } = host();
    tool.set({ id: 'clip-draw', args: { shape: 'cube', add: { everything: true } } });
    model.press([10, 10]);
    expect(await model.release([200, 12])).toBeUndefined();
    expect(runs).toEqual([]);
    model.press([10, 10]);
    await model.release([200, 60]);
    expect(runs.map((r) => r.id)).toEqual(['clipping.add', 'tool.set']);
  });
});
