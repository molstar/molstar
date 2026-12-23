/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Clipping's draw gesture, headless (viewer › Selection › Clipping, Draw), as the stage gives it a press (ui stage §3.4):
// armed by the draw tool, a press and a drag make one `clipping.add` with `drawn` (the canvas's CSS px), then the cut's
// handles; a press without a drag makes nothing and stays armed; a cancel leaves nothing.

import { derive, State } from '@molstar/core/reactive';
import { flush, render } from '@molstar/ui/dom';
import { Stage } from '@molstar/ui/stage/stage';
import { StageModel } from '@molstar/ui/stage/stage-model';
import { type StageMove, type StagePress, stageTools } from '@molstar/ui/stage/stage-tools';
import { pointer, stubPointerCapture } from '@molstar/ui/testing/gestures';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { clipDrawTool } from '../views/selection/clip-draw.js';

type Point = readonly [number, number];

function host(offset: Point = [0, 0]) {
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
  const draw = clipDrawTool({ plugin, run, offset: () => offset });
  const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  render(() => draw.draw!(), svg);
  const at = ([x, y]: Point) => ({ x, y, samples: [] }) as unknown as StageMove;
  const down = (p: Point) => draw.down!(at(p) as unknown as StagePress, undefined);
  /** A whole drag, as the stage tells it. */
  const drag = async (...points: Point[]) => {
    const claim = down(points[0]);
    for (const p of points.slice(1)) claim?.move?.(at(p));
    claim?.up?.(at(points.at(-1)!), points.length < 2);
    await new Promise((r) => setTimeout(r, 0));
  };
  const outline = () => (flush(), svg.querySelector('[stroke-dasharray]'));
  return { draw, tool, runs, down, at, drag, outline };
}

describe('the draw gesture (viewer › Selection › Clipping, Draw)', () => {
  it('disarmed: a press is the canvas’s', () => {
    const { down, runs } = host();
    expect(down([10, 10])).toBeUndefined();
    expect(runs).toEqual([]);
  });

  it('armed: a drag is one clipping.add with drawn (the canvas’s px), then the cut’s handles', async () => {
    const { tool, runs, down, at, drag, outline } = host([10, 20]);
    tool.set({ id: 'clip-draw', args: { shape: 'cube', add: { target: 'selection', keepWhole: true } } });
    const claim = down([110, 120])!;
    claim.move!(at([150, 170]));
    expect(['x', 'y', 'width', 'height'].map((k) => outline()?.getAttribute(k))).toEqual(['110', '120', '40', '50']);
    claim.cancel!();
    await drag([110, 120], [150, 160], [170, 180]);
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
    expect(outline()).toBeNull();
  });

  it('a press without a drag makes nothing (armed still); a cancel leaves nothing', async () => {
    const { tool, runs, down, at, drag, outline } = host();
    tool.set({ id: 'clip-draw', args: { shape: 'sphere', add: { everything: true } } });
    await drag([10, 10]);
    await drag([10, 10], [12, 13]);
    expect(runs).toEqual([]);
    const claim = down([10, 10])!;
    claim.move!(at([80, 80]));
    expect(outline()).not.toBeNull();
    claim.cancel!();
    expect([outline(), runs, tool.value?.id]).toEqual([null, [], 'clip-draw']);
  });

  it('a box dragged as a line (one side within the slop) is a click: no cut, armed still', async () => {
    const { tool, runs, drag } = host();
    tool.set({ id: 'clip-draw', args: { shape: 'cube', add: { everything: true } } });
    await drag([10, 10], [200, 12]);
    expect(runs).toEqual([]);
    await drag([10, 10], [200, 60]);
    expect(runs.map((r) => r.id)).toEqual(['clipping.add', 'tool.set']);
  });
});

describe('on a stage (ui stage §3.4)', () => {
  beforeAll(stubPointerCapture);
  const ends: (() => void)[] = [];
  afterEach(() => {
    for (const end of ends.splice(0)) end();
  });
  const mount = () => {
    vi.stubGlobal('matchMedia', () => ({ matches: false }));
    const { draw, tool, runs } = host();
    const model = new StageModel({ empty: false });
    const box = document.body.appendChild(document.createElement('div'));
    const tools = stageTools({ tool: derive(tool, (t) => (t?.id === 'clip-draw' ? draw : undefined)) });
    ends.push(render(() => <Stage model={model} canvas={<canvas />} canvasLabel="Scene" tools={tools} />, box));
    ends.push(() => (model.dispose(), box.remove()));
    const canvas = box.querySelector('canvas')!;
    const heard: string[] = [];
    canvas.addEventListener('pointerdown', () => heard.push('down'));
    const send = (type: string, x: number, y: number) =>
      canvas.dispatchEvent(Object.defineProperty(pointer(type, { x, y }), 'isPrimary', { value: true }));
    const outline = () => (flush(), box.querySelector('[stroke-dasharray]'));
    const arm = () => tool.set({ id: 'clip-draw', args: { shape: 'sphere', add: { everything: true } } });
    arm();
    return { tool, runs, canvas, heard, send, outline, arm };
  };
  const later = () => new Promise((r) => setTimeout(r, 0));

  it('the tool ended or switched mid-drag: the drag goes; re-armed, nothing stale (no outline, no add on a lone release)', async () => {
    const { tool, runs, send, outline, arm } = mount();
    send('pointerdown', 10, 10);
    send('pointermove', 80, 80);
    expect(outline()).not.toBeNull();
    tool.set({ id: 'measure', args: {} });
    expect(outline()).toBeNull();
    arm();
    send('pointermove', 90, 90);
    expect(outline()).toBeNull();
    send('pointerup', 120, 120);
    await later();
    expect(runs).toEqual([]);
  });

  it('Escape in mid drag leaves nothing, armed still; with Space held the press is the camera’s', async () => {
    const { tool, runs, canvas, heard, send, outline } = mount();
    const key = (type: string, k: string) =>
      canvas.dispatchEvent(new KeyboardEvent(type, { key: k, bubbles: true, cancelable: true, composed: true }));
    send('pointerdown', 10, 10);
    send('pointermove', 80, 80);
    key('keydown', 'Escape');
    expect([outline(), tool.value?.id]).toEqual([null, 'clip-draw']);
    send('pointerup', 80, 80);
    await later();
    key('keydown', ' ');
    send('pointerdown', 10, 10);
    send('pointermove', 80, 80);
    send('pointerup', 80, 80);
    key('keyup', ' ');
    await later();
    expect([heard, runs]).toEqual([['down'], []]);
  });
});
