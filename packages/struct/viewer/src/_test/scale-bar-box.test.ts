// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's scale bar declared to the stage (viewer › Stage, The scale bar; ui stage §2, Overlay boxes): its box
// where the engine draws it, gone while it is not drawn, and the bottom row lifted clear of it at a compact stage with
// the bar's notice shown. jsdom lays nothing out: the parts' boxes are given as laid out, moved up by the lift the
// stage writes (as its CSS does).

import type { StructPlugin } from '@molstar/struct-plugin';
import { ScaleLineParams } from '@molstar/graphics/canvas3d/helper/scale-line';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { DomHost } from '@molstar/ui/dom';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { ScaleBarBoxId, scaleBarBox } from '../views/looks/scale-bar-box.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

describe('scaleBarBox', () => {
  it('at the bottom middle by default: its longest line centred, its label above it; none while off', () => {
    const box = scaleBarBox(380, 400, { name: 'on', params: {} })!;
    expect(box.x).toBe(190 - 60);
    expect(box.width).toBe(120);
    // the line 16 px up from the bottom, its ticks and label above it
    expect(box.y + box.height).toBeGreaterThanOrEqual(400 - 16);
    expect(box.y).toBeLessThan(400 - 16 - 6 - 14);
    expect(scaleBarBox(380, 400, { name: 'off' })).toBeUndefined();
    expect(scaleBarBox(0, 0, { name: 'on' })).toBeUndefined();
  });

  it('at least as wide as its label: the shortest line with the largest font ("5000 µm" over 40 px)', () => {
    const min = ScaleLineParams.maxWidth.min!;
    const big = ScaleLineParams.labelSize.max!;
    for (const location of ['bottom-middle', 'bottom-left', 'bottom-right'] as const) {
      const box = scaleBarBox(800, 600, { name: 'on', params: { location, maxWidth: min, labelSize: big } })!;
      // seven characters at the font's size, half of each a bound below the widest glyphs
      expect(box.width).toBeGreaterThanOrEqual(7 * 0.5 * big);
      // its label centred over the line, at the line's longest and shortest
      for (const length of [min, min / 2.5]) {
        const lineLeft =
          location === 'bottom-left' ? 16 : location === 'bottom-right' ? 800 - 16 - length : 400 - length / 2;
        const centre = lineLeft + length / 2;
        // (within the canvas: what is past its edge is cut)
        expect(box.x).toBeLessThanOrEqual(Math.max(0, centre - (7 * 0.5 * big) / 2));
        expect(box.x + box.width).toBeGreaterThanOrEqual(Math.min(800, centre + (7 * 0.5 * big) / 2));
      }
    }
  });

  it('anchored where its location puts it: from a corner inward', () => {
    const box = scaleBarBox(380, 400, { name: 'on', params: { location: 'top-right', maxWidth: 100 } })!;
    // the line's end 16 px in; its label over a short line may reach past it, never past the canvas
    expect(box.x + box.width).toBeGreaterThanOrEqual(380 - 16);
    expect(box.x + box.width).toBeLessThanOrEqual(380);
    expect(box.y).toBeLessThan(16);
  });
});

describe('the stage keeps its bottom row clear of the scale bar', () => {
  let plugin: StructPlugin;
  let m: Awaited<ReturnType<typeof mountViewer>>;
  // the frames run by hand (the stage measures its parts once a frame after a change)
  const frames: (() => void)[] = [];
  const frame = () => {
    while (frames.length) frames.shift()!();
  };
  beforeAll(async () => {
    vi.spyOn(DomHost, 'requestAnimationFrame').mockImplementation((fn) => (frames.push(() => fn(0)), 0));
    plugin = await defaultPlugin();
    await load1cbs(plugin);
    await plugin.attachCanvas(standInCanvasHost([380, 400]).host);
    m = await mountViewer(plugin);
  });
  afterAll(async () => {
    await m.close();
    await plugin.dispose();
    vi.restoreAllMocks();
  });
  const settle = async () => {
    await m.viewer.settle();
    await microtasks();
    frame();
  };

  it('declared on the stage with a view and the scale on; taken back when the device turns it off', async () => {
    const { stage } = m.viewer;
    stage.setSize(380, 400);
    await settle();
    expect(stage.overlayBoxes.value).toEqual([scaleBarBox(380, 400, { name: 'on', params: {} })]);
    const helper = (plugin.models.settings.device.value.cameraHelper ?? {}) as object;
    await plugin.commands.run('settings.set', {
      area: 'device',
      values: { cameraHelper: { ...helper, scale: { name: 'off', params: {} } } },
    });
    await settle();
    expect(stage.overlayBoxes.value).toEqual([]);
    await plugin.commands.run('settings.set', {
      area: 'device',
      values: { cameraHelper: { ...helper, scale: { name: 'on', params: {} } } },
    });
    await settle();
    expect(stage.overlayBoxes.value).toHaveLength(1);
    expect(ScaleBarBoxId).toBe('scale-bar');
  });

  it('compact, the bar’s notice shown: the notice’s box does not meet the scale bar’s', async () => {
    const { stage } = m.viewer;
    const root = m.el.querySelector<HTMLElement>('[data-msui-stage]')!;
    const lift = () => Number.parseFloat(root.style.getPropertyValue('--msui-stage-clear-lift') || '0');
    const rect = (l: number, t: number, r: number, b: number, lifted: boolean) => () =>
      ({
        left: l,
        right: r,
        top: t - (lifted ? lift() : 0),
        bottom: b - (lifted ? lift() : 0),
        width: r - l,
        height: b - t,
      }) as DOMRect;
    root.getBoundingClientRect = rect(0, 0, 380, 400, false);
    stage.setSize(380, 400);
    await plugin.api.selection.set({ target: 'A:10' });
    await settle();
    await plugin.api.selection.clear();
    await settle();
    expect(root.hasAttribute('data-compact')).toBe(true);
    const slot = [...root.querySelectorAll<HTMLElement>('[data-msui-stage-row] > *')].find((s) =>
      s.textContent?.includes('Selection cleared'),
    )!;
    expect(slot).toBeTruthy();
    // as laid out at 380 px: the notice on the bottom row's centre, over the scale bar
    slot.getBoundingClientRect = rect(60, 356, 320, 388, true);
    stage.setSize(380, 401);
    stage.setSize(380, 400);
    frame();
    const [box] = stage.overlayBoxes.value;
    const n = slot.getBoundingClientRect();
    const meets = n.left < box.x + box.width && n.right > box.x && n.top < box.y + box.height && n.bottom > box.y;
    expect(lift()).toBeGreaterThan(0);
    expect(meets).toBe(false);
  });
});
