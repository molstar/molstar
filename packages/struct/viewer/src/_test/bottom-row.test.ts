// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bottom row stays down (viewer › Stage, The scale bar; ui stage §2, The bottom row stays down): with the axes and
// the scale on at a compact stage, the selection bar and the notice of its clearing show and go, and the corner's
// toolbar keeps its place; the engine draws the axes above what lies over them instead, and never its own scale: the
// row has the page's. jsdom lays nothing out: the notice's box is given as laid out over the axes, the frames run by
// hand (where a measure once a frame would run).

import type { StructPlugin } from '@molstar/struct-plugin';
import { formatLength, niceValue, worldPerPixel } from '@molstar/graphics/canvas3d/helper/scale-line';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { DomHost } from '@molstar/ui/dom';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

/** jsdom has no ResizeObserver: one that is told a size by hand. */
function stubSizes() {
  const seen = new Map<Element, Set<ResizeObserverCallback>>();
  class Stub {
    constructor(private readonly fn: ResizeObserverCallback) {}
    observe(el: Element) {
      if (!seen.has(el)) seen.set(el, new Set());
      seen.get(el)!.add(this.fn);
    }
    unobserve(el: Element) {
      seen.get(el)?.delete(this.fn);
    }
    disconnect() {
      for (const fns of seen.values()) fns.delete(this.fn);
    }
  }
  vi.stubGlobal('ResizeObserver', Stub);
  return {
    resize(el: Element, size: { width: number; height: number }) {
      const entry = { target: el, contentRect: size } as unknown as ResizeObserverEntry;
      for (const fn of [...(seen.get(el) ?? [])]) fn([entry], {} as ResizeObserver);
    },
  };
}

describe('the bottom row stays down over the axes', () => {
  let plugin: StructPlugin;
  let m: Awaited<ReturnType<typeof mountViewer>>;
  const sizes = stubSizes();
  const frames: (() => void)[] = [];
  const frame = () => {
    while (frames.length) frames.shift()!();
  };
  let drawn: () => any;
  const canvas = standInCanvasHost([380, 400]);
  beforeAll(async () => {
    vi.spyOn(DomHost, 'requestAnimationFrame').mockImplementation((fn) => (frames.push(() => fn(0)), 0));
    plugin = await defaultPlugin();
    await load1cbs(plugin);
    // what the canvas draws: under the plugin's own props, which never say a raise
    const own = Object.getOwnPropertyDescriptor(canvas.canvas3d, 'props')!.get!;
    drawn = () => own.call(canvas.canvas3d).camera.helper;
    await plugin.attachCanvas(canvas.host);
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

  it('compact, the scale bar on: the selection bar and its notice come and go, the corner’s toolbar stays', async () => {
    const { stage } = m.viewer;
    const root = m.el.querySelector<HTMLElement>('[data-msui-stage]')!;
    const scale = (plugin.models.settings.device.value.cameraHelper as { scale?: { name: string } } | undefined)?.scale;
    expect(scale?.name).toBe('on');
    root.getBoundingClientRect = () =>
      ({ left: 0, top: 0, right: 380, bottom: 400, width: 380, height: 400 }) as DOMRect;
    stage.setSize(380, 400);
    await settle();
    expect(root.hasAttribute('data-compact')).toBe(true);
    const tools = root.querySelector<HTMLElement>('.msui-stage-corner > .msui-stage-tools')!;
    expect(tools).toBeTruthy();
    const stays = (when: string) => {
      expect(root.style.cssText, when).not.toMatch(/lift/);
      expect(tools.isConnected && tools.parentElement?.classList.contains('msui-stage-corner'), when).toBe(true);
    };
    stays('before');
    await plugin.api.selection.set({ target: 'A:10' });
    await settle();
    stays('the selection bar shown');
    await plugin.api.selection.clear();
    await settle();
    const slot = [...root.querySelectorAll<HTMLElement>('[data-msui-stage-row] > *')].find((s) =>
      s.textContent?.includes('Selection cleared'),
    )!;
    expect(slot).toBeTruthy();
    // as laid out at 380 px: the notice at the bottom row's centre, over the axes' 60 px at the left
    slot.getBoundingClientRect = () =>
      ({ left: 40, top: 356, right: 340, bottom: 388, width: 300, height: 32 }) as DOMRect;
    stage.setSize(380, 401);
    stage.setSize(380, 400);
    await settle();
    stays('the notice shown over the axes');
    // the axes are drawn above the notice, which lies over their corner; the status stands beside them
    const rest = (plugin.models.settings.device.value.cameraHelper as any).axes.params.locationOffsetY;
    const up = () => {
      const helper = drawn();
      return [helper.axes.params.locationOffsetY - rest, helper.scale.name];
    };
    expect(up()).toEqual([0, 'off']);
    sizes.resize(root, { width: 380, height: 400 });
    await plugin.settle();
    expect(up()).toEqual([44, 'off']);
    expect(root.style.getPropertyValue('--msui-stage-drawn-left')).toBe('60px');
    slot.remove();
    sizes.resize(root, { width: 380, height: 400 });
    await plugin.settle();
    expect(up()).toEqual([0, 'off']);
  });

  it('the scale in the row says the camera’s, the device’s setting on and as it asks', async () => {
    const scale = () => m.el.querySelector<HTMLElement>('[data-msui-stage] [role="img"][aria-label^="Scale"]');
    const { canvas3d } = canvas;
    const drew = () => {
      (canvas3d.didDraw as unknown as { next(v: number): void }).next(1);
      return microtasks();
    };
    // what the canvas's own line would say
    await drew();
    const px = plugin.models.camera.perPixel().value!;
    expect(px).toBeCloseTo(worldPerPixel(canvas3d.camera, 1), 9);
    const value = niceValue(120 * px);
    expect(scale()!.textContent).toBe(formatLength(value));
    const line = scale()!.lastElementChild as HTMLElement;
    expect(line.style.inlineSize).toBe(`${Math.round(value / px)}px`);
    const helper = plugin.models.settings.device.value.cameraHelper as any;
    const set = (next: unknown) =>
      plugin.commands.run('settings.set', {
        area: 'device',
        values: { cameraHelper: { ...helper, scale: next } },
      } as never);
    await set({ name: 'on', params: { ...helper.scale.params, unit: 'nanometer' } });
    await settle();
    expect(scale()!.textContent).toBe(formatLength(value, 'nanometer'));
    await set({ name: 'off', params: {} });
    await settle();
    expect(scale()).toBeNull();
    await set(helper.scale);
    await settle();
    expect(scale()!.textContent).toBe(formatLength(value));
  });
});
