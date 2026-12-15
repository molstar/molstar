// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { loadLegendEyes } from '@molstar/seq-viewer/mount-legend';
import { until } from '@molstar/test-harness/wait';
import { DomHost } from '@molstar/ui/dom';
import { afterAll, afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { HoverAndSelect } from '../host-link.stories.js';

// The Host link story's root rendered in a DOM (jsdom) as Storybook renders it: the viewer mounts with a canvas, the
// list of items shows, and the pointer over a row reaches the link (the row's item lit in Seq*'s hover).

let mounted: HTMLElement | undefined;

/** jsdom has no 2D context: one that takes every call and measures text by its length (nothing drawn is checked). */
function stubContext(canvas: HTMLCanvasElement): unknown {
  const target: Record<string | symbol, unknown> = {
    canvas,
    measureText: (t: string) => ({ width: 6 * t.length, actualBoundingBoxAscent: 8, actualBoundingBoxDescent: 2 }),
    getImageData: (_x: number, _y: number, w: number, h: number) => ({
      data: new Uint8ClampedArray(4 * w * h),
      width: w,
      height: h,
    }),
    createImageData: (w: number, h: number) => ({ data: new Uint8ClampedArray(4 * w * h), width: w, height: h }),
    getTransform: () => ({ a: 1, b: 0, c: 0, d: 1, e: 0, f: 0 }),
    createLinearGradient: () => ({ addColorStop() {} }),
    createRadialGradient: () => ({ addColorStop() {} }),
    createPattern: () => ({}),
  };
  return new Proxy(target, {
    get: (t, k) => (k in t ? t[k] : () => {}),
    set: (t, k, v) => {
      t[k] = v;
      return true;
    },
  });
}

const raf = DomHost.requestAnimationFrame;
beforeEach(() => {
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation(function (this: HTMLCanvasElement) {
    return ((this as unknown as { __ctx?: unknown }).__ctx ??= stubContext(this)) as never;
  });
  DomHost.requestAnimationFrame = (fn) => {
    setTimeout(() => fn(performance.now()), 16);
  };
  vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'Date', 'performance'] });
});

afterEach(() => {
  DomHost.requestAnimationFrame = raf;
  mounted?.remove();
  mounted = undefined;
  vi.useRealTimers();
});

// The legend's eyes are a lazy chunk the first mount in a worker starts: the file waits for it, or it lands after the file ends.
afterAll(() => loadLegendEyes());

describe('the host link story in a DOM', () => {
  it('mounts the viewer and the list; a row hovered and clicked crosses the link', async () => {
    const el = (HoverAndSelect.render as () => HTMLElement)();
    document.body.append(el);
    mounted = el;
    expect(el.querySelector('canvas')).not.toBeNull();
    const rows = [...el.querySelectorAll<HTMLElement>('[data-item]')];
    expect(rows.map((r) => r.dataset.item)).toEqual(['item-1', 'item-2', 'item-3', 'item-4']);
    // linked once the view settles: the rows show their marks. The settling waits on real work too (a lazy chunk the
    // first mount in a worker loads), so the wait is in real time, the clock moved as it goes; never a count of turns
    await until(async () => {
      await vi.advanceTimersByTimeAsync(100);
      return rows[0].dataset.lit !== undefined;
    });
    expect(rows[0].dataset.lit).toBe('false');
    rows[2].dispatchEvent(new Event('pointerenter'));
    rows[2].dispatchEvent(new MouseEvent('click'));
    await vi.advanceTimersByTimeAsync(600);
    expect(rows[2].dataset.selected).toBe('true');
    expect(el.querySelector('pre')?.textContent).toContain('← hover Item 3');
    expect(el.querySelector('pre')?.textContent).toContain('← select Item 3');
  });
});
