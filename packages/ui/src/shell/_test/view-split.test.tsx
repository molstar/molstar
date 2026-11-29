/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `ViewSplit` (styles §8.4): two parts of a view, a divider the person moves by drag or key, the part below's height told
// to the app once a gesture and shown from what the app keeps.

import { State } from '@molstar/core/reactive';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { lostReleases, pointer, stubPointerCapture } from '../../testing/gestures.js';
import { ViewSplit } from '../view-split.js';

beforeAll(() => stubPointerCapture());

/** jsdom has no ResizeObserver: one that a test fires (`resized`), and counts its disconnects. */
const observers = new Set<() => void>();
let disconnected = 0;
beforeEach(() => {
  vi.stubGlobal(
    'ResizeObserver',
    class {
      readonly #fn: () => void;
      constructor(fn: () => void) {
        this.#fn = fn;
        observers.add(fn);
      }
      observe() {}
      disconnect() {
        observers.delete(this.#fn);
        disconnected++;
      }
    },
  );
});
const resized = () => {
  for (const fn of observers) fn();
  flush();
};

const rect = (height: number) => () => ({ height, width: 300, top: 0, left: 0, right: 300, bottom: height }) as DOMRect;

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.replaceChildren();
});

function mount(kept?: number, panel = 600) {
  const size = new State<number | undefined>(kept);
  const told: number[] = [];
  const host = document.createElement('div');
  document.body.append(host);
  const top = document.createElement('p');
  top.textContent = 'steps';
  const bottom = document.createElement('p');
  bottom.textContent = 'log';
  dispose = render(
    () =>
      ViewSplit({
        top,
        bottom,
        size,
        label: 'Resize the log',
        onResize: (px) => {
          told.push(px);
          size.set(px);
        },
      }),
    host,
  );
  flush();
  const root = host.firstElementChild as HTMLElement;
  const box = { panel };
  root.getBoundingClientRect = () => rect(box.panel)();
  const divider = root.querySelector<HTMLElement>('[role="separator"]')!;
  divider.getBoundingClientRect = rect(1);
  const lower = divider.nextElementSibling as HTMLElement;
  lower.getBoundingClientRect = () => rect(Number.parseFloat(lower.style.height) || Math.floor((box.panel - 1) / 2))();
  // laid out: the observer's first call
  resized();
  return { size, told, root, divider, lower, top, bottom, box };
}

describe('ViewSplit', () => {
  it('the parts in order, the divider a focusable separator; unmoved, the part below takes half', () => {
    const { root, divider, lower, top, bottom } = mount();
    expect([...root.children].map((c) => c.contains(top) || c.contains(bottom) || c === divider)).toEqual([
      true,
      true,
      true,
    ]);
    expect(root.firstElementChild!.contains(top)).toBe(true);
    expect(lower.contains(bottom)).toBe(true);
    expect(divider.tabIndex).toBe(0);
    expect(divider.getAttribute('aria-orientation')).toBe('horizontal');
    expect(divider.getAttribute('aria-label')).toBe('Resize the log');
    // the separator's value and bounds from the start: the part below's height, its least and most
    expect(divider.getAttribute('aria-valuenow')).toBe('299');
    expect(divider.getAttribute('aria-valuemin')).toBe('64');
    expect(divider.getAttribute('aria-valuemax')).toBe('535');
    expect(lower.hasAttribute('data-sized')).toBe(false);
  });

  it('shows the kept height and follows it', () => {
    const { size, divider, lower } = mount(240);
    expect(lower.style.height).toBe('240px');
    expect(lower.hasAttribute('data-sized')).toBe(true);
    expect(divider.getAttribute('aria-valuenow')).toBe('240');
    size.set(180);
    flush();
    expect(lower.style.height).toBe('180px');
  });

  it('ArrowUp grows the part below by 16 (Shift: 64), ArrowDown shrinks it; each key told', () => {
    const { divider, told } = mount(200);
    const key = (k: string, shiftKey = false) =>
      divider.dispatchEvent(new KeyboardEvent('keydown', { key: k, shiftKey, bubbles: true, cancelable: true }));
    key('ArrowUp');
    key('ArrowUp', true);
    key('ArrowDown');
    key('ArrowLeft');
    flush();
    expect(told).toEqual([216, 280, 264]);
    expect(divider.getAttribute('aria-valuenow')).toBe('264');
  });

  it('a drag moves it live and tells the height once, at the release, within the parts’ least', () => {
    const { divider, lower, told } = mount(200);
    divider.dispatchEvent(pointer('pointerdown', { x: 10, y: 400 }));
    divider.dispatchEvent(pointer('pointermove', { x: 10, y: 350 }));
    expect(lower.style.height).toBe('250px');
    divider.dispatchEvent(pointer('pointermove', { x: 10, y: 0 }));
    // the part above keeps its least (64 of 599)
    expect(lower.style.height).toBe('535px');
    expect(told).toEqual([]);
    divider.dispatchEvent(pointer('pointerup', { x: 10, y: 0 }));
    expect(told).toEqual([535]);
  });

  it('a cancelled drag goes back to the kept height and tells nothing; lost releases leave nothing behind', () => {
    const { divider, lower, told } = mount(200);
    divider.dispatchEvent(pointer('pointerdown', { x: 10, y: 400 }));
    divider.dispatchEvent(pointer('pointermove', { x: 10, y: 300 }));
    divider.dispatchEvent(pointer('pointercancel', { x: 10, y: 300 }));
    expect(lower.style.height).toBe('200px');
    expect(told).toEqual([]);
    const r = lostReleases({
      target: () => divider,
      from: { x: 10, y: 400 },
      to: { x: 10, y: 380 },
      worked: () => told.length > 0,
    });
    expect(r.grown).toBe(0);
    expect(r.worked).toBe(true);
  });

  it('a kept height taller than the panel is shown clamped (both parts at least 64), again as the panel resizes', () => {
    const { divider, lower, told, box } = mount(700, 400);
    expect(lower.style.height).toBe('335px');
    expect(divider.getAttribute('aria-valuenow')).toBe('335');
    expect(divider.getAttribute('aria-valuemax')).toBe('335');
    // the panel grows: the kept height back; shrinks: clamped again; nothing written
    box.panel = 1000;
    resized();
    expect(lower.style.height).toBe('700px');
    box.panel = 300;
    resized();
    expect(lower.style.height).toBe('235px');
    expect(told).toEqual([]);
  });

  it('Home and End: the part below at its least and its most', () => {
    const { divider, told } = mount(200);
    const key = (k: string) =>
      divider.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));
    key('Home');
    key('End');
    expect(told).toEqual([64, 535]);
    expect(divider.getAttribute('aria-valuenow')).toBe('535');
  });

  it('its resize observer goes with it', () => {
    const before = disconnected;
    mount(200);
    dispose?.();
    dispose = undefined;
    expect(disconnected).toBe(before + 1);
  });
});
