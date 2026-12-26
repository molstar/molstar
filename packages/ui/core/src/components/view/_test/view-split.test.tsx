/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `ViewSplit` (styles §8.4): two parts of a view on one ratio, a divider the person moves by drag or key, the part
// below's share told to the app once a gesture and shown from what the app keeps.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { lostReleases, pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { ViewSplit } from '../view-split.js';

const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/view-split.module.css.ts'), 'utf8');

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

function mount(kept?: number, panel = 601) {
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
        onResize: (share) => {
          told.push(share);
          size.set(share);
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
  const upper = root.firstElementChild as HTMLElement;
  const lower = divider.nextElementSibling as HTMLElement;
  // laid out: the observer's first call
  resized();
  /** The part below's share as drawn (its grow factor over the two). */
  const shown = () => Number(lower.style.flexGrow) / (Number(lower.style.flexGrow) + Number(upper.style.flexGrow));
  return { size, told, root, divider, upper, lower, top, bottom, box, shown };
}

describe('ViewSplit', () => {
  it('alone, the part above has the room; the same elements, and the share, are there after', () => {
    const alone = new State(true);
    const top = document.createElement('p');
    const host = document.body.appendChild(document.createElement('div'));
    dispose = render(
      () =>
        ViewSplit({
          top,
          bottom: document.createElement('p'),
          size: new State<number | undefined>(0.3),
          label: 'Resize',
          onResize: () => {},
          alone,
        }),
      host,
    );
    const root = host.firstElementChild as HTMLElement;
    expect(root.hasAttribute('data-alone')).toBe(true);
    const first = root.firstElementChild as HTMLElement;
    expect(first.style.flexGrow).toBe('1');
    expect(css).toMatch(
      /\.msui-view-view-split-split\[data-alone\] > :not\(\.msui-view-view-split-top\) \{\s*display: none/,
    );
    alone.set(false);
    flush();
    expect(root.hasAttribute('data-alone')).toBe(false);
    expect(top.isConnected).toBe(true);
    expect(first.style.flexGrow).toBe('0.7');
    expect(root.querySelector('[role="separator"]')!.getAttribute('aria-valuenow')).toBe('30');
  });

  it('the parts in order, the divider a focusable separator; unmoved, the part below takes half', () => {
    const { root, divider, lower, top, bottom, shown } = mount();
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
    // the separator's value and bounds from the start: the part below's share in percent, its least and most (64 of 600)
    expect(divider.getAttribute('aria-valuenow')).toBe('50');
    expect(divider.getAttribute('aria-valuemin')).toBe('11');
    expect(divider.getAttribute('aria-valuemax')).toBe('89');
    expect(shown()).toBeCloseTo(0.5);
  });

  it('one ratio of the room: the kept share shown and followed, kept as the panel resizes, whatever a part holds', () => {
    const { size, divider, box, shown, top, told } = mount(0.4);
    expect(shown()).toBeCloseTo(0.4);
    expect(divider.getAttribute('aria-valuenow')).toBe('40');
    size.set(0.3);
    flush();
    expect(shown()).toBeCloseTo(0.3);
    // what a part shows never moves the divider: the shares are grow factors over a zero basis (the CSS's)
    for (let i = 0; i < 50; i++) top.append(document.createElement('p'));
    resized();
    expect(shown()).toBeCloseTo(0.3);
    // the panel twice as tall: the same ratio
    box.panel = 1201;
    resized();
    expect(shown()).toBeCloseTo(0.3);
    expect(told).toEqual([]);
  });

  it('ArrowUp grows the part below by 16 px (Shift: 64), ArrowDown shrinks it; each key told as a share', () => {
    const { divider, told } = mount(0.5);
    const key = (k: string, shiftKey = false) =>
      divider.dispatchEvent(new KeyboardEvent('keydown', { key: k, shiftKey, bubbles: true, cancelable: true }));
    key('ArrowUp');
    key('ArrowUp', true);
    key('ArrowDown');
    key('ArrowLeft');
    flush();
    // of 600, each step from the share kept (to a thousandth): 0.5 + 16/600, + 64/600, - 16/600
    expect(told).toEqual([0.527, 0.634, 0.607]);
    expect(divider.getAttribute('aria-valuenow')).toBe('61');
  });

  it('a drag moves it live and tells the share once, at the release, within the parts’ least', () => {
    const { divider, told, shown } = mount(0.5);
    divider.dispatchEvent(pointer('pointerdown', { x: 10, y: 400 }));
    divider.dispatchEvent(pointer('pointermove', { x: 10, y: 340 }));
    expect(shown()).toBeCloseTo(0.6);
    divider.dispatchEvent(pointer('pointermove', { x: 10, y: 0 }));
    // the part above keeps its least (64 of 600)
    expect(shown()).toBeCloseTo(0.893);
    expect(told).toEqual([]);
    divider.dispatchEvent(pointer('pointerup', { x: 10, y: 0 }));
    expect(told).toEqual([0.893]);
  });

  it('a drag that ends as a cancel stays where it was let go and is kept (never back under the hand); lost releases leave nothing behind', () => {
    const { divider, told, shown } = mount(0.5);
    divider.dispatchEvent(pointer('pointerdown', { x: 10, y: 400 }));
    divider.dispatchEvent(pointer('pointermove', { x: 10, y: 300 }));
    divider.dispatchEvent(pointer('pointercancel', { x: 10, y: 300 }));
    const at = shown();
    expect(at).toBeGreaterThan(0.6);
    expect(told).toEqual([at]);
    // a resize before the app keeps it shows the share let go, not the old one
    resized();
    expect(shown()).toBeCloseTo(at);
    told.length = 0;
    const r = lostReleases({
      target: () => divider,
      from: { x: 10, y: 400 },
      to: { x: 10, y: 380 },
      worked: () => told.length > 0,
    });
    expect(r.grown).toBe(0);
    expect(r.worked).toBe(true);
  });

  it('a share that leaves a part under its least on a short panel is shown clamped, again as the panel resizes', () => {
    const { divider, told, box, shown } = mount(0.95, 401);
    // of 400, the part above keeps 64: at most 0.84
    expect(shown()).toBeCloseTo(0.84);
    expect(divider.getAttribute('aria-valuemax')).toBe('84');
    // the panel grows: the kept share back; shrinks: clamped again; nothing written
    box.panel = 2001;
    resized();
    expect(shown()).toBeCloseTo(0.95);
    box.panel = 301;
    resized();
    expect(shown()).toBeCloseTo(0.787);
    // shorter than two leasts (100 of 128): split evenly, neither part at 0 px
    box.panel = 101;
    resized();
    expect(shown()).toBeCloseTo(0.5);
    expect(divider.getAttribute('aria-valuemin')).toBe('50');
    expect(told).toEqual([]);
  });

  it('Home and End: the part below at its least and its most', () => {
    const { divider, told } = mount(0.5);
    const key = (k: string) =>
      divider.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));
    key('Home');
    key('End');
    expect(told).toEqual([0.107, 0.893]);
    expect(divider.getAttribute('aria-valuenow')).toBe('89');
  });

  it('its resize observer goes with it', () => {
    const before = disconnected;
    mount(0.5);
    dispose?.();
    dispose = undefined;
    expect(disconnected).toBe(before + 1);
  });
});
