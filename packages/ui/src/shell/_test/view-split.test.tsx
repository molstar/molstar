/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `ViewSplit` (styles §8.4): two parts of a view, a divider the person moves by drag or key, the part below's height told
// to the app once a gesture and shown from what the app keeps.

import { State } from '@molstar/core/reactive';
import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { lostReleases, pointer, stubPointerCapture } from '../../testing/gestures.js';
import { ViewSplit } from '../view-split.js';

beforeAll(() => stubPointerCapture());

const rect = (height: number) => () => ({ height, width: 300, top: 0, left: 0, right: 300, bottom: height }) as DOMRect;

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.replaceChildren();
});

function mount(kept?: number) {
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
  root.getBoundingClientRect = rect(600);
  const divider = root.querySelector<HTMLElement>('[role="separator"]')!;
  divider.getBoundingClientRect = rect(1);
  const lower = divider.nextElementSibling as HTMLElement;
  lower.getBoundingClientRect = () => rect(size.value ?? 300)();
  return { size, told, root, divider, lower, top, bottom };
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
    expect(divider.hasAttribute('aria-valuenow')).toBe(false);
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
});
