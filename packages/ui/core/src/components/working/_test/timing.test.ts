/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { createRoot } from '../../../dom/index.js';
import { spinnerShown } from '../timing.js';

beforeEach(() => {
  vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] });
});
afterEach(() => {
  vi.useRealTimers();
});

function setup() {
  const busy = new State(false);
  let dispose!: () => void;
  const shown = createRoot((d) => {
    dispose = d;
    return spinnerShown(busy);
  });
  return { busy, shown, dispose };
}

it('quick work shows no spinner; longer one after 150 ms, then for 400 ms at least', () => {
  const { busy, shown, dispose } = setup();
  busy.set(true);
  vi.advanceTimersByTime(149);
  busy.set(false);
  vi.advanceTimersByTime(1000);
  expect(shown.value).toBe(false);
  busy.set(true);
  vi.advanceTimersByTime(150);
  expect(shown.value).toBe(true);
  busy.set(false);
  vi.advanceTimersByTime(399);
  expect(shown.value).toBe(true);
  vi.advanceTimersByTime(1);
  expect(shown.value).toBe(false);
  // shown long enough already: gone with the work
  busy.set(true);
  vi.advanceTimersByTime(1000);
  busy.set(false);
  expect(shown.value).toBe(false);
  dispose();
});

it('work that begins again while it shows keeps it; none of its timers outlives its scope', () => {
  const { busy, shown, dispose } = setup();
  busy.set(true);
  vi.advanceTimersByTime(200);
  busy.set(false);
  vi.advanceTimersByTime(100);
  busy.set(true);
  vi.advanceTimersByTime(1000);
  expect(shown.value).toBe(true);
  busy.set(false);
  busy.set(true);
  dispose();
  expect(vi.getTimerCount()).toBe(0);
});
