/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { listen } from '@molstar/core/reactive';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import {
  AbsoluteUnit,
  histogramPath,
  sameStats,
  statsState,
  UnitSwitch,
  type ValueUnit,
  valueAxis,
  valueUnits,
} from '../histogram.js';

afterEach(() => {
  document.body.innerHTML = '';
});

const stats = { min: -2, max: 8, mean: 1, sigma: 2 };

/** A unit of the caller's. */
const Percent: ValueUnit = {
  id: 'percent',
  label: '%',
  title: 'Percent',
  text: (v) => `${v * 100} %`,
  number: (v) => v * 100,
};

describe('the value axis', () => {
  it('maps values to [0, 1] and back, clamped', () => {
    const axis = valueAxis(stats);
    expect(axis.at(-2)).toBe(0);
    expect(axis.at(3)).toBe(0.5);
    expect(axis.at(100)).toBe(1);
    expect(axis.valueAt(0.25)).toBe(0.5);
    expect(axis.valueAt(-1)).toBe(-2);
    expect(axis.clamp(9)).toBe(8);
  });

  it('keeps an empty range from dividing by zero', () => {
    const axis = valueAxis({ min: 1, max: 1, mean: 1, sigma: 0 });
    expect(axis.span).toBe(1);
    expect(axis.at(1)).toBe(0);
  });
});

describe('values in a unit', () => {
  it('writes absolute values to three digits, with a typographic minus', () => {
    expect(AbsoluteUnit.text(0.073421, stats)).toBe('0.0734');
    expect(AbsoluteUnit.text(-1234.5, stats)).toBe('−1230');
    expect(AbsoluteUnit.number(-1234.5, stats)).toBe(-1230);
  });

  it('valueUnits: the values’ own by default, the caller’s first else; an unknown id shows the first', () => {
    const own = valueUnits({});
    expect(own.units).toEqual([AbsoluteUnit]);
    expect(own.unit.value).toBe(AbsoluteUnit);
    expect(valueUnits({ units: [Percent, AbsoluteUnit] }).unit.value).toBe(Percent);
    expect(valueUnits({ units: [Percent], unit: state('other') }).unit.value).toBe(Percent);
  });
});

describe('histogramPath', () => {
  it('draws a step per bin, placed by value on the axis, log counts', () => {
    const axis = valueAxis({ min: 0, max: 4, mean: 2, sigma: 1 });
    // Two bins over [2, 4]: the right half of the axis.
    const d = histogramPath({ min: 2, max: 4, counts: [0, 9] }, axis);
    expect(d).toBe('M0.5000 1L0.5000 1.0000L0.7500 1.0000L0.7500 0.0000L1.0000 0.0000L1.0000 1Z');
    expect(histogramPath(undefined, axis)).toBe('');
    expect(histogramPath({ min: 0, max: 1, counts: [] }, axis)).toBe('');
  });
});

describe('UnitSwitch', () => {
  it('is a radio group of the units, none for one: a click or the arrows pick, one Tab stop', () => {
    const unit = state('percent');
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(() => <UnitSwitch units={[Percent, AbsoluteUnit]} unit={unit} />, container);
    const radios = [...container.querySelectorAll<HTMLButtonElement>('[role="radio"]')];
    expect(radios.map((r) => r.textContent)).toEqual(['%', 'abs']);
    expect(radios.map((r) => r.getAttribute('aria-checked'))).toEqual(['true', 'false']);
    expect(radios.map((r) => r.tabIndex)).toEqual([0, -1]);
    radios[1].click();
    flush();
    expect(unit.value).toBe('absolute');
    expect(radios.map((r) => r.getAttribute('aria-checked'))).toEqual(['false', 'true']);
    radios[1].dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true }));
    flush();
    expect(unit.value).toBe('percent');
    expect(radios.map((r) => r.tabIndex)).toEqual([0, -1]);
    dispose();
    const one = render(() => <UnitSwitch units={[Percent]} unit={unit} />, container);
    expect(container.querySelector('[role="radio"]')).toBeNull();
    one();
  });
});

describe('the statistics a control is drawn for', () => {
  it('sameStats: alike when every number is; a different mean or deviation is not', () => {
    expect(sameStats(stats, { ...stats })).toBe(true);
    expect(sameStats(stats, { ...stats, mean: 1.5 })).toBe(false);
    expect(sameStats(stats, { ...stats, sigma: 3 })).toBe(false);
    expect(sameStats(stats, undefined)).toBe(false);
    expect(sameStats(undefined, undefined)).toBe(true);
  });

  it('statsState keeps the same object for a copy, and moves for other numbers', () => {
    const source = state<typeof stats | undefined>(stats);
    const drawn = statsState(source);
    const first = drawn.value;
    let moves = 0;
    const stop = listen(drawn, () => moves++);
    source.set({ ...stats });
    expect(drawn.value).toBe(first);
    expect(moves).toBe(0);
    source.set({ ...stats, mean: 2 });
    expect(drawn.value).not.toBe(first);
    expect(drawn.value!.mean).toBe(2);
    source.set({ ...stats, mean: 2, sigma: 4 });
    expect(drawn.value!.sigma).toBe(4);
    expect(moves).toBe(2);
    stop();
  });
});
