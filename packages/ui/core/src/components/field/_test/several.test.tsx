/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The fields a drag changes, on their own (field §3): their unit, and several values (field §4). Their drags, steps and
// Escape are the form's test (`forms/params/_test/params-drags.test.tsx`).

import { afterEach, describe, expect, it } from 'vitest';
import { type Child, flush, flushFrame, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { pointer } from '../../../testing/gestures.js';
import { ColorPicker } from '../../color/color-picker.js';
import { Swatches } from '../../swatches/swatches.js';
import { Interval } from '../interval.js';
import { NumberField } from '../number-field.js';
import { Slider } from '../slider.js';

afterEach(() => {
  document.body.innerHTML = '';
});

function mount(view: () => Child) {
  const container = document.createElement('div');
  document.body.append(container);
  render(view, container);
  flush();
  return container;
}
const type = (input: HTMLInputElement, text: string) => {
  input.value = text;
  input.dispatchEvent(new Event('input', { bubbles: true }));
  input.dispatchEvent(new Event('change', { bubbles: true }));
};
const slide = (range: HTMLInputElement, v: number) => {
  range.dispatchEvent(pointer('pointerdown', { x: 0, y: 0 }));
  range.value = String(v);
  range.dispatchEvent(new Event('input', { bubbles: true }));
  flushFrame();
  range.dispatchEvent(pointer('pointerup', { x: 0, y: 0 }));
};
const gesture = { begin() {}, commit() {}, cancel() {} };
const units = (el: Element) => [...el.querySelectorAll('span[aria-hidden=true]')].map((e) => e.textContent);

describe('a unit', () => {
  it('is after the number and read with it; without one there is no room for one', () => {
    const el = mount(() => (
      <>
        <Slider value={5} min={0} max={10} unit="Å" aria-label="A" onChange={() => {}} />
        <Slider value={5} min={0} max={10} aria-label="B" onChange={() => {}} />
        <Interval value={[1, 2]} min={0} max={10} unit="Å" ends={['from', 'to']} onChange={() => {}} />
        <Interval value={[1, 2]} ends={['from', 'to']} onChange={() => {}} />
        <NumberField value={5} aria-label="C" onChange={() => {}} />
      </>
    ));
    const fields = [...el.children];
    expect(fields.map(units)).toEqual([['Å'], [], ['Å'], [], []]);
    expect(fields[0].querySelector('[type=range]')!.getAttribute('aria-valuetext')).toBe('5 Å');
    expect(fields[2].querySelector('[type=range]')!.getAttribute('aria-valuetext')).toBe('1 Å');
    expect(fields[4].querySelector('input')!.hasAttribute('aria-describedby')).toBe(false);
  });
});

describe('several values', () => {
  it('a slider shows no number and no place on its track, says so, and its first change is for all, even to the value it holds', () => {
    const several = state(true);
    const set: number[] = [];
    const el = mount(() => (
      <Slider
        value={5}
        several={several}
        gesture={gesture}
        min={0}
        max={10}
        step={1}
        aria-label="Size"
        onChange={(v) => set.push(v)}
      />
    ));
    const range = el.querySelector<HTMLInputElement>('[type=range]')!;
    const number = el.querySelector<HTMLInputElement>('[type=text]')!;
    expect([number.value, number.placeholder, number.getAttribute('aria-description')]).toEqual([
      '',
      '—',
      'Several values',
    ]);
    expect(range.getAttribute('aria-valuetext')).toBe('Several values');
    expect(range.hasAttribute('data-several')).toBe(true);
    type(number, '5');
    expect(set).toEqual([5]);
    slide(range, 5);
    expect(set).toEqual([5, 5]);
    several.set(false);
    flush();
    expect([number.value, number.placeholder, range.hasAttribute('data-several')]).toEqual(['5', '', false]);
    expect(number.hasAttribute('aria-description')).toBe(false);
  });

  it('an interval shows neither end; the first end set is told with the other at its bound', () => {
    const set: [number, number][] = [];
    const el = mount(() => (
      <Interval
        value={[2, 6]}
        several={true}
        gesture={gesture}
        min={0}
        max={10}
        step={1}
        ends={['from', 'to']}
        onChange={(v) => set.push(v)}
      />
    ));
    const [lo] = el.querySelectorAll<HTMLInputElement>('[type=range]');
    expect(el.textContent).toBe('—');
    expect(lo.getAttribute('aria-valuetext')).toBe('Several values');
    slide(lo, 3);
    expect(set).toEqual([[3, 10]]);
  });

  it('a number field: a dash, its first number for all', () => {
    const set: number[] = [];
    const el = mount(() => <NumberField value={5} several={true} aria-label="N" onChange={(v) => set.push(v)} />);
    const input = el.querySelector('input')!;
    expect([input.value, input.placeholder]).toEqual(['', '—']);
    type(input, '5');
    expect(set).toEqual([5]);
  });

  it('a color picker marks no color; swatches ring no tile and the caption says so', () => {
    const picks: number[] = [];
    const el = mount(() => (
      <>
        <ColorPicker value={0xe5484d} several={true} gesture={gesture} onChange={(c) => picks.push(c)} />
        <Swatches
          label="Color"
          several={true}
          options={[
            { value: 'a', label: 'Chain', colors: ['red'] },
            { value: 'b', label: 'Element', colors: ['blue'] },
          ]}
          value="a"
        />
      </>
    ));
    expect(el.querySelectorAll('[role=radio][aria-checked=true]')).toHaveLength(0);
    const text = el.querySelector<HTMLInputElement>('input[aria-label=Color]')!;
    expect([text.value, text.placeholder]).toEqual(['', '—']);
    expect(el.textContent).toContain('Several values');
    // the color the first of them has is still a pick
    el.querySelector<HTMLElement>('[role=radio][aria-label="229, 72, 77"]')!.click();
    expect(picks).toEqual([0xe5484d]);
  });
});

describe('an interval’s knobs', () => {
  it('both at one place: the one on top can move, whichever end of the track it is', () => {
    const value = state<[number, number]>([1, 1]);
    const el = mount(() => <Interval value={value} min={0} max={10} ends={['from', 'to']} onChange={() => {}} />);
    const lo = el.querySelector<HTMLElement>('[type=range]')!;
    expect(lo.style.zIndex).toBe('');
    value.set([10, 10]);
    flush();
    expect(lo.style.zIndex).toBe('1');
  });
});

describe('a color’s text', () => {
  it('Escape gives a half-typed color back, the key the field’s', () => {
    const picks: number[] = [];
    const el = mount(() => <ColorPicker value={0xff0000} onChange={(c) => picks.push(c)} />);
    const text = el.querySelector<HTMLInputElement>('input[aria-label=Color]')!;
    text.focus();
    text.value = '#00f';
    text.dispatchEvent(new Event('input', { bubbles: true }));
    const e = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
    text.dispatchEvent(e);
    expect([text.value, e.defaultPrevented]).toEqual(['255, 0, 0', true]);
    text.blur();
    expect(picks).toEqual([]);
  });
});
