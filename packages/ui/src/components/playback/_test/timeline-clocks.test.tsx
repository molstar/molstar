/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { Durationless, type PositionFormat, Timeline, type TimelineMark } from '../timeline-model.js';
import { TimelineRow } from '../timeline-row.js';

// A timed row for several clocks (playback §3, timeline rows): marks on the track, the format a state.

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

function mount(content: () => Node) {
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(content, container));
  return container;
}

const key = (el: Element, k: string) =>
  el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));

const Marks: readonly TimelineMark[] = [
  { at: 0.5, label: 'Bound' },
  { at: 2, label: 'Opened', glyph: 'dot' },
  { at: 3.5, label: 'Released', glyph: 'diamond' },
  { at: 9, label: 'Past the end' },
];

describe('marks', () => {
  it('are buttons over the track after the scrubber, in range only, named by their words and place, tipped by their words', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} marks={Marks} />);
    const group = el.querySelector<HTMLElement>('[role=group][aria-label=Marks]')!;
    expect(group).not.toBeNull();
    // after the scrubber, in its track
    expect(group.previousElementSibling?.tagName).toBe('INPUT');
    const buttons = [...group.querySelectorAll<HTMLButtonElement>('button')];
    expect(buttons.map((b) => b.getAttribute('aria-label'))).toEqual([
      'Bound, 0.5 s',
      'Opened, 2.0 s',
      'Released, 3.5 s',
    ]);
    expect(buttons.map((b) => b.dataset.tip)).toEqual(['Bound', 'Opened', 'Released']);
    expect(buttons.map((b) => b.dataset.glyph)).toEqual(['tick', 'dot', 'diamond']);
    expect(buttons.map((b) => b.style.getPropertyValue('--msui-at'))).toEqual(['0.125', '0.5', '0.875']);
    t.dispose();
  });

  it('seek to their time when pressed', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} marks={Marks} />);
    el.querySelectorAll<HTMLButtonElement>('[aria-label=Marks] button')[1].click();
    expect(t.time!.value).toBe(2);
    t.dispose();
  });

  it('on a counted row: a frame, said as people count', () => {
    const c = new Timeline({ count: 10 });
    const el = mount(() => <TimelineRow model={c} marks={[{ at: 3, label: 'Contact' }]} />);
    const b = el.querySelector<HTMLButtonElement>('[aria-label=Marks] button')!;
    expect(b.getAttribute('aria-label')).toBe('Contact, 4');
    expect(b.style.getPropertyValue('--msui-at')).toBe(String(3 / 9));
    b.click();
    expect(c.index!.value).toBe(3);
    c.dispose();
  });

  it('are one Tab stop after the scrubber, the arrows between them stopping at the ends, Home and End', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} marks={Marks} />);
    const buttons = [...el.querySelectorAll<HTMLButtonElement>('[aria-label=Marks] button')];
    expect(buttons.map((b) => b.tabIndex)).toEqual([0, -1, -1]);
    buttons[0].focus();
    key(buttons[0], 'ArrowRight');
    expect(document.activeElement).toBe(buttons[1]);
    key(buttons[1], 'End');
    expect(document.activeElement).toBe(buttons[2]);
    key(buttons[2], 'ArrowRight');
    expect(document.activeElement).toBe(buttons[2]);
    key(buttons[2], 'Home');
    expect(document.activeElement).toBe(buttons[0]);
    expect(buttons.map((b) => b.tabIndex)).toEqual([0, -1, -1]);
    // a press by the keyboard seeks as a click does (a button)
    key(buttons[0], 'ArrowRight');
    (document.activeElement as HTMLButtonElement).click();
    expect(t.time!.value).toBe(2);
    t.dispose();
  });

  it('follow their state; a focused mark removed gives the focus to the one in its place, the last to the scrubber', async () => {
    const t = new Timeline({ duration: 4 });
    const marks = new State<readonly TimelineMark[]>(Marks.slice(0, 3));
    const el = mount(() => <TimelineRow model={t} marks={marks} />);
    const group = el.querySelector<HTMLElement>('[aria-label=Marks]')!;
    const buttons = () => [...group.querySelectorAll<HTMLButtonElement>('button')];
    buttons()[1].focus();
    marks.set([Marks[0], Marks[2]]);
    flush();
    await Promise.resolve();
    expect(buttons().map((b) => b.dataset.tip)).toEqual(['Bound', 'Released']);
    expect(document.activeElement).toBe(buttons()[1]);
    marks.set([]);
    flush();
    await Promise.resolve();
    expect(buttons()).toHaveLength(0);
    expect(document.activeElement).toBe(el.querySelector('input[type=range]'));
    t.dispose();
  });
});

describe('the format as a state', () => {
  const seconds: PositionFormat = (p, unit) => (unit === 'seconds' ? `${p.toFixed(1)} s` : `#${p}`);
  const steps: PositionFormat = (p, unit) => (unit === 'seconds' ? `step ${Math.round(p * 10)}` : `f${p}`);

  it('is followed by the readout, the scrubber’s value text and the marks’ names', () => {
    const t = new Timeline({ duration: 4 });
    t.seek(2);
    const format = new State<PositionFormat>(seconds);
    const el = mount(() => <TimelineRow model={t} format={format} marks={[{ at: 1, label: 'Bound' }]} />);
    const row = el.querySelector('[data-row]')!;
    const input = el.querySelector('input')!;
    const mark = el.querySelector('[aria-label=Marks] button')!;
    expect(row.textContent).toContain('2.0 s / 4.0 s');
    expect(input.getAttribute('aria-valuetext')).toBe('2.0 s of 4.0 s');
    expect(mark.getAttribute('aria-label')).toBe('Bound, 1.0 s');
    format.set(steps);
    flush();
    expect(row.textContent).toContain('step 20 / step 40');
    expect(input.getAttribute('aria-valuetext')).toBe('step 20 of step 40');
    expect(mark.getAttribute('aria-label')).toBe('Bound, step 10');
    t.dispose();
  });

  it('on a counted and a durationless row too', () => {
    const c = new Timeline({ count: 10 });
    const d = new Durationless();
    const format = new State<PositionFormat>(seconds);
    const a = mount(() => <TimelineRow model={c} format={format} />);
    const b = mount(() => <TimelineRow model={d} format={format} />);
    expect(a.querySelector('[data-row]')!.textContent).toContain('#1 / #10');
    format.set(steps);
    flush();
    expect(a.querySelector('[data-row]')!.textContent).toContain('f1 / f10');
    // a durationless row's time is no position (its labels write it), but it follows the state without a fault
    expect(b.querySelector('[role=progressbar]')).not.toBeNull();
    c.dispose();
    d.dispose();
  });
});
