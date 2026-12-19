/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { createRoot, flush, render } from '../../../dom/index.js';
import { accessibleName } from '../../../testing/axe.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { State } from '@molstar/core/reactive';
import { Durationless, Timeline, type TimelineModel, timelinePosition, timelineValueText } from '../timeline-model.js';
import { TimelineRow } from '../timeline-row.js';

// The timeline row's names, its speed choice, its positions and its empty state (playback §3).

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
  vi.useRealTimers();
});

function mount(content: () => Node) {
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(content, container));
  return container;
}

describe('a lane’s name', () => {
  it('is whole on hover, only while cut (the tooltip layer’s own-text rule)', () => {
    vi.useFakeTimers();
    const container = mount(() => <TimelineRow model={new Durationless()} label="A long simulation name" />);
    disposers.push(
      createRoot((dispose) => {
        const off = installTooltips(container);
        return () => {
          off();
          dispose();
        };
      }),
    );
    const label = container.querySelector<HTMLElement>('[role=group] > span:not([aria-hidden]):not([role])')!;
    expect(label.textContent).toBe('A long simulation name');
    expect(label.hasAttribute('data-tip-overflow')).toBe(true);
    const tip = () => container.querySelector<HTMLElement>('[role="tooltip"]')!;
    const over = () => label.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
    // Fits: no tip.
    over();
    vi.advanceTimersByTime(600);
    expect(tip().hidden).toBe(true);
    label.dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
    // Cut: the whole name.
    Object.defineProperty(label, 'scrollWidth', { value: 300, configurable: true });
    Object.defineProperty(label, 'clientWidth', { value: 168, configurable: true });
    over();
    vi.advanceTimersByTime(600);
    expect(tip().hidden).toBe(false);
    expect(tip().textContent).toBe('A long simulation name');
  });

  it('is marked on a timed and a counted row too', () => {
    const t = new Timeline({ duration: 4 });
    const c = new Timeline({ count: 5 });
    const a = mount(() => <TimelineRow model={t} label="Transition" />);
    const b = mount(() => <TimelineRow model={c} label="Frames" />);
    for (const el of [a, b]) {
      expect(el.querySelector('[role=group] > span[data-tip-overflow]')?.textContent).toMatch(/Transition|Frames/);
    }
    t.dispose();
    c.dispose();
  });
});

describe('the speed choice', () => {
  it('is named by its name and the speed it shows, followed as it changes (WCAG 2.5.3, label in name)', () => {
    const t = new Timeline({ duration: 4, speeds: [1, 2], speed: 2 });
    const container = mount(() => <TimelineRow model={t} />);
    const button = container.querySelector<HTMLButtonElement>('button[aria-haspopup="listbox"]')!;
    const shown = () => button.textContent!.trim();
    expect(shown()).toBe('2×');
    expect(accessibleName(button)).toBe('Speed 2×');
    t.setSpeed(1);
    flush();
    expect(shown()).toBe('1×');
    expect(accessibleName(button)).toBe('Speed 1×');
    t.dispose();
  });

  it('opens its list in the popover layer, never inside the row’s box', async () => {
    const shown: Element[] = [];
    // jsdom has no popover API: a stand-in records what the top layer was given, and goes with the test, pass or fail.
    const proto = HTMLElement.prototype as { showPopover?: unknown };
    const had = 'showPopover' in proto;
    proto.showPopover ??= () => {};
    const spy = vi.spyOn(HTMLElement.prototype, 'showPopover').mockImplementation(function (this: HTMLElement) {
      shown.push(this);
    });
    const t = new Timeline({ duration: 4, speeds: [1, 2] });
    try {
      const container = mount(() => <TimelineRow model={t} />);
      container.querySelector<HTMLButtonElement>('button[aria-label="Speed"]')!.click();
      flush();
      await Promise.resolve();
      const list = container.querySelector<HTMLElement>('[role=listbox]')!;
      const layer = list.closest('[popover]');
      expect(layer?.getAttribute('popover')).toBe('manual');
      expect(shown).toContain(layer);
    } finally {
      spy.mockRestore();
      if (!had) delete proto.showPopover;
    }
    t.dispose();
  });
});

describe('the positions a row shows and says', () => {
  it('are the number with its unit by default', () => {
    const t = new Timeline({ duration: 4 });
    t.seek(1.25);
    const c = new Timeline({ count: 10 });
    const a = mount(() => <TimelineRow model={t} />);
    const b = mount(() => <TimelineRow model={c} />);
    expect(a.querySelector('[role=group]')?.textContent).toContain('1.3 s / 4.0 s');
    expect(b.querySelector('[role=group]')?.textContent).toContain('1 / 10');
    t.dispose();
    c.dispose();
  });

  it('go through the app’s `format`, shown and said, timed and counted', () => {
    const t = new Timeline({ duration: 4 });
    t.seek(2);
    const c = new Timeline({ count: 10 });
    const format = (p: number, unit: string) => (unit === 'seconds' ? `${p * 100} ps` : `#${p}`);
    const a = mount(() => <TimelineRow model={t} format={format} />);
    const b = mount(() => <TimelineRow model={c} format={format} />);
    expect(a.querySelector('[role=group]')?.textContent).toContain('200 ps / 400 ps');
    expect(a.querySelector('input')?.getAttribute('aria-valuetext')).toBe('200 ps of 400 ps');
    expect(b.querySelector('[role=group]')?.textContent).toContain('#1 / #10');
    expect(b.querySelector('input')?.getAttribute('aria-valuetext')).toBe('frame #1 of #10');
    t.dispose();
    c.dispose();
  });
});

describe('a row with no clock', () => {
  it('is one line in the row’s place, with no control that cannot act', () => {
    const c = mount(() => (
      <TimelineRow model={undefined} label="Simulation" actions={() => <button type="button" />} />
    ));
    const row = c.querySelector('[data-row]')!;
    expect(row.getAttribute('aria-label')).toBe('Simulation');
    expect(row.textContent).toBe('Nothing to play');
    // its own defined class (an undefined one would read "undefined")
    expect(row.querySelector('.msui-playback-empty')?.textContent).toBe('Nothing to play');
    expect(row.querySelector('button, input, select, [role=progressbar]')).toBeNull();
  });

  it('says its line through the labels', () => {
    const c = mount(() => <TimelineRow model={undefined} lead={false} labels={{ noClock: 'Keine Wiedergabe' }} />);
    expect(c.querySelector('[data-row]')?.textContent).toBe('Keine Wiedergabe');
    expect(c.querySelector('[data-row]')?.getAttribute('aria-label')).toBe('Timeline');
  });
});

describe('what `format` is given', () => {
  it('is never negative or not a number (a model out of range)', () => {
    const playing = new State(false);
    const time = new State(-2);
    const duration = new State(Number.NaN);
    const model: TimelineModel = { playing, togglePlay: () => {}, time, duration };
    const given: number[] = [];
    const format = (p: number) => (given.push(p), String(p));
    timelinePosition(model, undefined, format);
    timelineValueText(model, undefined, format);
    expect(given.length).toBe(4);
    expect(given.every((p) => p >= 0 && Number.isFinite(p))).toBe(true);
  });
});

describe('a row whose clock comes and goes', () => {
  it('swaps between its controls and its line; a removed focus goes to the row, never the page', async () => {
    const t = new Timeline({ duration: 4 });
    const model = new State<TimelineModel | undefined>(undefined);
    const container = mount(() => <TimelineRow model={model} label="Simulation" />);
    expect(container.querySelector('[data-row]')?.textContent).toBe('Nothing to play');
    model.set(t);
    flush();
    expect(container.querySelector('input[type=range]')).not.toBeNull();
    expect(container.textContent).not.toContain('Nothing to play');
    // The focused play button: a press (a host that unloads the clock as it is pressed) removes it.
    const play = container.querySelector<HTMLButtonElement>('button[aria-label=Play], button[data-tip=Play]')!;
    play.focus();
    expect(document.activeElement).toBe(play);
    model.set(undefined);
    flush();
    await Promise.resolve();
    const row = container.querySelector<HTMLElement>('[data-row]')!;
    expect(row.textContent).toBe('Nothing to play');
    expect(document.activeElement).toBe(row);
    t.dispose();
  });
});

describe('a row as it stands (no marks, lanes or host columns)', () => {
  it('is one group whose parts are its own children, in order: the name, the position, the scrubber, the buttons', () => {
    const c = new Timeline({ count: 10 });
    const el = mount(() => <TimelineRow model={c} label="Frames" />);
    const row = el.querySelector<HTMLElement>('[data-row]')!;
    expect(el.children).toHaveLength(1);
    const parts = [...row.children].map(
      (p) => p.tagName.toLowerCase() + (p.getAttribute('aria-label') ? `:${p.getAttribute('aria-label')}` : ''),
    );
    expect(parts.slice(0, 4)).toEqual(['span', 'span', 'span', 'input:Frame']);
    expect(row.querySelector('input')!.parentElement).toBe(row);
    // the scrubber, then previous, play, next: the Tab order
    const stops = [...row.querySelectorAll<HTMLElement>('input, button')].map((b) => b.getAttribute('aria-label'));
    expect(stops).toEqual(['Frame', 'Previous frame', 'Play', 'Next frame']);
    c.dispose();
  });
});
