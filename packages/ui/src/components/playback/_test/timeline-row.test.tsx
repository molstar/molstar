/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { createRoot, flush, render } from '../../../dom/index.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { Durationless, Timeline } from '../timeline-model.js';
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
  it('opens its list in the popover layer, never inside the row’s box', async () => {
    const shown: Element[] = [];
    // jsdom has no popover API: a stand-in records what the top layer was given.
    HTMLElement.prototype.showPopover = function (this: HTMLElement) {
      shown.push(this);
    };
    const t = new Timeline({ duration: 4, speeds: [1, 2] });
    const container = mount(() => <TimelineRow model={t} />);
    container.querySelector<HTMLButtonElement>('button[aria-label="Speed"]')!.click();
    flush();
    await Promise.resolve();
    const list = container.querySelector<HTMLElement>('[role=listbox]')!;
    const layer = list.closest('[popover]');
    expect(layer?.getAttribute('popover')).toBe('manual');
    expect(shown).toContain(layer);
    delete (HTMLElement.prototype as { showPopover?: unknown }).showPopover;
    t.dispose();
  });
});
