/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import * as Stories from '../_stories/legend.stories.js';

// The stories are the contract: Acting draws what its hint says (legend §1, §2), in both themes.

afterEach(() => {
  for (const m of document.querySelectorAll('[role=menu]'))
    m.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
});

const draw = async (name: keyof typeof Stories) => {
  const el = (Stories[name] as { render: () => HTMLElement }).render();
  document.body.append(el);
  await Promise.resolve();
  flush();
  return el;
};

describe('Legend stories', () => {
  it('Acting: the eye, the selection, a menu per entry, a header, the new glyphs, light and dark, a narrow slot', async () => {
    const el = await draw('Acting');
    const legends = [...el.querySelectorAll<HTMLElement>('[aria-label="Legend"]')];
    // a legend and a narrow slot's, in each theme
    expect(legends).toHaveLength(4);
    expect(legends.map((l) => l.closest('[data-msui-theme]')?.getAttribute('data-msui-theme'))).toEqual([
      'light',
      'light',
      'dark',
      'dark',
    ]);
    const first = legends[0];
    const entries = [...first.querySelectorAll<HTMLElement>('[data-legend-entry]')];
    expect(entries.map((e) => e.getAttribute('aria-label'))).toContain('Not stated');
    expect(first.querySelector('[class*="hatched"]')).not.toBeNull();
    expect(first.querySelector('[class*="outline"]')).not.toBeNull();
    expect(first.querySelector('[role="radiogroup"]')).not.toBeNull();
    expect(entries.filter((e) => e.getAttribute('aria-current') === 'true')).toHaveLength(1);
    expect(first.querySelectorAll('button[aria-label^="Visibility of "][aria-pressed="false"]')).toHaveLength(1);
    // the menu key opens the entry's menu, its first row ringed
    entries[0].focus();
    entries[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'F10', shiftKey: true, bubbles: true }));
    const menu = document.querySelector('[role=menu]');
    expect(menu?.textContent).toContain('Show only this');
    menu!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(document.activeElement).toBe(entries[0]);
    expect(await axeViolations(el)).toBe('');
  });

  it('Acting: the question picks the rows: Kind the kinds, State the states, each with its own selection', async () => {
    const el = await draw('Acting');
    const first = el.querySelector<HTMLElement>('[aria-label="Legend"]')!;
    const rows = () =>
      [...first.querySelectorAll<HTMLElement>('[data-legend-entry]')].map((e) => e.getAttribute('aria-label'));
    const current = () => first.querySelector('[data-legend-entry][aria-current="true"]')?.getAttribute('aria-label');
    expect(rows()).toEqual([
      'Lake',
      'Town',
      'Boundary',
      'Not stated',
      'A kind named far longer than the legend is wide',
    ]);
    expect(current()).toBe('Lake');
    const radio = (label: string) =>
      [...first.querySelectorAll<HTMLElement>('[role="radio"]')].find((r) => r.textContent?.trim() === label)!;
    radio('State').click();
    flush();
    expect(rows()).toEqual([
      'Open',
      'Closed',
      'Planned',
      'Not stated',
      'A state named far longer than the legend is wide',
    ]);
    expect(current()).toBe('Open');
    radio('Kind').click();
    flush();
    expect(rows()[0]).toBe('Lake');
  });

  it('a cut label shows whole on hover: the stories install the tooltip layer (legend §2)', async () => {
    for (const name of ['Acting', 'Light'] as const) {
      const el = await draw(name);
      const tips = el.querySelectorAll<HTMLElement>('[role="tooltip"]');
      expect(tips).toHaveLength(1);
      // jsdom lays nothing out: the label's box says it is cut (its text wider than its room)
      const label = el.querySelector<HTMLElement>('[aria-label="Legend"] [data-tip-overflow]')!;
      Object.defineProperty(label, 'scrollWidth', { configurable: true, value: 300 });
      Object.defineProperty(label, 'clientWidth', { configurable: true, value: 120 });
      vi.useFakeTimers();
      try {
        label.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
        vi.advanceTimersByTime(1000);
        expect(tips[0].hidden).toBe(false);
        expect(tips[0].textContent).toBe(label.textContent);
        label.dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
      } finally {
        vi.useRealTimers();
      }
      el.remove();
    }
  });
});
