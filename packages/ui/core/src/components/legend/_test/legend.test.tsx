/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { classes } from '../_generated/legend.module.css.js';
import { Legend, type LegendItem, type LegendProps, type LegendRamp } from '../legend.js';
import { applyLegendSheet } from './sheet.js';

// The legend as a key (legend §1): a title that folds it, an entry per item (a mark and its label), a ramp per scale.

afterEach(() => {
  document.body.innerHTML = '';
});

const Items: LegendItem[] = [
  { label: 'Alpha', color: '#e1405f' },
  { label: 'Beta', color: '#f2b53a', glyph: 'dot' },
  { label: 'Gamma', color: '#8a93a3', glyph: 'line' },
  { label: 'Unknown', color: null },
];

const Ramp: LegendRamp = {
  caption: 'Field',
  lo: 'Low',
  hi: 'High',
  stops: [
    { t: 0, color: '#000000' },
    { t: 1, color: '#ffffff' },
  ],
};

function mount(props: LegendProps) {
  const host = document.createElement('div');
  document.body.append(host);
  render(() => <Legend {...props} />, host);
  const legend = host.querySelector<HTMLElement>('[role="group"][aria-label="Legend"]')!;
  const entries = () => [...legend.querySelectorAll<HTMLElement>(`.${classes.item}`)];
  const labels = () => entries().map((e) => e.querySelector(`.${classes.label}`)?.textContent);
  return { host, legend, entries, labels };
}

describe('Legend, a key', () => {
  it('draws its title, an entry per item (its mark by glyph, "no color" quiet) and a ramp with its ends', () => {
    const t = mount({ title: 'Kinds', items: Items, ramps: [Ramp] });
    const title = t.legend.querySelector<HTMLButtonElement>(`button.${classes.title}`)!;
    expect(title.textContent).toBe('Kinds');
    expect(title.getAttribute('aria-expanded')).toBe('true');
    expect(t.labels()).toEqual(['Alpha', 'Beta', 'Gamma', 'Unknown']);
    const marks = t.entries().map((e) => e.querySelector<HTMLElement>(`.${classes.mark}`)!);
    expect(marks.map((m) => [classes.swatch, classes.dot, classes.line].find((c) => m.classList.contains(c)))).toEqual([
      classes.swatch,
      classes.dot,
      classes.line,
      classes.swatch,
    ]);
    expect(marks.map((m) => m.classList.contains(classes.none))).toEqual([false, false, false, true]);
    expect(marks[0].parentElement!.style.getPropertyValue('--msui-legend-color')).toBe('#e1405f');
    const bar = t.legend.querySelector<HTMLElement>(`.${classes.bar}`)!;
    expect(bar.getAttribute('role')).toBe('img');
    expect(bar.getAttribute('aria-label')).toBe('Low to High');
    expect(t.legend.querySelector(`.${classes.caption}`)?.textContent).toBe('Field');
    expect(t.legend.querySelector(`.${classes.ends}`)?.textContent).toBe('LowHigh');
  });

  it('an entry with a count shows it short, muted and tabular at its end, the exact count in its tip', () => {
    const { entries } = mount({
      items: [
        { label: 'Alpha', color: '#e1405f', count: 24512 },
        { label: 'Beta', color: null },
      ],
    });
    const [alpha, beta] = entries();
    const count = alpha.querySelector<HTMLElement>(`.${classes.count}`)!;
    expect(count.textContent).toBe('24.5K');
    expect(count.getAttribute('data-tip')).toBe('24,512');
    expect(alpha.lastElementChild).toBe(count);
    expect(beta.querySelector(`.${classes.count}`)).toBeNull();
    const css = readFileSync(path.resolve(import.meta.dirname, '../legend.module.css'), 'utf8');
    const rule = css.slice(css.indexOf('.count {'), css.indexOf('}', css.indexOf('.count {')));
    expect(rule).toContain('tabular-nums');
    expect(rule).toContain('justify-self: end');
    // an acting entry says its count in its name, between its label and its buttons
    const acting = mount({
      items: [{ label: 'Alpha', color: '#e1405f', count: 1200 }],
      shown: new State(new Set(['Alpha'])),
      toggle: () => {},
    });
    const entry = acting.entries()[0];
    expect(entry.getAttribute('aria-label')).toBe('Alpha, 1,200');
    expect(entry.querySelector(`.${classes.count}`)!.nextElementSibling?.hasAttribute('data-eye')).toBe(true);
  });

  it('entries are the legend’s own children, so a host’s grid lays them out (a form’s two columns)', () => {
    const t = mount({ items: Items });
    expect(t.entries().every((e) => e.parentElement === t.legend)).toBe(true);
    expect(t.legend.querySelectorAll(':scope > div')).toHaveLength(Items.length);
  });

  it('folds to its title and unfolds (its own fold, or the host’s state)', () => {
    const t = mount({ title: 'Kinds', items: Items, ramps: [Ramp] });
    const title = t.legend.querySelector<HTMLButtonElement>(`button.${classes.title}`)!;
    title.click();
    flush();
    expect(title.getAttribute('aria-expanded')).toBe('false');
    expect(t.legend.hasAttribute('data-folded')).toBe(true);
    expect(t.entries()).toHaveLength(0);
    expect(t.legend.querySelector(`.${classes.bar}`)).toBeNull();
    title.click();
    flush();
    expect(t.labels()).toEqual(['Alpha', 'Beta', 'Gamma', 'Unknown']);

    const folded = new State(true);
    const h = mount({ title: 'Kept', items: Items, folded });
    expect(h.entries()).toHaveLength(0);
    folded.set(false);
    flush();
    expect(h.entries()).toHaveLength(4);
  });

  it('follows its items as a state', () => {
    const items = new State<readonly LegendItem[]>(Items.slice(0, 2));
    const t = mount({ items });
    expect(t.labels()).toEqual(['Alpha', 'Beta']);
    items.set(Items.slice(1));
    flush();
    expect(t.labels()).toEqual(['Beta', 'Gamma', 'Unknown']);
  });

  it('an entry with none of the acting props is a plain key: no control, no focus stop, no role', () => {
    const t = mount({ title: 'Kinds', items: Items });
    for (const e of t.entries()) {
      expect(e.querySelector('button, [tabindex]')).toBeNull();
      expect(e.hasAttribute('tabindex')).toBe(false);
      expect(e.hasAttribute('role')).toBe(false);
    }
    // only the title is a control
    expect(t.legend.querySelectorAll('button')).toHaveLength(1);
  });

  it('a plain legend is sized and takes the pointer as its host says: no bounds, no scroller, no Tab stop of its own', () => {
    const remove = applyLegendSheet();
    try {
      // a host as a corner over a canvas: it takes no pointer, its height fixed
      const slot = document.createElement('div');
      slot.style.pointerEvents = 'none';
      slot.style.height = '100px';
      document.body.append(slot);
      render(() => <Legend items={Items} ramps={[Ramp]} />, slot);
      const legend = slot.querySelector<HTMLElement>('[aria-label="Legend"]')!;
      const style = getComputedStyle(legend);
      expect(style.pointerEvents).toBe('none');
      // jsdom's initial values (none set)
      expect(['', 'auto']).toContain(style.getPropertyValue('min-inline-size'));
      expect(['', 'none']).toContain(style.getPropertyValue('max-inline-size'));
      expect(['', 'none']).toContain(style.getPropertyValue('max-block-size'));
      expect(['', 'visible']).toContain(style.getPropertyValue('overflow'));
      expect(style.minWidth).toBe('0px');
      expect(legend.hasAttribute('tabindex')).toBe(false);
      for (const e of legend.querySelectorAll<HTMLElement>(`.${classes.item}`))
        expect(getComputedStyle(e).pointerEvents).toBe('none');
    } finally {
      remove();
    }
  });
});
