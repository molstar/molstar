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
import { render } from '../../../dom/index.js';
import { classes } from '../_generated/legend.module.css.js';
import { Legend, type LegendItem } from '../legend.js';
import { applyLegendSheet } from './sheet.js';

// The legend's marks and size (legend §2): the outline and hatched glyphs; a width between its two tokens, its height
// bounded by its slot and scrolling past it; a cut label whole on hover. Read as computed styles from the legend's sheet
// (`applyLegendSheet`); jsdom lays out nothing, so a box's laid-out width, a scroll past a slot's height, the hit test
// of the pointer and the tip shown on a cut label are the story's to show (Acting's narrow slot), not this file's.

afterEach(() => {
  document.body.innerHTML = '';
});

describe('Legend, its marks and size', () => {
  it('draws the outline and hatched glyphs, each its own mark in the label column', () => {
    const items: LegendItem[] = [
      { label: 'Bounded', color: '#2c7bb6', glyph: 'outline' },
      { label: 'Not stated', color: null, glyph: 'hatched' },
    ];
    const host = document.createElement('div');
    document.body.append(host);
    render(() => <Legend items={items} />, host);
    const marks = [...host.querySelectorAll<HTMLElement>(`.${classes.mark}`)];
    expect(marks[0].classList.contains(classes.outline)).toBe(true);
    expect(marks[0].parentElement!.style.getPropertyValue('--msui-legend-color')).toBe('#2c7bb6');
    expect(marks[1].classList.contains(classes.hatched)).toBe(true);
    // computed from the legend's sheet: the outline a 12 px ring, not a fill; the hatched square edged in its ink
    const remove = applyLegendSheet();
    try {
      const outline = getComputedStyle(marks[0]);
      expect([outline.width, outline.height]).toEqual(['12px', '12px']);
      expect(outline.boxShadow).toMatch(/^inset 0 0 0 2px var\(--msui-legend-color/);
      expect(outline.backgroundImage).toBe('none');
      const hatched = getComputedStyle(marks[1]);
      expect([hatched.width, hatched.height]).toEqual(['12px', '12px']);
      expect(hatched.boxShadow).toBe('inset 0 0 0 1px var(--msui-legend-ink)');
      // jsdom drops a gradient holding a var() (and a color-mix): the pattern, and that it wins over "no color" (its
      // rule after it), are read from the source
      const css = readFileSync(path.join(import.meta.dirname, '../legend.module.css'), 'utf8');
      expect(css.slice(css.indexOf('\n.hatched {'))).toMatch(/background: repeating-linear-gradient\(/);
      expect(css.indexOf('\n.hatched {')).toBeGreaterThan(css.indexOf('\n.none {'));
    } finally {
      remove();
    }
  });

  it('an acting legend: its width between its two tokens, its height bounded by its slot, scrolling past it; its controls take the pointer', () => {
    const remove = applyLegendSheet();
    try {
      // a host as a corner over a canvas: it takes no pointer, its height fixed
      const slot = document.createElement('div');
      slot.style.pointerEvents = 'none';
      slot.style.height = '100px';
      document.body.append(slot);
      render(
        () => (
          <Legend
            title="Kinds"
            header={<span>Colored by kind</span>}
            items={[{ id: 'a', label: 'Alpha', color: '#000' }]}
            selected={new State<string | undefined>(undefined)}
            select={() => {}}
          />
        ),
        slot,
      );
      const legend = slot.querySelector<HTMLElement>('[aria-label="Legend"]')!;
      const style = getComputedStyle(legend);
      expect(style.getPropertyValue('min-inline-size')).toBe('var(--msui-legend-min, 180px)');
      expect(style.getPropertyValue('max-inline-size')).toBe('var(--msui-legend-max, 240px)');
      expect(style.getPropertyValue('max-block-size')).toBe('var(--msui-legend-max-height, 100%)');
      // past it, it scrolls by the one bar, in a gutter of its own
      expect(legend.firstElementChild!.hasAttribute('data-gutter')).toBe(true);
      // the box is the host's; its entries, header and title take the pointer
      expect(style.pointerEvents).toBe('none');
      expect(getComputedStyle(legend.querySelector('[data-legend-entry]')!).pointerEvents).toBe('auto');
      expect(getComputedStyle(legend.querySelector(`.${classes.header}`)!).pointerEvents).toBe('auto');
      expect(getComputedStyle(legend.querySelector(`.${classes.title}`)!).pointerEvents).toBe('auto');
      // a scroller with its entries one Tab stop: no stop of its own
      expect(legend.hasAttribute('tabindex')).toBe(false);
    } finally {
      remove();
    }
  });

  it('an entry’s label, cut, shows its whole text on hover (plain, and the selecting button)', () => {
    const items: LegendItem[] = [{ id: 'x', label: 'A label far longer than the legend is wide', color: '#000' }];
    const host = document.createElement('div');
    document.body.append(host);
    render(
      () => (
        <>
          <Legend items={items} />
          <Legend items={items} selected={new State<string | undefined>(undefined)} select={() => {}} />
        </>
      ),
      host,
    );
    const labels = [...host.querySelectorAll<HTMLElement>(`.${classes.label}`)];
    expect(labels.map((l) => l.tagName)).toEqual(['SPAN', 'BUTTON']);
    for (const l of labels) {
      expect(l.getAttribute('data-tip-overflow')).toBe('');
      // the tip is the element's own text: no title of its own
      expect(l.hasAttribute('data-tip')).toBe(false);
    }
  });
});
