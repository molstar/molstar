/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import {
  type LineForm,
  type LineItem,
  LinePriority,
  type LineSegment,
  lineFit,
  plainItems,
  ToolbarLineModel,
} from '../toolbar-line-model.js';

// Items yield by priority (stage §3.2): while the line does not fit, the item with the lowest priority that has a next
// form takes it, ties to the later item; the chip never yields.

/** A seeded generator (a linear congruential one): the same lines every run. */
function seeded(seed: number) {
  let s = seed >>> 0;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 2 ** 32;
  };
}

const Ladders: Record<LineSegment, readonly LineForm[]> = {
  tools: ['full', 'menu'],
  activity: ['full', 'narrow'],
  subject: ['full', 'min', 'icon'],
  option: ['full', 'menu'],
  view: ['full', 'icon', 'menu'],
};

/** A line of random items in the line's order, their priorities the defaults or any, their widths decreasing. */
function randomLine(next: () => number): LineItem[] {
  const items: LineItem[] = [];
  const some = (p: number) => next() < p;
  const priority = (seg: keyof typeof LinePriority) => (some(0.5) ? LinePriority[seg] : Math.floor(next() * 50));
  const item = (segment: LineSegment, priority: number): LineItem => {
    const forms = Ladders[segment];
    let w = 40 + Math.floor(next() * 200);
    const widths = forms.map((f) => (f === 'menu' ? 0 : (w = Math.max(24, Math.floor(w * (0.4 + 0.5 * next()))))));
    // a view item without a priority of its own goes to its menu below `viewMenuBelow`
    return { segment, priority, forms, widths, ...(segment === 'view' && some(0.5) ? { byWidth: true } : {}) };
  };
  if (some(0.8)) items.push(item('tools', priority('tools')));
  if (some(0.5)) items.push(item('activity', priority('activity')));
  if (some(0.5)) items.push(item('subject', priority('subject')));
  for (let i = Math.floor(next() * 6); i > 0; i--) items.push(item('option', priority('option')));
  for (let i = Math.floor(next() * 6); i > 0; i--) items.push(item('view', priority('view')));
  return items;
}

const lastStep = (it: LineItem) => it.forms.length - 1;

describe('items yield by priority', () => {
  it('no width at which a higher-priority item has yielded while a lower one still had a next form (seeded)', () => {
    const next = seeded(20261211);
    let checked = 0;
    for (let line = 0; line < 200; line++) {
      const items = randomLine(next);
      const chip = next() < 0.3 ? 120 : 0;
      const viewMenuBelow = next() < 0.5 ? 0 : 400 + Math.floor(next() * 800);
      let before: readonly number[] | undefined;
      for (let free = 1800; free >= 120; free -= 13) {
        const { steps } = lineFit({ free, compact: false, chip, viewMenuBelow, items });
        // sent to its menu by the width, not by the fit: no yield of its own
        const forced = (i: number) => !!items[i].byWidth && free < viewMenuBelow;
        for (let i = 0; i < items.length; i++) {
          if (steps[i] === 0 || forced(i)) continue;
          // i yielded: every item that yields before it (a lower priority, or the same and later) has no next form
          for (let j = 0; j < items.length; j++) {
            const first = items[j].priority < items[i].priority || (items[j].priority === items[i].priority && j > i);
            if (first && !forced(j))
              expect(steps[j], `line ${line} at ${free}: ${j} before ${i}`).toBe(lastStep(items[j]));
          }
        }
        // narrower never takes an item back to a wider form, but where the width sends the view to its menu (the line
        // as built: the room it frees goes back to the others)
        const crossing = before && free < viewMenuBelow && free + 13 >= viewMenuBelow && items.some((x) => x.byWidth);
        if (before && !crossing)
          for (let i = 0; i < items.length; i++) expect(steps[i]).toBeGreaterThanOrEqual(before[i]);
        before = [...steps];
        checked++;
      }
    }
    expect(checked).toBeGreaterThan(10_000);
  });

  it('the defaults: fields first (last first), the view to its icon then its menu, the subject, the tools, the activity', () => {
    const s = 28;
    const items: LineItem[] = [
      { segment: 'tools', priority: LinePriority.tools, forms: ['full', 'menu'], widths: [4 * s, 0] },
      { segment: 'activity', priority: LinePriority.activity, forms: ['full', 'narrow'], widths: [160, 2 * s] },
      { segment: 'subject', priority: LinePriority.subject, forms: ['full', 'min', 'icon'], widths: [300, 120, s] },
      ...plainItems(0, [100, 100], 0),
      { segment: 'view', priority: LinePriority.view, forms: ['full', 'icon', 'menu'], widths: [80, s, 0] },
    ];
    const order: number[][] = [];
    for (let free = 1400; free >= 100; free -= 1) {
      const { steps } = lineFit({ free, compact: false, chip: 0, viewMenuBelow: 0, items });
      if (!order.length || steps.some((x, i) => x !== order[order.length - 1][i])) order.push([...steps]);
    }
    // tools, activity, subject, field, field, view
    expect(order).toEqual([
      [0, 0, 0, 0, 0, 0],
      [0, 0, 0, 0, 1, 0],
      [0, 0, 0, 1, 1, 0],
      [0, 0, 0, 1, 1, 1],
      // the view's menu is wider than its icon: the subject's step comes at the same width
      [0, 0, 1, 1, 1, 2],
      [0, 0, 2, 1, 1, 2],
      [1, 0, 2, 1, 1, 2],
      [1, 1, 2, 1, 1, 2],
    ]);
  });

  it('an app’s priority keeps its item longest: a field at 50 outlasts the tools', () => {
    const items: LineItem[] = [...plainItems(4, [100, 100], 2)];
    items[2] = { ...items[2], priority: 50 };
    const at = (free: number) => lineFit({ free, compact: false, chip: 0, viewMenuBelow: 0, items });
    expect(at(330)).toMatchObject({ fit: 'one-menu', shown: 1, steps: [1, 1, 0, 2, 2] });
  });

  it('the line ties go to the later item: of two fields at one priority, the second yields first', () => {
    const items = plainItems(0, [100, 100], 0);
    expect(lineFit({ free: 200, compact: false, chip: 0, viewMenuBelow: 0, items }).steps).toEqual([0, 1]);
  });

  it('compact keeps nothing without kept items: one menu', () => {
    const items = plainItems(4, [100], 2);
    expect(lineFit({ free: 1200, compact: true, chip: 0, viewMenuBelow: 0, items })).toMatchObject({
      fit: 'one-menu',
      shown: 0,
      steps: [1, 1, 2, 2],
    });
  });
});

describe('viewMenuBelow', () => {
  it('sends only the view items without a priority of their own to the View menu; the fit places the others', () => {
    const [own, plain] = [
      { segment: 'view', priority: 20, forms: ['full', 'icon', 'menu'], widths: [28, 28, 0] },
      { segment: 'view', priority: 20, forms: ['full', 'icon', 'menu'], widths: [28, 28, 0], byWidth: true },
    ] as LineItem[];
    const at = (items: LineItem[]) => lineFit({ free: 600, compact: false, chip: 0, viewMenuBelow: 800, items });
    expect(at([own]).steps).toEqual([0]);
    expect(at([own]).fit).toBe('full');
    expect(at([plain]).steps).toEqual([2]);
    expect(at([plain]).fit).toBe('view-menu');
    expect(at([own, plain]).steps).toEqual([0, 2]);
  });
});

describe('the model', () => {
  it('a resize within a fit shows nothing new; a fit that changes is a new value', () => {
    const model = new ToolbarLineModel({ compact: new State(false) });
    model.setItems(plainItems(4, [92, 100, 116, 104, 92], 3));
    model.setFree(1100);
    const layout = model.layout.value;
    for (let w = 1100; w < 1200; w++) model.setFree(w);
    expect(model.layout.value).toBe(layout);
    model.setFree(700);
    expect(model.layout.value).not.toBe(layout);
    expect(model.layout.value.fit).toBe('view-menu');
    expect(layout.fit).toBe('full');
    model.dispose();
  });
});
