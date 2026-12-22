/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `step-list.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a stepper of 32 steps, the
// 20th current. `window.stepList` measures the focused step's ring, the current step's place in the open list and what
// the stepper's leading icon is.

import '../../../styles/base.js';
import { focusRing, nextFrame } from '../../../_test/focus-ring.js';
import { render } from '../../../dom/index.js';
import { adoptStyles } from '../../../styles/registry.js';
import { StepperRow } from '../playback.js';
import { Stepper } from '../stepper-model.js';

const stepper = new Stepper({
  steps: Array.from({ length: 32 }, (_, i) => ({ title: `Scene ${i + 1}` })),
  index: 19,
});

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () => (
    <div style="width: 320px; padding: 16px;">
      <StepperRow model={stepper} label="Scenes" />
    </div>
  ),
  container,
);

declare global {
  interface Window {
    stepList: typeof stepList;
  }
}

const stepList = {
  frame: nextFrame,
  ring: focusRing,
  /** The steps' list's current row against its scrolling rows: px out of view (0: whole in view). */
  currentInView(): { outOfView: number; scrollTop: number } {
    const row = document.querySelector<HTMLElement>('[data-step-row][aria-current]');
    if (!row) throw new Error('no current step row');
    let v: HTMLElement | null = row.parentElement;
    while (v && getComputedStyle(v).overflowY !== 'auto' && getComputedStyle(v).overflowY !== 'scroll')
      v = v.parentElement;
    if (!v) throw new Error('no scrolling rows');
    const a = row.getBoundingClientRect();
    const b = v.getBoundingClientRect();
    return { outOfView: Math.max(0, b.top - a.top, a.bottom - b.bottom), scrollTop: v.scrollTop };
  },
  /** The stepper's leading icon: what it is to a person (a role, a pointer, a hover fill) and to the page. */
  lead(): { role: string | null; hidden: string | null; cursor: string; tag: string; background: string } {
    const lead = document.querySelector<HTMLElement>('[role="group"] > span[aria-hidden="true"]');
    if (!lead) throw new Error('no leading icon');
    const cs = getComputedStyle(lead);
    return {
      role: lead.getAttribute('role'),
      hidden: lead.getAttribute('aria-hidden'),
      cursor: cs.cursor,
      tag: lead.tagName,
      background: cs.backgroundColor,
    };
  },
  leadBox(): { x: number; y: number } {
    const r = document.querySelector<HTMLElement>('[role="group"] > span[aria-hidden="true"]')!;
    const b = r.getBoundingClientRect();
    return { x: b.left + b.width / 2, y: b.top + b.height / 2 };
  },
  stepsOpen(): boolean {
    return !!document.querySelector('ul');
  },
};
window.stepList = stepList;
