/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `bottom-row.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the story's stage beside a
// docked column at several widths. `window.bottomRow` measures what the bottom row's parts take.

import '../../styles/base.js';
import { render } from '../../dom/index.js';
import { adoptStyles } from '../../styles/registry.js';
import { BottomRowDemo } from '../_stories/bottom-row.js';

const Cases = [
  { id: 'long-800', width: 800, message: 'long' },
  { id: 'long-1440', width: 1440, message: 'long' },
  { id: 'short-800', width: 800, message: 'short' },
  { id: 'short-1440', width: 1440, message: 'short' },
  { id: 'reserve-1440', width: 1440, message: 'long', reserve: 160 },
] as const;

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () =>
    Cases.map((c) => (
      <div id={c.id} style="margin-bottom: 8px;">
        <BottomRowDemo width={c.width} message={c.message} reserve={'reserve' in c ? c.reserve : undefined} />
      </div>
    )) as never,
  container,
);

const frame = () => new Promise<number>((done) => requestAnimationFrame(done));

/** A part's drawn ends, px from its stage's left, and whether its words are cut. */
export interface Part {
  left: number;
  right: number;
  cut: boolean;
}

const bottomRow = {
  async ready(): Promise<boolean> {
    for (let i = 0; i < 4; i++) await frame();
    for (const a of document.getAnimations()) a.finish();
    return document.querySelectorAll('[data-bottom-row]').length === Cases.length;
  },
  measure(id: string): { docked: number; width: number; status: Part; chips: Part[]; tools: Part; slot: Part } {
    const root = document.querySelector<HTMLElement>(`#${id} [data-bottom-row]`)!;
    const x = root.getBoundingClientRect().left;
    const part = (el: Element, words: Element | null = null): Part => {
      const r = el.getBoundingClientRect();
      return { left: r.left - x, right: r.right - x, cut: !!words && words.scrollWidth > words.clientWidth + 1 };
    };
    const status = root.querySelector('[data-kind="error"]')!;
    const chips = [...root.querySelectorAll('[class*="status-line-chip"]')].filter((e) => e.matches('[class$="chip"]'));
    const slot = chips[0].parentElement!.parentElement!;
    return {
      docked: root.querySelector('[data-docked]')!.getBoundingClientRect().right - x,
      width: root.getBoundingClientRect().width,
      status: part(status, status.querySelector('[data-tip-part]')),
      // as drawn: the slot clips what it has no room for
      chips: chips.map((c) => {
        const p = part(c, c.querySelector('[data-tip-part]'));
        const s = part(slot);
        const left = Math.max(p.left, s.left);
        return { ...p, left, right: Math.max(left, Math.min(p.right, s.right)) };
      }),
      tools: part(slot.nextElementSibling!.lastElementChild!),
      slot: part(slot),
    };
  },
};

declare global {
  interface Window {
    bottomRow: typeof bottomRow;
  }
}
window.bottomRow = bottomRow;
