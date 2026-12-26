/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `bottom-row.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the story's stage beside a
// docked column at several widths, with and without the middle kept clear. `window.bottomRow` measures what the bottom
// row's parts take.

import '../../styles/base.js';
import { render } from '../../dom/index.js';
import { adoptStyles } from '../../styles/registry.js';
import { BottomRowDemo } from '../_stories/bottom-row.js';

const Widths = [560, 620, 790, 800, 900, 1000, 1440];
const Cases = Widths.flatMap((width) =>
  (['short', 'long'] as const).flatMap((message) =>
    [0, 160].map((reserve) => ({ id: `${message}-${width}${reserve ? '-reserve' : ''}`, width, message, reserve })),
  ),
);

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () =>
    Cases.map((c) => (
      <div id={c.id} style="margin-bottom: 8px;">
        <BottomRowDemo width={c.width} message={c.message} reserve={c.reserve || undefined} />
      </div>
    )) as never,
  container,
);

const frame = () => new Promise<number>((done) => requestAnimationFrame(done));

/** A part's box, px from its stage's corner. */
export interface Box {
  left: number;
  right: number;
  top: number;
  bottom: number;
}

export interface RowMeasure {
  /** The free room: the docked column's right edge to the stage's. */
  docked: number;
  width: number;
  status: Box & { cut: boolean };
  /** Every chip made: its box (none when it is out), what its words are given, its ✕ where a press reaches it. */
  chips: { box: Box | undefined; words: number; pressed: boolean; focusable: number; cut: boolean }[];
  tools: Box;
  /** The hover label's place in the corner (none beside the pointer). */
  label?: Box;
}

const bottomRow = {
  cases: Cases.map((c) => c.id),
  async ready(): Promise<boolean> {
    for (let i = 0; i < 4; i++) await frame();
    for (const a of document.getAnimations()) a.finish();
    return document.querySelectorAll('[data-bottom-row]').length === Cases.length;
  },
  measure(id: string): RowMeasure {
    const root = document.querySelector<HTMLElement>(`#${id} [data-bottom-row]`)!;
    root.scrollIntoView({ block: 'center' });
    const o = root.getBoundingClientRect();
    const box = (el: Element): Box => {
      const r = el.getBoundingClientRect();
      return { left: r.left - o.left, right: r.right - o.left, top: r.top - o.top, bottom: r.bottom - o.top };
    };
    const cut = (words: Element) => words.scrollWidth > words.clientWidth + 1;
    // (a message's one line: what does not fit is below it)
    const cutBelow = (words: Element) => words.scrollHeight > words.clientHeight + 1;
    const status = root.querySelector('[data-kind="error"]')!;
    const chips = [...root.querySelectorAll('[data-demo-chip]')];
    const label = root.querySelector('[data-placement="corner"]');
    return {
      ...(label ? { label: box(label) } : {}),
      docked: root.querySelector('[data-docked]')!.getBoundingClientRect().right - o.left,
      width: o.width,
      status: { ...box(status), cut: cutBelow(status.querySelector('[data-tip-part]')!) },
      chips: chips.map((c) => {
        const words = c.querySelector('[data-tip-part]')!;
        const x = c.querySelector('button:last-child')!;
        const r = x.getBoundingClientRect();
        const shown = (c as HTMLElement).checkVisibility();
        return {
          box: shown ? box(c) : undefined,
          words: words.clientWidth,
          pressed: shown && x.contains(document.elementFromPoint(r.left + r.width / 2, r.top + r.height / 2)),
          focusable: [...c.querySelectorAll('button')].filter((b) => b.checkVisibility()).length,
          cut: cut(words),
        };
      }),
      tools: box(chips[0].parentElement!.parentElement!.nextElementSibling!.lastElementChild!),
    };
  },
};

declare global {
  interface Window {
    bottomRow: typeof bottomRow;
  }
}
window.bottomRow = bottomRow;
