/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `row-columns.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the story's section (a
// params form's generated rows, an app's own `Row`s beside them) at several widths. `window.rowColumns` measures where
// each row's label, value and note are.

import '../../../styles/base.js';
import { render } from '../../../dom/index.js';
import { adoptStyles } from '../../../styles/registry.js';
import { RowsTogether } from '../_stories/rows-together.js';

const Widths = [360, 290, 200];

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () =>
    Widths.map((w) => (
      <div id={`w${w}`} style={`width: ${w}px; margin-bottom: 16px;`}>
        <RowsTogether />
      </div>
    )) as never,
  container,
);

const frame = () => new Promise<number>((done) => requestAnimationFrame(done));

/** The middle of the first line of an element's text (an input's: its own middle), px from the page's top. */
function firstLine(el: HTMLElement): number {
  const input = el.querySelector<HTMLElement>('input:not([type="range"]), [role="switch"]');
  if (input) {
    const r = input.getBoundingClientRect();
    return (r.top + r.bottom) / 2;
  }
  const text = document.createTreeWalker(el, NodeFilter.SHOW_TEXT).nextNode()!;
  const range = document.createRange();
  range.selectNodeContents(text);
  const r = range.getClientRects()[0];
  return (r.top + r.bottom) / 2;
}

export interface RowBoxes {
  name: string;
  /** Left edges, from the section's. */
  label: number;
  value: number;
  /** The value under its label. */
  stacked: boolean;
  /** How far the value's first line is from the label's. */
  off: number;
  /** The line under the row: its left edge from the value's, and its top from the value's bottom. */
  note?: { x: number; y: number };
}

const rowColumns = {
  async ready(): Promise<boolean> {
    for (let i = 0; i < 3; i++) await frame();
    return document.querySelectorAll('[data-field]').length > 0;
  },
  measure(w: number): RowBoxes[] {
    const root = document.getElementById(`w${w}`)!;
    const left = root.getBoundingClientRect().left;
    return [...root.querySelectorAll<HTMLElement>('[data-field]')].map((row) => {
      // an own row's note is its third child, a generated row's a line after it
      const [label, control] = row.children as unknown as HTMLElement[];
      const text = label.firstElementChild!.getBoundingClientRect();
      const value = control.getBoundingClientRect();
      const under = row.nextElementSibling?.matches('[id$="-error"], [id*="-disabled"]')
        ? row.nextElementSibling
        : undefined;
      const note = (row.children[2] ?? under)?.getBoundingClientRect();
      return {
        name: label.textContent!,
        label: text.left - left,
        value: value.left - left,
        stacked: value.top >= text.bottom,
        off: control.querySelector('textarea') ? 0 : firstLine(control) - firstLine(label),
        ...(note ? { note: { x: note.left - value.left, y: note.top - value.bottom } } : {}),
      };
    });
  },
};

declare global {
  interface Window {
    rowColumns: typeof rowColumns;
  }
}
window.rowColumns = rowColumns;
