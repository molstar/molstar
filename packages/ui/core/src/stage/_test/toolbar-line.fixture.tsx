/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `toolbar-line.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the story's line at
// several widths, with a tool on, a selection and the choice in words. `window.toolbarLine` measures its blocks.

import '../../styles/base.js';
import { type DrawnBlock, blocksIn } from '../../_test/blocks.js';
import { render } from '../../dom/index.js';
import { ItemLine, type LineItem } from '../../components/item-line/item-line.js';
import { adoptStyles } from '../../styles/registry.js';
import { LineToolsDemo, type LineToolsProps } from '../_stories/line-tools.js';

const Cases: Record<string, LineToolsProps> = {
  path: { width: 1040 },
  chip: { width: 1040, tool: 'draw' },
  words: { width: 1040, words: true },
  selected: { width: 1040, count: 3, tool: 'draw' },
  narrow: { width: 640, tool: 'draw' },
  icon: { width: 500, tool: 'draw' },
  compact: { width: 400 },
};

adoptStyles(document);
// content of a told width between groups: what it draws has all of it
const box = (id: string) => () => <div data-box={id} style="flex: 1; height: 20px; background: var(--msui-line);" />;
const Grouped: LineItem[] = [
  { id: 'x', width: 60, view: box('x'), group: { id: '1' } },
  { id: 'a', icon: 'plus', label: 'A', run: () => {}, group: { id: '2' } },
  { id: 'y', width: 80, view: box('y'), group: { id: '3' } },
];
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () =>
    [
      <div id="grouped" style="display: flex; width: 400px; height: 36px;">
        <ItemLine items={Grouped} />
      </div>,
      ...Object.entries(Cases).map(([id, c]) => (
        <div id={id}>
          <LineToolsDemo {...c} />
        </div>
      )),
    ] as never,
  container,
);

export interface LineButton {
  readonly name: string;
  readonly left: number;
  readonly top: number;
  readonly width: number;
  readonly height: number;
  /** Its badge's least distance (px) inside the button's edges; none without one. */
  readonly badge: number | undefined;
}

const toolbarLine = {
  cases: Object.keys(Cases),
  async ready(): Promise<void> {
    for (let i = 0; i < 6; i++) await new Promise((done) => requestAnimationFrame(done));
  },
  blocks(id: string): DrawnBlock[] {
    const root = document.querySelector<HTMLElement>(`#${id} [data-line-stage]`)!;
    return blocksIn(root, (el) => el.closest<HTMLElement>('[data-line-block]')?.dataset.lineBlock);
  },
  buttons(id: string): LineButton[] {
    const root = document.querySelector<HTMLElement>(`#${id} [data-msui-item-line]`)!;
    const o = root.getBoundingClientRect();
    return [...root.querySelectorAll('button')]
      .filter((b) => b.getBoundingClientRect().width > 0)
      .map((b) => {
        const r = b.getBoundingClientRect();
        const m = b.querySelector('[data-toolbar-badge] svg')?.getBoundingClientRect();
        return {
          name: b.getAttribute('aria-label') ?? b.textContent ?? '',
          left: r.left - o.left,
          top: r.top - o.top,
          width: r.width,
          height: r.height,
          badge: m && Math.min(m.left - r.left, m.top - r.top, r.right - m.right, r.bottom - m.bottom),
        };
      });
  },
};
export type ToolbarLinePage = typeof toolbarLine;
(window as unknown as { toolbarLine: ToolbarLinePage }).toolbarLine = toolbarLine;
