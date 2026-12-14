/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `select-below.browser.ts` builds and loads in Chromium (by hand, `test:browser`): selects whose lists open
// under their fields in a low window. `window.selectBelow` opens one, opens its groups and measures it.

import '../../../styles/base.js';
import { render } from '../../../dom/index.js';
import { adoptStyles } from '../../../styles/registry.js';
import { Select, type SelectOption } from '../select.js';

/** With a search on top (20), and grouped, shorter than the search's start. */
const long: SelectOption[] = Array.from({ length: 20 }, (_, i) => [`${i}`, `Option ${i}`] as const);
const grouped: SelectOption[] = [
  ['0', 'Option 0'],
  ...Array.from({ length: 10 }, (_, i) => [`${i + 1}`, `Option ${i + 1}`, i < 5 ? 'First' : 'Second'] as const),
];

const Selects = [
  { id: 'top', top: 40, options: long },
  { id: 'grouped', top: 100, options: grouped },
  { id: 'end', top: 230, options: long },
];

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () =>
    Selects.map((s, i) => (
      <div id={s.id} style={`position: absolute; left: ${20 + i * 260}px; top: ${s.top}px; width: 200px;`}>
        <Select placement="below" options={s.options} value="0" aria-label={s.id} />
      </div>
    )) as never,
  container,
);

const frame = () => new Promise<number>((done) => requestAnimationFrame(done));

const selectBelow = {
  async open(id: string): Promise<void> {
    document.querySelector<HTMLElement>(`#${id} button[aria-haspopup]`)!.click();
    await frame();
    await frame();
    // its entrance (a rise) over: its place, not its way there
    for (const a of document.getAnimations()) a.finish();
  },
  async openGroups(id: string): Promise<void> {
    for (const h of document.querySelectorAll<HTMLElement>(`#${id} [data-group-head]`)) h.click();
    await frame();
    await frame();
  },
  /** The list's side, its gap from the field (negative: it covers it), its height, and whether it scrolls. */
  measure(id: string): { side: string | undefined; gap: number; height: number; scrolls: boolean; onScreen: boolean } {
    const field = document.querySelector(`#${id} button[aria-haspopup]`)!.getBoundingClientRect();
    const layer = document.querySelector<HTMLElement>(`#${id} [popover]`)!;
    const r = layer.getBoundingClientRect();
    return {
      side: layer.dataset.side,
      gap: layer.dataset.side === 'below' ? r.top - field.bottom : field.top - r.bottom,
      height: r.height,
      scrolls: [...layer.querySelectorAll('*')].some((e) => e.scrollHeight > e.clientHeight + 1),
      onScreen: r.top >= 0 && r.bottom <= window.innerHeight,
    };
  },
};

declare global {
  interface Window {
    selectBelow: typeof selectBelow;
  }
}
window.selectBelow = selectBelow;
