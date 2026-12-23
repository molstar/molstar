/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `floating.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a button in four UI roots (as
// it is, at a page zoom of 2, scaled to half, in a shadow root) and what floats from it: a menu with a flyout, a
// popover, a tip. `window.floats` places the button, opens one, moves, scrolls or removes the button, and measures.

import '../../../styles/base.js';
import type { State } from '@molstar/core/reactive';
import { render, Show } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { adoptStyles } from '../../../styles/registry.js';
import { type MenuItem, openMenu } from '../../context-menu/context-menu.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { Popover } from '../popover.js';

type Where = 'plain' | 'zoom' | 'scaled' | 'shadow';
type Kind = 'menu' | 'popover' | 'tip';

adoptStyles(document);
const holders: Record<Where, { style: string; k: number }> = {
  plain: { style: '', k: 1 },
  zoom: { style: 'zoom: 2;', k: 2 },
  scaled: { style: 'transform: scale(0.5); transform-origin: 0 0;', k: 0.5 },
  shadow: { style: '', k: 1 },
};
interface Part {
  readonly root: HTMLElement;
  readonly button: HTMLButtonElement;
  readonly scroller: HTMLElement;
  readonly popover: State<boolean>;
}
const parts = {} as Record<Where, Part>;
for (const [name, { style }] of Object.entries(holders) as [Where, { style: string }][]) {
  const holder = document.createElement('div');
  holder.setAttribute('style', `position: absolute; inset: 0 auto auto 0; width: 600px; height: 300px; ${style}`);
  document.body.append(holder);
  let into: HTMLElement | ShadowRoot = holder;
  if (name === 'shadow') {
    into = holder.attachShadow({ mode: 'open' });
    adoptStyles(into);
  }
  const root = document.createElement('div');
  root.className = 'msui-root';
  root.style.cssText = 'width: 600px; height: 300px;';
  into.append(root);
  const popover = state(false);
  let button!: HTMLButtonElement;
  let scroller!: HTMLElement;
  render(() => {
    const el = (
      <div
        style="position: absolute; width: 60px; height: 40px;"
        ref={(x: HTMLElement) => {
          scroller = x;
        }}
      >
        <div style="height: 40px;">
          <button
            type="button"
            aria-haspopup="menu"
            data-tip="What the button does"
            style="width: 20px; height: 20px;"
            ref={(x: HTMLButtonElement) => {
              button = x;
            }}
          >
            …
          </button>
        </div>
        <Show when={popover}>
          {() => (
            <Popover anchor={button} column={null} title="Settings" onClose={() => popover.set(false)}>
              <input aria-label="Name" />
            </Popover>
          )}
        </Show>
      </div>
    );
    installTooltips(root);
    return el as never;
  }, root);
  scroller.style.display = 'none';
  parts[name] = { root, button, scroller, popover };
}

const rows: MenuItem[] = [
  { id: 'a', label: 'Rename', run: () => {} },
  { id: 'b', label: 'More', items: [{ id: 'c', label: 'Copy', run: () => {} }] },
];
const frame = () => new Promise<number>((done) => requestAnimationFrame(done));
let part = parts.plain;
let at: Where = 'plain';
let close = () => {};

let reads = 0;
const counted = Element.prototype.getBoundingClientRect;
Element.prototype.getBoundingClientRect = function () {
  reads++;
  return counted.call(this);
};
const box = (el: Element) => {
  const r = counted.call(el);
  return { left: r.left, top: r.top, right: r.right, bottom: r.bottom };
};
const floating = (kind: Kind) =>
  [...part.root.querySelectorAll<HTMLElement>('[popover]')].filter(
    (e) =>
      e.matches(':popover-open') &&
      !e.hasAttribute('data-float-away') &&
      (kind === 'tip') === (e.getAttribute('role') === 'tooltip'),
  );

const floats = {
  /** The button of `where` with its top left corner at a point of the window. */
  put(where: Where, x: number, y: number): void {
    close();
    for (const p of Object.values(parts)) p.scroller.style.display = 'none';
    at = where;
    part = parts[where];
    const { k } = holders[where];
    part.scroller.style.cssText = `position: absolute; width: 60px; height: 40px; left: ${x / k}px; top: ${y / k}px;`;
  },
  async open(kind: Kind): Promise<void> {
    part.button.focus({ focusVisible: true } as FocusOptions);
    if (kind === 'menu') close = openMenu({ below: part.button }, rows);
    if (kind === 'popover') {
      part.popover.set(true);
      close = () => part.popover.set(false);
    }
    await frame();
    await frame();
    for (const a of part.root.getAnimations({ subtree: true })) a.finish();
  },
  async flyout(): Promise<void> {
    const row = [...part.root.querySelectorAll<HTMLElement>('[role="menuitem"]')][1];
    row.click();
    await frame();
    for (const a of part.root.getAnimations({ subtree: true })) a.finish();
  },
  /** What floats, in the window's px, with the button's box. */
  boxes: (kind: Kind) => ({ button: box(part.button), floating: floating(kind).map(box) }),
  /** Moves the button with no event (its row laid out again), then lets it stand. */
  async move(dx: number, dy: number): Promise<void> {
    const { k } = holders[at];
    part.scroller.style.left = `${Number.parseFloat(part.scroller.style.left) + dx / k}px`;
    part.scroller.style.top = `${Number.parseFloat(part.scroller.style.top) + dy / k}px`;
    for (let i = 0; i < 8; i++) await frame();
  },
  /** Scrolls the button out of its scroller, or back. */
  async scroll(top: number): Promise<void> {
    part.scroller.style.overflow = 'auto';
    (part.scroller.firstElementChild as HTMLElement).style.height = '400px';
    part.scroller.scrollTop = top;
    for (let i = 0; i < 4; i++) await frame();
  },
  /** The button drawn or not (`display: none`). */
  async drawn(on: boolean): Promise<void> {
    part.button.style.display = on ? '' : 'none';
    for (let i = 0; i < 4; i++) await frame();
  },
  scrolls(): void {
    part.scroller.style.overflow = 'auto';
    (part.scroller.firstElementChild as HTMLElement).style.height = '400px';
  },
  /** The boxes read over `n` frames in which nothing moves. */
  async still(n: number): Promise<number> {
    for (let i = 0; i < 10; i++) await frame();
    reads = 0;
    for (let i = 0; i < n; i++) await frame();
    return reads;
  },
  async remove(): Promise<void> {
    part.scroller.tabIndex = -1;
    part.button.remove();
    await frame();
  },
  restore(): void {
    part.scroller.removeAttribute('tabindex');
    part.scroller.firstElementChild!.append(part.button);
  },
  /** What has the focus: its text, its role or its name. */
  focus(): string {
    let a = document.activeElement;
    while (a?.shadowRoot) a = a.shadowRoot.activeElement;
    if (a === part.button) return 'button';
    if (a === part.scroller) return 'scroller';
    return a?.getAttribute('aria-label') ?? a?.textContent ?? '';
  },
  expanded: () => part.button.getAttribute('aria-expanded'),
};
declare global {
  interface Window {
    floats: typeof floats;
  }
}
window.floats = floats;
