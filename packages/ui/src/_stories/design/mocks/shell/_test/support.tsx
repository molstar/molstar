/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Child, render } from '../../../../../dom/index.js';

// What the shell mocks' twins share: a mount, and a press in the browser's event order.

let disposers: (() => void)[] = [];

export function mount(content: () => Child): HTMLElement {
  const container = document.createElement('div');
  container.setAttribute('data-msui-theme', 'light');
  document.body.append(container);
  disposers.push(render(content, container));
  return container;
}

export function unmountAll() {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
}

/** A press as a browser sends it: pointerdown, mousedown, pointerup, mouseup, click. */
export function press(el: Element) {
  const init = { bubbles: true, cancelable: true, composed: true, button: 0 };
  const Pointer = typeof PointerEvent === 'undefined' ? MouseEvent : PointerEvent;
  el.dispatchEvent(new Pointer('pointerdown', init));
  el.dispatchEvent(new MouseEvent('mousedown', init));
  el.dispatchEvent(new Pointer('pointerup', init));
  el.dispatchEvent(new MouseEvent('mouseup', init));
  el.dispatchEvent(new MouseEvent('click', init));
}

export function key(el: Element, k: string) {
  el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));
  el.dispatchEvent(new KeyboardEvent('keyup', { key: k, bubbles: true, cancelable: true }));
}

/** A button by its accessible name (its label, `aria-label` or tip) under `root`. */
export function button(root: ParentNode, name: string): HTMLElement {
  const all = [...root.querySelectorAll<HTMLElement>('button, [role="radio"], [role^="menuitem"]')];
  const found = all.find(
    (b) =>
      b.getAttribute('aria-label') === name || b.getAttribute('data-tip') === name || b.textContent?.trim() === name,
  );
  if (!found)
    throw new Error(
      `no button "${name}" among: ${all.map((b) => b.getAttribute('aria-label') ?? b.textContent?.trim()).join(', ')}`,
    );
  return found;
}

/** A menu row by its label, in the document (menus mount where they open). */
export function menuRow(label: string): HTMLElement {
  return button(document, label);
}
