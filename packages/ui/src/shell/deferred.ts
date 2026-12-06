/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shell's rare paths, loaded on first use so the shell view's first chunks do not carry them: where the focus goes
// when a group folds whole (shell §3.2, dom §7), a captioned rail button's name (styles §10).

import { captionName } from '../components/toolbar/caption-name.js';
import { deepActiveElement } from '../dom/index.js';
import { foldPlace } from './fold-place.js';
import { isFolded } from './folds.js';
import type { ShellModel } from './shell-model.js';

const shown = (el: Element | null | undefined): el is HTMLElement =>
  !!el && !el.closest('[hidden], [inert], [data-shown="false"]');

/** A captioned rail button's name and shortcut (styles §10, a name holds the visible words). */
export function nameCaptioned(el: HTMLElement, item: { readonly title: string; readonly caption?: string }): void {
  const n = captionName(item.title, item.caption);
  el.setAttribute('aria-label', n.name);
  if (n.keys) el.setAttribute('aria-keyshortcuts', n.keys);
}

/**
 * A header's fold pressed on `group` (its `data-group`, its open view's frame): a group folded whole (the right column
 * into the rail, the left to its strip, the bottom to its button), with the focus left in it or on the page, gives the
 * focus to the button that brings it back: its open view's rail or strip button when shown, else the rail's More (the
 * rail out of room); the bottom group's fold button; with none, the main area. Never the page: its node is hidden, and
 * the focus left on it went there. A focus elsewhere (a press that focuses nothing) stays.
 */
export function toFoldedButton(group: HTMLElement, shell: ShellModel): void {
  const l = shell.layout.value;
  const id = group.dataset.group!;
  const ref = group.querySelector('[data-msui-view]')?.getAttribute('data-msui-view');
  const place = foldPlace(l, id);
  const now = deepActiveElement();
  const had = !now || now === document.body || group.contains(now);
  if (!had || !isFolded(l, id) || !place || place.kind === 'header') return;
  const root = group.closest('[data-msui-shell]');
  if (!root) return;
  let to: HTMLElement | undefined;
  if (place.kind === 'button') {
    const b = root.querySelector('[data-bottom-fold]');
    if (shown(b)) to = b;
  } else {
    const buttons = [...root.querySelectorAll<HTMLElement>('[data-rail-button], [data-edge-button]')].filter(shown);
    // its view's button, else the rail's More (no view's: its tip the labels' `more`)
    to =
      buttons.find((b) => b.dataset.ref === ref) ??
      (place.home === 'right' ? buttons.find((b) => !b.dataset.ref && b.dataset.tip === shell.labels.more) : undefined);
  }
  (to ?? root.querySelector<HTMLElement>('[data-msui-shell-main]'))?.focus({ preventScroll: true });
}
