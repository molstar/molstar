/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A view's handle's press (shell §2.1, A view's handle): its view's places as a menu, in every layout (the compact one
// too: the drag is the desktop's, `DockDrag`; the menu is not). A click after a drag never reaches it (the drag's).

import { openMenuBelow } from '../components/context-menu/context-menu.js';
import { eventTarget, on } from '../dom/index.js';
import { placementRows } from './placement-items.js';
import type { ShellModel } from './shell-model.js';
import { ViewHandleAttr } from './view-handle.js';

/**
 * Listens on the shell's root (in the view's scope): a click, Shift+F10 or the menu key on a view's handle of this shell
 * whose press is the shell's (not one whose press is its own, `data-own-press`) opens its places under it, the focus in
 * the menu from the keys.
 */
export function handleMenus(shell: ShellModel, root: HTMLElement): void {
  const places = (e: MouseEvent | KeyboardEvent) => {
    const el = (eventTarget(e) as Element | null)?.closest?.<HTMLElement>(`[${ViewHandleAttr}]:not([data-own-press])`);
    const ref = el?.getAttribute(ViewHandleAttr);
    if (!el || !ref || el.closest('[data-msui-shell]') !== root || !shell.view(ref)) return;
    e.preventDefault();
    openMenuBelow(el.closest<HTMLElement>('.msui-root') ?? root, el, placementRows(shell, ref), undefined, {
      pointer: e.detail > 0,
    });
  };
  on<MouseEvent>(root, 'click', places);
  on<KeyboardEvent>(root, 'keydown', (e) => {
    if ((e.key === 'F10' && e.shiftKey) || e.key === 'ContextMenu') places(e);
  });
}
