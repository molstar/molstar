/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { on } from '../dom/index.js';
import type { ShellModel } from './shell-model.js';

/**
 * A pane's hover and focus outside the region (a window's view, a window's pane maximized), fed to the model as the
 * region's are (shell §2.1): the pointer over `el`, the focus in it.
 */
export function paneInputs(shell: ShellModel, el: HTMLElement, pane: () => string | undefined): void {
  on(el, 'pointerover', () => shell.setPaneHovered(pane()));
  on(el, 'pointerleave', () => shell.setPaneHovered(undefined));
  on(el, 'focusin', () => shell.setPaneFocused(pane()));
  on(el, 'focusout', (e: FocusEvent) => {
    if (!el.contains(e.relatedTarget as Node | null)) shell.setPaneFocused(undefined);
  });
}
