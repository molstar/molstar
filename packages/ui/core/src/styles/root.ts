/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Child } from '../dom/jsx-types.js';
import { render } from '../dom/render.js';
import { onCleanup } from '../dom/scope.js';
import './base.js';
import { adoptStyles, releaseStyles, type StyleRoot } from './registry.js';
import { ThemeAttribute } from './theme.js';

// A root of the UI (styles §9): an element with the styles where it is and the reset on it.

/**
 * Marks `el` a root (`.msui-root`) by where it is now: not inside another, or with a theme of its own (styles §9.1).
 */
export function markRoot(el: HTMLElement): void {
  el.classList.toggle('msui-root', el.hasAttribute(ThemeAttribute) || !el.parentElement?.closest('.msui-root'));
}

/**
 * Renders into `host`, an element in the page, as a root: the styles adopted into its document or shadow root. Returns
 * what takes the content away and releases them; so does the end of its scope.
 */
export function renderRoot(content: () => Child, host: HTMLElement): () => void {
  const root = host.getRootNode() as StyleRoot;
  adoptStyles(root);
  markRoot(host);
  try {
    return render(() => {
      onCleanup(() => releaseStyles(root));
      return content();
    }, host);
  } catch (e) {
    releaseStyles(root);
    throw e;
  }
}
