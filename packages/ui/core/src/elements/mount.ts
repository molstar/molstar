/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { installTooltips } from '../components/tooltip/tooltip.js';
import type { Child } from '../dom/jsx-types.js';
import { renderRoot } from '../styles/root.js';
import { ThemeAttribute, type ThemeName } from '../styles/theme.js';
import { classes } from './_generated/mount.module.css.js';

export interface MountOptions {
  /** The element's theme. Default: the one it has (`data-msui-theme`), else `auto`, the system's light or dark. */
  theme?: ThemeName;
}

/**
 * Puts content in an element of a page (styles §9.1), after what is in it: with the UI's styles, the theme's ground, ink
 * and font, and the tips of what has a `title`. The element carries the theme (`data-msui-theme`, the page's to change
 * later), so a host's own colors are tokens set on it. Returns what takes the content off and leaves the element as it
 * was: a page that removes the element calls it.
 */
export function mountUi(el: HTMLElement, content: () => Child, options: MountOptions = {}): () => void {
  if (!el.isConnected) throw new Error('mountUi: the element is not in the page yet');
  const theme = el.getAttribute(ThemeAttribute);
  const root = el.classList.contains('msui-root');
  el.setAttribute(ThemeAttribute, options.theme ?? theme ?? 'auto');
  el.classList.add(classes.ground);
  const restore = () => {
    if (theme === null) el.removeAttribute(ThemeAttribute);
    else el.setAttribute(ThemeAttribute, theme);
    el.classList.remove(classes.ground);
    el.classList.toggle('msui-root', root);
    if (!el.classList.length) el.removeAttribute('class');
  };
  let remove: (() => void) | undefined;
  try {
    remove = renderRoot(() => {
      const made = content();
      installTooltips(el);
      return made;
    }, el);
  } catch (e) {
    restore();
    throw e;
  }
  return () => {
    if (!remove) return;
    remove();
    remove = undefined;
    restore();
  };
}
