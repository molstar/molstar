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

/** The mounts on an element, the latest last, each with its theme; and the element as it was before the first. */
interface Mounts {
  readonly live: { readonly theme: string }[];
  readonly theme: string | null;
  readonly root: boolean;
}
const mounts = new WeakMap<HTMLElement, Mounts>();

/**
 * Puts content in an element of a page (styles §9.1), after what is in it: with the UI's styles, the theme's ground, ink
 * and font, and the tips of what has a `title`. The element carries the theme (`data-msui-theme`, the page's to change
 * later), so a host's own colors are tokens set on it. Returns what takes the content off and, the last one on the
 * element gone, leaves the element as it was: a page that removes the element calls it.
 */
export function mountUi(el: HTMLElement, content: () => Child, options: MountOptions = {}): () => void {
  if (!el.isConnected) throw new Error('mountUi: the element is not in the page yet');
  const has = el.getAttribute(ThemeAttribute);
  const on = mounts.get(el) ?? { live: [], theme: has, root: el.classList.contains('msui-root') };
  const mount = { theme: options.theme ?? has ?? 'auto' };
  mounts.set(el, on);
  on.live.push(mount);
  el.setAttribute(ThemeAttribute, mount.theme);
  el.classList.add(classes.ground);
  const restore = () => {
    const latest = on.live.at(-1) === mount;
    on.live.splice(on.live.indexOf(mount), 1);
    const theme = on.live.at(-1)?.theme ?? on.theme;
    if (theme === null) el.removeAttribute(ThemeAttribute);
    else if (latest) el.setAttribute(ThemeAttribute, theme);
    if (on.live.length) return;
    mounts.delete(el);
    el.classList.remove(classes.ground);
    el.classList.toggle('msui-root', on.root);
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
