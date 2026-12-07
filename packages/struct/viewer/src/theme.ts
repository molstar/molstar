/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The UI's theme (F-THEME-1) and the viewer's styles (F-THEME-2; viewer › Themes). The theme is `@molstar/ui`'s
// tokens on the viewer's root (`data-msui-theme`), the spec's until the person picks one, then kept in the plugin's
// `layout` store (`settings.set`, never in a session). Its light or dark is the plugin's `uiTheme`: the canvas's
// background follows it while `look.behavior.background-follows-ui` is on (the viewer spec's `backgroundFollowsTheme`,
// default on, the host's layer), never over a background the person set; the chrome over the canvas follows the
// canvas's own color (F-SHELL-14). The viewer's own styles are in `@molstar/ui`'s cascade layers and scoped to its
// root, so a host's unlayered styles win and another Mol* UI on the page is untouched.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { defineElements } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ViewerRoot } from './root.js';
import { type UiTheme, UiThemes } from './spec.js';

/** The theme after `theme` in the rail's cycle (`view.next-theme`). */
export function nextTheme(theme: UiTheme): UiTheme {
  return UiThemes[(UiThemes.indexOf(theme) + 1) % UiThemes.length];
}

const isTheme = (v: unknown): v is UiTheme => typeof v === 'string' && (UiThemes as readonly string[]).includes(v);

/** The theme shown: the person's kept one (`layout.theme`), else the spec's. */
export function themeState(plugin: StructPlugin, fallback: UiTheme = 'auto'): ReadonlyState<UiTheme> {
  const layout = plugin.models.settings.group('layout');
  return derive(layout, (v) => (isTheme(v.theme) ? v.theme : fallback));
}

/**
 * Light or dark: what the plugin's `models.settings.uiTheme` takes (the background behavior follows it; viewer ›
 * Themes).
 * Blue and contrast are dark; auto is the platform's (`prefers-color-scheme`).
 */
export function themeKind(theme: UiTheme, platformDark: boolean): 'light' | 'dark' {
  return theme === 'light' ? 'light' : theme === 'auto' ? (platformDark ? 'dark' : 'light') : 'dark';
}

/** The theme the person picked (`layout.theme`), none while they picked none (the spec's shows). */
export function pickedTheme(plugin: StructPlugin): ReadonlyState<UiTheme | undefined> {
  return derive(plugin.models.settings.group('layout'), (v) => (isTheme(v.theme) ? v.theme : undefined));
}

/** The themes' names as a person reads them (the rail's Theme menu, Settings' Storage). */
export const ThemeLabels: Readonly<Record<UiTheme, string>> = {
  auto: 'Auto (system)',
  light: 'Light',
  dark: 'Dark',
  blue: 'Blue',
  contrast: 'High contrast',
};

/** Keeps the person's theme (a command, so a host's picker does the same). */
export async function setTheme(plugin: StructPlugin, theme: UiTheme): Promise<void> {
  await plugin.commands.run('settings.set', { area: 'layout', values: { theme } }, { origin: 'person' });
}

/**
 * Where a browser keeps the person's theme (`localStorage`): the app's page reads this key in an inline script before
 * its first paint (`apps/struct-viewer/src/index.html`), so the two agree on this key and on `data-msui-theme`.
 */
export const ThemeStorageKey = 'struct-viewer/theme';

/** What a theme's keeping needs of `localStorage`. */
export type ThemeStorage = Pick<Storage, 'getItem' | 'setItem' | 'removeItem'>;

/** The page's `localStorage`, or none (absent, or its access throws: a blocked or private browser). */
function pageStorage(): ThemeStorage | undefined {
  try {
    return typeof localStorage === 'undefined' ? undefined : localStorage;
  } catch {
    return undefined;
  }
}

/** The theme a browser kept, or `undefined` (none kept, an unknown value, storage unavailable: the spec's default). */
export function readStoredTheme(storage: ThemeStorage | undefined = pageStorage()): UiTheme | undefined {
  try {
    const v = storage?.getItem(ThemeStorageKey);
    return isTheme(v) ? v : undefined;
  } catch {
    return undefined;
  }
}

/** Keeps the theme in the browser; false when the storage refused (the theme then lasts the visit). */
export function writeStoredTheme(theme: UiTheme, storage: ThemeStorage | undefined = pageStorage()): boolean {
  try {
    if (!storage) return false;
    storage.setItem(ThemeStorageKey, theme);
    return true;
  } catch {
    return false;
  }
}

/** Forgets the kept theme (the next visit starts with the spec's); false when the storage refused. */
export function forgetStoredTheme(storage: ThemeStorage | undefined = pageStorage()): boolean {
  try {
    if (!storage) return false;
    storage.removeItem(ThemeStorageKey);
    return true;
  } catch {
    return false;
  }
}

/**
 * Keeps each theme `theme` picks in the browser (the person's, `pickedTheme`: none picked writes nothing, so a theme
 * forgotten stays forgotten); the returned function stops it.
 */
export function keepTheme(theme: ReadonlyState<UiTheme | undefined>, storage?: ThemeStorage): () => void {
  const sub = theme.subscribe((t) => void (t && writeStoredTheme(t, storage)));
  return () => sub.unsubscribe();
}

export { ViewerRoot } from './root.js';

/**
 * The viewer's own CSS: layered (`msui.components`, under every unlayered host rule) and scoped to its root. Layout
 * only: the components and tokens draw everything else (viewer › Visual language). The sequence band's pane joins the
 * canvas seamlessly (viewer › Sequence, Join): no hairline on either side of it, no active-pane line on it or its split's
 * other panes, no panel surface, shadow or padding (by the band's element, whatever the panes' order).
 * The root takes no focus ring: it is focused by script only, as the command menu closes with its opener gone (viewer ›
 * Command menu).
 */
export const ViewerCss = `@layer msui.components {
  [${ViewerRoot}] {
    position: relative;
    display: flex;
    width: 100%;
    height: 100%;
    min-width: 0;
    min-height: 0;
    overflow: hidden;
    background: var(--msui-bg);
    color: var(--msui-text);
    font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
  }
  [${ViewerRoot}]:focus {
    outline: none;
  }
  [${ViewerRoot}] [data-struct-canvas] {
    position: absolute;
    inset: 0;
  }
  [${ViewerRoot}] [data-dir] > [data-pane][data-pane]:has([data-struct-sequence-band])::after,
  [${ViewerRoot}] [data-dir] > [data-pane][data-pane]:has([data-struct-sequence-band])::before,
  [${ViewerRoot}] [data-dir] > [data-pane][data-pane]:has([data-struct-sequence-band]) + [data-pane]::before,
  [${ViewerRoot}] [data-dir] > [data-pane][data-pane]:has([data-struct-sequence-band]) ~ [data-pane]::after,
  [${ViewerRoot}] [data-dir] > [data-pane][data-pane]:has(+ [data-pane] [data-struct-sequence-band])::after {
    display: none;
  }
  [${ViewerRoot}] [data-group]:has([data-struct-sequence-band]) {
    background: none;
    box-shadow: none;
  }
  [${ViewerRoot}] [data-view-body] :has(> * > [data-struct-sequence-band]) {
    padding: 0;
  }
  [${ViewerRoot}] [data-struct-looks] {
    display: grid;
    justify-items: end;
    gap: var(--msui-space-2);
    max-width: 16rem;
    pointer-events: none;
  }
  [${ViewerRoot}] [data-struct-menu-layer] {
    display: contents;
  }
  [${ViewerRoot}] [data-struct-menu-layer] > * {
    transition: opacity var(--msui-motion-fast) var(--msui-ease);
  }
  [${ViewerRoot}] [data-struct-menu-layer][data-previewing] > * {
    opacity: 0.3;
  }
  [${ViewerRoot}] [data-struct-legend],
  [${ViewerRoot}] [data-struct-preview-chip] {
    padding: var(--msui-space-2);
    border-radius: var(--msui-radius-md);
    background: var(--msui-surface-raised);
    color: var(--msui-text);
    box-shadow: var(--msui-shadow-float);
  }
}`;

let defined = false;

/** Registers the viewer's styles once (adopted with `@molstar/ui`'s by every root that takes them). */
export function defineViewerStyles(): void {
  if (defined) return;
  defined = true;
  defineStyles('struct-viewer', ViewerCss);
}

/**
 * Adopts the UI's styles (the viewer's with them) into the document or shadow root it is connected in, and gives them
 * up when it leaves: a viewer made on a detached element adopts nothing until it is placed. The styles go to the
 * root's adopted sheets (or the document's head, a shadow root's first child), never into the host's element.
 */
class ViewerStyles extends UiElement<never> {
  static readonly tag = 'struct-viewer-styles';
  protected render(): null {
    return null;
  }
}

let elementDefined = false;

/** The element that holds the viewer's styles' adoption while it is connected (hidden, empty). */
export function viewerStylesElement(): HTMLElement {
  if (!elementDefined && typeof customElements !== 'undefined') {
    if (!customElements.get(ViewerStyles.tag)) defineElements([ViewerStyles]);
    elementDefined = true;
  }
  const el = document.createElement(ViewerStyles.tag);
  el.hidden = true;
  return el;
}
