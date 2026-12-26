/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The UI's theme (F-THEME-1) and the viewer's styles (F-THEME-2; viewer › Themes). The theme is `@molstar/ui`'s
// tokens on the viewer's root (`data-msui-theme`), the spec's until the person picks one, then kept in the plugin's
// `layout` store (`settings.set`, never in a session). The list of themes, their names and which are dark are
// `@molstar/ui/styles/theme`'s. Its light or dark is the plugin's `uiTheme`: the canvas's
// background follows it while `look.behavior.background-follows-ui` is on (the viewer spec's `backgroundFollowsTheme`,
// default on, the host's layer), never over a background the person set; the chrome over the canvas follows the
// canvas's own color (F-SHELL-14). The viewer's own styles are in `@molstar/ui`'s cascade layers and scoped to its
// root, so a host's unlayered styles win and another Mol* UI on the page is untouched.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { defineElements } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { defineStyles } from '@molstar/ui/styles/registry';
import { isThemeName, type ThemeName } from '@molstar/ui/styles/theme';
import { codedError, type StructPlugin } from '@molstar/struct-plugin';
import { ViewerRoot } from './root.js';
import { themeProblem } from './values.js';

/** The theme shown: the person's kept one (`layout.theme`), else the spec's. */
export function themeState(plugin: StructPlugin, fallback: ThemeName = 'auto'): ReadonlyState<ThemeName> {
  const layout = plugin.models.settings.group('layout');
  return derive(layout, (v) => (isThemeName(v.theme) ? v.theme : fallback));
}

/** The theme the person picked (`layout.theme`), none while they picked none: the spec's or the page's shows. */
export function pickedTheme(plugin: StructPlugin): ReadonlyState<ThemeName | undefined> {
  return derive(plugin.models.settings.person('layout'), (v) => (isThemeName(v.theme) ? v.theme : undefined));
}

/** The person's theme, kept (a command, so a picker of the page's own does the same). */
export async function setTheme(plugin: StructPlugin, theme: ThemeName): Promise<void> {
  await plugin.commands.run('settings.set', { area: 'layout', values: { theme } }, { origin: 'person' });
}

/** What reads the page's colors again when its theme is said (viewer › Themes, The page's colors), by plugin. */
const PageReaders = new WeakMap<StructPlugin, () => void>();

/** `read` called at each `setPageTheme`, until the returned function. */
export function onPageTheme(plugin: StructPlugin, read: () => void): () => void {
  PageReaders.set(plugin, read);
  return () => void PageReaders.delete(plugin);
}

/**
 * The page's theme from now on: kept nowhere, the person's later pick over it; none: the person's, or the spec's. Throws
 * on what is no theme.
 */
export function setPageTheme(plugin: StructPlugin, theme: ThemeName | undefined): void {
  const why = theme === undefined ? undefined : themeProblem(theme);
  if (why) throw codedError('struct.viewer.invalid-value', `theme: ${why}`, undefined, undefined, { field: 'theme' });
  plugin.models.settings.setHost('layout', { theme });
  PageReaders.get(plugin)?.();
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
  [${ViewerRoot}] [data-struct-scale] {
    pointer-events: none;
  }
  [${ViewerRoot}] [data-struct-looks] {
    display: grid;
    justify-items: end;
    gap: var(--msui-space-2);
    max-width: 16rem;
    pointer-events: none;
  }
  [${ViewerRoot}] [data-home-key]::before {
    content: attr(data-key-hint);
    color: var(--msui-text-muted);
  }
  [${ViewerRoot}] [data-scene-actions] {
    display: grid;
  }
  [${ViewerRoot}] [data-scene-panel] [data-compact] [data-scene-word] {
    display: none;
  }
  [${ViewerRoot}] [data-scene-panel] [role='toolbar'][data-compact] {
    flex-wrap: wrap;
  }
  [${ViewerRoot}] [data-scene-panel] [role='toolbar'] > button {
    flex: none;
  }
  [${ViewerRoot}] [data-scene-close] {
    display: none;
  }
  [${ViewerRoot}] [data-scene-parts],
  [${ViewerRoot}] [data-scene-stack] {
    display: flex;
    flex: 1;
    flex-direction: column;
    min-height: 0;
  }
  [${ViewerRoot}] [data-scene-size] {
    display: none;
  }
  [${ViewerRoot}] [data-scene-half] [data-view-part],
  [${ViewerRoot}] [data-scene-half] [data-state-tree-cell] {
    flex-basis: auto;
  }
  [${ViewerRoot}] [data-scene-apart] [data-scene-parts] {
    position: relative;
    flex: 1 1 auto;
  }
  [${ViewerRoot}] [data-scene-apart] [data-scene-size] {
    display: block;
    flex: none;
    height: calc(max(var(--scene-rows), 4) * var(--msui-row) + var(--msui-space-2));
    max-height: 420px;
  }
  [${ViewerRoot}] [data-scene-apart] [data-scene-stack] {
    position: absolute;
    inset: 0;
  }
  @media (pointer: coarse) {
    [${ViewerRoot}] [data-scene-close] {
      display: contents;
    }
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
