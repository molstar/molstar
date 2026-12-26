/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';

/**
 * The canvas's menus with no viewer (viewer › Selection › Menus): a right click, a press held on touch and the menu key
 * on `element`, the one the canvas fills (`createStructCanvas`'s). Their code loads now, apart from the page's start; one
 * that does not load is said in the plugin's log. The menu key opens one where the page lets `element` take the focus
 * (`tabindex="0"`). Once a plugin; `dispose()` takes them away, the plugin's own dispose too.
 */
export function mountCanvasMenus(plugin: StructPlugin, element: HTMLElement): { dispose(): void } {
  let detach: (() => void) | undefined;
  let gone = false;
  void Promise.all([import('./canvas-menus.js'), import('./viewer-menus.js')]).then(
    ([m, { aloneMenuHost }]) => {
      if (!gone) detach = m.attachPluginMenus(plugin, element, aloneMenuHost(plugin));
    },
    () => {
      if (!gone)
        plugin.models.log.write({
          text: 'The canvas’s menus did not load: the page’s connection, or a new version of it',
          kind: 'warning',
        });
    },
  );
  return {
    dispose() {
      gone = true;
      detach?.();
      detach = undefined;
    },
  };
}
