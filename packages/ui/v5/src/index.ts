/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Arpit Agarwal <79632012+Aarpit688@users.noreply.github.com>
 */

import { createElement } from 'react';
import { Plugin } from '@molstar/plugin-ui-v5/plugin';
import { PluginUIContext } from '@molstar/plugin-ui-v5/context';
import type { PluginUISpec } from '@molstar/plugin-ui-v5/spec';

export async function createPluginUI(options: {
  target: HTMLElement;
  /** May return a function that unmounts the UI, it is called when the plugin is disposed */
  render: (component: any, container: Element) => any;
  spec: PluginUISpec;
  onBeforeUIRender?: (ctx: PluginUIContext) => Promise<void> | void;
}) {
  const { spec, target, onBeforeUIRender, render } = options;
  const ctx = new PluginUIContext(spec);
  await ctx.init();
  if (onBeforeUIRender) {
    await onBeforeUIRender(ctx);
  }
  const unmount = render(createElement(Plugin, { plugin: ctx }), target);
  if (typeof unmount === 'function') ctx.unmountUI = unmount;
  try {
    await ctx.canvas3dInitialized;
  } catch {
    // Error reported in UI/console elsewhere.
  }
  return ctx;
}
